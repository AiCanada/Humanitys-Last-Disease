"""Run fLPS2 on anonymous sequences and check distributed protein and DNA annotations."""

import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from collections.abc import Iterator
from pathlib import Path
from textwrap import wrap

PROGRAM = Path("fLPS2programs/bin/linux/fLPS2").resolve()
# The distributed ELF names the author's cluster loader. Use the host glibc.
COMMAND = ("/lib64/ld-linux-x86-64.so.2", PROGRAM)


def run(path: Path, flags: tuple[str, ...] | list[str] = ()) -> bytes:
    return subprocess.check_output([*COMMAND, *flags, path], timeout=900)


def annotations(raw: bytes, name: str, length: int) -> dict:
    items = []
    for line in raw.decode().splitlines():
        cols = line.split("\t")
        if len(cols) not in (9, 11) or cols[0] != name or int(cols[1]) != length:
            raise ValueError("Mismatched native fLPS sequence")
        items.append({"type": cols[2], "start": int(cols[4]), "end": int(cols[5]), "count": int(cols[6]),
                      "p": float(cols[7]), "signature": cols[8]})
    return {"length": length, "regions": len(items), "annotations": items}


def predict(rows: list[dict]) -> Iterator[dict]:
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "query.fasta"
        for row in rows:
            seq = row["value"]
            path.write_text(">query\n" + "\n".join(wrap(seq, 60)) + "\n")
            output = run(path, ["-n"] if row["kind"] == "dna" else [])
            yield {"index": row["index"], "values": annotations(output, "query", len(seq))}


def full_reference(archive: zipfile.ZipFile, target: str) -> bytes:
    """The GitHub ZIP stops at 60,000 DNA annotations. Check its entire prefix against McGill."""
    original = archive.read(target)
    if not target.startswith("fLPS2examples/output/human.promoters."):
        return original
    path = Path("fLPS2examples.tar.gz")
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != (
            "75690eed3ff5c6692ea1ac747aca34d460bb9e5c84bc7d1b7504823a63195438"
        ):
            raise ValueError("Invalid McGill example archive")
    with tarfile.open(path) as complete:
        for name in ("fLPS2examples/input/human.promoters.fasta", "fLPS2examples/README.about.examples"):
            if complete.extractfile(name).read() != archive.read(name):
                raise ValueError("The two fLPS distributions use different inputs or commands")
        data = complete.extractfile(target).read()
    if not data.startswith(original) or len(original.splitlines()) != 60000 or len(data.splitlines()) != 126201:
        raise ValueError("The complete DNA reference disagrees with the GitHub subset")
    return data


def reference() -> Iterator[dict]:
    checks = {}
    with zipfile.ZipFile("source/fLPS2examples.zip") as archive, tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp) / "fLPS2examples"
        for name in ("YEAST.fasta", "YEAST.fasta.COMPOSITION", "human.promoters.fasta"):
            archive.extract(f"fLPS2examples/input/{name}", tmp)
        # Use all commands in README.about.examples, including the named-output option.
        for name, flags, pattern in (
            ("YEAST", ["-m10", "-M1000", "-o", "long", "-c", "equal", "-O", "YEAST"], "YEAST.9130."),
            ("YEAST", ["-m5", "-M25", "-t1e-05", "-rFYW", "-ooneline", "-d", "-O", "YEAST"], "YEAST.9406."),
            ("YEAST", ["-z", "thorough", "-o", "short", "-O", "YEAST"], "YEAST.9298."),
            ("YEAST", ["-o", "masked", "-O", "YEAST", "-c", "input/YEAST.fasta.COMPOSITION"], "YEAST.9490."),
            ("human.promoters", ["-n", "-o", "long", "-O", "human.promoters"], "human.promoters.9455."),
        ):
            before = set(folder.iterdir())
            subprocess.run([*COMMAND, *flags, f"input/{name}.fasta"], cwd=folder, stdout=sys.stderr,
                           check=True, timeout=900)
            output, = set(folder.iterdir()) - before
            target, = [p for p in archive.namelist() if p.startswith("fLPS2examples/output/" + pattern)]
            expected = full_reference(archive, target).splitlines()
            observed = output.read_bytes().splitlines()
            checks[pattern.rstrip(".")] = check = {"expected": len(expected), "observed": len(observed)}
            if expected != observed:
                pairs = zip(expected, observed, strict=False)
                i = next((i for i, (x, y) in enumerate(pairs) if x != y), min(len(expected), len(observed)))
                check["first_difference"] = i + 1
        # Report distribution differences independently of whether the program
        # reproduces this binary on the ordinary single-candidate input path.
        yield {"reference_files": checks}
        for name, kind in (("YEAST", "protein"), ("human.promoters", "dna")):
            fasta = folder / "input" / f"{name}.fasta"
            part = Path(tmp) / "native-check.fasta"
            part.write_text("".join(">" + entry for entry in fasta.read_text().split(">")[1:5]))
            raw = run(part, ["-n"] if kind == "dna" else [])
            by_name = {}
            for line in raw.splitlines(keepends=True):
                by_name.setdefault(line.split(b"\t")[0].decode(), []).append(line)
            for entry in fasta.read_text().split(">")[1:5]:
                header, *lines = entry.splitlines()
                value = "".join(lines)
                label = header.split()[0]
                native = annotations(b"".join(by_name.get(label, [])), label, len(value))
                yield {"kind": kind, "value": value, "expected": native}


if __name__ == "__main__":
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
