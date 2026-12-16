"""Run fLPS2 on anonymous sequences and check distributed protein and DNA annotations."""

import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from collections import Counter
from collections.abc import Iterator
from itertools import zip_longest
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


def compare_reference(expected: bytes, observed: bytes, *, masked: bool = False) -> tuple[dict, dict]:
    """Keep the ordered release check separate from diagnostics that ignore line order."""
    left, right = expected.splitlines(), observed.splitlines()
    check = {"expected": len(left), "observed": len(right)}
    if left != right:
        check["first_difference"] = next(
            i for i, (a, b) in enumerate(zip_longest(left, right), 1) if a != b
        )
    # Subtract counts, not sets. Distributed files can contain duplicate records.
    delta = Counter(left)
    delta.subtract(right)
    details = {
        "reference_sha256": hashlib.sha256(expected).hexdigest(),
        "output_sha256": hashlib.sha256(observed).hexdigest(),
        "missing_lines": sum(n for n in delta.values() if n > 0),
        "extra_lines": sum(-n for n in delta.values() if n < 0),
        "reordered_only": left != right and not any(delta.values()),
    }
    if left == right and expected != observed:
        details["line_endings_only"] = True
    if masked:
        # Do not index by identifier. Some headers occur more than once.
        headers = bodies = 0
        for a, b in zip_longest(left, right):
            if a != b:
                if a is not None and b is not None and a.startswith(b">") and b.startswith(b">"):
                    headers += 1
                else:
                    bodies += 1
        details.update(changed_header_lines=headers, other_changed_lines=bodies)
    return check, details


def _native_cases(entries: list[str], raw: bytes, kind: str) -> Iterator[dict]:
    """Reject unrelated rows before treating a missing label as an empty result."""
    inputs = {}
    for entry in entries:
        header, *lines = entry.splitlines() or [""]
        fields = header.split()
        value = "".join(lines)
        if not fields or fields[0] in inputs or not value:
            raise ValueError("Invalid or duplicate fLPS control")
        inputs[fields[0]] = value
    if len(inputs) != 4:
        raise ValueError("Incomplete fLPS control set")
    by_name: dict[str, list[bytes]] = {label: [] for label in inputs}
    for line in raw.splitlines(keepends=True):
        label = line.split(b"\t", 1)[0].decode()
        if label not in by_name:
            raise ValueError("Unexpected fLPS control label")
        by_name[label].append(line)
    for label, value in inputs.items():
        native = annotations(b"".join(by_name[label]), label, len(value))
        yield {"kind": kind, "value": value, "expected": native}


def reference() -> Iterator[dict]:
    checks = {}
    diagnostics = {}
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
            key = pattern.rstrip(".")
            checks[key], diagnostics[key] = compare_reference(
                full_reference(archive, target), output.read_bytes(), masked="masked" in flags,
            )
        # Report distribution differences independently of whether the program
        # reproduces this binary on the ordinary single-candidate input path.
        yield {"reference_files": checks, "reference_diagnostics": diagnostics}
        for name, kind in (("YEAST", "protein"), ("human.promoters", "dna")):
            fasta = folder / "input" / f"{name}.fasta"
            part = Path(tmp) / "native-check.fasta"
            entries = fasta.read_text().split(">")[1:5]
            part.write_text("".join(">" + entry for entry in entries))
            raw = run(part, ["-n"] if kind == "dna" else [])
            yield from _native_cases(entries, raw, kind)


if __name__ == "__main__":
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
