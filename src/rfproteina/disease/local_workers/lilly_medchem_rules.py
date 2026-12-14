"""Run the published Python driver in a private directory with anonymous IDs."""

import json
import re
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

SOURCE = Path("source").resolve()
STEMS = ("okmedchem", "bad0", "bad1", "bad2", "bad3")


def run(path: Path, folder: Path) -> Iterator[tuple[str, list[str]]]:
    command = [sys.executable, "-I", str(SOURCE / "Lilly_Medchem_Rules.py"), str(path)]
    with (folder / "okmedchem.smi").open("xb") as passed:
        subprocess.run(command, cwd=folder, stdout=passed, check=True, timeout=150)
    for stem in STEMS:
        output = folder / (stem + ".smi")
        yield stem, output.read_text().splitlines() if output.exists() else []


def reading(stem: str, line: str) -> tuple[str, dict]:
    parts = line.split(maxsplit=2)
    note = parts[2].strip() if len(parts) > 2 else ""
    match = re.search(r"\bD\((\d+)\)", note)
    return parts[1], {"outcome": stem, "demerits": int(match[1]) if match else None, "alerts": note}


def predict(rows: list[dict]) -> Iterator[dict]:
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        path = folder / "input.smi"
        path.write_text("".join(f"{r['value']} sample{r['index']}\n" for r in rows))
        results = {}
        for stem, lines in run(path, folder):
            for line in lines:
                name, values = reading(stem, line)
                if name in results:
                    raise ValueError("Repeated rule outcome")
                results[name] = values
        for row in rows:
            label = f"sample{row['index']}"
            if label not in results:
                raise ValueError("Missing rule outcome")
            yield {"index": row["index"], "values": results.pop(label)}
        if results:
            raise ValueError("Unmatched rule output")


def reference() -> Iterator[dict]:
    test = SOURCE / "test"
    path = test / "example_molecules.smi"
    rows = path.read_text().splitlines()
    if len(rows) != 35862:
        raise ValueError("Incomplete native test set")
    source = {row.split()[1]: row.split()[0] for row in rows}
    with tempfile.TemporaryDirectory() as temp:
        for stem, lines in run(path, Path(temp)):
            expected = (test / (stem + ".correct.smi")).read_text().splitlines()
            if not expected or len(expected) != len(lines) or any(
                x.split() != y.split() for x, y in zip(expected, lines, strict=True)
            ):
                raise ValueError(f"{stem} reference mismatch, {len(expected)} expected vs {len(lines)} observed")
            for line in expected:
                label, values = reading(stem, line)
                value = source.get(label)
                if value and re.fullmatch(r"[CONScnos0-9()=#-]+", value):
                    yield {"value": value, "kind": "ligand", "expected": values}
                    break
            else:
                raise ValueError(f"Missing integrated example for {stem}")


if __name__ == "__main__":
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
