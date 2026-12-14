"""Run unmodified-chain pICalculax with a Python 3 print-syntax conversion only."""

import contextlib
import io
import json
import sys
from collections.abc import Iterator
from lib2to3.refactor import RefactoringTool
from pathlib import Path
from types import ModuleType

from rdkit import Chem


def load() -> ModuleType:
    source = Path("source/pICalculax.py")
    sys.path.insert(0, str(source.parent.resolve()))
    converter = RefactoringTool(["lib2to3.fixes.fix_print"])
    code = str(converter.refactor_string(source.read_text() + "\n", source.name))
    module = ModuleType("pICalculax")
    exec(compile(code, source.name, "exec"), module.__dict__)
    return module


def reference(native: ModuleType) -> Iterator[dict]:
    published = {"ICECREAM": 4.14, "FATCAT": 5.02}
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        native.pred_fasta(list(published))
    observed = {seq: float(value) for value, seq in (line.split() for line in output.getvalue().splitlines())}
    if observed != published:
        raise ValueError("The printed predictions differ from the upstream README")
    for sequence, pi in published.items():
        yield {"kind": "protein", "value": sequence, "expected": {"isoelectric_point": pi}}


def predict(native: ModuleType, rows: list[dict]) -> Iterator[dict]:
    for row in rows:
        mol = Chem.MolFromFASTA(row["value"])
        if mol is not None:
            pkas, charges = native.find_pKas(mol)
            value = float(native.pI(pkas, charges))
            # 21 and +/-42 are native sentinel values when pI is undefined.
            if 0 <= value <= 14:
                yield {"index": row["index"], "values": {"isoelectric_point": value}}
                continue
        yield {"index": row["index"], "unsupported": True}


if __name__ == "__main__":
    program = load()
    result = reference(program) if "--reference" in sys.argv else predict(program, json.load(sys.stdin))
    json.dump(list(result), sys.stdout, allow_nan=False)
