"""Check cold CLI startup and the public tensor helper independently."""

import pickle
import subprocess
import sys
from typing import get_type_hints


def test_help_and_common_utilities_do_not_import_torch() -> None:
    # Other pytest modules can already have loaded torch during collection.
    script = """
import sys
from rfproteina.disease.cli import build_parser
from rfproteina.utils import common

assert "--help" in build_parser().format_help()
assert common.listmap(str, [1, 2]) == ["1", "2"]
assert {"torch", "ensure_dtype"} <= set(dir(common))
assert not hasattr(common, "unknown_attribute")
assert "torch" not in sys.modules
assert "beartype" not in sys.modules
"""
    subprocess.run([sys.executable, "-B", "-c", script], check=True)


def test_common_tensor_helper_keeps_its_public_api() -> None:
    import torch

    from rfproteina.utils import common
    from rfproteina.utils.common import ensure_dtype

    assert common.torch is torch
    assert common.ensure_dtype is ensure_dtype
    assert ensure_dtype.__module__ == "rfproteina.utils.common"
    assert pickle.loads(pickle.dumps(ensure_dtype)) is ensure_dtype
    assert get_type_hints(ensure_dtype) == {"tensor": torch.Tensor, "dtype": torch.dtype, "return": torch.Tensor}
    value = torch.tensor([1, 2], dtype=torch.int64)
    assert ensure_dtype(value, torch.int64) is value
    converted = ensure_dtype(value, torch.float32)
    assert converted.dtype == torch.float32 and converted.tolist() == [1.0, 2.0]
