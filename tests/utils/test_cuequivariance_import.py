"""Keep the cuEquivariance import workaround local to the known PyTorch warning."""

import warnings

import pytest

from rfproteina.utils.verbosity import cuequivariance_import_warnings

_SCRIPT_WARNING = "`torch.jit.script` is deprecated. Please switch to `torch.compile` or `torch.export`."


def _warn(message=_SCRIPT_WARNING, filename="torch/jit/_script.py", category=FutureWarning):
    warnings.warn_explicit(message, category, filename, 1)


def test_only_known_torchscript_notice_is_filtered_during_cueq_import():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with cuequivariance_import_warnings():
            warnings.simplefilter("once")  # cuEquivariance resets the filter before its decorator runs.
            _warn()
            _warn("`torch.jit.script` is not supported in Python 3.14+ and may break.")
            _warn("Another PyTorch warning")
            _warn(category=UserWarning)
            warnings.simplefilter("always")
            _warn(filename="other_library.py")
        assert [notice.category for notice in caught] == [FutureWarning, FutureWarning, UserWarning, FutureWarning]
        assert caught[-1].filename == "other_library.py"
        _warn()
        assert len(caught) == 5


def test_failed_cueq_import_restores_warning_policy():
    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        with pytest.raises(ImportError, match="missing extension"), cuequivariance_import_warnings():
            warnings.simplefilter("once")
            _warn()
            raise ImportError("missing extension")
        with pytest.raises(FutureWarning, match="torch.jit.script"):
            _warn()
