"""Tensor-only helper for common.py, kept separate from CLI and path utilities."""

import torch


def ensure_dtype(tensor: torch.Tensor, dtype: torch.dtype) -> torch.Tensor:
    """Convert tensor to target dtype if it's not already that dtype."""
    return tensor if tensor.dtype == dtype else tensor.to(dtype)
