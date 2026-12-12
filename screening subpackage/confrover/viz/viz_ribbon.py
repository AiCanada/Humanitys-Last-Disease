# Artificial Intelligence Canada Inc.
# Project H.U.M.A.N. V0.888
# High Utility Molecular Affinity Nexus
#
# Licensed under the Apache License, Version 2.0

"""Shaded secondary-structure ribbons for the headless NumPy movie exporter."""

import numpy as np


def _unit(vectors: np.ndarray) -> np.ndarray:
    return vectors / np.maximum(np.linalg.norm(vectors, axis=-1, keepdims=True), 1e-10)


def _surface(
    points: np.ndarray, ss: str, colors: np.ndarray, steps: int = 10, sides: int = 12
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sweep the profile used by template.html along a cubic backbone spline."""
    n = len(points)
    codes = np.array(list(ss))
    guides = points.copy()
    # Remove the pleat from strands without smoothing away a helical turn.
    guides[1:-1] += 0.25 * np.diff(points, n=2, axis=0) * (codes[1:-1, None] == "E")
    slopes = np.gradient(guides, axis=0)
    f = np.linspace(0, n - 1, (n - 1) * steps + 1)
    i = np.minimum(f.astype(int), n - 2)
    t = (f - i)[:, None]
    centers = (
        guides[i]
        + (guides[i + 1] - guides[i]) * t**2 * (3 - 2 * t)
        + t * (1 - t) * ((1 - t) * slopes[i] - t * slopes[i + 1])
    )
    tangent = _unit(np.gradient(centers, axis=0))

    # Keep the transverse axis continuous through alternating strand bends.
    # A straight run borrows its neighbour's frame or a perpendicular axis.
    edges = np.diff(points, axis=0)
    axes = np.zeros_like(points)
    axes[1:-1] = np.cross(edges[:-1], edges[1:])
    valid = np.flatnonzero(np.linalg.norm(axes, axis=1) > 1e-6)
    if valid.size:
        axes = axes[valid[np.maximum(0, np.searchsorted(valid, np.arange(n), side="right") - 1)]]
    else:
        axes[:] = np.eye(3)[np.argmin(np.abs(tangent[0]))]
    axes = _unit(axes)
    flips = (axes[1:] * axes[:-1]).sum(axis=1) < 0
    axes[1:] *= np.cumprod(np.where(flips, -1, 1))[:, None]
    normal = _unit(np.cross(tangent, axes[i] * (1 - t) + axes[i + 1] * t))
    across = np.cross(normal, tangent)

    residue = np.floor(f + 0.5).astype(int)
    helix, sheet = codes[residue] == "H", codes[residue] == "E"
    widths = np.where(helix, 1.05, np.where(sheet, 1.20, 0.36))
    heights = np.where(helix, 0.34, np.where(sheet, 0.28, 0.36))
    ends = np.flatnonzero((codes == "E") & np.r_[codes[1:] != "E", True])
    remaining = np.minimum(ends[np.searchsorted(ends, residue[sheet])] + 0.5, n - 1) - f[sheet]
    widths[sheet] = np.where(remaining < 1.7, 0.06 + (2.15 - 0.06) * remaining / 1.7, 1.20)
    for profile in (widths, heights):
        profile[:] = np.convolve(np.pad(profile, 2, mode="edge"), [0.1, 0.2, 0.4, 0.2, 0.1], mode="valid")
        profile[[0, -1]] = 0.01
    angle = np.arange(sides) * (2 * np.pi / sides)
    u = across[:, None] * np.cos(angle)[None, :, None]
    v = normal[:, None] * np.sin(angle)[None, :, None]
    w, h = widths[:, None, None], heights[:, None, None]
    vertices = centers[:, None] + w * u + h * v
    normals = _unit(u / w + v / h)
    return vertices, normals, colors[residue, None, :]


def _spans(start: np.ndarray, end: np.ndarray, limit: int) -> tuple[np.ndarray, np.ndarray]:
    """Expand clipped, half-open pixel spans into owner and pixel indices."""
    start = np.ceil(start).clip(0, limit).astype(int)
    length = np.maximum(0, np.ceil(end).clip(0, limit).astype(int) - start)
    owner = np.repeat(np.arange(len(length)), length)
    offset = np.cumsum(length) - length
    return owner, np.arange(len(owner)) + (start - offset)[owner]


def _paint(triangles: np.ndarray, depth: np.ndarray, pixels: np.ndarray) -> None:
    """Scan-convert visible triangles. Interpolate depth and RGB at each sample."""
    height, width = depth.shape
    a, b, c = triangles.transpose(1, 0, 2)
    # Cull back faces before sorting the vertices top to bottom.
    front = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) < (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    triangles = triangles[front]
    order = triangles[:, :, 1].argsort(axis=1)
    a, b, c = np.take_along_axis(triangles, order[:, :, None], axis=1).transpose(1, 0, 2)
    row, y = _spans(a[:, 1], c[:, 1], height)
    lower = (y >= b[row, 1])[:, None]
    start, end = np.where(lower, b[row], a[row]), np.where(lower, c[row], b[row])

    def intersect(p: np.ndarray, q: np.ndarray) -> np.ndarray:
        return p + (q - p) * ((y - p[:, 1]) / (q[:, 1] - p[:, 1]))[:, None]

    left, right = intersect(a[row], c[row]), intersect(start, end)
    reverse = (left[:, 0] > right[:, 0])[:, None]
    left, right = np.where(reverse, right, left), np.where(reverse, left, right)
    slope = (right - left) / np.maximum(1e-9, right[:, :1] - left[:, :1])
    # A close-up can fill the entire screen with just a few triangles.
    # Bound the temporary interpolation arrays independently of resolution.
    lengths = np.clip(right[:, 0], 0, width) - np.clip(left[:, 0], 0, width)
    groups = np.cumsum(np.ceil(lengths)) // 131072
    boundaries = np.flatnonzero(np.diff(groups)) + 1
    for first, last in zip(np.r_[0, boundaries], np.r_[boundaries, len(y)], strict=True):
        line, x = _spans(left[first:last, 0], right[first:last, 0], width)
        line += first
        row = y[line]
        samples = left[line] + slope[line] * (x - left[line, 0])[:, None]
        z = samples[:, 2].astype(depth.dtype)
        np.maximum.at(depth, (row, x), z)
        visible = z == depth[row, x]
        pixels[row[visible], x[visible]] = samples[visible, 3:]


def draw(
    points: np.ndarray,
    ss: str,
    colors: np.ndarray,
    rotation: np.ndarray,
    scale: float,
    width: int,
    height: int,
    background: np.ndarray,
) -> np.ndarray:
    """Render one conformer with 2x supersampling and a shared depth buffer."""
    pixels = np.empty((2 * height, 2 * width, 3), dtype=np.uint8)
    pixels[:] = background * 255
    depth = np.full(pixels.shape[:2], -np.inf, dtype=np.float32)
    distances = np.linalg.norm(np.diff(points, axis=0), axis=1)
    breaks = np.flatnonzero((distances > 4.5) | (distances < 1e-6)) + 1
    for first, last in zip(np.r_[0, breaks], np.r_[breaks, len(points)], strict=True):
        if last - first < 2:
            continue
        verts, normals, rgb = _surface(points[first:last], ss[first:last], colors[first:last])
        verts = verts @ rotation.T
        verts[:, :, :2] *= [2 * scale, -2 * scale]
        verts[:, :, :2] += [width - 0.5, height - 0.5]
        normals = normals @ rotation.T
        diffuse = np.maximum(0, normals @ [-0.40, 0.57, 0.72])
        shine = np.maximum(0, normals @ [-0.22, 0.30, 0.928]) ** 24
        shade = rgb * (0.52 + 0.61 * diffuse[:, :, None]) + 0.27 * shine[:, :, None]
        data = np.concatenate((verts, np.clip(shade * 255, 0, 255)), axis=2)
        ring = np.arange(data.shape[0] * data.shape[1]).reshape(data.shape[:2])
        a, b = ring[:-1], np.roll(ring[:-1], -1, axis=1)
        c, d = ring[1:], np.roll(ring[1:], -1, axis=1)
        faces = np.stack((a, b, c, c, b, d), axis=-1).reshape(-1, 3)
        for start in range(0, len(faces), 4096):
            _paint(data.reshape(-1, 6)[faces[start : start + 4096]], depth, pixels)
    return (pixels.reshape(height, 2, width, 2, 3).sum(axis=(1, 3), dtype=np.uint16) // 4).astype(np.uint8)
