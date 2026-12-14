"""Static, depth-shaded protein ribbons for the PDF. No browser or display server required."""

from __future__ import annotations

from io import BytesIO
from typing import TYPE_CHECKING

import numpy as np
from PIL import Image
from scipy.interpolate import CubicHermiteSpline

if TYPE_CHECKING:
    from collections.abc import Iterator

    from rfproteina.disease.generation_report_structures import Backbone


PALETTE = {"H": "#a23e78", "E": "#0072b2", "C": "#687886", "?": "#b2966d"}
BINDER_COLOR = "#142f87"
_CODES = tuple(PALETTE)
_BINDER_MATERIAL = 2 * len(PALETTE)
_BACKGROUND = -1e6
# ReportLab measures the requested frame in points. Render at 432 dpi and
# filter once to 288 dpi so curves and thin coils survive print and zoom.
_SAMPLES_PER_POINT = 6
_PIXELS_PER_POINT = 4


def _camera(groups: list[np.ndarray]) -> np.ndarray:
    """An orthographic camera with the long axis horizontal and both subjects in view."""
    points = np.concatenate(groups)
    centered = points - points.mean(axis=0)
    _, basis = np.linalg.eigh(centered.T @ centered)
    horizontal, vertical = basis[:, 2], basis[:, 1]
    if len(groups) == 2:
        # Use one rigid view of the whole scene. Keep the two centres apart in projection.
        delta = groups[1].mean(axis=0) - groups[0].mean(axis=0)
        if np.linalg.norm(delta) > 1e-6:
            horizontal = delta / np.linalg.norm(delta)
            side = centered - np.outer(centered @ horizontal, horizontal)
            _, axes = np.linalg.eigh(side.T @ side)
            if np.ptp(side @ axes[:, 2]) > 1e-6:
                vertical = axes[:, 2]
            else:
                vertical = np.cross(horizontal, np.eye(3)[np.argmin(abs(horizontal))])
            vertical = vertical / np.linalg.norm(vertical)
    # Fix the sign ambiguity of the principal axes for repeatable page orientations.
    if len(groups) == 1 and horizontal[np.argmax(abs(horizontal))] < 0:
        horizontal = -horizontal
    if vertical[np.argmax(abs(vertical))] < 0:
        vertical = -vertical
    # Image rows increase downwards. Positive depth points towards the reader.
    return np.column_stack((horizontal, -vertical, np.cross(horizontal, vertical)))


def _unit(vectors: np.ndarray) -> np.ndarray:
    lengths = np.linalg.norm(vectors, axis=-1, keepdims=True)
    return vectors / np.where(lengths > 1e-8, lengths, 1)


def _widths(points: np.ndarray, guides: np.ndarray, codes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Match the viewer's traceFrames. Keep consecutive cross sections from flipping."""
    prev = np.vstack((points[:1], points[:-1]))
    following = np.vstack((points[1:], points[-1:]))
    smooth = np.select([codes == "E", codes == "H"], [0.46, 0.10], default=0.25)
    smooth[[0, -1]] = 0
    centers = points + smooth[:, None] * ((prev + following) / 2 - points)
    velocities = np.gradient(centers, axis=0)
    velocities[codes == "H"] *= 1.42
    velocities[0] = centers[1] - centers[0]
    velocities[-1] = centers[-1] - centers[-2]
    axes = _unit(velocities)
    bend = np.cross(points - prev, following - points)
    sheet = (codes == "E") & (np.linalg.norm(guides, axis=1) > 1e-6)
    bend[sheet] = guides[sheet]
    bend[0] = bend[0] if sheet[0] else bend[1]
    bend[-1] = bend[-1] if sheet[-1] else bend[-2]
    directions = _unit(bend - axes * (bend * axes).sum(axis=1, keepdims=True))
    for i, direction in enumerate(directions):
        if direction @ direction < 1e-6:
            axis = axes[i]
            seed = directions[i - 1] if i else np.zeros(3)
            direction = seed - (seed @ axis) * axis
            if direction @ direction < 1e-6:
                direction = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
            directions[i] = _unit(direction)
        if i and directions[i] @ directions[i - 1] < 0:
            directions[i] *= -1
    return centers, velocities, directions


def _ribbon(points: np.ndarray, codes: np.ndarray, guides: np.ndarray, steps: int) -> tuple[np.ndarray, ...]:
    """Sweep the same rounded ribbon profiles and strand arrowheads as the interactive viewer."""
    centers, velocities, directions = _widths(points, guides, codes)
    ends = (codes == "E") & np.r_[False, codes[:-1] == "E"] & np.r_[codes[1:] != "E", True]
    radius = np.select([ends, codes == "H", codes == "E"], [0.11, 1.26, 1.14], default=0.31)
    thickness = np.select([codes == "H", codes == "E"], [0.23, 0.19], default=0.31)
    path = CubicHermiteSpline(np.arange(len(points)), centers, velocities, axis=0)
    position = np.arange((len(points) - 1) * steps + 1) / steps
    i = np.minimum(position.astype(int), len(points) - 2)
    u = position - i
    ease = u * u * (3 - 2 * u)
    tangent = _unit(path(position, 1))
    across = directions[i] + (directions[i + 1] - directions[i]) * u[:, None]
    across = _unit(across - tangent * (tangent * across).sum(axis=1, keepdims=True))
    normal = np.cross(tangent, across)
    width = radius[i] + (radius[i + 1] - radius[i]) * ease
    arrow = ends[i + 1]
    width[arrow] = np.interp(u[arrow], [0, 0.2, 1], [1.14, 1.95, 0.11])
    depth = np.minimum(width, thickness[i] + (thickness[i + 1] - thickness[i]) * ease)
    # The two broad faces are flat, with a small round bevel along both edges.
    sides = 12
    theta = (np.arange(sides) + 0.5) * (2 * np.pi / sides)
    x, y = np.cos(theta), np.sin(theta)
    rim = across[:, None, :] * x[:, None] + normal[:, None, :] * y[:, None]
    extension = (width - depth)[:, None] * across
    vertices = path(position)[:, None, :] + extension[:, None, :] * np.sign(x)[:, None] + depth[:, None, None] * rim
    left = np.arange((len(position) - 1) * sides)
    right = left + np.where(left % sides == sides - 1, 1 - sides, 1)
    faces = np.stack((left, right, left + sides, right, right + sides, left + sides), axis=1).reshape(-1, 3)
    color = np.array([_CODES.index(code) for code in codes])
    tags = color[i[:-1] + ((u[:-1] >= 0.5) & ~arrow[:-1])]
    # Close both ends, including any breaks, without extending the backbone.
    faces_end = np.array([(0, k, k + 1) for k in range(1, sides - 1)])
    caps = np.vstack((faces_end[:, ::-1], faces_end + sides)) + vertices.shape[0] * sides
    return (
        np.concatenate((vertices, vertices[[0, -1]])).reshape(-1, 3),
        np.vstack((rim.reshape(-1, 3), np.repeat([-tangent[0], tangent[-1]], sides, axis=0))),
        np.vstack((faces, caps)),
        np.r_[np.repeat(tags, 2 * sides), np.repeat(color[[0, -1]], sides - 2)],
    )


def _segments(chain: Backbone) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Split at missing residues and spatial gaps before interpolating any coordinates."""
    points = np.asarray(chain.points, dtype=float)
    if not len(points) or not np.isfinite(points).all():
        return
    codes = np.asarray(list(chain.codes if len(chain.codes) == len(points) else "?" * len(points)))
    guides = np.zeros_like(points)
    if len(chain.guides) == len(points):
        guides[:] = [v if v is not None else (0, 0, 0) for v in chain.guides]
    distance = np.linalg.norm(np.diff(points, axis=0), axis=1)
    breaks = (distance < 2.5) | (distance > 4.5)
    if len(chain.numbers) == len(points):
        breaks |= np.diff(chain.numbers) != 1
    for idx in np.split(np.arange(len(points)), np.flatnonzero(breaks) + 1):
        yield points[idx], codes[idx], guides[idx]


def _marker(point: np.ndarray, code: str) -> tuple[np.ndarray, ...]:
    """Preserve the color of an isolated residue without drawing a connecting ribbon."""
    normals = np.vstack((np.eye(3), -np.eye(3)))
    faces = np.indices((2, 2, 2)).reshape(3, -1).T * 3 + np.arange(3)
    return point + normals * 0.32, normals, faces, np.full(8, _CODES.index(code))


def _rasterize(
    vertices: np.ndarray,
    normals: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    depth: np.ndarray,
    material: np.ndarray,
    surface: np.ndarray,
) -> None:
    """Rasterize triangles in bounded batches, keeping depth and smooth normals."""
    height, width = depth.shape
    tri = vertices[faces].astype(np.float32)
    a, b, c = tri.transpose(1, 0, 2)
    ab, ac = b - a, c - a
    area = ab[:, 0] * ac[:, 1] - ab[:, 1] * ac[:, 0]
    lo = np.maximum(np.ceil(tri[:, :, :2].min(axis=1)).astype(int), 0)
    hi = np.minimum(np.floor(tri[:, :, :2].max(axis=1)).astype(int), (width - 1, height - 1))
    extent = np.maximum(hi - lo + 1, 0)
    counts = extent[:, 0] * extent[:, 1]
    counts[abs(area) < 1e-7] = 0
    limits = np.r_[0, np.cumsum(counts)]
    normals = normals.astype(np.float32, copy=False)
    zbuffer = depth.ravel()
    start = 0
    while start < len(faces):
        # Process whole faces together so memory depends on image size rather than chain length.
        stop = max(start + 1, np.searchsorted(limits, limits[start] + 180_000, side="right") - 1)
        face = np.repeat(np.arange(start, stop), counts[start:stop])
        local = np.arange(limits[start], limits[stop]) - limits[face]
        start = stop
        x = lo[face, 0] + local % extent[face, 0]
        y = lo[face, 1] + local // extent[face, 0]
        dx, dy = x - a[face, 0], y - a[face, 1]
        u = (dx * ac[face, 1] - dy * ac[face, 0]) / area[face]
        v = (dy * ab[face, 0] - dx * ab[face, 1]) / area[face]
        inside = (u >= -1e-6) & (v >= -1e-6) & (u + v <= 1.000001)
        pixel = y[inside] * width + x[inside]
        f, u, v = face[inside], u[inside], v[inside]
        z = (a[f, 2] + u * ab[f, 2] + v * ac[f, 2]).astype(np.float32)
        np.maximum.at(zbuffer, pixel, z)
        front = z == zbuffer[pixel]
        pixel, f, u, v = pixel[front], f[front], u[front], v[front]
        i, j, k = faces[f].T
        material.ravel()[pixel] = tags[f]
        u = u.astype(np.float32)[:, None]
        v = v.astype(np.float32)[:, None]
        surface.reshape(-1, 3)[pixel] = (1 - u - v) * normals[i] + u * normals[j] + v * normals[k]


def _shade(depth: np.ndarray, material: np.ndarray, surface: np.ndarray) -> np.ndarray:
    """Light the visible surface and separate overlapping ribbons at print scale."""
    visible = depth > _BACKGROUND
    y, x = np.nonzero(visible)
    z = depth[visible]
    result = np.full((*depth.shape, 3), 255, dtype=np.uint8)
    if not len(z):
        return result
    # Use per-pixel normals so bevels have a continuous highlight across triangle seams.
    nx, ny, nz = _unit(surface[visible]).T
    key = np.clip(0.80 * nz - 0.38 * nx - 0.46 * ny, 0, 1)
    fill = np.clip(0.82 * nx + 0.24 * ny + 0.52 * nz, 0, 1)
    glint = np.clip(0.95 * nz - 0.20 * nx - 0.24 * ny, 0, 1) ** 24
    light = 0.50 + 0.62 * key + 0.14 * fill
    # Sample short contact shadows in screen space. A fixed printed radius
    # keeps them subtle on both tiny fragments and large multi-chain views.
    shadow = np.zeros_like(z)
    for radius in (1, _SAMPLES_PER_POINT // 2, _SAMPLES_PER_POINT):
        diagonal = max(1, round(radius * 0.707))
        for sign in (-1, 1):
            step = sign * radius
            diag = sign * diagonal
            for dy, dx in ((0, step), (step, 0), (diag, diag), (diag, -diag)):
                nearby = depth[(y + dy).clip(0, depth.shape[0] - 1), (x + dx).clip(0, depth.shape[1] - 1)]
                shadow += np.clip((nearby - z - radius) / (2 * radius), 0, 1)
    colors = np.asarray([list(bytes.fromhex(color[1:])) for color in PALETTE.values()], dtype=np.float32)
    # Two target palettes (solo and pale in the complex) and one distinct binder material.
    binder_rgb = np.frombuffer(bytes.fromhex(BINDER_COLOR[1:]), dtype=np.uint8)
    colors = np.vstack((colors, 0.57 * colors + 0.43 * 255, binder_rgb))
    rgb = colors[material[visible]]
    rgb *= light[:, None]
    rgb += (255 - rgb) * (0.17 * glint[:, None])
    rgb *= (1 - shadow * 0.022)[:, None]
    fade = 0.12 * (z.max() - z) / max(float(np.ptp(z)), 1)
    rgb += (255 - rgb) * fade[:, None]
    result[visible] = np.clip(rgb, 0, 255).astype(np.uint8)
    return result


def ribbon_image(target: tuple[Backbone, ...], binder: tuple[Backbone, ...], width: int, height: int) -> bytes | None:
    """Render all chains in the same coordinate frame using the program's secondary structure display."""
    parts = [[segment for chain in group for segment in _segments(chain)] for group in (target, binder)]
    groups = [np.concatenate([p for p, _, _ in group]) for group in parts if group]
    if not groups:
        return None
    camera = _camera(groups)
    count = sum(len(group) for group in groups)
    steps = 4 if count > 3000 else 6 if count > 1000 else 10
    meshes = []
    for index, group in enumerate(parts):
        for points, codes, guides in group:
            mesh = _ribbon(points, codes, guides, steps) if len(points) > 1 else _marker(points[0], codes[0])
            vertices, normals, faces, tags = mesh
            if index == 1:
                tags.fill(_BINDER_MATERIAL)
            elif parts[1]:
                tags += len(PALETTE)
            meshes.append((vertices @ camera, normals @ camera, faces, tags))
    low = np.min([vertices.min(axis=0) for vertices, *_ in meshes], axis=0)
    high = np.max([vertices.max(axis=0) for vertices, *_ in meshes], axis=0)
    frame = np.array([width, height])
    span = np.maximum((high - low)[:2], 1.0)
    margin = min(3, min(width, height) / 8)
    scale = float(np.min((frame - 2 * margin) / span))
    # Exclude blank margins from the high-resolution depth and normal buffers.
    # Work in whole points so the final composite requires no second resampling.
    padding = np.maximum(0, np.floor((frame - span * scale) / 2 - margin).astype(int))
    size = (frame - 2 * padding) * _SAMPLES_PER_POINT
    scale *= _SAMPLES_PER_POINT
    center = (low + high) / 2
    depth = np.full(tuple(size[::-1]), _BACKGROUND, dtype=np.float32)
    material = np.zeros_like(depth, dtype=np.uint8)
    surface = np.zeros((*depth.shape, 3), dtype=np.float32)
    offset = np.r_[size * 0.5, 0]
    for vertices, normals, faces, tags in meshes:
        _rasterize((vertices - center) * scale + offset, normals, faces, tags, depth, material, surface)
    pixels = _shade(depth, material, surface)
    artwork = Image.fromarray(pixels).resize(tuple((frame - 2 * padding) * _PIXELS_PER_POINT), Image.Resampling.LANCZOS)
    image = Image.new("RGB", tuple(frame * _PIXELS_PER_POINT), "white")
    image.paste(artwork, tuple(padding * _PIXELS_PER_POINT))
    buffer = BytesIO()
    image.save(buffer, format="PNG", dpi=(72 * _PIXELS_PER_POINT,) * 2)
    return buffer.getvalue()
