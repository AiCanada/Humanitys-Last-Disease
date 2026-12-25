"""Wrap one exported PNG in a one-page print PDF and read that PDF back.

Pillow reads the PNG. The PDF is a lossless RGB image flattened on white,
at 300 ppi. pypdf reads the page and the pixels. This script prints sizes
and the reader name. It does not print a path.
"""
from __future__ import annotations

import sys
import zlib
from pathlib import Path

from PIL import Image
from pypdf import PdfReader


def main() -> None:
    png = Path(sys.argv[1])
    image = Image.open(png)
    image.load()
    width, height = image.size
    ppi = 300
    sheet = image.convert("RGBA")
    probes = ((0, 0), (width // 2, height // 2), (width - 1, height - 1))
    flat = bytearray()
    expected = []
    raw = sheet.tobytes()
    for index in range(0, len(raw), 4):
        red, green, blue, alpha = raw[index:index + 4]
        scale = alpha / 255
        pixel = tuple(round(channel * scale + 255 * (1 - scale)) for channel in (red, green, blue))
        flat.extend(pixel)
    for x, y in probes:
        start = (y * width + x) * 3
        expected.append(tuple(flat[start:start + 3]))
    pdf = png.with_suffix(".pdf")
    pdf.write_bytes(_pdf(width, height, ppi, bytes(flat)))
    page = _media_box(pdf.read_bytes())
    expect = (width / ppi * 72, height / ppi * 72)
    if abs(page[0] - expect[0]) > 0.2 or abs(page[1] - expect[1]) > 0.2:
        raise SystemExit(f"PDF page {page} does not match {expect}")
    reader = PdfReader(str(pdf))
    if len(reader.pages) != 1:
        raise SystemExit("PDF does not contain one page")
    resources = reader.pages[0]["/Resources"]["/XObject"]
    images = [item for item in resources.values() if str(item.get("/Subtype")) == "/Image"]
    if len(images) != 1:
        raise SystemExit(f"PDF contains {len(images)} images")
    embedded = images[0]
    size = (int(embedded.get("/Width")), int(embedded.get("/Height")))
    if size != (width, height):
        raise SystemExit("Embedded image size differs from the PNG")
    decoded = embedded.get_data()
    if len(decoded) != width * height * 3:
        raise SystemExit("pypdf did not return the print pixels")
    for (x, y), pixel in zip(probes, expected):
        start = (y * width + x) * 3
        got = tuple(decoded[start:start + 3])
        if got != pixel:
            raise SystemExit(f"Print pixel {(x, y)} differs from the flattened PNG")
    print(
        f"Print file {ppi} ppi {width} x {height} matches the PDF page. "
        "Second reader: pypdf. Embedded image "
        f"{width} x {height}. Channels match the PNG flattened on white."
    )


def _pdf(width: int, height: int, ppi: int, rgb: bytes) -> bytes:
    points = (width / ppi * 72, height / ppi * 72)
    compressed = zlib.compress(rgb)
    content = f"q {points[0]:.4f} 0 0 {points[1]:.4f} 0 0 cm /Im Do Q".encode()
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Count 1 /Kids [3 0 R] >>",
        (
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {points[0]:.4f} {points[1]:.4f}] "
            "/Contents 4 0 R /Resources << /XObject << /Im 5 0 R >> >> >>"
        ).encode(),
        b"<< /Length " + str(len(content)).encode() + b" >>\nstream\n" + content + b"\nendstream",
        (
            f"<< /Type /XObject /Subtype /Image /Width {width} /Height {height} "
            f"/ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /FlateDecode /Length {len(compressed)} >>\n"
        ).encode() + b"stream\n" + compressed + b"\nendstream",
    ]
    body = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for number, item in enumerate(objects, start=1):
        offsets.append(len(body))
        body.extend(f"{number} 0 obj\n".encode())
        body.extend(item)
        body.extend(b"\nendobj\n")
    startxref = len(body)
    body.extend(f"xref\n0 {len(offsets)}\n".encode())
    body.extend(b"0000000000 65535 f \n")
    for offset in offsets[1:]:
        body.extend(f"{offset:010d} 00000 n \n".encode())
    body.extend(
        f"trailer << /Size {len(offsets)} /Root 1 0 R >>\nstartxref\n{startxref}\n%%EOF\n".encode()
    )
    return bytes(body)


def _media_box(raw: bytes) -> tuple[float, float]:
    text = raw.decode("latin1")
    token = "/MediaBox"
    start = text.find(token)
    if start < 0:
        raise SystemExit("PDF has no page box")
    box = text[start + len(token):].strip().lstrip("[").split("]", 1)[0].split()
    if len(box) != 4:
        raise SystemExit("PDF page box is incomplete")
    left, bottom, right, top = (float(item) for item in box)
    return right - left, top - bottom


if __name__ == "__main__":
    main()
