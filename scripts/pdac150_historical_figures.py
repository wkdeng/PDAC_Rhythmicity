"""Output-only labels for authorized historical reproductions."""
from __future__ import annotations

import io
import math
import os
from pathlib import Path

FOOTER_LINES = ("Historical reproduction", "RNA duplicate-ZT issue")
FOOTER_HEIGHT_MM = 8.0

def _safe(path: Path) -> None:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Historical label target must be a real existing file: {path}")

def _atomic_bytes(path: Path, payload: bytes) -> None:
    temporary = path.with_name(path.name + ".pdac150tmp")
    try:
        temporary.write_bytes(payload); os.replace(temporary, path)
    finally:
        if temporary.exists(): temporary.unlink()

def _label_png(path: Path) -> dict:
    from PIL import Image, ImageDraw, ImageFont
    from matplotlib import font_manager
    _safe(path)
    with Image.open(path) as original:
        dpi = original.info.get("dpi", (300, 300)); dpi_x = float(dpi[0])
        footer_px = math.ceil(FOOTER_HEIGHT_MM / 25.4 * dpi_x)
        image = original.convert("RGBA")
        canvas = Image.new("RGBA", (image.width, image.height + footer_px), "white")
        canvas.alpha_composite(image, (0, 0))
        draw = ImageDraw.Draw(canvas)
        font = ImageFont.truetype(font_manager.findfont("DejaVu Sans"), max(1, math.ceil(7 * dpi_x / 72)))
        line_height = font.getbbox("Ag")[3] - font.getbbox("Ag")[1]
        y = image.height + max(0, (footer_px - 2 * line_height) // 2)
        for line in FOOTER_LINES:
            box = draw.textbbox((0, 0), line, font=font); draw.text(((image.width - (box[2]-box[0])) / 2, y), line, fill="black", font=font)
            y += line_height
        out = io.BytesIO(); canvas.convert("RGB").save(out, format="PNG", dpi=(dpi_x, float(dpi[1])))
    _atomic_bytes(path, out.getvalue())
    return {"footer_height_mm": FOOTER_HEIGHT_MM, "original_pixels": image.size, "labeled_pixels": (image.width, image.height + footer_px), "dpi": dpi}

def _label_pdf(path: Path) -> dict:
    from pypdf import PdfReader, PdfWriter, Transformation
    from reportlab.pdfgen import canvas
    _safe(path); reader = PdfReader(str(path)); writer = PdfWriter(); footer = FOOTER_HEIGHT_MM / 25.4 * 72
    for old in reader.pages:
        width, height = float(old.mediabox.width), float(old.mediabox.height)
        page = writer.add_blank_page(width=width, height=height + footer)
        page.merge_transformed_page(old, Transformation().translate(tx=0, ty=footer), expand=False)
        overlay = io.BytesIO(); c = canvas.Canvas(overlay, pagesize=(width, height + footer)); c.setFont("Helvetica", 7)
        for y, text in ((footer * .61, FOOTER_LINES[0]), (footer * .22, FOOTER_LINES[1])): c.drawCentredString(width / 2, y, text)
        c.save(); page.merge_page(PdfReader(io.BytesIO(overlay.getvalue())).pages[0])
    out = io.BytesIO(); writer.write(out); _atomic_bytes(path, out.getvalue())
    return {"footer_height_mm": FOOTER_HEIGHT_MM, "pages": len(reader.pages)}

def label_historical_pair(png: Path, pdf: Path) -> dict:
    """Append a narrow historical-status footer to generated Figure 6 outputs only."""
    return {"png": _label_png(Path(png)), "pdf": _label_pdf(Path(pdf)), "footer_height_mm": FOOTER_HEIGHT_MM, "labels": FOOTER_LINES}
