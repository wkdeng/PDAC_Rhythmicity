#!/usr/bin/env python3
"""Update the vector overview's sample count without changing the source artwork."""
from __future__ import annotations

import argparse
import io
import json
from pathlib import Path
import sys

import pdfplumber
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ByteStringObject, ContentStream, TextStringObject
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.pdac150_cohort import cohort, sha256


def prepare(root: Path) -> Path:
    cohort(root)
    source = root / "data/figures/publication/fig01_chiral_benchmark/figure1/Figure1A_C.pdf"
    output = root / "data/pdac150_preparation/artwork/Figure1A_C_pdac150.pdf"
    source_hash = sha256(source)
    reader = PdfReader(source)
    if len(reader.pages) != 1 or reader.pages[0].extract_text().count("(n=178)") != 1:
        raise ValueError("Expected exactly one original TCGA (n=178) annotation")
    with pdfplumber.open(source) as pdf:
        match, = pdf.pages[0].search(r"\(n=178\)")
        char = match["chars"][0]
        baseline = char["matrix"][5]
        font_size = char["size"]
        color = char["non_stroking_color"]
    writer = PdfWriter(clone_from=source)
    page = writer.pages[0]
    stream = ContentStream(page.get_contents(), writer)
    # This asset uses an Identity-H Arial subset. Remove the complete original
    # count operation so neither visible nor extractable stale text remains.
    encoded_count = bytes.fromhex("001000050011001d001e001f0015")
    removed = 0
    for operands, operator in stream.operations:
        strings = operands[0] if operator == b"TJ" else operands[:1] if operator == b"Tj" else []
        for i, item in enumerate(strings):
            if isinstance(item, (TextStringObject, ByteStringObject)):
                raw = item.original_bytes if isinstance(item, TextStringObject) else bytes(item)
                if raw == encoded_count:
                    strings[i] = ByteStringObject(b"")
                    removed += 1
    if removed != 1:
        raise ValueError(f"Expected one encoded count operation, found {removed}")
    page.replace_contents(stream)
    overlay = io.BytesIO()
    drawing = canvas.Canvas(overlay, pagesize=(float(page.mediabox.width), float(page.mediabox.height)))
    drawing.setFont("Helvetica-Bold", font_size)
    drawing.setFillColorRGB(*color)
    drawing.drawCentredString((match["x0"] + match["x1"]) / 2, baseline, "(n=150)")
    drawing.save()
    overlay.seek(0)
    page.merge_page(PdfReader(overlay).pages[0])
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(".tmp.pdf")
    with temporary.open("wb") as handle:
        writer.write(handle)
    text = PdfReader(temporary).pages[0].extract_text()
    if "(n=178)" in text or text.count("(n=150)") != 1 or sha256(source) != source_hash:
        raise ValueError("Artwork count or source integrity check failed")
    temporary.replace(output)
    proof = {"source": str(source.relative_to(root)), "source_sha256": source_hash,
             "output": str(output.relative_to(root)), "output_sha256": sha256(output),
             "change": "TCGA count 178 to 150; source retained; vector text, color and placement preserved",
             "count_font": "Helvetica-Bold (original Arial subset does not contain digit 5)"}
    output.with_suffix(".json").write_text(json.dumps(proof, indent=2) + "\n")
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=ROOT)
    args = parser.parse_args()
    print(prepare(args.project_root.resolve()))
