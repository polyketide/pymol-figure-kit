#!/usr/bin/env python3
"""pptx_composer.py — Self-Contained ECMA-376 OOXML PPTX + Vector SVG + Optional PDF + Native Label Gate.

Outputs:
  1. `<stem>.pptx`: Native editable PowerPoint slide with embedded PNG(s), native Arial text boxes,
     optional thin neutral leader lines (`0.75 pt #595959`), and provenance note below.
  2. `<stem>.svg`: Vector SVG twin (same geometry/labels).
  3. `<stem>_composed.png`: High-res composite PNG rendered via Pillow for zero-GUI margin & visual audit.
  4. Native Python `run_label_gate(out_pptx)` checking G1 (ink under labels), G2 (pair overlap),
     and G3 (off-slide boxes) in presentation slide order without external scripts.
"""
from __future__ import annotations

import collections
import html
import io
import os
from pathlib import Path
import statistics
from typing import Any, Dict, List, Optional, Sequence, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from PIL import Image, ImageDraw, ImageFont

EMU_PER_PT = 12700
EMU_PER_IN = 914400
EMU_PER_MM = 36000
EMU_PER_CM = 360000.0
MM_TO_PT = 72.0 / 25.4
FONT = "Arial"

_NS = {
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "p": "http://schemas.openxmlformats.org/presentationml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}


def _E(pt: float) -> int:
    return int(round(pt * EMU_PER_PT))


def _esc(s: str) -> str:
    return html.escape(str(s), quote=True)


CONTENT_TYPES_TMPL = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/contenttypes">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Default Extension="png" ContentType="image/png"/>
  <Override PartName="/ppt/presentation.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.presentation.main+xml"/>
  {slide_overrides}
  <Override PartName="/ppt/slideLayouts/slideLayout1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideLayout+xml"/>
  <Override PartName="/ppt/slideMasters/slideMaster1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideMaster+xml"/>
  <Override PartName="/ppt/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.theme+xml"/>
</Types>"""

ROOT_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="ppt/presentation.xml"/>
</Relationships>"""

PRES_TMPL = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<p:presentation xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"
                xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
                xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" saveSubsetFonts="1">
  <p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>
  <p:sldIdLst>{sld_ids}</p:sldIdLst>
  <p:sldSz cx="{cx}" cy="{cy}"/>
  <p:notesSz cx="6858000" cy="9144000"/>
</p:presentation>"""

PRES_RELS_TMPL = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="slideMasters/slideMaster1.xml"/>
  {slide_rels}
  <Relationship Id="rId99" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="theme/theme1.xml"/>
</Relationships>"""

SLIDE_HEAD = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<p:sld xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"
       xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
       xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">
  <p:cSld><p:spTree>
    <p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>
    <p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>"""

SLIDE_TAIL = """  </p:spTree></p:cSld>
  <p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr>
</p:sld>"""

SLIDE_LAYOUT = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<p:sldLayout xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"
             xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
             xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" type="blank" preserve="1">
  <p:cSld name="Blank"><p:spTree>
    <p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>
    <p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>
  </p:spTree></p:cSld>
  <p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr>
</p:sldLayout>"""

SLIDE_LAYOUT_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="../slideMasters/slideMaster1.xml"/>
</Relationships>"""

SLIDE_MASTER = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<p:sldMaster xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"
             xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
             xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">
  <p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>
    <p:spTree>
      <p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>
      <p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>
    </p:spTree>
  </p:cSld>
  <p:clrMap bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>
  <p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/></p:sldLayoutIdLst>
</p:sldMaster>"""

SLIDE_MASTER_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="../theme/theme1.xml"/>
</Relationships>"""

THEME_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<a:theme xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" name="PubTheme">
  <a:themeElements>
    <a:clrScheme name="PubClr">
      <a:dk1><a:srgbClr val="000000"/></a:dk1><a:lt1><a:srgbClr val="FFFFFF"/></a:lt1>
      <a:dk2><a:srgbClr val="1F2937"/></a:dk2><a:lt2><a:srgbClr val="F3F4F6"/></a:lt2>
      <a:accent1><a:srgbClr val="005C43"/></a:accent1><a:accent2><a:srgbClr val="E69F00"/></a:accent2>
      <a:accent3><a:srgbClr val="56B4E9"/></a:accent3><a:accent4><a:srgbClr val="9C6C54"/></a:accent4>
      <a:accent5><a:srgbClr val="9B9B9B"/></a:accent5><a:accent6><a:srgbClr val="00B3B3"/></a:accent6>
      <a:hlink><a:srgbClr val="0563C1"/></a:hlink><a:folHlink><a:srgbClr val="954F72"/></a:folHlink>
    </a:clrScheme>
    <a:fontScheme name="ArialOnly">
      <a:majorFont><a:latin typeface="Arial"/><a:ea typeface="Arial"/><a:cs typeface="Arial"/></a:majorFont>
      <a:minorFont><a:latin typeface="Arial"/><a:ea typeface="Arial"/><a:cs typeface="Arial"/></a:minorFont>
    </a:fontScheme>
    <a:fmtScheme name="Flat"><a:fillStyleLst><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:fillStyleLst><a:lnStyleLst><a:ln w="9525"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln><a:ln w="9525"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln><a:ln w="9525"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln></a:lnStyleLst><a:effectStyleLst><a:effectStyle><a:effectLst/></a:effectStyle><a:effectStyle><a:effectLst/></a:effectStyle><a:effectStyle><a:effectLst/></a:effectStyle></a:effectStyleLst><a:bgFillStyleLst><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:bgFillStyleLst></a:fmtScheme>
  </a:themeElements>
</a:theme>"""


class FigureSlide:
    """Builds one PowerPoint slide + twin vector SVG representation in points."""

    def __init__(self, slide_w_mm: float = 152.0, slide_h_mm: float = 124.0) -> None:
        self.w_pt = slide_w_mm * MM_TO_PT
        self.h_pt = slide_h_mm * MM_TO_PT
        self._id = 2
        self.shapes: List[str] = []
        self.media: List[Tuple[str, str]] = []
        self._svg_elements: List[str] = []
        self._draw_ops: List[Dict[str, Any]] = []

    def _next_id(self) -> int:
        i = self._id
        self._id += 1
        return i

    def add_picture(self, name: str, img_path: str, x: float, y: float, w: float, h: float) -> None:
        sid = self._next_id()
        rid = f"rId{len(self.media) + 2}"
        self.media.append((rid, img_path))
        self.shapes.append(
            f'<p:pic><p:nvPicPr><p:cNvPr id="{sid}" name="{_esc(name)}"/><p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr>'
            f'<p:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>'
            f'<p:spPr><a:xfrm><a:off x="{_E(x)}" y="{_E(y)}"/><a:ext cx="{_E(w)}" cy="{_E(h)}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>'
        )
        self._svg_elements.append(
            f'<image x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" href="{_esc(Path(img_path).name)}"/>'
        )
        self._draw_ops.append({"kind": "pic", "path": img_path, "x": x, "y": y, "w": w, "h": h})

    def add_line(self, name: str, x1: float, y1: float, x2: float, y2: float, *, width_pt: float = 0.75, color_hex: str = "#595959") -> None:
        sid = self._next_id()
        hx = color_hex.lstrip("#")
        flip_h = ' flipH="1"' if x2 < x1 else ""
        flip_v = ' flipV="1"' if y2 < y1 else ""
        ox, oy = min(x1, x2), min(y1, y2)
        ew, eh = max(abs(x2 - x1), 0.1), max(abs(y2 - y1), 0.1)
        self.shapes.append(
            f'<p:cxnSp><p:nvCxnSpPr><p:cNvPr id="{sid}" name="{_esc(name)}"/><p:cNvCxnSpPr/><p:nvPr/></p:nvCxnSpPr>'
            f'<p:spPr><a:xfrm{flip_h}{flip_v}><a:off x="{_E(ox)}" y="{_E(oy)}"/><a:ext cx="{_E(ew)}" cy="{_E(eh)}"/></a:xfrm>'
            f'<a:prstGeom prst="line"><a:avLst/></a:prstGeom><a:ln w="{_E(width_pt)}"><a:solidFill><a:srgbClr val="{hx}"/></a:solidFill></a:ln></p:spPr></p:cxnSp>'
        )
        self._svg_elements.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="#{hx}" stroke-width="{width_pt:.2f}"/>'
        )
        self._draw_ops.append({"kind": "line", "x1": x1, "y1": y1, "x2": x2, "y2": y2, "width_pt": width_pt, "color": "#" + hx})

    def add_textbox(
        self, name: str, text: str, x: float, y: float, w: float, h: float,
        *, size_pt: float = 7.0, bold: bool = True, color_hex: str = "#000000",
        align: str = "ctr", wrap: str = "none",
    ) -> None:
        sid = self._next_id()
        hx = color_hex.lstrip("#")
        sz = int(round(size_pt * 100))
        b_attr = ' b="1"' if bold else ' b="0"'
        lines = text.split("\n")
        runs_xml = []
        for idx_l, ln in enumerate(lines):
            if idx_l > 0:
                runs_xml.append("<a:br/>")
            runs_xml.append(
                f'<a:r><a:rPr lang="en-US" sz="{sz}"{b_attr} dirty="0">'
                f'<a:solidFill><a:srgbClr val="{hx}"/></a:solidFill>'
                f'<a:latin typeface="{FONT}"/></a:rPr><a:t>{_esc(ln)}</a:t></a:r>'
            )

        self.shapes.append(
            f'<p:sp><p:nvSpPr><p:cNvPr id="{sid}" name="{_esc(name)}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>'
            f'<p:spPr><a:xfrm><a:off x="{_E(x)}" y="{_E(y)}"/><a:ext cx="{_E(max(w, 1.0))}" cy="{_E(max(h, 1.0))}"/></a:xfrm>'
            f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/></p:spPr>'
            f'<p:txBody><a:bodyPr wrap="{wrap}" lIns="0" tIns="0" rIns="0" bIns="0" anchor="ctr"/><a:lstStyle/>'
            f'<a:p><a:pPr algn="{align}"/>{"".join(runs_xml)}</a:p></p:txBody></p:sp>'
        )
        tx = x + (0.5 * w if align == "ctr" else 0.0)
        ta = "middle" if align == "ctr" else "start"
        fw = "bold" if bold else "normal"
        for idx_l, ln in enumerate(lines):
            ty = y + size_pt * (0.95 + idx_l * 1.25)
            self._svg_elements.append(
                f'<text x="{tx:.2f}" y="{ty:.2f}" font-family="Arial, Helvetica, sans-serif" '
                f'font-size="{size_pt:.1f}" font-weight="{fw}" fill="#{hx}" text-anchor="{ta}">{_esc(ln)}</text>'
            )
        self._draw_ops.append({
            "kind": "text", "text": text, "x": x, "y": y, "w": w, "h": h,
            "size_pt": size_pt, "bold": bold, "color": "#" + hx, "align": align,
        })


def _load_pil_font(size_px: int, bold: bool) -> ImageFont.ImageFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for p in candidates:
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, size_px)
            except Exception:
                pass
    return ImageFont.load_default()


def render_composed_preview(slide: FigureSlide, out_png: str, scale: float = 4.0) -> Dict[str, float]:
    """Render slide (picture + vector labels + leader lines) to PNG via Pillow (zero PNG metadata)."""
    W = int(round(slide.w_pt * scale))
    H = int(round(slide.h_pt * scale))
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)

    for op in slide._draw_ops:
        if op["kind"] == "pic":
            im = Image.open(op["path"]).convert("RGB")
            pw = max(1, int(round(op["w"] * scale)))
            ph = max(1, int(round(op["h"] * scale)))
            im_rs = im.resize((pw, ph), Image.Resampling.LANCZOS)
            canvas.paste(im_rs, (int(round(op["x"] * scale)), int(round(op["y"] * scale))))
        elif op["kind"] == "line":
            draw.line(
                [(op["x1"] * scale, op["y1"] * scale), (op["x2"] * scale, op["y2"] * scale)],
                fill=op["color"],
                width=max(1, int(round(op["width_pt"] * scale))),
            )
        elif op["kind"] == "text":
            fnt = _load_pil_font(max(8, int(round(op["size_pt"] * scale))), op["bold"])
            lines = op["text"].split("\n")
            for idx_l, ln in enumerate(lines):
                ty = op["y"] * scale + idx_l * op["size_pt"] * 1.25 * scale
                if op["align"] == "ctr":
                    bbox = draw.textbbox((0, 0), ln, font=fnt)
                    tw = bbox[2] - bbox[0]
                    tx = (op["x"] + 0.5 * op["w"]) * scale - 0.5 * tw
                else:
                    tx = op["x"] * scale
                draw.text((tx, ty), ln, fill=op["color"], font=fnt)

    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    # Save pure RGB image without pnginfo chunks
    canvas.save(out_png, format="PNG")

    arr = np.asarray(canvas.convert("L"))
    ink = arr < 250
    if not ink.any():
        return {"min_margin_pt": 0.0}
    r, c = np.where(ink)
    margins_pt = {
        "top": float(r.min()) / scale,
        "bottom": float(H - 1 - r.max()) / scale,
        "left": float(c.min()) / scale,
        "right": float(W - 1 - c.max()) / scale,
    }
    margins_pt["min_margin_pt"] = round(min(margins_pt.values()), 2)
    return {k: round(v, 2) for k, v in margins_pt.items()}


def write_pptx_slides(out_pptx: str, slides: Sequence[FigureSlide]) -> None:
    if not slides:
        raise ValueError("Need at least one slide")
    w_pt, h_pt = slides[0].w_pt, slides[0].h_pt
    cx, cy = _E(w_pt), _E(h_pt)

    slide_overrides = "\n  ".join(
        f'<Override PartName="/ppt/slides/slide{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slide+xml"/>'
        for i in range(1, len(slides) + 1)
    )
    sld_ids = "".join(
        f'<p:sldId id="{256 + i}" r:id="rId{i + 1}"/>'
        for i in range(1, len(slides) + 1)
    )
    slide_rels = "\n  ".join(
        f'<Relationship Id="rId{i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide" Target="slides/slide{i}.xml"/>'
        for i in range(1, len(slides) + 1)
    )

    Path(out_pptx).parent.mkdir(parents=True, exist_ok=True)
    media_counter = 0
    with zipfile.ZipFile(out_pptx, "w", zipfile.ZIP_DEFLATED) as zo:
        zo.writestr("[Content_Types].xml", CONTENT_TYPES_TMPL.format(slide_overrides=slide_overrides))
        zo.writestr("_rels/.rels", ROOT_RELS)
        zo.writestr("ppt/presentation.xml", PRES_TMPL.format(sld_ids=sld_ids, cx=cx, cy=cy))
        zo.writestr("ppt/_rels/presentation.xml.rels", PRES_RELS_TMPL.format(slide_rels=slide_rels))
        zo.writestr("ppt/slideLayouts/slideLayout1.xml", SLIDE_LAYOUT)
        zo.writestr("ppt/slideLayouts/_rels/slideLayout1.xml.rels", SLIDE_LAYOUT_RELS)
        zo.writestr("ppt/slideMasters/slideMaster1.xml", SLIDE_MASTER)
        zo.writestr("ppt/slideMasters/_rels/slideMaster1.xml.rels", SLIDE_MASTER_RELS)
        zo.writestr("ppt/theme/theme1.xml", THEME_XML)

        for i, sl in enumerate(slides, start=1):
            slide_xml = SLIDE_HEAD + "".join(sl.shapes) + SLIDE_TAIL
            ET.fromstring(slide_xml)
            zo.writestr(f"ppt/slides/slide{i}.xml", slide_xml)
            rel_lines = [
                '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>'
            ]
            for rid, src in sl.media:
                media_counter += 1
                mname = f"media/image{media_counter}.png"
                zo.write(src, f"ppt/{mname}")
                rel_lines.append(
                    f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="../{mname}"/>'
                )
            zo.writestr(
                f"ppt/slides/_rels/slide{i}.xml.rels",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n  '
                + "\n  ".join(rel_lines) + "\n</Relationships>",
            )


def write_svg(slide: FigureSlide, out_svg: str) -> None:
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{slide.w_pt:.2f}pt" height="{slide.h_pt:.2f}pt" '
        f'viewBox="0 0 {slide.w_pt:.2f} {slide.h_pt:.2f}">\n'
        f'<rect width="100%" height="100%" fill="#FFFFFF"/>\n'
        + "\n".join(slide._svg_elements)
        + "\n</svg>\n"
    )
    ET.fromstring(svg)
    Path(out_svg).parent.mkdir(parents=True, exist_ok=True)
    Path(out_svg).write_text(svg, encoding="utf-8")


def write_native_vector_pdf(slide: FigureSlide, out_pdf: str) -> Optional[Dict[str, Any]]:
    """Export selectable Helvetica vector PDF if PyMuPDF (`pymupdf`) is installed."""
    try:
        import pymupdf
    except ImportError:
        return None

    def _hex01(hx: str) -> Tuple[float, float, float]:
        s = hx.lstrip("#")
        if len(s) != 6:
            return (0.0, 0.0, 0.0)
        return (int(s[0:2], 16) / 255.0, int(s[2:4], 16) / 255.0, int(s[4:6], 16) / 255.0)

    doc = pymupdf.open()
    pg = doc.new_page(width=slide.w_pt, height=slide.h_pt)
    pg.draw_rect(pymupdf.Rect(0, 0, slide.w_pt, slide.h_pt), color=None, fill=(1.0, 1.0, 1.0))

    for op in slide._draw_ops:
        if op["kind"] == "pic":
            pg.insert_image(
                pymupdf.Rect(op["x"], op["y"], op["x"] + op["w"], op["y"] + op["h"]),
                filename=op["path"],
                keep_proportion=False,
            )
        elif op["kind"] == "line":
            pg.draw_line(
                pymupdf.Point(op["x1"], op["y1"]),
                pymupdf.Point(op["x2"], op["y2"]),
                color=_hex01(op["color"]),
                width=float(op["width_pt"]),
            )
        elif op["kind"] == "text":
            fn = "hebo" if op["bold"] else "helv"
            sz = float(op["size_pt"])
            col = _hex01(op["color"])
            lines = op["text"].split("\n")
            for idx_l, ln in enumerate(lines):
                if not ln.strip():
                    continue
                ty = op["y"] + sz * (0.95 + idx_l * 1.25)
                if op["align"] == "ctr":
                    tw = pymupdf.get_text_length(ln, fontname=fn, fontsize=sz)
                    tx = op["x"] + 0.5 * op["w"] - 0.5 * tw
                else:
                    tx = op["x"]
                pg.insert_text(pymupdf.Point(tx, ty), ln, fontname=fn, fontsize=sz, color=col)

    Path(out_pdf).parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_pdf), deflate=True, garbage=3)
    n_spans = len(pg.get_text("words"))
    doc.close()
    return {"pdf": out_pdf, "word_spans": n_spans}


def run_label_gate(
    pptx_path: str,
    *,
    max_ink: float = 0.10,
    dark_thresh: float = 175.0,
    label_h_cm: float = 0.35,
) -> Dict[str, Any]:
    """Native pure-Python OOXML G1/G2/G3 label gate in presentation slide order (`p:sldIdLst`)."""
    with zipfile.ZipFile(pptx_path) as z:
        pres = ET.fromstring(z.read("ppt/presentation.xml"))
        sz = pres.find("p:sldSz", _NS)
        W = int(sz.get("cx")) / EMU_PER_CM
        H = int(sz.get("cy")) / EMU_PER_CM
        rel_map = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("ppt/_rels/presentation.xml.rels"))}
        lst = pres.find("p:sldIdLst", _NS)
        slide_names = [
            os.path.normpath(os.path.join("ppt", rel_map[s.get("{%s}id" % _NS["r"])].lstrip("/").replace("ppt/", "", 1)))
            for s in (lst if lst is not None else [])
        ]

        bad_ink: List[Tuple[int, str, str, float]] = []
        bad_pair: List[Tuple[int, str, str, str]] = []
        bad_off: List[Tuple[int, str]] = []
        inks: List[float] = []
        n_lab = 0

        for i, n in enumerate(slide_names, 1):
            rels = {}
            rn = "ppt/slides/_rels/" + os.path.basename(n) + ".rels"
            if rn in z.namelist():
                for r in ET.fromstring(z.read(rn)):
                    rels[r.get("Id")] = r.get("Target")
            shapes = []
            for el in ET.fromstring(z.read(n)).find(".//p:spTree", _NS):
                tag = el.tag.split("}")[1]
                if tag not in ("sp", "pic", "cxnSp", "grpSp"):
                    continue
                off, ext = el.find(".//a:xfrm/a:off", _NS), el.find(".//a:xfrm/a:ext", _NS)
                if off is None or ext is None:
                    continue
                txt = "".join((t.text or "") for t in el.findall(".//a:t", _NS))
                s = dict(
                    tag=tag,
                    name=el.find(".//p:cNvPr", _NS).get("name") or "",
                    txt=txt,
                    x=int(off.get("x")) / EMU_PER_CM,
                    y=int(off.get("y")) / EMU_PER_CM,
                    w=int(ext.get("cx")) / EMU_PER_CM,
                    h=int(ext.get("cy")) / EMU_PER_CM,
                )
                if tag == "pic":
                    tgt = rels.get(el.find(".//a:blip", _NS).get("{%s}embed" % _NS["r"]))
                    member = os.path.normpath(os.path.join("ppt/slides", tgt)) if tgt else None
                    if member:
                        s["img"] = z.read(member)
                shapes.append(s)

            pics = [s for s in shapes if s["tag"] == "pic" and s.get("img")]
            labels = [s for s in shapes if s["tag"] == "sp" and s["txt"] and s["h"] <= label_h_cm]
            for s in labels:
                if s["x"] < -0.01 or s["y"] < -0.01 or s["x"] + s["w"] > W + 0.01 or s["y"] + s["h"] > H + 0.01:
                    bad_off.append((i, s["txt"][:14]))
            for p in pics:
                im = np.asarray(Image.open(io.BytesIO(p["img"])).convert("RGB")).astype(int)
                ph, pw = im.shape[:2]
                dark = (im.sum(2) / 3.0 < dark_thresh) | ((im[..., 0] > 190) & (im[..., 2] < 90))
                mine = [
                    s for s in labels
                    if p["x"] <= s["x"] + s["w"] / 2 <= p["x"] + p["w"]
                    and p["y"] <= s["y"] + s["h"] / 2 <= p["y"] + p["h"]
                ]
                n_lab += len(mine)
                for s in mine:
                    x0 = max(int((s["x"] - p["x"]) / p["w"] * pw), 0)
                    x1 = min(int((s["x"] + s["w"] - p["x"]) / p["w"] * pw), pw)
                    y0 = max(int((s["y"] - p["y"]) / p["h"] * ph), 0)
                    y1 = min(int((s["y"] + s["h"] - p["y"]) / p["h"] * ph), ph)
                    if x1 <= x0 or y1 <= y0:
                        continue
                    v = float(dark[y0:y1, x0:x1].mean())
                    inks.append(v)
                    if v > max_ink:
                        bad_ink.append((i, p["name"][:24], s["txt"][:14], round(v, 2)))
                for j in range(len(mine)):
                    for k in range(j + 1, len(mine)):
                        q, r = mine[j], mine[k]
                        ox = min(q["x"] + q["w"], r["x"] + r["w"]) - max(q["x"], r["x"])
                        oy = min(q["y"] + q["h"], r["y"] + r["h"]) - max(q["y"], r["y"])
                        if ox > 0.03 and oy > 0.03:
                            bad_pair.append((i, p["name"][:24], q["txt"][:14], r["txt"][:14]))

    ok = not (bad_ink or bad_pair or bad_off)
    med_i = round(statistics.median(inks), 3) if inks else 0.0
    mean_i = round(statistics.mean(inks), 3) if inks else 0.0
    summary = (
        f"deck: {Path(pptx_path).name}  slides {len(slide_names)}  slide {W:.2f} x {H:.2f} cm\n"
        f"labels on pictures: {n_lab}\n"
        f"ink under label box: median {med_i:.3f}  mean {mean_i:.3f}  > {max_ink:.2f}: {len(bad_ink)}\n"
        f"label pairs overlapping: {len(bad_pair)}\n"
        f"labels off the slide: {len(bad_off)}\n"
        f"GATE: {'pass' if ok else 'FAIL'}"
    )
    return {
        "ok": ok,
        "returncode": 0 if ok else 1,
        "n_labels": n_lab,
        "bad_ink": bad_ink,
        "bad_pair": bad_pair,
        "bad_off": bad_off,
        "output": summary,
    }


def compose_single_panel_figure(
    out_stem: str,
    render_png: str,
    layout_res: Dict[str, Any],
    *,
    title: str,
    subtitle: str,
    footnote: str,
    rect_pt: Tuple[float, float, float, float],
    slide_w_mm: float,
    slide_h_mm: float,
    export_pdf: bool = False,
) -> Dict[str, Any]:
    """Compose complete figure PPTX + SVG + preview PNG + optional native PDF + gate audit."""
    sl = FigureSlide(slide_w_mm=slide_w_mm, slide_h_mm=slide_h_mm)
    rx, ry, rw, rh = rect_pt

    sl.add_textbox("title", title, rx, ry - 26.0, rw, 13.0, size_pt=9.5, bold=True, color_hex="#000000", align="l")
    if subtitle:
        max_sub_chars = max(36, int(rw / 3.85))
        sub_fit = subtitle if len(subtitle) <= max_sub_chars else (subtitle[: max_sub_chars - 3].rstrip() + "...")
        sl.add_textbox("subtitle", sub_fit, rx, ry - 13.5, rw, 10.5, size_pt=7.2, bold=False, color_hex="#404040", align="l")

    sl.add_picture("panel A", render_png, rx, ry, rw, rh)

    for idx, lab in enumerate(layout_res["labels"]):
        if lab.get("leader"):
            ld = lab["leader"]
            sl.add_line(f"leader_{idx}", ld["x1"], ld["y1"], ld["x2"], ld["y2"], width_pt=0.75, color_hex="#595959")
        sl.add_textbox(
            f"lbl_{lab['obj_key']}",
            lab["text"],
            lab["x"],
            lab["y"],
            lab["w"],
            lab["h"],
            size_pt=lab["font_size_pt"],
            bold=lab["bold"],
            color_hex=lab["color_hex"],
            align="ctr",
            wrap="none",
        )

    if footnote:
        import textwrap
        chars_per_line = max(40, int(rw / 3.4))
        wrapped = "\n".join(textwrap.wrap(footnote, width=chars_per_line)[:3])
        sl.add_textbox(
            "footnote", wrapped, rx, ry + rh + 4.0, rw, 26.0,
            size_pt=6.5, bold=False, color_hex="#404040", align="l", wrap="none",
        )

    out_pptx = f"{out_stem}.pptx"
    out_svg = f"{out_stem}.svg"
    out_comp = f"{out_stem}_composed.png"

    write_pptx_slides(out_pptx, [sl])
    write_svg(sl, out_svg)
    margins = render_composed_preview(sl, out_comp, scale=4.0)
    gate = run_label_gate(out_pptx)
    pdf_info = write_native_vector_pdf(sl, f"{out_stem}.pdf") if export_pdf else None

    return {
        "pptx": out_pptx,
        "svg": out_svg,
        "composed_png": out_comp,
        "pdf": pdf_info["pdf"] if pdf_info else None,
        "margins_pt": margins,
        "label_gate": gate,
    }
