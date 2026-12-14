#!/usr/bin/env python3
"""html_report.py — Mode B self-contained offline bilingual (EN / 日本語) interactive HTML audit report."""
from __future__ import annotations

import base64
import html
import json
from pathlib import Path
from typing import Any, Dict


def write_html_report(sidecar: Dict[str, Any], out_html: str, render_png_path: str) -> str:
    """Emit a single-file offline zero-CDN HTML report with EN/JA toggle and interactive residue table."""
    png_b64 = base64.b64encode(Path(render_png_path).read_bytes()).decode("ascii")
    motif = sidecar.get("motif", {})
    vm = motif.get("view_in_motif_frame") or {}
    sel = sidecar.get("selection", {})
    res_rows = sel.get("residues", [])
    cvd = sidecar.get("render", {}).get("cvd_delta_e76", {})
    gate = sidecar.get("outputs", {}).get("label_gate", {})
    mgn = sidecar.get("outputs", {}).get("margins_pt", {})
    lbl = sidecar.get("labels", {})

    rows_json = json.dumps(res_rows, ensure_ascii=False)
    cvd_json = json.dumps(cvd, ensure_ascii=False)
    labels_json = json.dumps(lbl.get("labels", []), ensure_ascii=False)
    in_pdb = html.escape(Path(sidecar.get("input_pdb", "")).name)
    m_name = html.escape(motif.get("name", ""))
    mode = html.escape(sidecar.get("mode", ""))

    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>pymol-figure-kit Audit · {in_pdb}</title>
<style>
  :root {{ --bg:#f7f9f7; --card:#fff; --ink:#193b32; --muted:#566a62; --acc:#0b6e4f; --bd:#d5e2db; }}
  body {{ font:15px/1.6 system-ui,-apple-system,sans-serif; color:var(--ink); background:var(--bg); margin:1.8rem auto; padding:0 1.2rem; max-width:1180px; }}
  header {{ display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:.8rem; margin-bottom:1rem; }}
  button {{ font:inherit; padding:.35rem .75rem; border:1px solid var(--acc); background:#fff; color:var(--acc); border-radius:6px; cursor:pointer; font-weight:600; }}
  button:hover {{ background:#e8f5ef; }}
  .grid {{ display:grid; grid-template-columns:1.25fr 1fr; gap:1.2rem; align-items:start; }}
  @media (max-width:900px) {{ .grid {{ grid-template-columns:1fr; }} }}
  .card {{ background:var(--card); border:1px solid var(--bd); border-radius:10px; padding:1rem; box-shadow:0 1px 3px rgba(0,0,0,.04); }}
  .kpis {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(160px,1fr)); gap:.75rem; margin-bottom:1rem; }}
  .kpi b {{ display:block; font-size:1.2rem; color:var(--acc); }}
  .stage {{ position:relative; display:inline-block; width:100%; border:1px solid var(--bd); border-radius:8px; overflow:hidden; background:#fff; }}
  .stage img {{ width:100%; display:block; }}
  table {{ width:100%; border-collapse:collapse; font-size:.9rem; }}
  th,td {{ padding:.45rem .55rem; border-bottom:1px solid #e6eee9; text-align:left; }}
  th {{ background:#eef5f0; }}
  tr:hover {{ background:#f1f9f5; cursor:pointer; }}
  .pill {{ display:inline-block; padding:.1rem .45rem; border-radius:999px; font-size:.76rem; font-weight:600; background:#e0f2fe; color:#075985; }}
</style>
</head>
<body>
<header>
  <div>
    <h1 style="margin:0;font-size:1.55rem" data-en="pymol-figure-kit · Verifiable Structure Report ({in_pdb})" data-ja="pymol-figure-kit · 構造図幾何監査レポート ({in_pdb})">pymol-figure-kit · Verifiable Structure Report ({in_pdb})</h1>
    <small style="color:var(--muted)" data-en="Mode: {mode} | MotifFrame R₀: {m_name} | Offline Zero-CDN Audit" data-ja="モード: {mode} | モチーフ正規化座標 R₀: {m_name} | 完全オフライン単一HTML監査">Mode: {mode} | MotifFrame R₀: {m_name} | Offline Zero-CDN Audit</small>
  </div>
  <button id="langBtn" onclick="toggleLang()">日本語 / EN</button>
</header>

<div class="kpis">
  <div class="card kpi"><small data-en="Label Gate (G1/G2/G3)" data-ja="ラベル検証 (G1/G2/G3)">Label Gate (G1/G2/G3)</small><b>{"PASS" if gate.get("ok") else "FAIL"}</b><small>margin = {mgn.get("min_margin_pt", "-")} pt</small></div>
  <div class="card kpi"><small data-en="3-Tier Selected Residues" data-ja="3段階選定残基数">3-Tier Selected Residues</small><b>{len(res_rows)} residues</b><small>{sel.get("n_dashes", 0)} dashes · {len(sel.get("waters", []))} bridge HOH</small></div>
  <div class="card kpi"><small data-en="Camera in Motif R₀" data-ja="モチーフ座標 R₀ 内カメラ">Camera in Motif R₀</small><b>az {vm.get("azimuth_deg","-")}° / el {vm.get("elevation_deg","-")}°</b><small>roll {vm.get("roll_deg","-")}°</small></div>
  <div class="card kpi"><small data-en="Labels & Leaders" data-ja="ラベル数 / 引出線">Labels & Leaders</small><b>{lbl.get("n_labels", 0)} labels</b><small>{lbl.get("n_leaders", 0)} leaders · {lbl.get("leader_crossings", 0)} crossings</small></div>
</div>

<div class="grid">
  <div class="card">
    <h3 style="margin-top:0" data-en="3-Ray Composite Render" data-ja="3層レイトレース合成図">3-Ray Composite Render</h3>
    <div class="stage"><img alt="3-ray render" src="data:image/png;base64,{png_b64}"></div>
    <h4 data-en="Color-Vision-Deficiency Contrast (ΔE₇₆)" data-ja="色覚多様性コントラスト (ΔE₇₆)">Color-Vision-Deficiency Contrast (ΔE₇₆)</h4>
    <div id="cvdBox" style="font-size:.86rem"></div>
  </div>
  <div class="card">
    <h3 style="margin-top:0" data-en="Selected Active-Site / Interface Residues" data-ja="選定残基・原子スティック文法">Selected Active-Site / Interface Residues</h3>
    <table><thead><tr>
      <th data-en="Residue" data-ja="残基">Residue</th>
      <th data-en="Tier" data-ja="階層">Tier</th>
      <th data-en="Role" data-ja="機能役割">Role</th>
      <th data-en="Min Å" data-ja="最短距離">Min Å</th>
      <th data-en="Atoms" data-ja="表示原子">Atoms</th>
    </tr></thead><tbody id="resBody"></tbody></table>
  </div>
</div>

<script>
const residues = {rows_json};
const cvd = {cvd_json};
let lang = "en";
function toggleLang() {{
  lang = (lang === "en") ? "ja" : "en";
  document.querySelectorAll("[data-en]").forEach(el => {{
    el.textContent = el.getAttribute("data-" + lang);
  }});
}}
const tb = document.getElementById("resBody");
for (const r of residues) {{
  const tr = document.createElement("tr");
  const stub = r.uses_backbone_stub ? " [MC]" : "";
  tr.innerHTML = `<td><b>${{r.resn}} ${{r.resi}}</b> (${{r.chain}})${{stub}}</td><td><span class="pill">T${{r.tier}}</span></td><td>${{r.role||""}}</td><td>${{r.min_dist}}</td><td><small>${{(r.stick_atoms||[]).join(",")}}</small></td>`;
  tb.appendChild(tr);
}}
const cvdLines = Object.entries(cvd).map(([k, v]) => `<b>${{k}}</b>: ` + Object.entries(v).map(([p, d]) => `${{p}}=${{d}}`).join(", "));
document.getElementById("cvdBox").innerHTML = cvdLines.join("<br>") || "N/A";
</script>
</body>
</html>
"""
    Path(out_html).parent.mkdir(parents=True, exist_ok=True)
    Path(out_html).write_text(doc, encoding="utf-8")
    return out_html
