#!/usr/bin/env python3
"""pse_audit.py — Introspect & verify PyMOL `.pse` sessions and `.pml` scripts.

Usage:
  python3 scripts/pse_audit.py --selftest
  python3 scripts/pse_audit.py SESSION.pse --out audit.json [--preview preview.png]
  python3 scripts/pse_audit.py --pml SCRIPT.pml --out audit.json
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Dict, List, Optional

SCRIPTS_DIR = Path(__file__).resolve().parent
PSE_WORKER = str(SCRIPTS_DIR / "_pse_worker.py")


def _find_pymol() -> Optional[str]:
    env_bin = os.environ.get("PYMOL_BIN")
    if env_bin and Path(env_bin).exists():
        return env_bin
    on_path = shutil.which("pymol")
    if on_path:
        return on_path
    mac_default = "/opt/homebrew/bin/pymol"
    if Path(mac_default).exists():
        return mac_default
    return None


def parse_pml_script(pml_path: str) -> Dict[str, Any]:
    """Deterministically parse `.pml` settings, set_color RGBs, distance dashes, and set_view."""
    txt = Path(pml_path).read_text(encoding="utf-8", errors="replace")
    settings: Dict[str, Any] = {}
    for m in re.finditer(r"^\s*set\s+([A-Za-z0-9_]+)\s*,\s*([^\n#;]+)", txt, flags=re.M):
        key = m.group(1).strip()
        val_s = m.group(2).strip().split(",")[0].strip()
        try:
            settings[key] = float(val_s) if ("." in val_s or "e" in val_s.lower()) else int(val_s)
        except Exception:
            settings[key] = val_s

    custom_colors: Dict[str, List[float]] = {}
    for m in re.finditer(r"^\s*set_color\s+([A-Za-z0-9_]+)\s*,\s*\[([^\]]+)\]", txt, flags=re.M):
        cname = m.group(1).strip()
        try:
            custom_colors[cname] = [round(float(x), 4) for x in m.group(2).split(",")]
        except Exception:
            pass

    view_18 = None
    mv = re.search(r"set_view\s*\(([^)]+)\)", txt, flags=re.S)
    if mv:
        nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", mv.group(1))
        if len(nums) >= 18:
            view_18 = [round(float(x), 5) for x in nums[:18]]

    n_distances = len(re.findall(r"^\s*distance\s+", txt, flags=re.M))
    n_shows = len(re.findall(r"^\s*show\s+", txt, flags=re.M))
    n_selects = len(re.findall(r"^\s*select\s+", txt, flags=re.M))
    return {
        "pml_path": str(pml_path),
        "n_lines": len(txt.splitlines()),
        "settings": settings,
        "custom_colors": custom_colors,
        "view_18": view_18,
        "slab_thickness_A": round(abs(view_18[16] - view_18[15]), 3) if view_18 and len(view_18) >= 17 else None,
        "n_distance_cmds": n_distances,
        "n_show_cmds": n_shows,
        "n_select_cmds": n_selects,
    }


def introspect_pse(
    pse_path: str,
    out_json: str,
    preview_png: Optional[str] = None,
    timeout_s: float = 60.0,
) -> Dict[str, Any]:
    pymol_bin = _find_pymol()
    if not pymol_bin:
        raise RuntimeError("PyMOL executable not found on PATH or PYMOL_BIN")
    cmd_args = [pymol_bin, "-cq", PSE_WORKER, "--", str(pse_path), str(out_json)]
    if preview_png:
        cmd_args.append(str(preview_png))
    proc = subprocess.run(cmd_args, capture_output=True, text=True, timeout=timeout_s, check=False)
    if proc.returncode != 0 or not Path(out_json).exists():
        raise RuntimeError(f"PyMOL .pse introspection failed (rc={proc.returncode}): {proc.stderr}")
    return json.loads(Path(out_json).read_text(encoding="utf-8"))


def run_selftest() -> int:
    with tempfile.TemporaryDirectory(prefix="pse_audit_st_") as td:
        sample_pml = Path(td) / "test.pml"
        sample_pml.write_text(
            "\n".join([
                "reinitialize",
                "set orthoscopic, 1",
                "set valence, 0",
                "set ray_trace_mode, 1",
                "set cartoon_transparency, 0.65",
                "set_color lig_gold, [0.9020, 0.6240, 0.0000]",
                "select lig_A_TAU, prot and chain A and resn TAU",
                "show sticks, lig_A_TAU",
                "distance hb_1, (prot and chain A and resi 70 and name NE2), (lig_A_TAU and name O1)",
                "set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-50, 0,0,0, 35.0, 68.5, 20.0)",
            ]) + "\n",
            encoding="utf-8",
        )
        res = parse_pml_script(str(sample_pml))
        assert res["settings"].get("orthoscopic") == 1
        assert res["settings"].get("valence") == 0
        assert res["slab_thickness_A"] == 33.5
        assert res["n_distance_cmds"] == 1
        assert "lig_gold" in res["custom_colors"]
        print("pml_parser_control: OK")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Introspect PyMOL .pse session or .pml script parameters")
    ap.add_argument("pse", nargs="?", help="Input .pse session file")
    ap.add_argument("--pml", help="Inspect a .pml script instead of .pse")
    ap.add_argument("--out", help="Output JSON path")
    ap.add_argument("--preview", help="Optional preview PNG output path (for .pse)")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return run_selftest()
    if args.pml:
        res = parse_pml_script(args.pml)
        if args.out:
            Path(args.out).parent.mkdir(parents=True, exist_ok=True)
            Path(args.out).write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        else:
            print(json.dumps(res, indent=2))
        return 0
    if not args.pse or not args.out:
        ap.error("Provide `<session.pse> --out <json>` or `--pml <script.pml>`")
    res = introspect_pse(args.pse, args.out, preview_png=args.preview)
    print(json.dumps({
        "pse_path": res["pse_path"],
        "total_atoms": res["total_atoms"],
        "n_stick_polymer_residues": res["n_stick_polymer_residues"],
        "human_stick_pruning_ratio": res["human_stick_pruning_ratio"],
        "slab_thickness_A": res["slab_thickness_A"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
