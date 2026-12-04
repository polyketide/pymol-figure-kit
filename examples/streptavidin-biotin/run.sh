#!/usr/bin/env bash
# Reproduces the three images in this folder from the public PDB entry 1STP
# (streptavidin with biotin; Weber, Ohlendorf, Wendoloski & Salemme, Science 243, 85-88, 1989; PMID 2911722).
# Needs: PyMOL on PATH (or PYMOL_BIN), and a python with numpy + Pillow (PYTHON, default python3).
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
CUT=../../scripts/pocket_cutaway.py
[ -f 1stp.cif ] || curl -sSf -o 1stp.cif https://files.rcsb.org/download/1STP.cif
COMMON=(1stp.cif --ligand "chain A and resn BTN" --protein "polymer and chain A" --wall-color 0.8,1,1)

# 1. default: camera down the pocket mouth, plane rule keeps >= 90 % of the lining
"$PY" "$CUT" "${COMMON[@]}" --out out/default
# 2. the residues the figure is about are never cut
"$PY" "$CUT" "${COMMON[@]}" --named "A/79+A/108+A/128" --out out/named
# 3. the naive cut through the ligand centroid, same camera: the image is written, the gate refuses (exit 2)
set +e
"$PY" "$CUT" "${COMMON[@]}" --offset 0 --view out/default.json --keep-frame --out out/centroid
rc=$?
set -e
[ "$rc" -eq 2 ] || { echo "expected the centroid cut to be refused (exit 2), got $rc"; exit 1; }

"$PY" - <<'PYEOF'
from PIL import Image, ImageDraw, ImageFont
ims = [Image.open(f"out/{n}.png").convert("RGB") for n in ("centroid", "default", "named")]
w, h = ims[0].size
s = 0.4
W, H = int(w * s), int(h * s)
c = Image.new("RGB", (3 * W + 40, H), "white")
font = ImageFont.load_default(size=26)
for i, (im, label) in enumerate(zip(ims, ("centroid cut (refused)", "plane rule (default)", "named residues kept"))):
    c.paste(im.resize((W, H)), (i * (W + 20), 0))
    ImageDraw.Draw(c).text((i * (W + 20) + 12, 10), label, fill=(0, 0, 0), font=font)
c.save("compare.png")
print("wrote compare.png")
PYEOF
