#!/usr/bin/env bash
# Reproduces the 6-stage auto-framed TauD active-site figure pack from public PDB 1OS7
# (E. coli taurine/alpha-ketoglutarate dioxygenase; Elkins et al., Biochemistry 41, 5185-5192, 2002; PMID 11955067).
# Needs: PyMOL on PATH (or PYMOL_BIN), and a python with numpy + Pillow (PYTHON, default python3).
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
AUTOF=../../scripts/pymol_autofig.py

[ -f 1os7.cif ] || curl -sSf -o 1os7.cif https://files.rcsb.org/download/1OS7.cif

"$PY" "$AUTOF" \
  --pdb 1os7.cif \
  --mode active_site \
  --ligand "AKG,TAU" \
  --ligand-chain A \
  --chains A \
  --preset house_active_site_3ray \
  --size 1500x1125 \
  --dpi 600 \
  --out out/taud_1os7 \
  --html out/taud_1os7_report.html \
  --pdf
