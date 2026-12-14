# pymol-figure-kit

Reproducible, geometry-gated PyMOL figure tools for structural biology and enzymology — converting raw PDB/mmCIF coordinates into publication-ready 3-ray active-site and protein-protein interface figures with automated OOXML label collision checks, editable PowerPoint/SVG/PDF/HTML exports, and empirical session auditing.

[![selftest](https://github.com/polyketide/pymol-figure-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/pymol-figure-kit/actions/workflows/ci.yml)

---

## Quick Demo 1: `1OS7` TauD Active Site (`v0.2.1` Auto-Figure Pipeline)

The 6-stage `pymol_autofig.py` engine automatically detects free and covalent catalytic cofactors (such as internal aldimine `LLP`), coordinated metals / metalloclusters (`Fe2+`, `SF4`), and bridged waters; filters crystallization buffers/glycans with `9.5 Å` active-site pocket clustering; centers flavin (`FAD`/`FMN`) and nicotinamide (`NAD`/`NAP`/`NDP`) views on the reactive ring while prioritizing catalytic sidechains; searches 150 camera candidates against steric/slab occlusion; renders a 3-ray orthoscopic composited PyMOL scene; solves 2D label/leader placement; verifies `>= 28.8 pt` outer margins in pure Python; and emits editable `.pptx`, `.svg`, `.pdf`, `.pml`, `.sidecar.json`, and standalone `.html` reports.

*`v0.2.1` upgrades:* covalent cofactor promotion (`LLP`/`TPQ`/`CRO`), `9.5 Å` active-site spatial clustering & glycan/detergent artifact filtering, metal-only single-chain anchoring, reactive-head `MotifFrame` centering & catalytic sidechain weighting for dinucleotide cofactors, and bounding-box/chunked `clash_census` & `select_ppi_interface` for large multi-chain assemblies.

![TauD 1OS7 composed active-site figure](examples/taud-active-site/out/taud_1os7_composed.png)

![Terminal reproduction of the 1OS7 autofig demo](examples/taud-active-site/terminal_autofig.png)

Reproduce locally:

```bash
cd examples/taud-active-site
bash run.sh
```

Direct CLI example:

```bash
python scripts/pymol_autofig.py \
  --pdb examples/taud-active-site/1os7.cif \
  --mode active_site \
  --ligand "AKG,TAU" \
  --ligand-chain A \
  --chains A \
  --preset house_active_site_3ray \
  --size 1500x1125 \
  --dpi 600 \
  --out examples/taud-active-site/out/taud_1os7 \
  --html examples/taud-active-site/out/taud_1os7_report.html \
  --pdf
```

<details>
<summary>Verified chemical identities &amp; structural citations in this repository</summary>

- **2-oxoglutaric acid (`AKG`)**: canonical SMILES `O=C(O)CCC(=O)C(=O)O` | InChIKey `KPGXRSRHYNQIFN-UHFFFAOYSA-N`
- **Taurine (`TAU`)**: canonical SMILES `NCCS(=O)(=O)O` | InChIKey `XOAAWQZATWQOTB-UHFFFAOYSA-N`
- **D-biotin (`BTN`)**: canonical SMILES `O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@@H]21` | InChIKey `YBJHBAHKTGYVGT-ZKWXMUAHSA-N`
- **PDB `1OS7`**: *Escherichia coli* TauD (Fe2+/AKG/taurine complex) — Elkins *et al.*, *Biochemistry* 41, 5185–5192 (2002), PMID 11955067.
- **PDB `1STP`**: *Streptavidin*–biotin complex — Weber *et al.*, *Science* 243, 85–88 (1989), PMID 2911722.

</details>

---

## Quick Demo 2: `1STP` Pocket Cutaway Plane Rule (`v0.1.0`)

`pocket_cutaway.py` computes an oriented half-space cutaway plane behind the pocket mouth so that `>= 90%` of pocket-lining residues remain intact and named catalytic/binding residues are never sliced off.

![Comparison of centroid cut, plane rule, and named residue retention on 1STP](examples/streptavidin-biotin/compare.png)

Reproduce locally:

```bash
cd examples/streptavidin-biotin
bash run.sh
```

---

## Repository Modules (`v0.2.1`)

| Component | Path | Role |
|---|---|---|
| **Auto-Figure Engine** | `scripts/pymol_autofig.py` + `scripts/autofig/` | 6-stage pipeline: PDB/mmCIF parser, residue role triage (`metal`, `polar`, `aromatic`, `hydrophobic`, water bridge), `SO(3)` motif frame camera solver, 3-ray PyMOL renderer (`house_active_site_3ray`, `ppi_interface_3ray`, `emerald_3ray`), 2D UV label solver, native PowerPoint `.pptx` / `.svg` / `.pdf` / `.html` export. |
| **Session & Script Auditor** | `scripts/pse_audit.py` + `scripts/_pse_worker.py` | Extracts camera `get_view`, slab depth, `stick_radius`, lighting, atom counts, and object trees from `.pse` sessions (via PyMOL) or standalone `.pml` scripts (offline). |
| **Pocket Cutaway Gate** | `scripts/pocket_cutaway.py` | Geometry-gated half-space slab/surface cutaway along the pocket-mouth vector with retention refusal (`exit 2`). |
| **Empirical Priors** | `priors/empirical_figure_priors.json` | Distilled statistics from 221 open-access enzyme figures, 28 Zenodo `.pse` sessions, and 36 CC-BY vector PDF figure pages (`stick_radius` median `0.25`, `label_size_pt` median `6.97 pt`, role retention ratios vs `4.0 A` shell). |

---

## Offline Selftests & CI Gate

All pure-Python geometric, label-layout, SVG, HTML, `.pml` parser, and OOXML margin gates run without requiring PyMOL (`numpy` + `Pillow` only):

```bash
python scripts/pocket_cutaway.py --selftest
python scripts/pymol_autofig.py --selftest
python scripts/pse_audit.py --selftest
```

When `pymol` is available on `PATH` (or via `PYMOL_BIN`), `pymol_autofig.py --selftest` automatically appends a live 4-pass PyMOL UV projection and `.pml`/`.pptx` parity check.

---

## Requirements

- **Core / Offline CI**: Python `>= 3.10`, `numpy`, `pillow`
- **3D Rendering & `.pse` Extraction**: Open-Source PyMOL (`pymol` CLI on `PATH` or `PYMOL_BIN=/path/to/pymol`)

## License

MIT License
