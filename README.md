# pymol-figure-kit

[![selftest](https://github.com/polyketide/pymol-figure-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/pymol-figure-kit/actions/workflows/ci.yml)

Headless PyMOL drivers for structural figures whose geometry is **measured, not eyeballed**.

- `scripts/pocket_cutaway.py` cuts the protein open to show a ligand in its pocket. The ligand is drawn
  whole, the cut plane is placed by a rule, and every render writes a JSON sidecar with what was cut away.
- `recipes/active_site.pml` is a template for a binding-mode figure (sticks, polar contacts, metal anchor)
  and a pocket-surface figure.

![naive centroid cut, plane rule, named residues kept](examples/streptavidin-biotin/compare.png)

*Streptavidin with biotin (PDB 1STP), one camera, three cut planes. Left: plane through the ligand centroid,
38.5 % of the pocket lining removed (the script writes the image and refuses it, exit 2). Middle: default
plane rule, 7.7 % removed, 6.0 % of the ligand hidden. Right: `--named "A/79+A/108+A/128"`, 0.0 % removed,
9.4 % hidden. Numbers are from the JSON sidecars in `examples/streptavidin-biotin/out/`. The entry holds one
chain; Trp120 of the neighbouring subunit, which closes this pocket in the tetramer, is not in the file, so the
pocket here is more open than in the biological assembly.*

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input & Runner** | [`examples/streptavidin-biotin/run.sh`](examples/streptavidin-biotin/run.sh) | Fetches public PDB `1STP` (`streptavidin–biotin`) and runs three cut-plane policies through one camera |
| **Output JSON** | [`out/named.json`](examples/streptavidin-biotin/out/named.json) · [`out/default.json`](examples/streptavidin-biotin/out/default.json) · [`out/centroid.json`](examples/streptavidin-biotin/out/centroid.json) | Measured plane offset, pocket-lining cut %, hidden ligand pixels %, CIELAB cut-face contrast, and required caption disclosures |
| **Output Images** | [`compare.png`](examples/streptavidin-biotin/compare.png) · [`out/named.png`](examples/streptavidin-biotin/out/named.png) · [`out/centroid.png`](examples/streptavidin-biotin/out/centroid.png) | Composite cutaway renders (naive centroid cut writes diagnostics and exits `2`; `--named` keeps `100%` of protected side chains and exits `0`) |

```bash
bash examples/streptavidin-biotin/run.sh
```

![pymol-figure-kit CLI gate enforcement and JSON sidecar output](examples/streptavidin-biotin/terminal_demo.png)

## Why

`show surface` plus `clip near` in PyMOL clips every object, the ligand included, and reports nothing. The
usual workaround, putting the plane through the ligand, looks natural but removes the near half of the
pocket wall, often including the residues the figure is about.

`pocket_cutaway.py` renders separate layers through one camera and composites them by depth:

| layer | content |
|---|---|
| A | protein surface behind the cut plane |
| M | the same with another `ray_interior_color`; A vs M is the exact cut-face mask |
| J | A plus the ligand behind the plane in a flat colour; A vs J is the unoccluded ligand |
| F | ligand in front of the plane |
| S0 / S1 | whole ligand as sticks, without / with outline |

Result = A + cut-face contour + ligand sticks where the ligand is visible.

## How the camera and the plane are chosen

- **Camera.** Without `--view`, the camera looks down the pocket mouth: the direction, out of a
  Fibonacci sphere of candidates, with the fewest protein atoms in a 5 Å by 25 Å cylinder from the ligand
  centroid. `--scan N` tries N directions and keeps the best score; the mouth axis is always a candidate.
- **Plane.** Start at the ligand centroid and move toward the camera until at most `--max-lining-cut`
  percent (default 10) of the protein atoms within 4 Å of the ligand, and no side-chain atom of a
  `--named` residue, lie in front of the plane. `--offset` fixes the plane instead.

## Gates (exit 2 = refused; the message names the switch)

Checked on the coordinates, before anything is rendered (no image is written):

| gate | switch that records the decision |
|---|---|
| ligand in several disconnected pieces (unmodelled atoms) | `--allow-fragmented` |
| another hetero group within 5 Å of the ligand, in neither object | `--het-sticks`, `--het-wall`, `--ignore-het` |
| a chain lining the ligand is missing from `--protein` | `--allow-missing-chain` |
| more than one ligand residue | `--multi-ligand` |

Checked on the render (the image and the JSON are written, then the script exits 2):

| gate | default | switch that records the decision |
|---|---|---|
| pocket lining removed | > 10 % | `--max-lining-cut` |
| side-chain atom of a named residue removed | any | `--allow-named-cut` |
| ligand pixels hidden behind the wall | > 10 % | `--max-hidden` |
| ligand pixels drawn on the cut face | > 25 % | `--max-on-face` |

The hidden limit is set low on purpose: a fifth of a small ligand's pixels can be a whole functional group.

## What the JSON sidecar records

Composite measurements (ligand pixels hidden, on the cut face, see-through), colour contrast between wall
and cut face (ΔL\*, ΔE76), the plane (offset from the centroid, which rule placed it, lining cut %), side
chains removed or cut through within 5 Å, named atoms removed, the mouth direction, the full 18-float view,
and the sentences a caption must carry (for example a non-default probe radius).

## Install

- PyMOL 2.x or 3.x with ray tracing (open-source PyMOL or Schrödinger PyMOL), as `pymol` on `PATH` or via
  `PYMOL_BIN`. The script calls it as `pymol -cq`.
- Python 3.10 or later with `numpy` and `Pillow` for the driver itself.

Tested with PyMOL 3.1.0, Python 3.12.5, numpy 2.4.6, Pillow 12.2.0 on macOS.

```bash
python3 scripts/pocket_cutaway.py --selftest       # compositing and plane logic, no PyMOL needed
bash examples/streptavidin-biotin/run.sh           # downloads 1STP from RCSB and renders the three panels
```

## Usage

```bash
python3 scripts/pocket_cutaway.py STRUCTURE.cif \
    --ligand "chain A and resn BTN" --protein "polymer and chain A" \
    --wall-color 0.8,1,1 --out figs/pocket \
    [--named "A/79+A/108"] [--scan 60] [--view previous.json --keep-frame]
```

- `--wall-color` takes `r,g,b` in 0 to 1 or `#rrggbb`; `--cut-color auto` picks the cut-face grey with the
  larger lightness gap to the wall as rendered, because hue does not survive colour-vision deficiency.
- `--patch "selection:#rrggbb"` paints part of the wall.
- `--style-from my_figure.py` reads the stick settings from an existing PyMOL script instead of copying them
  by hand; it refuses a script that does not set all of them.
- A previous `OUT.json` passed as `--view` reproduces the image only together with `--keep-frame`.
- `--probe` other than 1.4 Å gives a different surface; the sidecar then asks the caption to say so.

Restrict `--ligand` and `--protein` to one chain and check that the ligand is complete in that chain:
the same residue name can be modelled to a different extent in each chain of a deposited structure.

## The active-site recipe

`recipes/active_site.pml` is a PyMOL script with `{PLACEHOLDERS}` for the structure, substrate, co-substrate,
metal and residue numbers. Conventions it encodes: `set valence, 0` for crystal structures; hydrogens removed;
the interaction network drawn between substrate and protein only; the metal as an anchor with coordination
dashes, not part of the network. Count every selection before drawing it
(`print(cmd.count_atoms("..."))`): a selection that matches nothing draws nothing, silently.

## License

MIT, see `LICENSE`. The example structure is PDB entry 1STP (Weber, P.C., Ohlendorf, D.H., Wendoloski, J.J.
and Salemme, F.R., Science 243, 85-88, 1989), downloaded from RCSB PDB by the example script.
