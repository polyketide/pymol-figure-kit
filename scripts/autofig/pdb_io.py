#!/usr/bin/env python3
"""pdb_io.py — Pure-Python/NumPy PDB & mmCIF parser, ligand completeness audit, and clash census.

Local-only, zero external dependencies beyond Python stdlib + NumPy.
Matches PyMOL's default mmCIF auth-id conventions (`auth_asym_id`, `auth_seq_id`).
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
import re
import shlex
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np


BUFFER_ARTIFACTS: Set[str] = {
    "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "SO4", "PO4", "EPE", "ACT",
    "DMS", "TRS", "MES", "HEP", "MPD", "BME", "DTT", "CL", "NA", "K",
    "IOD", "BR", "NH4", "NO3", "FMT", "CIT", "TAR", "ACY", "IMD",
    "BTB", "B3P", "MPO", "HEZ", "TLA", "MAL", "OAA", "NH2",
    "NAG", "NDG", "BMA", "MAN", "FUC", "GAL", "GLC", "BGC", "SUC", "TRE",
    "LMT", "BOG", "P6G", "PE4", "PG0", "12P", "C8E", "LDA", "SDS",
    "OLA", "MYR", "PLM", "STE", "CLR",
}

METALS: Set[str] = {
    "FE", "FE2", "FES", "SF4", "F3S", "3FE", "NFS", "ZN", "MG", "MN", "MN3", "CU", "CU1",
    "CA", "CO", "NI", "MO", "W", "CD", "HG", "V",
}

STRUCTURAL_IONS: Set[str] = {"CA", "NA", "K", "CS", "RB", "BA", "SR", "Y1", "TB", "GD"}

METALLOCLUSTERS: Set[str] = {"SF4", "FES", "F3S", "3FE", "NFS"}

COVALENT_COFACTORS: Set[str] = {"LLP", "TPQ", "LTQ", "TYQ", "MDO", "CRO", "CSX"}

CANONICAL_COFACTORS: Set[str] = {
    "HEM", "HEC", "HEA", "HEB", "PLP", "PMP", "LLP", "SAM", "SAH", "SIN", "MTA",
    "FAD", "FMN", "NAD", "NAP", "NDP", "NAI", "AKG", "OGA", "COA", "ACO", "BTN",
}

POLYMER_RESN: Set[str] = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL", "LLP", "KCX", "SEP", "TPO", "PTR", "CSO", "CSD",
    "CME", "OCS", "HYP", "MLY", "M3L", "ALY", "FME", "ACE", "NME",
    # Nucleic acids if present
    "DA", "DT", "DG", "DC", "DU", "A", "U", "G", "C", "I",
}

TWO_LETTER_ELEMS: Set[str] = {
    "FE", "ZN", "MG", "MN", "CU", "CA", "CL", "BR", "NA", "NI", "CO", "SE", "MO", "CD", "HG",
}

POLAR_ELEMS: Set[str] = {"N", "O", "S"}

ELEMENT_COVALENT_CUTOFF: Dict[str, float] = {
    "S": 2.15,
    "P": 1.95,
    "SE": 2.20,
    "CL": 1.95,
    "BR": 2.10,
    "I": 2.30,
    "FE": 2.35,
    "MG": 2.30,
    "ZN": 2.30,
    "MN": 2.35,
}

# Expected heavy-atom count for canonical 20 AAs (excl. OXT)
AA_HEAVY_COUNTS: Dict[str, int] = {
    "ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9,
    "GLY": 4, "HIS": 10, "ILE": 8, "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11,
    "PRO": 7, "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7,
}


@dataclass
class AtomRecord:
    idx: int
    group: str          # ATOM or HETATM
    chain: str
    resn: str
    resi: str           # string integer (may include insertion code if needed, usually digits)
    resi_num: int
    ins_code: str
    atom_name: str
    elem: str
    xyz: np.ndarray     # shape (3,)
    bfactor: float
    is_polymer: bool
    is_water: bool
    is_metal: bool


@dataclass
class ResidueGroup:
    key: Tuple[str, str, str]  # (chain, resn, resi)
    chain: str
    resn: str
    resi: str
    resi_num: int
    is_polymer: bool
    is_water: bool
    is_metal: bool
    atom_indices: List[int] = field(default_factory=list)
    atom_map: Dict[str, int] = field(default_factory=dict)


@dataclass
class StructureModel:
    path: str
    atoms: List[AtomRecord]
    xyz: np.ndarray                         # (N, 3) float64
    residues: Dict[Tuple[str, str, str], ResidueGroup]
    chains: List[str]
    bonds: Dict[int, List[int]]             # covalent adjacency for non-metal heavy atoms
    title: str = ""

    def residue_coords(self, key: Tuple[str, str, str]) -> np.ndarray:
        rg = self.residues[key]
        return self.xyz[rg.atom_indices]

    def polymer_atom_indices(self, chain: Optional[str] = None) -> np.ndarray:
        return np.array(
            [a.idx for a in self.atoms if a.is_polymer and (chain is None or a.chain == chain)],
            dtype=int,
        )

    def chain_polymer_residues(self, chain: Optional[str] = None) -> List[ResidueGroup]:
        return [
            rg for rg in self.residues.values()
            if rg.is_polymer and (chain is None or rg.chain == chain)
        ]


def _parse_int_prefix(s: str) -> int:
    m = re.match(r"^(-?\d+)", s.strip())
    return int(m.group(1)) if m else 0


def _infer_element(raw_elem: str, atom_name: str, resn: str) -> str:
    e = re.sub(r"[^A-Za-z]", "", raw_elem or "").upper()
    if e:
        return e
    an = re.sub(r"[^A-Za-z]", "", atom_name or "").upper()
    if resn.upper() in METALS and an[:2] in TWO_LETTER_ELEMS:
        return an[:2]
    if len(an) >= 2 and an[:2] in TWO_LETTER_ELEMS and resn.upper() not in POLYMER_RESN:
        return an[:2]
    return an[:1] if an else "C"


def _is_metal_residue(resn: str, elem: str, n_atoms_hint: int = 1) -> bool:
    ru = resn.upper()
    if ru in METALS:
        return True
    if elem in {"FE", "ZN", "MG", "MN", "CU", "CA", "CO", "NI", "MO", "CD", "HG"} and n_atoms_hint <= 8:
        return True
    return False


def _tokenize_cif_line(line: str) -> List[str]:
    # Fast path when no quotes exist
    if "'" not in line and '"' not in line:
        return line.split()
    try:
        return shlex.split(line)
    except ValueError:
        return line.split()


def _parse_pdb_records(path: str) -> Tuple[List[dict], str]:
    raw_atoms: List[dict] = []
    title_lines: List[str] = []
    in_first_model = True
    seen_model = False
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            rec = ln[:6].strip()
            if rec == "TITLE":
                title_lines.append(ln[10:].strip())
            elif rec == "MODEL":
                if seen_model:
                    break
                seen_model = True
                in_first_model = True
            elif rec == "ENDMDL":
                if seen_model:
                    in_first_model = False
                    break
            elif rec in ("ATOM", "HETATM") and in_first_model:
                alt = ln[16] if len(ln) > 16 else " "
                if alt not in (" ", "A", "1"):
                    continue
                atom_name = ln[12:16].strip()
                resn = ln[17:20].strip()
                chain = (ln[21] if len(ln) > 21 else "A").strip() or "A"
                resi = ln[22:26].strip() or "0"
                ins = (ln[26] if len(ln) > 26 else "").strip()
                x = float(ln[30:38])
                y = float(ln[38:46])
                z = float(ln[46:54])
                bfac = float(ln[60:66]) if len(ln) >= 66 and ln[60:66].strip() else 0.0
                raw_elem = ln[76:78].strip() if len(ln) >= 78 else ""
                elem = _infer_element(raw_elem, atom_name, resn)
                if elem in ("H", "D"):
                    continue
                raw_atoms.append(dict(
                    group=rec, chain=chain, resn=resn, resi=resi, ins_code=ins,
                    atom_name=atom_name, elem=elem,
                    xyz=np.array([x, y, z], dtype=np.float64),
                    bfactor=bfac,
                ))
    return raw_atoms, " ".join(title_lines).strip()


def _parse_cif_records(path: str) -> Tuple[List[dict], str]:
    raw_atoms: List[dict] = []
    title = ""
    cols: List[str] = []
    in_atom_loop = False
    first_model: Optional[str] = None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i].strip()
        if ln.startswith("_struct.title"):
            parts = _tokenize_cif_line(ln)
            if len(parts) >= 2:
                title = parts[1]
            elif i + 1 < n:
                title = lines[i + 1].strip().strip(";'\"")
        if ln == "loop_":
            cols = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1])
                j += 1
            if cols:
                in_atom_loop = True
                i = j
                continue
        if in_atom_loop:
            if not ln or ln.startswith("#") or ln.startswith("_") or ln == "loop_":
                in_atom_loop = False
                continue
            toks = _tokenize_cif_line(ln)
            if len(toks) < len(cols):
                i += 1
                continue
            row = dict(zip(cols, toks))
            model_num = row.get("pdbx_PDB_model_num", "1")
            if first_model is None:
                first_model = model_num
            if model_num != first_model:
                i += 1
                continue
            alt = row.get("label_alt_id", ".")
            if alt not in (".", "?", "A", "1"):
                i += 1
                continue
            group = row.get("group_PDB", "ATOM")
            chain = row.get("auth_asym_id") or row.get("label_asym_id") or "A"
            if chain in (".", "?"):
                chain = row.get("label_asym_id") or "A"
            resn = row.get("auth_comp_id") or row.get("label_comp_id") or "UNK"
            resi = row.get("auth_seq_id") or row.get("label_seq_id") or "0"
            if resi in (".", "?"):
                resi = row.get("label_seq_id") or "0"
            ins = row.get("pdbx_PDB_ins_code", "")
            if ins in (".", "?"):
                ins = ""
            atom_name = (row.get("auth_atom_id") or row.get("label_atom_id") or "").strip('"').strip("'")
            raw_elem = row.get("type_symbol", "")
            elem = _infer_element(raw_elem, atom_name, resn)
            if elem in ("H", "D"):
                i += 1
                continue
            try:
                x = float(row["Cartn_x"])
                y = float(row["Cartn_y"])
                z = float(row["Cartn_z"])
            except (KeyError, ValueError):
                i += 1
                continue
            try:
                bfac = float(row.get("B_iso_or_equiv", 0.0))
            except ValueError:
                bfac = 0.0
            raw_atoms.append(dict(
                group=group, chain=chain, resn=resn, resi=resi, ins_code=ins,
                atom_name=atom_name, elem=elem,
                xyz=np.array([x, y, z], dtype=np.float64),
                bfactor=bfac,
            ))
        i += 1
    return raw_atoms, title


def load_structure(path: str) -> StructureModel:
    """Parse a .pdb or .cif file into a StructureModel (heavy atoms only, altloc A/blank)."""
    if path.lower().endswith((".cif", ".mmcif")):
        raw, title = _parse_cif_records(path)
    else:
        raw, title = _parse_pdb_records(path)

    # Pre-count atoms per residue to detect polymer vs water vs metal vs small-molecule ligand
    res_counts: Counter = Counter((r["chain"], r["resn"], r["resi"]) for r in raw)

    atoms: List[AtomRecord] = []
    residues: Dict[Tuple[str, str, str], ResidueGroup] = {}
    chain_order: List[str] = []
    seen_chains: Set[str] = set()

    for idx, r in enumerate(raw):
        key = (r["chain"], r["resn"], r["resi"])
        ru = r["resn"].upper()
        is_wat = ru in ("HOH", "WAT", "DOD")
        is_poly = (r["group"] == "ATOM") or (ru in POLYMER_RESN)
        is_met = (not is_poly) and (not is_wat) and _is_metal_residue(ru, r["elem"], res_counts[key])
        rec = AtomRecord(
            idx=idx,
            group=r["group"],
            chain=r["chain"],
            resn=r["resn"],
            resi=r["resi"],
            resi_num=_parse_int_prefix(r["resi"]),
            ins_code=r["ins_code"],
            atom_name=r["atom_name"],
            elem=r["elem"],
            xyz=r["xyz"],
            bfactor=r["bfactor"],
            is_polymer=is_poly,
            is_water=is_wat,
            is_metal=is_met,
        )
        atoms.append(rec)
        if r["chain"] not in seen_chains:
            seen_chains.add(r["chain"])
            chain_order.append(r["chain"])
        if key not in residues:
            residues[key] = ResidueGroup(
                key=key,
                chain=r["chain"],
                resn=r["resn"],
                resi=r["resi"],
                resi_num=rec.resi_num,
                is_polymer=is_poly,
                is_water=is_wat,
                is_metal=is_met,
            )
        rg = residues[key]
        rg.atom_indices.append(idx)
        rg.atom_map[r["atom_name"]] = idx

    xyz = np.vstack([a.xyz for a in atoms]) if atoms else np.zeros((0, 3), dtype=np.float64)

    # Build intra-residue + polymer covalent bond graph for non-metal, non-water atoms
    bonds: Dict[int, List[int]] = defaultdict(list)
    non_wat_idxs = [a.idx for a in atoms if not a.is_water and not a.is_metal]
    # Fast cell/residue-local bonding for speed: intra-residue + adjacent polymer residues
    for rg in residues.values():
        if rg.is_water or rg.is_metal or len(rg.atom_indices) < 2:
            continue
        idxs = rg.atom_indices
        sub_xyz = xyz[idxs]
        dmat = np.linalg.norm(sub_xyz[:, None, :] - sub_xyz[None, :, :], axis=-1)
        m = len(idxs)
        for ii in range(m):
            ai = atoms[idxs[ii]]
            ci = ELEMENT_COVALENT_CUTOFF.get(ai.elem, 1.78)
            for jj in range(ii + 1, m):
                aj = atoms[idxs[jj]]
                cut = max(ci, ELEMENT_COVALENT_CUTOFF.get(aj.elem, 1.78))
                if 0.4 < dmat[ii, jj] <= cut:
                    bonds[idxs[ii]].append(idxs[jj])
                    bonds[idxs[jj]].append(idxs[ii])

    # Inter-residue covalent links (e.g. peptide bonds + covalent ligand attachments like LLP/HEM-Cys)
    het_or_special = [rg for rg in residues.values() if (not rg.is_polymer and not rg.is_water and not rg.is_metal)]
    if het_or_special and len(non_wat_idxs) > 0:
        poly_idxs = np.array([a.idx for a in atoms if a.is_polymer], dtype=int)
        if len(poly_idxs) > 0:
            poly_xyz = xyz[poly_idxs]
            for rg in het_or_special:
                h_idxs = np.array(rg.atom_indices, dtype=int)
                h_xyz = xyz[h_idxs]
                dmat = np.linalg.norm(h_xyz[:, None, :] - poly_xyz[None, :, :], axis=-1)
                ii_list, jj_list = np.where((dmat > 0.4) & (dmat <= 2.15))
                for ii, jj in zip(ii_list, jj_list):
                    a1, a2 = atoms[int(h_idxs[ii])], atoms[int(poly_idxs[jj])]
                    cut = max(
                        ELEMENT_COVALENT_CUTOFF.get(a1.elem, 1.78),
                        ELEMENT_COVALENT_CUTOFF.get(a2.elem, 1.78),
                    )
                    if dmat[ii, jj] <= cut:
                        bonds[a1.idx].append(a2.idx)
                        bonds[a2.idx].append(a1.idx)

    return StructureModel(
        path=path,
        atoms=atoms,
        xyz=xyz,
        residues=residues,
        chains=chain_order,
        bonds=bonds,
        title=title,
    )


def connected_components_of_indices(indices: Sequence[int], bonds: Dict[int, List[int]]) -> int:
    idx_set = set(indices)
    seen: Set[int] = set()
    comps = 0
    for start in indices:
        if start in seen:
            continue
        comps += 1
        stack = [start]
        seen.add(start)
        while stack:
            cur = stack.pop()
            for nxt in bonds.get(cur, ()):
                if nxt in idx_set and nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
    return comps


def formula_of_indices(model: StructureModel, indices: Sequence[int]) -> str:
    cnt = Counter(model.atoms[i].elem for i in indices)
    order = ["C", "H", "N", "O", "P", "S"]
    parts = []
    for e in order:
        if cnt[e]:
            parts.append(f"{e}{cnt[e] if cnt[e] > 1 else ''}")
    for e in sorted(cnt):
        if e not in order:
            parts.append(f"{e}{cnt[e] if cnt[e] > 1 else ''}")
    return "".join(parts)


def audit_ligands(
    model: StructureModel,
    requested_resn: Optional[Sequence[str]] = None,
    requested_chain: Optional[str] = None,
    allow_fragmented: bool = False,
) -> dict:
    """Audit all small-molecule ligands and metals per chain; pick the most complete chain copy.

    Implements pymol SKILL §1b:
    - Excludes buffer/cryoprotectant artifacts unless explicitly requested.
    - Counts heavy atoms and covalent fragments per (chain, resn, resi).
    - When `requested_resn` has multiple items (e.g., ['AKG', 'TAU']), prefers the chain where
      the largest subset (ideally all) of requested ligands co-occur with complete heavy-atom counts.
    """
    req_set = {r.upper() for r in requested_resn} if requested_resn else None
    candidates: List[dict] = []
    candidates_cov: List[dict] = []
    metals: List[dict] = []

    for rg in model.residues.values():
        ru = rg.resn.upper()
        if rg.is_water:
            continue
        if rg.is_polymer:
            if ru in COVALENT_COFACTORS and (req_set is None or ru in req_set):
                n_frags = connected_components_of_indices(rg.atom_indices, model.bonds)
                cov_entry = {
                    "key": rg.key,
                    "chain": rg.chain,
                    "resn": rg.resn,
                    "resi": rg.resi,
                    "n_atoms": len(rg.atom_indices),
                    "n_fragments": n_frags,
                    "formula": formula_of_indices(model, rg.atom_indices),
                    "_covalent": True,
                }
                if req_set is not None and ru in req_set:
                    candidates.append(cov_entry)
                else:
                    # Save covalent cofactors for fallback promotion if no non-polymer active-site ligand exists
                    candidates_cov.append(cov_entry)
            continue
        if rg.is_metal:
            # Always collect crystallographic catalytic metals (filter by proximity to chosen ligand below)
            metals.append({
                "key": rg.key,
                "chain": rg.chain,
                "resn": rg.resn,
                "resi": rg.resi,
                "n_atoms": len(rg.atom_indices),
                "formula": formula_of_indices(model, rg.atom_indices),
            })
            continue
        if req_set is not None:
            if ru not in req_set:
                continue
        else:
            if ru in BUFFER_ARTIFACTS:
                continue
        n_frags = connected_components_of_indices(rg.atom_indices, model.bonds)
        candidates.append({
            "key": rg.key,
            "chain": rg.chain,
            "resn": rg.resn,
            "resi": rg.resi,
            "n_atoms": len(rg.atom_indices),
            "n_fragments": n_frags,
            "formula": formula_of_indices(model, rg.atom_indices),
        })

    # Per-resn chain comparison summary
    by_resn: Dict[str, List[dict]] = defaultdict(list)
    for c in candidates:
        by_resn[c["resn"].upper()].append(c)

    warnings: List[str] = []
    for rn, entries in by_resn.items():
        counts = sorted({e["n_atoms"] for e in entries})
        if len(counts) > 1:
            detail = ", ".join(f"{e['chain']}:{e['resi']}={e['n_atoms']}" for e in entries)
            warnings.append(f"Incomplete/unequal {rn} across chains ({detail}); selecting most complete.")

    # Promote covalent catalytic cofactors (LLP/TPQ/CRO...) when no free ligand candidate exists
    if not candidates and candidates_cov:
        candidates.extend(candidates_cov)

    # Choose best chain if requested_chain not pinned
    chosen_chain = requested_chain
    if chosen_chain is None and candidates:
        by_chain: Dict[str, List[dict]] = defaultdict(list)
        for c in candidates:
            by_chain[c["chain"]].append(c)
        # Score chain by: (distinct requested/canonical cofactors, intactness, total heavy atoms)
        def _chain_score(ch: str) -> Tuple[int, int, int, int]:
            items = by_chain[ch]
            distinct = len({it["resn"].upper() for it in items})
            canon = len({it["resn"].upper() for it in items if it["resn"].upper() in CANONICAL_COFACTORS})
            intact = sum(1 for it in items if it["n_fragments"] == 1)
            atoms = sum(it["n_atoms"] for it in items)
            return (distinct, canon, intact, atoms)
        chosen_chain = max(by_chain.keys(), key=_chain_score)
    elif chosen_chain is None and metals:
        cat_metals = [m for m in metals if m["resn"].upper() not in STRUCTURAL_IONS] or metals
        m_by_chain: Dict[str, List[dict]] = defaultdict(list)
        for m in cat_metals:
            m_by_chain[m["chain"]].append(m)
        chosen_chain = max(
            m_by_chain.keys(),
            key=lambda ch: (sum(m["n_atoms"] for m in m_by_chain[ch]), len(m_by_chain[ch])),
        )

    selected_ligands = [
        c for c in candidates
        if (chosen_chain is None or c["chain"] == chosen_chain)
    ]
    # If multiple copies of the same resn exist in the chosen chain, keep the largest intact one per resn
    dedup: Dict[str, dict] = {}
    for c in selected_ligands:
        rn = c["resn"].upper()
        prev = dedup.get(rn)
        if prev is None or (c["n_fragments"] == 1, c["n_atoms"]) > (prev["n_fragments"] == 1, prev["n_atoms"]):
            dedup[rn] = c
    selected_ligands = list(dedup.values())

    # Spatial active-site pocket clustering (<= 9.5 A to primary cofactor anchor) when blind
    if req_set is None and len(selected_ligands) > 1:
        prim = max(
            selected_ligands,
            key=lambda c: (
                1 if c["resn"].upper() in CANONICAL_COFACTORS else 0,
                1 if c["n_fragments"] == 1 else 0,
                c["n_atoms"],
            ),
        )
        p_xyz = model.residue_coords(prim["key"])
        clustered = [prim]
        for c in selected_ligands:
            if c["key"] == prim["key"]:
                continue
            d_cp = float(np.linalg.norm(model.residue_coords(c["key"])[:, None, :] - p_xyz[None, :, :], axis=-1).min())
            if d_cp <= 9.5:
                clustered.append(c)
        selected_ligands = clustered

    for c in selected_ligands:
        if c["n_fragments"] > 1 and not allow_fragmented:
            warnings.append(
                f"Fragmented ligand {c['chain']}:{c['resn']}{c['resi']} "
                f"({c['n_fragments']} pieces, {c['n_atoms']} atoms, {c['formula']})"
            )

    # Only keep metals explicitly requested OR within 4.5 A of selected ligands (or single pocket cluster)
    selected_metals = []
    lig_xyz = (
        np.vstack([model.residue_coords(c["key"]) for c in selected_ligands])
        if selected_ligands else np.zeros((0, 3), dtype=np.float64)
    )
    anchor_met_xyz: Optional[np.ndarray] = None
    if not len(lig_xyz) and metals:
        cat_ch = [m for m in metals if (chosen_chain is None or m["chain"] == chosen_chain) and m["resn"].upper() not in STRUCTURAL_IONS]
        if not cat_ch:
            cat_ch = [m for m in metals if (chosen_chain is None or m["chain"] == chosen_chain)]
        if cat_ch:
            prim_m = max(cat_ch, key=lambda m: (1 if m["resn"].upper() in METALLOCLUSTERS else 0, m["n_atoms"]))
            anchor_met_xyz = model.residue_coords(prim_m["key"])

    for m in metals:
        explicitly_req = (req_set is not None and m["resn"].upper() in req_set)
        if explicitly_req and (chosen_chain is None or m["chain"] == chosen_chain):
            selected_metals.append(m)
            continue
        if len(lig_xyz) > 0:
            if m["resn"].upper() in STRUCTURAL_IONS and req_set is None:
                continue
            m_xyz = model.residue_coords(m["key"])
            if float(np.linalg.norm(lig_xyz[:, None, :] - m_xyz[None, :, :], axis=-1).min()) <= 4.5:
                selected_metals.append(m)
        elif chosen_chain is None or m["chain"] == chosen_chain:
            if anchor_met_xyz is not None:
                if m["resn"].upper() in STRUCTURAL_IONS and any(x["resn"].upper() not in STRUCTURAL_IONS for x in metals if x["chain"] == chosen_chain):
                    continue
                m_xyz = model.residue_coords(m["key"])
                if float(np.linalg.norm(anchor_met_xyz[:, None, :] - m_xyz[None, :, :], axis=-1).min()) <= 6.5:
                    selected_metals.append(m)
            else:
                selected_metals.append(m)

    return {
        "chosen_chain": chosen_chain,
        "selected_ligands": selected_ligands,
        "selected_metals": selected_metals,
        "all_ligand_candidates": candidates,
        "all_metals": metals,
        "warnings": warnings,
    }


def clash_census(
    model: StructureModel,
    chain_a: str,
    chain_b: str,
) -> dict:
    """Implements pymol v35 predicted-interface clash census across two polymer chains.

    Returns distance-bin histogram [0-2.2, 2.2-2.5, 2.5-3.4, 3.4-4.5] A,
    severe interpenetration pairs (< 2.2 A), and like-charge short clashes.
    """
    idx_a = np.array([a.idx for a in model.atoms if a.is_polymer and a.chain == chain_a], dtype=int)
    idx_b = np.array([a.idx for a in model.atoms if a.is_polymer and a.chain == chain_b], dtype=int)
    if len(idx_a) == 0 or len(idx_b) == 0:
        return {
            "ok": False,
            "error": f"Empty polymer selection for chain {chain_a} ({len(idx_a)}) or {chain_b} ({len(idx_b)})",
            "bins": {},
            "severe_pairs": [],
            "excluded_residue_pairs": set(),
            "locally_valid": False,
        }

    xa_all, xb_all = model.xyz[idx_a], model.xyz[idx_b]
    # Bounding-box spatial prefilter + chunked distance calculation (prevents O(N^2) RAM blowup on megachains)
    lo_b, hi_b = xb_all.min(axis=0) - 5.0, xb_all.max(axis=0) + 5.0
    keep_a = np.all((xa_all >= lo_b) & (xa_all <= hi_b), axis=1)
    idx_a = idx_a[keep_a]
    xa = model.xyz[idx_a]

    if len(xa) > 0:
        lo_a, hi_a = xa.min(axis=0) - 5.0, xa.max(axis=0) + 5.0
        keep_b = np.all((xb_all >= lo_a) & (xb_all <= hi_a), axis=1)
        idx_b = idx_b[keep_b]
    xb = model.xyz[idx_b]

    ia_parts: List[np.ndarray] = []
    ib_parts: List[np.ndarray] = []
    dist_parts: List[np.ndarray] = []
    chunk = 1024
    for s0 in range(0, len(xa), chunk):
        if len(xb) == 0:
            break
        s1 = min(s0 + chunk, len(xa))
        dsub = np.linalg.norm(xa[s0:s1, None, :] - xb[None, :, :], axis=-1)
        ii_sub, jj_sub = np.where(dsub <= 4.5)
        if len(ii_sub) > 0:
            ia_parts.append(ii_sub + s0)
            ib_parts.append(jj_sub)
            dist_parts.append(dsub[ii_sub, jj_sub])
    if ia_parts:
        ia = np.concatenate(ia_parts)
        ib = np.concatenate(ib_parts)
        dists = np.concatenate(dist_parts)
    else:
        ia = np.zeros(0, dtype=int)
        ib = np.zeros(0, dtype=int)
        dists = np.zeros(0, dtype=np.float64)

    b_0_22 = int((dists < 2.2).sum())
    b_22_25 = int(((dists >= 2.2) & (dists < 2.5)).sum())
    b_25_34 = int(((dists >= 2.5) & (dists < 3.4)).sum())
    b_34_45 = int(((dists >= 3.4) & (dists <= 4.5)).sum())

    severe_pairs: List[dict] = []
    like_charge_pairs: List[dict] = []
    excluded_res_pairs: Set[Tuple[Tuple[str, str, str], Tuple[str, str, str]]] = set()

    pos_names = {"NZ", "NH1", "NH2", "NE"}
    neg_names = {"OD1", "OD2", "OE1", "OE2"}

    order = np.argsort(dists)
    for k in order:
        d = float(dists[k])
        aa = model.atoms[int(idx_a[ia[k]])]
        ab = model.atoms[int(idx_b[ib[k]])]
        ka = (aa.chain, aa.resn, aa.resi)
        kb = (ab.chain, ab.resn, ab.resi)
        if d < 2.2:
            excluded_res_pairs.add((ka, kb))
            if len(severe_pairs) < 25:
                severe_pairs.append({
                    "a": f"{aa.chain}:{aa.resn}{aa.resi}:{aa.atom_name}",
                    "b": f"{ab.chain}:{ab.resn}{ab.resi}:{ab.atom_name}",
                    "dist": round(d, 2),
                })
        if d < 2.8:
            same_pos = (aa.resn in ("ARG", "LYS") and aa.atom_name in pos_names and
                        ab.resn in ("ARG", "LYS") and ab.atom_name in pos_names)
            same_neg = (aa.resn in ("ASP", "GLU") and aa.atom_name in neg_names and
                        ab.resn in ("ASP", "GLU") and ab.atom_name in neg_names)
            if same_pos or same_neg:
                excluded_res_pairs.add((ka, kb))
                if len(like_charge_pairs) < 15:
                    like_charge_pairs.append({
                        "a": f"{aa.chain}:{aa.resn}{aa.resi}:{aa.atom_name}",
                        "b": f"{ab.chain}:{ab.resn}{ab.resi}:{ab.atom_name}",
                        "dist": round(d, 2),
                        "kind": "pos-pos" if same_pos else "neg-neg",
                    })

    # Detect PDB/model provenance flag (crystal vs AF/Boltz/Protenix single-B or model)
    return {
        "ok": True,
        "chain_a": chain_a,
        "chain_b": chain_b,
        "bins": {
            "0.0-2.2": b_0_22,
            "2.2-2.5": b_22_25,
            "2.5-3.4": b_25_34,
            "3.4-4.5": b_34_45,
        },
        "n_severe_clashes": b_0_22,
        "severe_pairs": severe_pairs,
        "like_charge_clashes": like_charge_pairs,
        "excluded_residue_pairs": excluded_res_pairs,
        "locally_valid": (b_0_22 == 0 and len(like_charge_pairs) == 0),
    }


def parse_residue_tokens(model: StructureModel, tokens: Sequence[str], default_chain: Optional[str] = None) -> List[Tuple[str, str, str]]:
    """Resolve strings like 'B:56', 'A/56', '56', 'Tyr56' into verified StructureModel residue keys."""
    out: List[Tuple[str, str, str]] = []
    for tok in tokens:
        t = tok.strip()
        if not t:
            continue
        ch = default_chain
        resi_str = t
        if ":" in t:
            ch, resi_str = t.split(":", 1)
        elif "/" in t:
            ch, resi_str = t.split("/", 1)
        m = re.search(r"(-?\d+[A-Za-z]?)$", resi_str.strip())
        if not m:
            continue
        rnum = m.group(1)
        matches = [
            rg.key for rg in model.residues.values()
            if rg.is_polymer and rg.resi == rnum and (ch is None or rg.chain == ch)
        ]
        if matches:
            out.extend(matches)
    # Deduplicate preserving order
    seen: Set[Tuple[str, str, str]] = set()
    uniq = []
    for k in out:
        if k not in seen:
            seen.add(k)
            uniq.append(k)
    return uniq
