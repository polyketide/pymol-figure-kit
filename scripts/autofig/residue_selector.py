#!/usr/bin/env python3
"""residue_selector.py — 3-Tier semantic residue & contact selector + atom-level stick grammar.

Replaces naive `within 4 of ligand` dumps with a structured budget:
- Searches ALL polymer chains (never drops cross-protomer catalytic residues like dimer Tyr56).
- Tier 1: Core catalytic/narrative residues (must_include, attack centers, metal coordination).
- Tier 2: Direct polar recognition contacts (heavy N/O/S <= 3.4 A) + true bridging waters.
- Tier 3: Aromatic/steric pocket wall residues up to `max_residues`.
- Atom grammar: intact Pro 5-ring (`N+CA+CB+CG+CD`), backbone stub (`N+CA+C+O`) whenever a main-chain
  atom forms a drawn H-bond, and clean sidechain (`not name C+N+O`) otherwise.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from .pdb_io import (
    POLAR_ELEMS,
    ResidueGroup,
    StructureModel,
    audit_ligands,
    clash_census,
)

AROMATIC_RING_ATOMS: Dict[str, Tuple[str, ...]] = {
    "PHE": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TYR": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TRP": ("CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "HIS": ("CG", "ND1", "CD2", "CE1", "NE2"),
}

ONE_LETTER: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "LLP": "K", "KCX": "K",
}

BACKBONE_SET = {"N", "CA", "C", "O", "OXT"}
CARBONYLS_AND_N = {"N", "C", "O", "OXT"}


@dataclass
class SelectedResidue:
    key: Tuple[str, str, str]     # (chain, resn, resi)
    chain: str
    resn: str
    resi: str
    tier: int                     # 1=narrative/catalytic, 2=polar/metal, 3=aromatic/steric
    min_dist: float
    min_polar_dist: float
    backbone_contact: bool        # True if main-chain N or O forms a drawn contact
    sidechain_contact: bool
    non_contact: bool             # True if must_include but > 4.2 A (caption caveat!)
    stick_atom_names: List[str]   # exact atoms to display as sticks
    uses_backbone_stub: bool
    label_text: str
    role: str = ""
    anchor_atom: str = "CA"       # preferred functional atom for 2D/3D labeling


@dataclass
class PolarDash:
    name: str
    a_chain: str
    a_resn: str
    a_resi: str
    a_atom: str
    b_chain: str
    b_resn: str
    b_resi: str
    b_atom: str
    dist: float
    kind: str                     # 'polar', 'metal', 'salt_bridge', 'attack'
    a_xyz: np.ndarray
    b_xyz: np.ndarray


@dataclass
class BridgingWater:
    key: Tuple[str, str, str]
    chain: str
    resi: str
    xyz: np.ndarray
    end_a_dist: float
    end_b_dist: float
    end_a_desc: str
    end_b_desc: str


@dataclass
class SelectionPlan:
    mode: str                                 # 'active_site' or 'ppi_interface'
    ligand_keys: List[Tuple[str, str, str]]
    metal_keys: List[Tuple[str, str, str]]
    focus_chains: List[str]
    residues: List[SelectedResidue]
    dashes: List[PolarDash]
    waters: List[BridgingWater]
    clash_info: Optional[dict] = None
    audit_warnings: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)


def format_res_label(resn: str, resi: str, chain: str, multi_chain: bool, anchor_chain: Optional[str]) -> str:
    cap = resn.capitalize() if len(resn) == 3 else resn
    if resn.upper() == "LLP":
        cap = "LLP"
    base = f"{cap}{resi}"
    if multi_chain and anchor_chain and chain != anchor_chain:
        return f"{base} ({chain})"
    return base


def _residue_stick_grammar(
    rg: ResidueGroup,
    model: StructureModel,
    backbone_contact: bool,
) -> Tuple[List[str], bool, str]:
    """Compute exact stick atom names + anchor atom so rings stay closed and dashes never float."""
    ru = rg.resn.upper()
    all_names = [model.atoms[i].atom_name for i in rg.atom_indices]
    if ru == "PRO":
        # Intact 5-membered ring: N + CA + CB + CG + CD (never cut CD or N!)
        keep = [n for n in all_names if n not in ("C", "O", "OXT")]
        anchor = "CG" if "CG" in keep else ("CB" if "CB" in keep else "CA")
        return keep, True, anchor
    if ru == "GLY" or backbone_contact:
        # Must show peptide stub N-CA-C-O whenever main-chain N or O participates in an H-bond
        keep = list(all_names)
        anchor = "O" if ("O" in keep and backbone_contact) else ("CA" if "CA" in keep else keep[0])
        return keep, True, anchor
    # Pure sidechain contact: hide C, O, N; keep CA + CB + sidechain so ALA also renders CA-CB
    keep = [n for n in all_names if n not in CARBONYLS_AND_N]
    if not keep:
        keep = list(all_names)
    # Pick distal functional atom as label anchor (not distant CA)
    distal_pref = ("NZ", "NH1", "NH2", "CZ", "OE1", "OE2", "OD1", "OD2", "OH", "NE2", "ND1", "SG", "SD", "CG", "CB", "CA")
    anchor = next((p for p in distal_pref if p in keep), keep[-1])
    return keep, False, anchor


def select_active_site(
    model: StructureModel,
    ligand_keys: Sequence[Tuple[str, str, str]],
    *,
    metal_keys: Optional[Sequence[Tuple[str, str, str]]] = None,
    must_include: Optional[Sequence[Tuple[str, str, str]]] = None,
    attack_specs: Optional[Sequence[dict]] = None,
    max_residues: int = 10,
    polar_cutoff: float = 3.4,
    water_cutoff: float = 3.5,
) -> SelectionPlan:
    """Build a publication-budget active-site selection plan from verified coordinates."""
    metal_keys = list(metal_keys or [])
    must_set = set(must_include or [])
    if not ligand_keys and not metal_keys:
        raise ValueError("select_active_site requires at least one ligand_key or metal_key")

    lig_key_set = set(ligand_keys)
    lig_atom_idxs = [i for lk in ligand_keys for i in model.residues[lk].atom_indices]
    lig_xyz = model.xyz[lig_atom_idxs]
    lig_polar_idxs = [i for i in lig_atom_idxs if model.atoms[i].elem in (POLAR_ELEMS | {"P"})]
    if not lig_polar_idxs:
        lig_polar_idxs = list(lig_atom_idxs)

    met_atom_idxs = [i for mk in metal_keys for i in model.residues[mk].atom_indices]

    # Identify catalytic reactive core atoms (prioritized over buried AMP/pyrophosphate tails)
    reactive_atom_names_by_resn = {
        "FAD": {"N1", "C2", "O2", "N3", "C4", "O4", "C4X", "C4A", "N5", "C5X", "C5A", "C6", "C7", "C8", "C9", "C9A", "N10"},
        "FMN": {"N1", "C2", "O2", "N3", "C4", "O4", "C4X", "C4A", "N5", "C5X", "C5A", "C6", "C7", "C8", "C9", "C9A", "N10"},
        "NAD": {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"},
        "NAP": {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"},
        "NDP": {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"},
        "NAI": {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"},
        "SAM": {"SD", "CE", "CG", "CB", "CA", "N", "O", "OXT", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'"},
        "SAH": {"SD", "CE", "CG", "CB", "CA", "N", "O", "OXT", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'"},
        "SIN": {"SD", "NE", "CE", "CG", "CB", "CA", "N", "O", "OXT", "C5'", "C4'"},
        "LLP": {"N1", "C2", "C3", "O3", "C4", "C4A", "C5", "C6", "NZ", "CE", "CD"},
        "PLP": {"N1", "C2", "C3", "O3", "C4", "C4A", "C5", "C6"},
        "PMP": {"N1", "C2", "C3", "O3", "C4", "C4A", "N4A", "C5", "C6"},
        "COA": {"S1P", "C2P", "C3P", "N4P", "C5P", "O5P", "C6P", "C7P"},
        "ACO": {"S1P", "C2P", "C3P", "N4P", "C5P", "O5P", "C6P", "C7P", "C", "O", "CH3"},
    }
    reactive_idxs: List[int] = list(met_atom_idxs)
    for lk in ligand_keys:
        lrg = model.residues[lk]
        ru = lrg.resn.upper()
        if ru in reactive_atom_names_by_resn:
            matched_r = [i for i in lrg.atom_indices if model.atoms[i].atom_name in reactive_atom_names_by_resn[ru]]
            reactive_idxs.extend(matched_r if matched_r else lrg.atom_indices)
        else:
            # Co-substrates, inhibitors, heme cores, etc. are wholly reactive centers
            reactive_idxs.extend(lrg.atom_indices)
    reactive_xyz = model.xyz[reactive_idxs] if reactive_idxs else lig_xyz

    # Collect attack-spec residues into Tier 1
    attack_res_keys: Set[Tuple[str, str, str]] = set()
    attack_dashes: List[PolarDash] = []
    for sp in (attack_specs or []):
        # sp: {"a": (chain, resn, resi, atom) or ("LIG", ..., atom), "b": ..., "label": ...}
        ak, bk = sp.get("a"), sp.get("b")
        if ak and bk:
            # Resolve atom indices
            def _find_atom(spec_tuple):
                ch, rn, ri, an = spec_tuple
                for rg in model.residues.values():
                    if rg.chain == ch and (rn is None or rg.resn.upper() == rn.upper()) and rg.resi == str(ri):
                        if an in rg.atom_map:
                            return rg.key, rg.atom_map[an]
                return None, None
            ka, ia = _find_atom(ak)
            kb, ib = _find_atom(bk)
            if ia is not None and ib is not None:
                aa, ab = model.atoms[ia], model.atoms[ib]
                if aa.is_polymer:
                    attack_res_keys.add(ka)
                if ab.is_polymer:
                    attack_res_keys.add(kb)
                d = float(np.linalg.norm(aa.xyz - ab.xyz))
                attack_dashes.append(PolarDash(
                    name=f"atk_{len(attack_dashes)+1}",
                    a_chain=aa.chain, a_resn=aa.resn, a_resi=aa.resi, a_atom=aa.atom_name,
                    b_chain=ab.chain, b_resn=ab.resn, b_resi=ab.resi, b_atom=ab.atom_name,
                    dist=d, kind="attack", a_xyz=aa.xyz, b_xyz=ab.xyz,
                ))

    anchor_chain = ligand_keys[0][0] if ligand_keys else metal_keys[0][0]

    # Evaluate every polymer residue across ALL chains (cross-protomer aware!)
    scored: List[dict] = []
    for rg in model.residues.values():
        if not rg.is_polymer or rg.key in lig_key_set:
            continue
        r_idxs = rg.atom_indices
        r_xyz = model.xyz[r_idxs]
        d_to_lig = np.linalg.norm(r_xyz[:, None, :] - lig_xyz[None, :, :], axis=-1) if len(lig_xyz) else np.full((len(r_idxs), 1), 99.0)
        min_all = float(d_to_lig.min())

        # Quick spatial prune (unless explicitly required by must_include)
        if min_all > 7.5 and rg.key not in must_set and rg.key not in attack_res_keys:
            if not met_atom_idxs:
                continue
            d_to_met = float(np.linalg.norm(r_xyz[:, None, :] - model.xyz[met_atom_idxs][None, :, :], axis=-1).min())
            if d_to_met > 5.0:
                continue

        # Sidechain distance (excl. C, N, O)
        sc_idxs = [i for i in r_idxs if model.atoms[i].atom_name not in CARBONYLS_AND_N]
        min_sc = float(np.linalg.norm(model.xyz[sc_idxs][:, None, :] - lig_xyz[None, :, :], axis=-1).min()) if (sc_idxs and len(lig_xyz)) else min_all

        # Metal coordination check (first shell <= 2.65 A)
        metal_pairs: List[Tuple[int, int, float]] = []
        if met_atom_idxs:
            for ri_idx in r_idxs:
                ra = model.atoms[ri_idx]
                if ra.elem not in POLAR_ELEMS:
                    continue
                for mi_idx in met_atom_idxs:
                    dm = float(np.linalg.norm(ra.xyz - model.atoms[mi_idx].xyz))
                    if dm <= 2.85:
                        metal_pairs.append((ri_idx, mi_idx, dm))

        # Polar contact pairs to ligand (heavy N/O/S <= polar_cutoff)
        polar_pairs: List[Tuple[int, int, float]] = []
        bb_polar_hit = False
        sc_polar_hit = False
        for ri_idx in r_idxs:
            ra = model.atoms[ri_idx]
            if ra.elem not in POLAR_ELEMS:
                continue
            for li_idx in lig_polar_idxs:
                la = model.atoms[li_idx]
                if la.elem not in POLAR_ELEMS:
                    continue
                dp = float(np.linalg.norm(ra.xyz - la.xyz))
                if dp <= polar_cutoff:
                    polar_pairs.append((ri_idx, li_idx, dp))
                    if ra.atom_name in ("N", "O", "C", "OXT"):
                        bb_polar_hit = True
                    else:
                        sc_polar_hit = True

        min_polar = min((p[2] for p in polar_pairs), default=99.0)
        is_metal_coord = len(metal_pairs) > 0

        # Aromatic ring centroid distance check
        is_arom = False
        arom_dist = 99.0
        ru = rg.resn.upper()
        if ru in AROMATIC_RING_ATOMS and all(a in rg.atom_map for a in AROMATIC_RING_ATOMS[ru]):
            ring_xyz = model.xyz[[rg.atom_map[a] for a in AROMATIC_RING_ATOMS[ru]]].mean(axis=0)
            arom_dist = float(np.linalg.norm(lig_xyz - ring_xyz, axis=-1).min()) if len(lig_xyz) else 99.0
            if arom_dist <= 4.3:
                is_arom = True

        # Reactive-head proximity (prioritizes catalytic sidechains near N5/C4N/SD/C4A/substrate/metal over AMP tails)
        min_reactive = (
            float(np.linalg.norm(model.xyz[sc_idxs][:, None, :] - reactive_xyz[None, :, :], axis=-1).min())
            if (sc_idxs and len(reactive_xyz)) else min_all
        )
        near_reactive_polar = (sc_polar_hit and min_reactive <= 3.85) or (min_reactive <= 3.65 and ru in {"HIS", "ASP", "GLU", "LYS", "ARG", "TYR", "CYS", "SER", "THR"})

        # Tier assignment
        if rg.key in must_set or rg.key in attack_res_keys or is_metal_coord:
            tier = 1
        elif polar_pairs and (sc_polar_hit or bb_polar_hit):
            tier = 2
        elif near_reactive_polar or is_arom or (min_sc <= 3.75 and ru != "GLY"):
            tier = 3
        else:
            continue

        # Ranking score within tier (smaller = higher priority)
        is_bb_only = (not sc_polar_hit) and bb_polar_hit and (not is_metal_coord) and (rg.key not in must_set)
        is_reactive_site = near_reactive_polar or is_metal_coord or (rg.key in must_set) or (rg.key in attack_res_keys)
        rank_key = (
            tier,
            0 if rg.key in must_set else 1,
            0 if not is_bb_only else 1,
            0 if is_reactive_site else 1,
            min(min_reactive if is_reactive_site else 99.0, min_polar, min((p[2] for p in metal_pairs), default=99.0), arom_dist, min_sc),
        )
        scored.append({
            "rg": rg,
            "tier": tier,
            "rank_key": rank_key,
            "min_all": min_all,
            "min_sc": min_sc,
            "min_polar": min_polar,
            "bb_hit": bb_polar_hit and (not sc_polar_hit),
            "sc_hit": sc_polar_hit or is_metal_coord or is_arom,
            "polar_pairs": polar_pairs,
            "metal_pairs": metal_pairs,
            "is_arom": is_arom,
        })

    scored.sort(key=lambda d: d["rank_key"])

    # Enforce narrative budget: always keep all Tier 1, then fill up to max_residues with Tier 2 -> Tier 3
    chosen: List[dict] = []
    for d in scored:
        if d["tier"] == 1 or len(chosen) < max_residues:
            chosen.append(d)

    # Also keep strongest 1 dash per polar residue (or up to 2 if distinct ligand atoms)
    chosen_keys = {d["rg"].key for d in chosen}
    multi_chain = len({d["rg"].chain for d in chosen} | {anchor_chain}) > 1

    selected_residues: List[SelectedResidue] = []
    dashes: List[PolarDash] = list(attack_dashes)
    notes: List[str] = []

    for d in chosen:
        rg: ResidueGroup = d["rg"]
        # Check if residue only contacts via backbone -> keep peptide stub
        use_bb = d["bb_hit"] and len(d["polar_pairs"]) > 0
        stick_names, uses_stub, anchor_atom = _residue_stick_grammar(rg, model, use_bb)
        non_contact = (rg.key in must_set) and (d["min_all"] > 4.2) and (not d["metal_pairs"])
        if non_contact:
            notes.append(
                f"{rg.resn}{rg.resi}({rg.chain}) is {d['min_all']:.2f} A from ligand (>4.2 A, non-contact site; kept as narrative anchor)."
            )
        if rg.chain != anchor_chain:
            notes.append(
                f"Cross-chain active-site residue {rg.resn}{rg.resi}({rg.chain}) retained from partner chain (min dist {d['min_all']:.2f} A)."
            )
        role_parts = []
        if d["metal_pairs"]:
            role_parts.append("metal_coord")
        if rg.key in attack_res_keys:
            role_parts.append("catalytic")
        if d["polar_pairs"]:
            role_parts.append("polar_hbond")
        if d["is_arom"]:
            role_parts.append("aromatic")
        if not role_parts:
            role_parts.append("steric/site")

        selected_residues.append(SelectedResidue(
            key=rg.key,
            chain=rg.chain,
            resn=rg.resn,
            resi=rg.resi,
            tier=d["tier"],
            min_dist=round(d["min_all"], 2),
            min_polar_dist=round(d["min_polar"], 2),
            backbone_contact=use_bb,
            sidechain_contact=d["sc_hit"],
            non_contact=non_contact,
            stick_atom_names=stick_names,
            uses_backbone_stub=uses_stub,
            label_text=format_res_label(rg.resn, rg.resi, rg.chain, multi_chain, anchor_chain),
            role="+".join(role_parts),
            anchor_atom=anchor_atom,
        ))

        # Add metal coordination dashes
        for ri_idx, mi_idx, dm in sorted(d["metal_pairs"], key=lambda x: x[2])[:2]:
            ra, ma = model.atoms[ri_idx], model.atoms[mi_idx]
            dashes.append(PolarDash(
                name=f"met_{len(dashes)+1}",
                a_chain=ra.chain, a_resn=ra.resn, a_resi=ra.resi, a_atom=ra.atom_name,
                b_chain=ma.chain, b_resn=ma.resn, b_resi=ma.resi, b_atom=ma.atom_name,
                dist=dm, kind="metal", a_xyz=ra.xyz, b_xyz=ma.xyz,
            ))

        # Add polar dashes (closest per ligand atom, up to 2 per residue to avoid hairball clutter)
        seen_lig_at: Set[int] = set()
        for ri_idx, li_idx, dp in sorted(d["polar_pairs"], key=lambda x: x[2]):
            if li_idx in seen_lig_at:
                continue
            ra, la = model.atoms[ri_idx], model.atoms[li_idx]
            if (not use_bb) and ra.atom_name in ("N", "C", "O", "OXT"):
                continue
            seen_lig_at.add(li_idx)
            dashes.append(PolarDash(
                name=f"hb_{len(dashes)+1}",
                a_chain=ra.chain, a_resn=ra.resn, a_resi=ra.resi, a_atom=ra.atom_name,
                b_chain=la.chain, b_resn=la.resn, b_resi=la.resi, b_atom=la.atom_name,
                dist=dp, kind="polar", a_xyz=ra.xyz, b_xyz=la.xyz,
            ))
            if len(seen_lig_at) >= 2:
                break

    # Detect TRUE bridging waters (pymol SKILL §2: SAME water < 3.5 A to BOTH ligand/metal AND chosen residue)
    chosen_polar_idxs = [
        i for k in chosen_keys for i in model.residues[k].atom_indices
        if model.atoms[i].elem in POLAR_ELEMS
    ]
    end_a_idxs = lig_polar_idxs + met_atom_idxs
    waters: List[BridgingWater] = []
    if end_a_idxs and chosen_polar_idxs:
        ea_xyz = model.xyz[end_a_idxs]
        eb_xyz = model.xyz[chosen_polar_idxs]
        for rg in model.residues.values():
            if not rg.is_water:
                continue
            w_idx = rg.atom_indices[0]
            w_xyz = model.xyz[w_idx]
            da = np.linalg.norm(ea_xyz - w_xyz, axis=-1)
            db = np.linalg.norm(eb_xyz - w_xyz, axis=-1)
            ia, ib = int(np.argmin(da)), int(np.argmin(db))
            if float(da[ia]) <= water_cutoff and float(db[ib]) <= water_cutoff:
                aa = model.atoms[end_a_idxs[ia]]
                ab = model.atoms[chosen_polar_idxs[ib]]
                waters.append(BridgingWater(
                    key=rg.key,
                    chain=rg.chain,
                    resi=rg.resi,
                    xyz=w_xyz,
                    end_a_dist=round(float(da[ia]), 2),
                    end_b_dist=round(float(db[ib]), 2),
                    end_a_desc=f"{aa.resn}{aa.resi}:{aa.atom_name}",
                    end_b_desc=f"{ab.resn}{ab.resi}:{ab.atom_name}",
                ))
                dashes.append(PolarDash(
                    name=f"watA_{len(dashes)+1}",
                    a_chain=rg.chain, a_resn=rg.resn, a_resi=rg.resi, a_atom=model.atoms[w_idx].atom_name,
                    b_chain=aa.chain, b_resn=aa.resn, b_resi=aa.resi, b_atom=aa.atom_name,
                    dist=float(da[ia]), kind="polar", a_xyz=w_xyz, b_xyz=aa.xyz,
                ))
                dashes.append(PolarDash(
                    name=f"watB_{len(dashes)+1}",
                    a_chain=rg.chain, a_resn=rg.resn, a_resi=rg.resi, a_atom=model.atoms[w_idx].atom_name,
                    b_chain=ab.chain, b_resn=ab.resn, b_resi=ab.resi, b_atom=ab.atom_name,
                    dist=float(db[ib]), kind="polar", a_xyz=w_xyz, b_xyz=ab.xyz,
                ))
                if len(waters) >= 4:
                    break

    focus_chains = sorted({anchor_chain} | {r.chain for r in selected_residues})
    return SelectionPlan(
        mode="active_site",
        ligand_keys=list(ligand_keys),
        metal_keys=list(metal_keys),
        focus_chains=focus_chains,
        residues=selected_residues,
        dashes=dashes,
        waters=waters,
        notes=notes,
    )


def select_ppi_interface(
    model: StructureModel,
    chain_a: str,
    chain_b: str,
    *,
    must_include: Optional[Sequence[Tuple[str, str, str]]] = None,
    max_residues: int = 10,
    cutoff: float = 4.0,
    polar_cutoff: float = 3.5,
) -> SelectionPlan:
    """Select balanced, clash-filtered PPI interface residues across chain_a <-> chain_b."""
    census = clash_census(model, chain_a, chain_b)
    excluded = census["excluded_residue_pairs"]
    must_set = set(must_include or [])

    res_a = model.chain_polymer_residues(chain_a)
    res_b = model.chain_polymer_residues(chain_b)
    if not res_a or not res_b:
        raise ValueError(f"Empty chain {chain_a} or {chain_b}")

    idx_a_all = np.array([i for rg in res_a for i in rg.atom_indices], dtype=int)
    idx_b_all = np.array([i for rg in res_b for i in rg.atom_indices], dtype=int)
    xa_all, xb_all = model.xyz[idx_a_all], model.xyz[idx_b_all]
    lo_b, hi_b = xb_all.min(axis=0) - (cutoff + 0.5), xb_all.max(axis=0) + (cutoff + 0.5)
    idx_a = idx_a_all[np.all((xa_all >= lo_b) & (xa_all <= hi_b), axis=1)]
    xa = model.xyz[idx_a]
    if len(xa) > 0:
        lo_a, hi_a = xa.min(axis=0) - (cutoff + 0.5), xa.max(axis=0) + (cutoff + 0.5)
        idx_b = idx_b_all[np.all((xb_all >= lo_a) & (xb_all <= hi_a), axis=1)]
    else:
        idx_b = np.zeros(0, dtype=int)
    xb = model.xyz[idx_b]

    pos_res = {"ARG", "LYS", "HIS"}
    neg_res = {"ASP", "GLU"}
    pos_at = {"NZ", "NH1", "NH2", "NE", "ND1", "NE2"}
    neg_at = {"OD1", "OD2", "OE1", "OE2"}

    # Collect valid interface residue pairs (2.35 <= d <= cutoff, not in severe clash set) via chunking
    per_res_score: Dict[Tuple[str, str, str], dict] = {}
    pair_contacts: List[Tuple[float, str, int, int]] = []

    chunk = 1024
    for s0 in range(0, len(xa), chunk):
        if len(xb) == 0:
            break
        s1 = min(s0 + chunk, len(xa))
        dsub = np.linalg.norm(xa[s0:s1, None, :] - xb[None, :, :], axis=-1)
        ia_l, ib_l = np.where((dsub >= 2.35) & (dsub <= cutoff))
        for ii, jj in zip(ia_l, ib_l):
            aa = model.atoms[int(idx_a[s0 + ii])]
            ab = model.atoms[int(idx_b[jj])]
            ka, kb = (aa.chain, aa.resn, aa.resi), (ab.chain, ab.resn, ab.resi)
            if (ka, kb) in excluded:
                continue
            d = float(dsub[ii, jj])
            is_salt = (
                ((aa.resn in pos_res and aa.atom_name in pos_at and ab.resn in neg_res and ab.atom_name in neg_at) or
                 (aa.resn in neg_res and aa.atom_name in neg_at and ab.resn in pos_res and ab.atom_name in pos_at))
                and d <= 3.8
            )
            is_polar = (aa.elem in POLAR_ELEMS and ab.elem in POLAR_ELEMS and d <= polar_cutoff)
            if is_salt or is_polar:
                pair_contacts.append((d, "salt_bridge" if is_salt else "polar", aa.idx, ab.idx))

            for k, other_k, own_at in ((ka, kb, aa), (kb, ka, ab)):
                rec = per_res_score.setdefault(k, {
                    "rg": model.residues[k],
                    "salt": 0,
                    "polar": 0,
                    "n_contacts": 0,
                    "min_d": 99.0,
                    "bb_hit": False,
                    "sc_hit": False,
                    "partners": set(),
                })
                rec["n_contacts"] += 1
                rec["min_d"] = min(rec["min_d"], d)
                rec["partners"].add(other_k)
                if is_salt:
                    rec["salt"] += 1
                if is_polar:
                    rec["polar"] += 1
                    if own_at.atom_name in ("N", "C", "O", "OXT"):
                        rec["bb_hit"] = True
                    else:
                        rec["sc_hit"] = True

    # Ensure must_include residues appear
    for mk in must_set:
        if mk not in per_res_score and mk in model.residues:
            per_res_score[mk] = {
                "rg": model.residues[mk], "salt": 0, "polar": 0, "n_contacts": 0,
                "min_d": 9.9, "bb_hit": False, "sc_hit": True, "partners": set(),
            }

    def _rank(item: dict) -> Tuple[int, int, int, int, float]:
        k = item["rg"].key
        return (
            0 if k in must_set else 1,
            -item["salt"],
            -item["polar"],
            -item["n_contacts"],
            item["min_d"],
        )

    ranked_a = sorted([v for k, v in per_res_score.items() if k[0] == chain_a], key=_rank)
    ranked_b = sorted([v for k, v in per_res_score.items() if k[0] == chain_b], key=_rank)

    # Pick balanced pairs across A and B up to max_residues
    half = max(2, max_residues // 2)
    chosen_map: Dict[Tuple[str, str, str], dict] = {}
    for lst, quota in ((ranked_a, half), (ranked_b, max_residues - half)):
        for it in lst[:quota]:
            chosen_map[it["rg"].key] = it
    # Fill remaining if one side had fewer
    for it in sorted(per_res_score.values(), key=_rank):
        if len(chosen_map) >= max_residues:
            break
        chosen_map.setdefault(it["rg"].key, it)

    selected_residues: List[SelectedResidue] = []
    for k, it in sorted(chosen_map.items(), key=lambda kv: (kv[0][0], kv[1]["rg"].resi_num)):
        rg = it["rg"]
        use_bb = it["bb_hit"] and (not it["sc_hit"])
        stick_names, uses_stub, anchor_atom = _residue_stick_grammar(rg, model, use_bb)
        tier = 1 if (k in must_set or it["salt"] > 0) else (2 if it["polar"] > 0 else 3)
        selected_residues.append(SelectedResidue(
            key=rg.key,
            chain=rg.chain,
            resn=rg.resn,
            resi=rg.resi,
            tier=tier,
            min_dist=round(it["min_d"], 2),
            min_polar_dist=round(it["min_d"], 2),
            backbone_contact=use_bb,
            sidechain_contact=it["sc_hit"],
            non_contact=False,
            stick_atom_names=stick_names,
            uses_backbone_stub=uses_stub,
            label_text=f"{rg.resn.capitalize()}{rg.resi} ({rg.chain})",
            role="salt_bridge" if it["salt"] else ("polar" if it["polar"] else "hydrophobic"),
            anchor_atom=anchor_atom,
        ))

    # Draw polar/salt-bridge dashes only between CHOSEN residues (1 strongest dash per residue pair)
    dashes: List[PolarDash] = []
    seen_res_pairs: Set[Tuple[Tuple[str, str, str], Tuple[str, str, str]]] = set()
    for d, kind, ia, ib in sorted(pair_contacts, key=lambda x: x[0]):
        aa, ab = model.atoms[ia], model.atoms[ib]
        ka, kb = (aa.chain, aa.resn, aa.resi), (ab.chain, ab.resn, ab.resi)
        if ka not in chosen_map or kb not in chosen_map:
            continue
        if (ka, kb) in seen_res_pairs:
            continue
        # Ensure atom is actually shown in stick_atom_names
        ra_names = {r.key: r.stick_atom_names for r in selected_residues}
        if aa.atom_name not in ra_names[ka] or ab.atom_name not in ra_names[kb]:
            continue
        seen_res_pairs.add((ka, kb))
        dashes.append(PolarDash(
            name=f"if_{len(dashes)+1}",
            a_chain=aa.chain, a_resn=aa.resn, a_resi=aa.resi, a_atom=aa.atom_name,
            b_chain=ab.chain, b_resn=ab.resn, b_resi=ab.resi, b_atom=ab.atom_name,
            dist=d, kind=kind, a_xyz=aa.xyz, b_xyz=ab.xyz,
        ))
        if len(dashes) >= 8:
            break

    # Bridging waters across chain_a and chain_b
    waters: List[BridgingWater] = []
    chosen_a_polar = [i for r in selected_residues if r.chain == chain_a for i in model.residues[r.key].atom_indices if model.atoms[i].elem in POLAR_ELEMS]
    chosen_b_polar = [i for r in selected_residues if r.chain == chain_b for i in model.residues[r.key].atom_indices if model.atoms[i].elem in POLAR_ELEMS]
    if chosen_a_polar and chosen_b_polar and census["locally_valid"]:
        xa, xb = model.xyz[chosen_a_polar], model.xyz[chosen_b_polar]
        for rg in model.residues.values():
            if not rg.is_water:
                continue
            w_idx = rg.atom_indices[0]
            w_xyz = model.xyz[w_idx]
            da = np.linalg.norm(xa - w_xyz, axis=-1)
            db = np.linalg.norm(xb - w_xyz, axis=-1)
            ia, ib = int(np.argmin(da)), int(np.argmin(db))
            if float(da[ia]) <= 3.5 and float(db[ib]) <= 3.5:
                aa, ab = model.atoms[chosen_a_polar[ia]], model.atoms[chosen_b_polar[ib]]
                waters.append(BridgingWater(
                    key=rg.key, chain=rg.chain, resi=rg.resi, xyz=w_xyz,
                    end_a_dist=round(float(da[ia]), 2), end_b_dist=round(float(db[ib]), 2),
                    end_a_desc=f"{aa.resn}{aa.resi}:{aa.atom_name}",
                    end_b_desc=f"{ab.resn}{ab.resi}:{ab.atom_name}",
                ))
                if len(waters) >= 3:
                    break

    notes: List[str] = []
    if not census["locally_valid"]:
        notes.append(
            f"CLASH CENSUS WARNING: {census['n_severe_clashes']} severe interpenetration pair(s) < 2.2 A "
            f"and {len(census['like_charge_clashes'])} like-charge clash(es); invalid pairs excluded from figure."
        )

    return SelectionPlan(
        mode="ppi_interface",
        ligand_keys=[],
        metal_keys=[],
        focus_chains=[chain_a, chain_b],
        residues=selected_residues,
        dashes=dashes,
        waters=waters,
        clash_info=census,
        notes=notes,
    )
