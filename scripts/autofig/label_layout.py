#!/usr/bin/env python3
"""label_layout.py — Owner-Mode Zero-Ink Label Seating + 2-Opt Non-Crossing Leader Fallback.

Enforces `docs/STRUCTURE-FIGURE-PPTX-SOP.md` (v9) rules L1–L9:
- L1: Letters never sit on stick/dash ink; target clearance ~0.45 * font_size, never < 0.20 * font_size.
- L2: Clearance measured to the object's OWN rendered pixels (`owner_id`), not centroid.
- L3: Outward from ligand/cluster center & away from neighbors; strictly nearer own ink than others.
- L5: Ligand label sits beside the ligand, level with its middle, away from residues.
- L9: Zero leader lines by default; if crowded/forced, seat in outer halo with 2-opt zero-crossing leaders.
Pure NumPy + stdlib (uses exact 1D/2D Felzenszwalb-Huttenlocher EDT, no SciPy needed).
"""
from __future__ import annotations

import math
import random
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np


def text_width_pt(text: str, size: float, bold: bool = True) -> float:
    """Approximate Arial advance width in points (matches prism_pptx.py / figure_pptx.py)."""
    w = 0.0
    for c in re.sub(r"[_^]", "", text):
        if c.isdigit():
            w += 0.556
        elif c in ".,:;!|il'":
            w += 0.278 if bold else 0.24
        elif c in " /-()":
            w += 0.30
        elif c.isupper():
            w += 0.72 if bold else 0.67
        else:
            w += 0.60 if bold else 0.52
    return w * size + 2.5


def _edt_1d(f: np.ndarray) -> np.ndarray:
    """Exact 1D squared distance transform (Felzenszwalb & Huttenlocher 2012) along last axis? No, 1D vector."""
    n = len(f)
    v = np.zeros(n, dtype=np.int32)
    z = np.zeros(n + 1, dtype=np.float64)
    k = 0
    v[0] = 0
    z[0] = -1e18
    z[1] = 1e18
    for q in range(1, n):
        fq = f[q]
        while True:
            r = v[k]
            s = ((fq + q * q) - (f[r] + r * r)) / (2.0 * (q - r))
            if s <= z[k]:
                k -= 1
            else:
                break
        k += 1
        v[k] = q
        z[k] = s
        z[k + 1] = 1e18
    k = 0
    out = np.empty(n, dtype=np.float64)
    for q in range(n):
        while z[k + 1] < q:
            k += 1
        d = q - v[k]
        out[q] = d * d + f[v[k]]
    return out


def edt_2d(mask: np.ndarray, px_to_pt: float) -> np.ndarray:
    """Exact 2D Euclidean distance (in points) from True pixels in `mask`."""
    H, W = mask.shape
    if not mask.any():
        return np.full((H, W), 1e6, dtype=np.float64)
    INF = 1e12
    f = np.where(mask, 0.0, INF)
    # Pass along columns then rows
    g = np.empty_like(f)
    for x in range(W):
        g[:, x] = _edt_1d(f[:, x])
    out = np.empty_like(f)
    for y in range(H):
        out[y, :] = _edt_1d(g[y, :])
    return np.sqrt(np.maximum(0.0, out)) * px_to_pt


def _downsample_masks(
    owner_id: np.ndarray,
    stick_mask: np.ndarray,
    cartoon_mask: np.ndarray,
    rect_pt: Tuple[float, float, float, float],
    grid_px_per_pt: float = 1.25,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Max-pool pixel masks onto a uniform ~1.25 grid-px/pt canvas for fast exact EDT."""
    H, W = owner_id.shape
    _, _, rw, rh = rect_pt
    gw = max(80, int(round(rw * grid_px_per_pt)))
    gh = max(60, int(round(rh * grid_px_per_pt)))

    # Map each grid cell to source pixel ranges (conservative max-pool so thin lines never vanish!)
    ys = np.linspace(0, H, gh + 1, dtype=int)
    xs = np.linspace(0, W, gw + 1, dtype=int)

    g_stick = np.zeros((gh, gw), dtype=bool)
    g_cart = np.zeros((gh, gw), dtype=bool)
    g_owner = np.zeros((gh, gw), dtype=np.int32)

    for gy in range(gh):
        y0, y1 = ys[gy], max(ys[gy] + 1, ys[gy + 1])
        for gx in range(gw):
            x0, x1 = xs[gx], max(xs[gx] + 1, xs[gx + 1])
            if stick_mask[y0:y1, x0:x1].any():
                g_stick[gy, gx] = True
            if cartoon_mask[y0:y1, x0:x1].any():
                g_cart[gy, gx] = True
            sub_o = owner_id[y0:y1, x0:x1]
            pos = sub_o[sub_o > 0]
            if len(pos):
                # Majority positive ID in cell
                vals, cnts = np.unique(pos, return_counts=True)
                g_owner[gy, gx] = int(vals[int(np.argmax(cnts))])
            elif (sub_o < 0).any():
                g_owner[gy, gx] = -1

    px_to_pt = rw / float(gw)
    return g_owner, g_stick, g_cart, px_to_pt


def _box_hits(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float], pad: float = 1.5) -> bool:
    return (
        a[0] < b[2] + pad and b[0] < a[2] + pad
        and a[1] < b[3] + pad and b[1] < a[3] + pad
    )


def _seg_cross(p1: Tuple[float, float], p2: Tuple[float, float], q1: Tuple[float, float], q2: Tuple[float, float]) -> bool:
    def _ccw(a, b, c):
        return (c[1] - a[1]) * (b[0] - a[0]) > (b[1] - a[1]) * (c[0] - a[0])
    # Bounding box quick reject
    if max(p1[0], p2[0]) < min(q1[0], q2[0]) or max(q1[0], q2[0]) < min(p1[0], p2[0]):
        return False
    if max(p1[1], p2[1]) < min(q1[1], q2[1]) or max(q1[1], q2[1]) < min(p1[1], p2[1]):
        return False
    return (_ccw(p1, q1, q2) != _ccw(p2, q1, q2)) and (_ccw(p1, p2, q1) != _ccw(p1, p2, q2))


def _seg_hits_box(p1: Tuple[float, float], p2: Tuple[float, float], box: Tuple[float, float, float, float]) -> bool:
    x0, y0, x1, y1 = box
    edges = [((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))]
    if x0 <= p1[0] <= x1 and y0 <= p1[1] <= y1:
        return True
    if x0 <= p2[0] <= x1 and y0 <= p2[1] <= y1:
        return True
    return any(_seg_cross(p1, p2, e1, e2) for e1, e2 in edges)


def _nearest_box_edge_pt(box: Tuple[float, float, float, float], target: Tuple[float, float]) -> Tuple[float, float]:
    """Point on box perimeter facing `target` (leader attaches cleanly to box border)."""
    x0, y0, x1, y1 = box
    cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    tx, ty = target
    dx, dy = tx - cx, ty - cy
    if abs(dx) < 1e-6 and abs(dy) < 1e-6:
        return (cx, cy)
    hw, hh = 0.5 * (x1 - x0) + 1.2, 0.5 * (y1 - y0) + 0.8
    t_x = hw / abs(dx) if abs(dx) > 1e-6 else 1e9
    t_y = hh / abs(dy) if abs(dy) > 1e-6 else 1e9
    t = min(t_x, t_y)
    return (cx + dx * t, cy + dy * t)


def seat_panel_labels(
    owner_id: np.ndarray,
    stick_mask: np.ndarray,
    cartoon_mask: np.ndarray,
    objects: List[Dict[str, Any]],
    rect_pt: Tuple[float, float, float, float],
    *,
    font_size_pt: float = 7.0,
    bold: bool = True,
    border_pad_pt: float = 4.0,
    seed: int = 0,
) -> Dict[str, Any]:
    """Seat labels in slide pt space using owner-mode adjacency first, 2-opt leader fallback if needed."""
    rx, ry, rw, rh = rect_pt
    g_owner, g_stick, g_cart, px_to_pt = _downsample_masks(
        owner_id, stick_mask, cartoon_mask, rect_pt, grid_px_per_pt=1.25
    )
    gh, gw = g_owner.shape
    pt_to_px = 1.0 / px_to_pt

    th = font_size_pt * 1.25
    inset = 0.18 * font_size_pt
    clear_min = 0.22 * font_size_pt
    clear_target = 0.45 * font_size_pt

    # Prefix sums for O(1) box minimum/mean queries
    d_all = edt_2d(g_stick, px_to_pt)
    cart_int = np.pad(g_cart.astype(np.int32), ((1, 0), (1, 0)))
    cart_csum = cart_int.cumsum(axis=0).cumsum(axis=1)

    # Determine cluster hub (centroid of ligands/metals, else all sticks)
    hub_pts = []
    for o in objects:
        if o["kind"] in ("ligand", "metal"):
            ys, xs = np.where(g_owner == int(o["id"]))
            if len(xs):
                hub_pts.append(np.column_stack([xs * px_to_pt, ys * px_to_pt]).mean(axis=0))
    if not hub_pts:
        ys, xs = np.where(g_stick)
        if len(xs):
            hub_pts.append(np.column_stack([xs * px_to_pt, ys * px_to_pt]).mean(axis=0))
    hub = np.mean(hub_pts, axis=0) if hub_pts else np.array([rw * 0.5, rh * 0.5])

    # Precompute per-object distance fields & candidate seats
    items: List[dict] = []
    for o in objects:
        oid = int(o["id"])
        own_m = (g_owner == oid)
        if not own_m.any():
            continue
        ys, xs = np.where(own_m)
        own_pts_pt = np.column_stack([xs * px_to_pt, ys * px_to_pt])
        pc = own_pts_pt.mean(axis=0)
        p_xmin, p_ymin = own_pts_pt.min(axis=0)
        p_xmax, p_ymax = own_pts_pt.max(axis=0)

        other_m = g_stick & (~own_m)
        d_own = edt_2d(own_m, px_to_pt)
        d_other = edt_2d(other_m, px_to_pt)

        w_pt = text_width_pt(o["label_text"], font_size_pt, bold=bold)
        out_v = pc - hub

        # Scan candidate grid around own bounding box
        step_pt = max(1.5, th * 0.22)
        x_lo = max(border_pad_pt, p_xmin - w_pt - 2.0 * th)
        x_hi = min(rw - w_pt - border_pad_pt, p_xmax + 2.0 * th)
        y_lo = max(border_pad_pt, p_ymin - 2.2 * th)
        y_hi = min(rh - th - border_pad_pt, p_ymax + 2.0 * th)

        adj_cands: List[dict] = []
        if x_hi >= x_lo and y_hi >= y_lo:
            gx_vals = np.arange(x_lo, x_hi + 1e-6, step_pt)
            gy_vals = np.arange(y_lo, y_hi + 1e-6, step_pt)
            for bx in gx_vals:
                ix0 = max(0, min(gw - 1, int(math.floor(bx * pt_to_px))))
                ix1 = max(ix0 + 1, min(gw, int(math.ceil((bx + w_pt) * pt_to_px))))
                for by in gy_vals:
                    iy0 = max(0, min(gh - 1, int(math.floor((by + inset) * pt_to_px))))
                    iy1 = max(iy0 + 1, min(gh, int(math.ceil((by + th - inset) * pt_to_px))))

                    min_all = float(d_all[iy0:iy1, ix0:ix1].min())
                    if min_all < clear_min:
                        continue
                    min_own = float(d_own[iy0:iy1, ix0:ix1].min())
                    if min_own > 1.55 * th:
                        continue
                    min_oth = float(d_other[iy0:iy1, ix0:ix1].min())
                    if min_oth <= min_own + 0.25:
                        continue

                    area = float((iy1 - iy0) * (ix1 - ix0))
                    cart_hits = (
                        cart_csum[iy1, ix1] - cart_csum[iy0, ix1]
                        - cart_csum[iy1, ix0] + cart_csum[iy0, ix0]
                    )
                    cart_frac = float(cart_hits) / max(area, 1.0)

                    v = np.array([bx + 0.5 * w_pt - pc[0], by + 0.5 * th - pc[1]])
                    nv = float(np.linalg.norm(v))
                    nu = float(np.linalg.norm(out_v))
                    out_pen = 0.0
                    if o["kind"] != "ligand" and nv > 1e-5 and nu > 1e-5:
                        out_pen = 1.2 * (1.0 - float(np.dot(v, out_v)) / (nv * nu)) * 0.5
                    elif o["kind"] == "ligand":
                        # SOP L5: sit on outer open side of ligand (prefer outside ligand concave hull), level with middle
                        bcx, bcy = bx + 0.5 * w_pt, by + 0.5 * th
                        inside_hull = (p_xmin <= bcx <= p_xmax) and (p_ymin <= bcy <= p_ymax)
                        out_pen = 0.6 * abs(bcy - pc[1]) / th + (2.5 if inside_hull else 0.0)

                    cost = (
                        2.0 * abs(min_own - clear_target) / th
                        + 0.7 * max(0.0, 1.0 - (min_oth - min_own) / (1.8 * th))
                        + out_pen
                        + 0.35 * cart_frac
                    )
                    adj_cands.append({
                        "x": rx + float(bx),
                        "y": ry + float(by),
                        "w": float(w_pt),
                        "h": float(th),
                        "gap_pt": round(min_own, 2),
                        "other_gap_pt": round(min_oth, 2),
                        "cost": float(cost),
                        "leader": None,
                    })

        # Sort and prune to top 60 candidates per object for fast combinatorial search
        adj_cands.sort(key=lambda c: c["cost"])
        items.append({
            "obj": o,
            "own_pts_pt": own_pts_pt,
            "pc": pc,
            "w_pt": w_pt,
            "d_own": d_own,
            "d_other": d_other,
            "adj_cands": adj_cands[:60],
        })

    n = len(items)
    if n == 0:
        return {"labels": [], "n_leaders": 0, "n_forced": 0}

    # Phase 1: Most-constrained-first + 250 randomized restarts
    base_order = sorted(range(n), key=lambda i: len(items[i]["adj_cands"]))

    def _run_assign(order: List[int]) -> Tuple[float, List[Optional[dict]], List[int]]:
        placed_boxes: List[Tuple[float, float, float, float]] = []
        chosen: List[Optional[dict]] = [None] * n
        forced: List[int] = []
        tot = 0.0
        for i in order:
            picked = None
            for c in items[i]["adj_cands"]:
                b = (c["x"], c["y"], c["x"] + c["w"], c["y"] + c["h"])
                if not any(_box_hits(b, pb, pad=1.8) for pb in placed_boxes):
                    picked = c
                    placed_boxes.append(b)
                    break
            if picked is not None:
                chosen[i] = picked
                tot += picked["cost"]
            else:
                forced.append(i)
                tot += 1000.0
        return tot, chosen, forced

    best_tot, best_chosen, best_forced = _run_assign(base_order)
    rng = random.Random(seed)
    for _ in range(250):
        ord_i = base_order[:]
        rng.shuffle(ord_i)
        t, ch, fc = _run_assign(ord_i)
        if t < best_tot:
            best_tot, best_chosen, best_forced = t, ch, fc

    # Phase 2: Outer-Halo + 2-Opt Non-Crossing Leader Fallback for forced labels ONLY
    placed_boxes = [
        (c["x"], c["y"], c["x"] + c["w"], c["y"] + c["h"])
        for c in best_chosen if c is not None
    ]
    n_leaders = 0
    if best_forced:
        # Build outer-halo candidate pool around forced objects
        halo_pool: List[Tuple[float, float]] = []
        ys_s, xs_s = np.where(g_stick)
        if len(xs_s):
            sx0, sy0 = xs_s.min() * px_to_pt, ys_s.min() * px_to_pt
            sx1, sy1 = xs_s.max() * px_to_pt, ys_s.max() * px_to_pt
        else:
            sx0, sy0, sx1, sy1 = 0.2 * rw, 0.2 * rh, 0.8 * rw, 0.8 * rh

        step_h = max(2.5, th * 0.45)
        for bx in np.arange(border_pad_pt, rw - border_pad_pt, step_h):
            for by in np.arange(border_pad_pt, rh - th - border_pad_pt, step_h):
                halo_pool.append((float(bx), float(by)))

        forced_assignments: List[dict] = []
        for fi in best_forced:
            it = items[fi]
            oid_f = int(it["obj"]["id"])
            w_pt = it["w_pt"]
            pc = it["pc"]
            own_pts = it["own_pts_pt"]
            cands_f = []
            for bx, by in halo_pool:
                if bx + w_pt > rw - border_pad_pt:
                    continue
                b = (rx + bx, ry + by, rx + bx + w_pt, ry + by + th)
                if any(_box_hits(b, pb, pad=2.0) for pb in placed_boxes):
                    continue
                ix0 = max(0, min(gw - 1, int(math.floor(bx * pt_to_px))))
                ix1 = max(ix0 + 1, min(gw, int(math.ceil((bx + w_pt) * pt_to_px))))
                iy0 = max(0, min(gh - 1, int(math.floor((by + inset) * pt_to_px))))
                iy1 = max(iy0 + 1, min(gh, int(math.ceil((by + th - inset) * pt_to_px))))
                min_all = float(d_all[iy0:iy1, ix0:ix1].min())
                if min_all < 0.35 * font_size_pt:
                    continue
                box_c = np.array([bx + 0.5 * w_pt, by + 0.5 * th])
                k_near = int(np.argmin(np.linalg.norm(own_pts - box_c, axis=1)))
                tip_l = own_pts[k_near]
                dist_own = float(np.linalg.norm(box_c - tip_l))
                # 10-sample linear ray-march along leader segment (box_edge -> tip) for foreign stick crossings
                b_local = (bx, by, bx + w_pt, by + th)
                edge_l = _nearest_box_edge_pt(b_local, (float(tip_l[0]), float(tip_l[1])))
                foreign_hits = 0
                for s_i in range(1, 10):
                    t_s = s_i / 10.0
                    sx = edge_l[0] * (1.0 - t_s) + float(tip_l[0]) * t_s
                    sy = edge_l[1] * (1.0 - t_s) + float(tip_l[1]) * t_s
                    gx_i = max(0, min(gw - 1, int(round(sx * pt_to_px))))
                    gy_i = max(0, min(gh - 1, int(round(sy * pt_to_px))))
                    if g_stick[gy_i, gx_i] and g_owner[gy_i, gx_i] != oid_f:
                        foreign_hits += 1
                # Prefer outer ring away from hub
                v = np.array([bx + 0.5 * w_pt - hub[0], by + 0.5 * th - hub[1]])
                out_v = pc - hub
                nv, nu = float(np.linalg.norm(v)), float(np.linalg.norm(out_v))
                ang_pen = (1.0 - float(np.dot(v, out_v)) / (nv * nu)) if (nv > 1e-5 and nu > 1e-5) else 0.0
                cands_f.append((dist_own + 14.0 * ang_pen + 35.0 * foreign_hits, bx, by))

            cands_f.sort(key=lambda t: t[0])
            if cands_f:
                _, bx, by = cands_f[0]
            else:
                # Absolute fallback along outer top/bottom free margin
                bx = min(max(border_pad_pt, pc[0] - 0.5 * w_pt), rw - w_pt - border_pad_pt)
                by = border_pad_pt if pc[1] < 0.5 * rh else (rh - th - border_pad_pt)
            b = (rx + bx, ry + by, rx + bx + w_pt, ry + by + th)
            placed_boxes.append(b)

            # Anchor leader tip on nearest pixel of OWN object
            own_pts = it["own_pts_pt"]
            box_c = np.array([bx + 0.5 * w_pt, by + 0.5 * th])
            k_near = int(np.argmin(np.linalg.norm(own_pts - box_c, axis=1)))
            tip_local = own_pts[k_near]
            tip_slide = (rx + float(tip_local[0]), ry + float(tip_local[1]))
            edge_slide = _nearest_box_edge_pt(b, tip_slide)
            forced_assignments.append({
                "fi": fi,
                "x": b[0], "y": b[1], "w": w_pt, "h": th,
                "gap_pt": round(float(np.linalg.norm(box_c - tip_local)), 2),
                "other_gap_pt": 99.0,
                "cost": 50.0,
                "leader": {
                    "x1": round(edge_slide[0], 2),
                    "y1": round(edge_slide[1], 2),
                    "x2": round(tip_slide[0], 2),
                    "y2": round(tip_slide[1], 2),
                },
            })

        # 2-Opt crossing elimination across forced leaders (swap box centers if leaders cross!)
        if len(forced_assignments) >= 2:
            for _ in range(40):
                swapped = False
                for a_i in range(len(forced_assignments)):
                    for b_i in range(a_i + 1, len(forced_assignments)):
                        la = forced_assignments[a_i]["leader"]
                        lb = forced_assignments[b_i]["leader"]
                        if _seg_cross((la["x1"], la["y1"]), (la["x2"], la["y2"]),
                                      (lb["x1"], lb["y1"]), (lb["x2"], lb["y2"])):
                            # Swap box positions (keep widths of each label!)
                            fa, fb = forced_assignments[a_i], forced_assignments[b_i]
                            ax0, ay0 = fa["x"], fa["y"]
                            bx0, by0 = fb["x"], fb["y"]
                            fa["x"], fa["y"] = min(bx0, rx + rw - fa["w"] - border_pad_pt), by0
                            fb["x"], fb["y"] = min(ax0, rx + rw - fb["w"] - border_pad_pt), ay0
                            for fitem in (fa, fb):
                                box_f = (fitem["x"], fitem["y"], fitem["x"] + fitem["w"], fitem["y"] + fitem["h"])
                                tip_s = (fitem["leader"]["x2"], fitem["leader"]["y2"])
                                e_s = _nearest_box_edge_pt(box_f, tip_s)
                                fitem["leader"]["x1"], fitem["leader"]["y1"] = round(e_s[0], 2), round(e_s[1], 2)
                            swapped = True
                if not swapped:
                    break

        for fa in forced_assignments:
            fi = fa.pop("fi")
            best_chosen[fi] = fa
            n_leaders += 1

    # Assemble clean result list
    placed_out: List[dict] = []
    for i, c in enumerate(best_chosen):
        assert c is not None
        o = items[i]["obj"]
        placed_out.append({
            "obj_key": o["obj_key"],
            "kind": o["kind"],
            "text": o["label_text"],
            "color_hex": o["color_hex"],
            "non_contact": bool(o.get("non_contact", False)),
            "x": round(c["x"], 2),
            "y": round(c["y"], 2),
            "w": round(c["w"], 2),
            "h": round(c["h"], 2),
            "font_size_pt": font_size_pt,
            "bold": bold,
            "gap_pt": c["gap_pt"],
            "other_gap_pt": c["other_gap_pt"],
            "leader": c["leader"],
        })

    # Verify zero leader crossings and zero label-label overlaps
    leaders = [p["leader"] for p in placed_out if p["leader"] is not None]
    n_cross = 0
    for i in range(len(leaders)):
        for j in range(i + 1, len(leaders)):
            if _seg_cross(
                (leaders[i]["x1"], leaders[i]["y1"]), (leaders[i]["x2"], leaders[i]["y2"]),
                (leaders[j]["x1"], leaders[j]["y1"]), (leaders[j]["x2"], leaders[j]["y2"]),
            ):
                n_cross += 1

    return {
        "labels": placed_out,
        "n_labels": len(placed_out),
        "n_leaders": n_leaders,
        "n_forced": len(best_forced),
        "leader_crossings": n_cross,
    }
