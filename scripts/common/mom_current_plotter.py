"""Headless Momentum 2.5D surface current (|J_surf|) extractor and plotter.

Reads Momentum's ASCII mesh file (`proj.msh`) and HDF5 branch current file
(`proj.msf`) written to `<sim_dir>/work/`. Verified on ADS 2027 Momentum.

Can run under ADS 2027 embedded Python (3.14.6) using h5py/numpy/matplotlib.
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Sequence

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Polygon as MplPolygon
import numpy as np


def parse_mom_msh(msh_path: str | Path) -> dict:
    """Parse Momentum ASCII proj.msh into nodes, edges, cells, and branches.

    All coordinates are returned in meters (proj.msh native unit when Units: m).
    """
    msh_path = Path(msh_path)
    text = msh_path.read_text(encoding="utf-8", errors="ignore")
    lines = text.splitlines()

    nodes: dict[int, tuple[float, float, float]] = {}
    edges: dict[int, tuple[int, int]] = {}
    cells: dict[int, list[int]] = {}
    cell_edge_ids: dict[int, list[int]] = {}
    branches: list[tuple[int, int, int, int, int]] = []  # (bid, cid1, e1_id, cid2, e2_id)

    re_node = re.compile(r"^\s*p\s+(\d+)\s*:\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)")
    re_edge = re.compile(r"^\s*s\s+(\d+)\s*:\s*(\d+)\s+(\d+)")
    re_cell = re.compile(r"^\s*c\s+(\d+)\s*:\s*([^,;]+)")
    re_branch = re.compile(r"^\s*b\s+(\d+)\s*:\s*([-\d]+)\s+e\s+(\d+)\s+c\s+(\d+)\s*,\s*e\s+(\d+)\s+c\s+(\d+)")
    re_branch_single = re.compile(r"^\s*b\s+(\d+)\s*:\s*(?:[-\d]+\s+)?e\s+(\d+)\s+c\s+(\d+)\s*;")

    section = None
    for line in lines:
        s = line.strip()
        if not s:
            continue
        if s.startswith("NdefIA"):
            section = "N"
            continue
        if s.startswith("EdefIA"):
            section = "E"
            continue
        if s.startswith("CdefIA"):
            section = "C"
            continue
        if s.startswith("BdefIA"):
            section = "B"
            continue
        if s.startswith(("Overlap:", "beg_Xinfo", "PdefRA", "GdefRA", "end_momMdl")):
            section = None
            continue
        if s == ";":
            section = None
            continue

        if section == "N":
            m = re_node.match(line)
            if m:
                nodes[int(m.group(1))] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
        elif section == "E":
            m = re_edge.match(line)
            if m:
                edges[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
        elif section == "C":
            m = re_cell.match(line)
            if m:
                cid = int(m.group(1))
                signed_e = [int(tok) for tok in m.group(2).split()]
                cell_edge_ids[cid] = [abs(se) for se in signed_e]
                # Reconstruct ordered vertex loop
                v_loop: list[int] = []
                for idx, se in enumerate(signed_e):
                    eid = abs(se)
                    n1, n2 = edges[eid]
                    if se > 0:
                        va, vb = n1, n2
                    else:
                        va, vb = n2, n1
                    if idx == 0:
                        v_loop.append(va)
                        v_loop.append(vb)
                    else:
                        if v_loop[-1] == va:
                            v_loop.append(vb)
                        elif v_loop[-1] == vb:
                            v_loop.append(va)
                        else:
                            v_loop.append(va)
                if len(v_loop) > 2 and v_loop[-1] == v_loop[0]:
                    v_loop = v_loop[:-1]
                cells[cid] = v_loop
        elif section == "B":
            m = re_branch.match(line)
            if m:
                bid = int(m.group(1))
                # sign = int(m.group(2))  # typically -1 (outward from first cell)
                e1_loc = int(m.group(3))
                cid1 = int(m.group(4))
                e2_loc = int(m.group(5))
                cid2 = int(m.group(6))
                e1_id = cell_edge_ids[cid1][e1_loc]
                e2_id = cell_edge_ids[cid2][e2_loc]
                branches.append((bid, cid1, e1_id, cid2, e2_id))
            else:
                ms = re_branch_single.match(line)
                if ms:
                    bid = int(ms.group(1))
                    e1_loc = int(ms.group(2))
                    cid1 = int(ms.group(3))
                    e1_id = cell_edge_ids[cid1][e1_loc]
                    branches.append((bid, cid1, e1_id, -1, -1))

    # Compute cell centroids, 2D/3D areas, and z-coordinate
    centroids: dict[int, np.ndarray] = {}
    areas: dict[int, float] = {}
    cell_z: dict[int, float] = {}
    for cid, vloop in cells.items():
        pts = np.array([nodes[v] for v in vloop], dtype=float)
        c = pts.mean(axis=0)
        centroids[cid] = c
        cell_z[cid] = float(c[2])
        # Newell 3D polygon area (works for horizontal strips and vertical vias)
        if len(pts) >= 3:
            p0 = pts[0]
            area_vec = np.zeros(3, dtype=float)
            for k in range(1, len(pts) - 1):
                area_vec += 0.5 * np.cross(pts[k] - p0, pts[k + 1] - p0)
            areas[cid] = float(np.linalg.norm(area_vec))
        else:
            areas[cid] = 0.0

    z_vals = np.array(list(cell_z.values()), dtype=float)
    return {
        "nodes": nodes,
        "edges": edges,
        "cells": cells,
        "cell_edge_ids": cell_edge_ids,
        "branches": branches,
        "centroids": centroids,
        "areas": areas,
        "cell_z": cell_z,
        "z_max": float(np.max(z_vals)),
        "z_min": float(np.min(z_vals)),
    }


def load_msf_branch_currents(
    msf_path: str | Path,
    freq_ghz: float,
    port_weights: dict[int, complex] | None = None,
) -> tuple[float, np.ndarray, dict]:
    """Load complex branch currents from Momentum HDF5 proj.msf.

    port_weights maps 1-based port index (Port1 -> 1, Port2 -> 2) to complex weight.
    Default {1: 1.0+0j} corresponds to Port1 driven by Vs=1 V / 50 Ohm, others matched.
    """
    if port_weights is None:
        port_weights = {1: 1.0 + 0.0j}
    msf_path = Path(msf_path)
    with h5py.File(msf_path, "r") as f:
        data_grp = f["Data"]
        freq_keys = [k for k in data_grp.keys() if k.startswith("Freq")]
        freqs = [(k, float(data_grp[k].attrs["freq"])) for k in freq_keys]
        best_key, best_f_hz = min(freqs, key=lambda kv: abs(kv[1] / 1e9 - freq_ghz))
        fgrp = data_grp[best_key]

        bc_tot: np.ndarray | None = None
        meta = {"freq_ghz": best_f_hz / 1e9, "ports_loaded": {}}
        for p_idx, w in port_weights.items():
            pkey = f"Port{p_idx}"
            if pkey not in fgrp:
                raise KeyError(f"{pkey} not found in {msf_path}:{best_key} (avail={list(fgrp.keys())})")
            raw_bc = fgrp[pkey]["bc"][:]
            bc_c = raw_bc[:, 0].astype(np.float64) + 1j * raw_bc[:, 1].astype(np.float64)
            pv = fgrp[pkey]["pv"][:]
            pc = fgrp[pkey]["pc"][:]
            meta["ports_loaded"][pkey] = {
                "weight": [float(np.real(w)), float(np.imag(w))],
                "pv": [float(pv[0, 0]), float(pv[0, 1])] if pv.size >= 2 else [],
                "pc": [float(pc[0, 0]), float(pc[0, 1])] if pc.size >= 2 else [],
            }
            if bc_tot is None:
                bc_tot = complex(w) * bc_c
            else:
                bc_tot += complex(w) * bc_c

    assert bc_tot is not None
    return best_f_hz / 1e9, bc_tot, meta


def compute_cell_jsurf(mesh: dict, bc: np.ndarray) -> tuple[dict[int, np.ndarray], dict[int, float]]:
    """Reconstruct cell-averaged complex surface current density J [A/m].

    Using standard divergence-conforming rooftop/RWG centroid approximation:
      J_cell += (+I_b) * (r_edge_mid - r_cell_centroid) / Area_cell  (outward)
      J_cell += (-I_b) * (r_edge_mid - r_cell_centroid) / Area_cell  (inward)
    """
    branches = mesh["branches"]
    assert len(branches) == len(bc), (
        f"Branch count mismatch: proj.msh has {len(branches)}, proj.msf has {len(bc)}"
    )
    nodes = mesh["nodes"]
    edges = mesh["edges"]
    centroids = mesh["centroids"]
    areas = mesh["areas"]

    j_vec: dict[int, np.ndarray] = {cid: np.zeros(3, dtype=complex) for cid in mesh["cells"]}

    for idx, (_bid, cid1, e1_id, cid2, e2_id) in enumerate(branches):
        I_b = complex(bc[idx])
        if abs(I_b) == 0.0:
            continue
        n1a, n1b = edges[e1_id]
        r_e1 = 0.5 * (np.array(nodes[n1a]) + np.array(nodes[n1b]))
        a1 = areas[cid1]
        if a1 > 1e-18:
            j_vec[cid1] += I_b * (r_e1 - centroids[cid1]) / a1

        if cid2 >= 0 and e2_id >= 0:
            n2a, n2b = edges[e2_id]
            r_e2 = 0.5 * (np.array(nodes[n2a]) + np.array(nodes[n2b]))
            a2 = areas[cid2]
            if a2 > 1e-18:
                j_vec[cid2] -= I_b * (r_e2 - centroids[cid2]) / a2

    j_mag = {cid: float(np.linalg.norm(v)) for cid, v in j_vec.items()}
    return j_vec, j_mag


def plot_jsurf_map(
    mesh: dict,
    j_mag: dict[int, float],
    out_png: str | Path,
    title: str,
    vmax: float | None = None,
    cmap: str = "turbo",
    layer_z: float | None = None,
    z_tol: float = 1e-5,
    xlim_mm: tuple[float, float] | None = None,
    ylim_mm: tuple[float, float] | None = None,
    overlay_outline_polys_mm: Sequence[Sequence[tuple[float, float]]] | None = None,
) -> dict:
    """Plot 2D surface current magnitude |J_surf| (A/m) on a single metal layer (default top cond)."""
    if layer_z is None:
        layer_z = mesh["z_max"]

    nodes = mesh["nodes"]
    polys_mm: list[np.ndarray] = []
    vals: list[float] = []

    for cid, vloop in mesh["cells"].items():
        if abs(mesh["cell_z"][cid] - layer_z) > z_tol:
            continue
        pts_mm = np.array([[nodes[v][0] * 1e3, nodes[v][1] * 1e3] for v in vloop], dtype=float)
        if len(pts_mm) < 3:
            continue
        polys_mm.append(pts_mm)
        vals.append(j_mag[cid])

    assert len(polys_mm) > 0, f"No mesh cells found near z={layer_z} m"
    vals_arr = np.asarray(vals, dtype=float)
    assert float(np.max(vals_arr)) > 0.0, "All surface currents are zero!"

    if vmax is None:
        vmax = float(np.percentile(vals_arr, 98.5))
    vmax = max(vmax, 1e-6)

    fig, ax = plt.subplots(figsize=(6.8, 5.8), dpi=160)
    ax.set_facecolor("#eef2f6")
    coll = PolyCollection(
        polys_mm,
        array=vals_arr,
        cmap=cmap,
        edgecolors="none",
        linewidths=0.0,
        antialiased=False,
    )
    coll.set_clim(0.0, vmax)
    ax.add_collection(coll)

    if overlay_outline_polys_mm:
        for op in overlay_outline_polys_mm:
            ax.add_patch(
                MplPolygon(list(op), closed=True, fill=False, edgecolor="white", linewidth=0.9, linestyle="--", alpha=0.85)
            )

    all_xy = np.vstack(polys_mm)
    pad = 2.0
    if xlim_mm is not None:
        ax.set_xlim(*xlim_mm)
    else:
        ax.set_xlim(float(all_xy[:, 0].min()) - pad, float(all_xy[:, 0].max()) + pad)
    if ylim_mm is not None:
        ax.set_ylim(*ylim_mm)
    else:
        ax.set_ylim(float(all_xy[:, 1].min()) - pad, float(all_xy[:, 1].max()) + pad)

    ax.set_aspect("equal", "box")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(title, fontsize=10.5, fontweight="bold")
    cbar = fig.colorbar(coll, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("|J_surf| (A/m)")

    out_png = Path(out_png)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)

    return {
        "n_cells_plotted": int(len(polys_mm)),
        "j_max_A_per_m": round(float(np.max(vals_arr)), 4),
        "j_p98_A_per_m": round(float(np.percentile(vals_arr, 98.0)), 4),
        "j_mean_A_per_m": round(float(np.mean(vals_arr)), 4),
        "clim_vmax_A_per_m": round(float(vmax), 4),
        "png": str(out_png),
    }


def export_jsurf_from_work_dir(
    work_dir: str | Path,
    freq_ghz: float,
    out_png: str | Path,
    title: str,
    port_weights: dict[int, complex] | None = None,
    vmax: float | None = None,
    layer_z: float | None = None,
    xlim_mm: tuple[float, float] | None = None,
    ylim_mm: tuple[float, float] | None = None,
    overlay_outline_polys_mm: Sequence[Sequence[tuple[float, float]]] | None = None,
) -> dict:
    """One-call helper: parse proj.msh + proj.msf in work_dir and save |J_surf| PNG."""
    work_dir = Path(work_dir)
    msh_path = work_dir / "proj.msh"
    msf_path = work_dir / "proj.msf"
    if not msh_path.exists() or not msf_path.exists():
        raise FileNotFoundError(f"Missing proj.msh or proj.msf in {work_dir}")
    mesh = parse_mom_msh(msh_path)
    actual_f, bc, meta = load_msf_branch_currents(msf_path, freq_ghz, port_weights=port_weights)
    _jv, j_mag = compute_cell_jsurf(mesh, bc)
    stats = plot_jsurf_map(
        mesh, j_mag, out_png, title=title, vmax=vmax, layer_z=layer_z,
        xlim_mm=xlim_mm, ylim_mm=ylim_mm, overlay_outline_polys_mm=overlay_outline_polys_mm,
    )
    stats["actual_freq_ghz"] = round(actual_f, 6)
    stats["n_branches"] = int(len(bc))
    stats["meta"] = meta
    return stats


def extract_layer_complex_currents(
    work_dir: str | Path,
    freq_ghz: float,
    port_weights: dict[int, complex] | None = None,
    layer_z: float | None = None,
    z_tol: float = 1e-5,
) -> dict:
    """Parse proj.msh + proj.msf and return complex [Jx, Jy] surface currents on one metal layer.

    Coordinates are returned in millimeters (mm); currents are in A/m.
    """
    work_dir = Path(work_dir)
    msh_path = work_dir / "proj.msh"
    msf_path = work_dir / "proj.msf"
    if not msh_path.exists() or not msf_path.exists():
        raise FileNotFoundError(f"Missing proj.msh or proj.msf in {work_dir}")

    mesh = parse_mom_msh(msh_path)
    actual_f, bc, meta = load_msf_branch_currents(msf_path, freq_ghz, port_weights=port_weights)
    j_vec, _j_mag = compute_cell_jsurf(mesh, bc)

    if layer_z is None:
        layer_z = mesh["z_max"]

    nodes = mesh["nodes"]
    polys_mm: list[np.ndarray] = []
    centroids_mm: list[list[float]] = []
    j_xy_list: list[list[complex]] = []

    for cid, vloop in mesh["cells"].items():
        if abs(mesh["cell_z"][cid] - layer_z) > z_tol:
            continue
        pts_mm = np.array([[nodes[v][0] * 1e3, nodes[v][1] * 1e3] for v in vloop], dtype=float)
        if len(pts_mm) < 3:
            continue
        polys_mm.append(pts_mm)
        centroids_mm.append([float(mesh["centroids"][cid][0] * 1e3), float(mesh["centroids"][cid][1] * 1e3)])
        jv = j_vec[cid]
        j_xy_list.append([complex(jv[0]), complex(jv[1])])

    if not polys_mm:
        raise RuntimeError(f"No mesh cells found near z={layer_z} m in {msh_path}")

    return {
        "polys_mm": polys_mm,
        "centroids_mm": np.asarray(centroids_mm, dtype=float),
        "j_xy_complex": np.asarray(j_xy_list, dtype=np.complex128),
        "actual_freq_ghz": float(actual_f),
        "n_cells": int(len(polys_mm)),
        "layer_z_m": float(layer_z),
        "meta": meta,
    }


def sample_quiver_grid(
    polys_mm: Sequence[np.ndarray],
    j_xy_complex: np.ndarray,
    xlim_mm: tuple[float, float],
    ylim_mm: tuple[float, float],
    nx: int = 20,
    ny: int = 20,
    exclude_circles_mm: Sequence[tuple[float, float, float]] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample complex [Jx, Jy] on a uniform grid strictly inside the copper mesh polygons.

    Returns (qx_mm, qy_mm, jq_complex) with zero points inside air gaps, slots,
    outside copper, or inside any excluded circle (xc, yc, r).
    """
    from matplotlib.path import Path as MplPath

    x0, x1 = float(xlim_mm[0]), float(xlim_mm[1])
    y0, y1 = float(ylim_mm[0]), float(ylim_mm[1])
    dx = (x1 - x0) / float(nx)
    dy = (y1 - y0) / float(ny)
    xs = np.linspace(x0 + 0.5 * dx, x1 - 0.5 * dx, nx)
    ys = np.linspace(y0 + 0.5 * dy, y1 - 0.5 * dy, ny)
    XX, YY = np.meshgrid(xs, ys)
    pts = np.column_stack([XX.ravel(), YY.ravel()])

    n_pts = len(pts)
    assigned = np.full(n_pts, -1, dtype=int)

    if exclude_circles_mm:
        blocked = np.zeros(n_pts, dtype=bool)
        for xc, yc, rr in exclude_circles_mm:
            blocked |= (pts[:, 0] - xc) ** 2 + (pts[:, 1] - yc) ** 2 <= rr ** 2
    else:
        blocked = np.zeros(n_pts, dtype=bool)

    for ci, poly in enumerate(polys_mm):
        p_arr = np.asarray(poly, dtype=float)
        px_min, px_max = p_arr[:, 0].min(), p_arr[:, 0].max()
        py_min, py_max = p_arr[:, 1].min(), p_arr[:, 1].max()
        cand_mask = (
            (assigned < 0)
            & (~blocked)
            & (pts[:, 0] >= px_min) & (pts[:, 0] <= px_max)
            & (pts[:, 1] >= py_min) & (pts[:, 1] <= py_max)
        )
        if not np.any(cand_mask):
            continue
        cand_idx = np.flatnonzero(cand_mask)
        inside = MplPath(p_arr).contains_points(pts[cand_idx])
        if np.any(inside):
            assigned[cand_idx[inside]] = ci

    hit = assigned >= 0
    qx_mm = pts[hit, 0]
    qy_mm = pts[hit, 1]
    jq_complex = j_xy_complex[assigned[hit]]
    return qx_mm, qy_mm, jq_complex
