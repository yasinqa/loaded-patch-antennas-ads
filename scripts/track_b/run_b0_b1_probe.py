"""Step 2: Coaxial-Probe-Fed Track B Variants (B0_base_probe & B1_slot_bw_probe).

Creates NEW cells in TrackB_Unified245_wrk / TrackB_lib (NEVER modifies any
locked inset-fed cells!). Uses exact B0_base outer patch footprint
(48.40 x 40.97 mm, rt5880_1p575mm.subst, 90x90 mm finite cond2) with our
verified 12-gon circular anti-pad coaxial probe feed (zero probe short).

Runs under ADS 2027 embedded Python (3.14.6).
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("HPEESOF_DIR", r"G:\Program Files\Keysight\ADS2027")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(r"g:\uni\MicroWave and antena\project")
sys.path.insert(0, str(ROOT / "scripts" / "common"))
sys.path.insert(0, str(ROOT / "scripts" / "track_b"))

import ads_layout_utils as alu
import metrics_and_plots as mp
import mom_current_plotter as mcp
from run_b1_slot_bw import (
    b1_modified_u_slot_pts,
    b1_right_angle_slot_pair_pts,
    find_dual_modes_and_bw,
)
from keysight.ads import de
from keysight.ads.de.db import LayerId

WRK_PATH = ROOT / "ads_workspaces" / "TrackB_Unified245_wrk"
LIB_NAME = "TrackB_lib"
SUBST_FILE = "rt5880_1p575mm.subst"
B0_DIR = ROOT / "data" / "track_b" / "B0_base"
B1_DIR = ROOT / "data" / "track_b" / "B1_slot_bw"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = B1_DIR / "_jobs_probe"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

PATCH_W = 48.40
PATCH_L = 40.97
GND_SIZE = 90.0
R_PROBE = 0.635
R_PAD = 0.70
R_ANTIPAD = 1.15

P1_PROBE_PORT = {
    "name": "P1",
    "plus": "P1_plus",
    "minus": ["P1_minus_W", "P1_minus_E", "P1_minus_S", "P1_minus_N"],
    "z0_ohm": 50,
    "feed_type": "Direct",
}


def run_rfpro_job(job: dict) -> dict:
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    tag = job.get("analysis_name", job["cell"])
    job_file = JOBS_DIR / f"{tag}_job.json"
    job_file.write_text(json.dumps(job, indent=2), encoding="utf-8")
    sum_name = job.get("summary_filename", f"{job['cell']}_rfpro_summary.json")
    env = os.environ.copy()
    env["HPEESOF_DIR"] = r"G:\Program Files\Keysight\ADS2027"
    cmd = [EMPRO_BAT, "--silent", "python", str(RFPRO_RUNNER), str(job_file)]
    print(f"\n>>> Launching RFPro (Momentum Microwave): {tag} ...", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if res.stdout:
        print(res.stdout, flush=True)
    if res.returncode != 0:
        print("STDERR:", res.stderr, flush=True)
        raise RuntimeError(f"RFPro job failed for {tag} (exit {res.returncode})")
    return json.loads((Path(job["output_dir"]) / sum_name).read_text(encoding="utf-8"))


def add_coax_probe(
    design, cond2: LayerId, hole: LayerId, gnd_outer: list[tuple[float, float]],
    x_p: float, y_p: float, r_probe: float = R_PROBE, r_pad: float = R_PAD, r_antipad: float = R_ANTIPAD,
) -> tuple[list[tuple[float, float]], list[dict]]:
    # Guard against ADS 2027 GenPolygonWithHoles.self_intersects(30.0) false-positive bug
    antipad_pts = None
    y_use = y_p
    for dy in [0.0, 0.02, -0.02, 0.05, -0.05, 0.08, -0.08]:
        ap_try = alu.circle_pts(x_p, y_p + dy, r_antipad, n_pts=12, phase_rad=math.pi / 12.0)
        pwh = de.GenPolygonWithHoles(None, de.GenPolygon(list(gnd_outer)), [de.GenPolygon(ap_try)])
        if not pwh.self_intersects(30.0):
            antipad_pts = ap_try
            y_use = y_p + dy
            break
    assert antipad_pts is not None, f"Could not avoid false self_intersects at y_p={y_p}"
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [antipad_pts])
    pad_pts = alu.circle_pts(x_p, y_use, r_pad, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, cond2, pad_pts)
    via_pts = alu.circle_pts(x_p, y_use, r_probe, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, hole, via_pts)
    r_mid = r_antipad * math.cos(math.pi / 12.0)
    alu.add_pin_dot(design, cond2, "sig_p1", "P1_plus", x_p, y_use, angle=0.0)
    minus_coords = [
        (x_p - r_mid, y_use, 0.0, "P1_minus_W"),
        (x_p + r_mid, y_use, 180.0, "P1_minus_E"),
        (x_p, y_use - r_mid, 90.0, "P1_minus_S"),
        (x_p, y_use + r_mid, 270.0, "P1_minus_N"),
    ]
    for mx, my, ma, mn in minus_coords:
        alu.add_pin_dot(design, cond2, "gnd", mn, mx, my, angle=ma)
    pins_plot = [
        {"name": "P1_plus", "layer": "cond2", "x": x_p, "y": y_use, "polarity": "+"},
        *[{"name": mn, "layer": "cond2", "x": mx, "y": my, "polarity": "-"} for mx, my, _, mn in minus_coords],
    ]
    return antipad_pts, pins_plot


def build_b0_probe_cell(lib: de.Library, cell_name: str, y_p: float, save_geom: bool = False) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    patch_outer = alu.rect_pts(-PATCH_W / 2.0, -PATCH_L / 2.0, +PATCH_W / 2.0, +PATCH_L / 2.0)
    gnd_outer = alu.rect_pts(-GND_SIZE / 2.0, -GND_SIZE / 2.0, +GND_SIZE / 2.0, +GND_SIZE / 2.0)
    alu.add_polygon_uu(design, cond, patch_outer)
    antipad_pts, pins_plot = add_coax_probe(design, cond2, hole, gnd_outer, 0.0, y_p)
    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)
    if save_geom:
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_outer], gnd_outer, [antipad_pts], pins_plot,
            title=f"{cell_name} (y_p={y_p:.2f} mm, r_ap={R_ANTIPAD:.2f} mm)",
            zoom_box=(-26.0, 26.0, -23.0, 23.0),
            vias=[{"x": 0.0, "y": y_p, "r": R_PROBE, "label": "probe via (hole)"}],
        )


def b1_probe_ra_pts(ra_margin: float, l1: float, l2: float, w_ra: float) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
    """Allow Regime A (narrow bottom bridge, x_in > 1.8 mm) as well as Regime B."""
    x_outer = PATCH_W / 2.0 - ra_margin
    y_bot = -PATCH_L / 2.0 + ra_margin
    x_in = x_outer - l1
    y_top_ra = y_bot + l2
    assert x_in > 1.5, f"RA slot x_in={x_in:.2f} too close to x=0"
    assert y_top_ra < PATCH_L / 2.0 - 0.6
    right_pts = [
        (x_in, y_bot), (x_outer, y_bot), (x_outer, y_top_ra),
        (x_outer - w_ra, y_top_ra), (x_outer - w_ra, y_bot + w_ra), (x_in, y_bot + w_ra),
    ]
    left_pts = [(-x, y) for x, y in reversed(right_pts)]
    return left_pts, right_pts


def b1_probe_u_pts(y_top: float, l3: float, l4: float, w_in: float, l5: float, w_u: float) -> list[tuple[float, float]]:
    """STRICT FIX 1 modified U-slot rotated 90 deg (open-bottom, closed-top)."""
    y4 = y_top
    y3 = y4 - w_u
    y2 = y4 - l4
    y1 = y2 - w_u
    y0 = y2 - l3
    x1o = w_in / 2.0
    x1i = x1o - w_u
    x2o = l5 / 2.0
    x2i = x2o - w_u
    assert 0.0 < x1i < x1o < x2i < x2o
    return [
        (+x1o, y0), (+x1o, y1), (+x2o, y1), (+x2o, y4), (-x2o, y4), (-x2o, y1),
        (-x1o, y1), (-x1o, y0), (-x1i, y0), (-x1i, y2), (-x2i, y2), (-x2i, y3),
        (+x2i, y3), (+x2i, y2), (+x1i, y2), (+x1i, y0),
    ]


def build_b1_probe_cell(lib: de.Library, cell_name: str, p: dict, save_geom: bool = False) -> tuple[list[tuple[float, float]], list[list[tuple[float, float]]]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    patch_outer = alu.rect_pts(-PATCH_W / 2.0, -PATCH_L / 2.0, +PATCH_W / 2.0, +PATCH_L / 2.0)
    gnd_outer = alu.rect_pts(-GND_SIZE / 2.0, -GND_SIZE / 2.0, +GND_SIZE / 2.0, +GND_SIZE / 2.0)
    left_l, right_l = b1_probe_ra_pts(p["ra_margin"], p["l1"], p["l2"], p["w_ra"])
    x_in_ra = PATCH_W / 2.0 - p["ra_margin"] - p["l1"]
    # Check clearance: either RA slot clears U-slot horizontally OR stays below U-slot bottom
    y0_nom = p["y_top"] - p["l4"] - p["l3"]
    assert y0_nom > p["y_p"] + R_ANTIPAD + 0.8, f"U-slot bottom {y0_nom:.2f} too close to probe y_p={p['y_p']:.2f}"
    if x_in_ra <= p["l5"] / 2.0 + 0.5:
        assert p["y_p"] > -PATCH_L / 2.0 + p["ra_margin"] + p["w_ra"] + R_ANTIPAD + 0.5

    u_pts = None
    for nudge in [0.0, 0.05, -0.05, 0.1, -0.1]:
        u_try = b1_probe_u_pts(p["y_top"], p["l3"] + nudge, p["l4"], p["w_in"], p["l5"], p["w_u"])
        pwh = de.GenPolygonWithHoles(None, de.GenPolygon(list(patch_outer)), [de.GenPolygon(h) for h in [left_l, right_l, u_try]])
        if not pwh.self_intersects(30.0):
            u_pts = u_try
            break
    assert u_pts is not None, f"Could not resolve self_intersects for {p}"
    cond_holes = [left_l, right_l, u_pts]
    alu.add_polygon_with_holes_uu(design, cond, patch_outer, cond_holes)
    antipad_pts, pins_plot = add_coax_probe(design, cond2, hole, gnd_outer, 0.0, p["y_p"])
    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)
    if save_geom:
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_outer], gnd_outer, [antipad_pts], pins_plot,
            title=f"{cell_name} (l1={p['l1']:.1f}, l2={p['l2']:.1f}, l4={p['l4']:.1f}, l5={p['l5']:.1f}, yp={p['y_p']:.2f})",
            zoom_box=(-26.0, 26.0, -23.0, 23.0),
            cond_holes=cond_holes,
            vias=[{"x": 0.0, "y": p["y_p"], "r": R_PROBE, "label": "probe via (hole)"}],
        )
    return patch_outer, cond_holes


def run_b1p_trial(lib: de.Library, tag: str, p: dict, f_start: float = 2.20, f_stop: float = 2.70) -> dict:
    cname = f"B1p_try_{tag}"
    sig_p = B1_DIR / f"{cname}_sig.json"
    sum_p = B1_DIR / f"{cname}_summary.json"
    s1p_p = B1_DIR / f"{cname}.s1p"
    sig = {"params": p, "f_start": f_start, "f_stop": f_stop}
    if sum_p.exists() and s1p_p.exists() and sig_p.exists() and json.loads(sig_p.read_text(encoding="utf-8")) == sig:
        csum = json.loads(sum_p.read_text(encoding="utf-8"))
    else:
        build_b1_probe_cell(lib, cname, p, save_geom=False)
        csum = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}",
            "summary_filename": f"{cname}_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(B1_DIR),
            "s_filename": f"{cname}.s1p",
            "ports": [P1_PROBE_PORT],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": f_start,
            "f_stop_ghz": f_stop,
            "max_samples": 55,
            "farfield_freqs_ghz": [],
        })
        sig_p.write_text(json.dumps(sig, indent=2), encoding="utf-8")

    f, S, z0 = mp.read_touchstone(csum["s_file"])
    dm = find_dual_modes_and_bw(f, S[:, 0, 0], f_start, f_stop)
    z_info = []
    for m in dm["minima"]:
        idx = int(np.argmin(np.abs(f / 1e9 - m["f_ghz"])))
        z = z0 * (1.0 + S[idx, 0, 0]) / (1.0 - S[idx, 0, 0])
        z_info.append(f"{m['f_ghz']:.4f}({m['s11_db']:.1f},{z.real:.0f}{z.imag:+.0f}j)")
    print(
        f"  [B1p {tag}] [{', '.join(z_info)}] | sep={dm['sep_mhz']} MHz, saddle={dm['saddle_db']} dB | "
        f"BW={dm['best_band']['bw_mhz']:.2f} MHz ({dm['best_band']['bw_pct']:.2f}%) rt={csum['sim_runtime_s']:.1f}s",
        flush=True,
    )
    return {"tag": tag, "params": p, "metrics": dm, "s1p": csum["s_file"], "runtime_s": csum["sim_runtime_s"]}


def main() -> None:
    B0_DIR.mkdir(parents=True, exist_ok=True)
    B1_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    # ==================================================================
    # PART A: B0_base_probe control reference
    # ==================================================================
    print("=== PART A: B0_base_probe Calibration ===", flush=True)
    b0p_cals = []
    for yp in [-6.0, -6.7, -7.5]:
        cname = f"B0p_cal_{str(abs(yp)).replace('.', 'p')}"
        sum_p = B0_DIR / f"{cname}_summary.json"
        if sum_p.exists() and (B0_DIR / f"{cname}.s1p").exists():
            cs = json.loads(sum_p.read_text(encoding="utf-8"))
        else:
            build_b0_probe_cell(lib, cname, yp, save_geom=False)
            cs = run_rfpro_job({
                "cell": cname,
                "analysis_name": f"Mom_{cname}",
                "summary_filename": f"{cname}_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(B0_DIR),
                "s_filename": f"{cname}.s1p",
                "ports": [P1_PROBE_PORT],
                "feed_type": "Direct",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "adaptive",
                "f_start_ghz": 2.30,
                "f_stop_ghz": 2.60,
                "max_samples": 45,
                "farfield_freqs_ghz": [],
            })
        f, S, z0 = mp.read_touchstone(cs["s_file"])
        r = mp.find_resonance_in_window(f, S[:, 0, 0], 2.30, 2.60)
        idx = int(np.argmin(np.abs(f / 1e9 - r["f0_ghz"])))
        z = z0 * (1.0 + S[idx, 0, 0]) / (1.0 - S[idx, 0, 0])
        b0p_cals.append({"y_p": yp, **r, "zin_ohm": [round(float(z.real), 1), round(float(z.imag), 1)]})
        print(f"  [B0p y_p={yp:.1f}] f0={r['f0_ghz']:.4f} GHz, S11={r['s11_min_db']:.2f} dB, BW={r['bw_10db_mhz']:.2f} MHz, Z={z.real:.1f}{z.imag:+.1f}j", flush=True)

    best_b0p = min(b0p_cals, key=lambda r: r["s11_min_db"])
    if best_b0p["s11_min_db"] >= -20.0:
        # 1 interpolated y_p closer to 50 Ohm
        yp_new = round(best_b0p["y_p"] - 1.0 if best_b0p["zin_ohm"][0] < 50 else best_b0p["y_p"] + 1.0, 2)
        cname = f"B0p_cal_{str(abs(yp_new)).replace('.', 'p')}"
        build_b0_probe_cell(lib, cname, yp_new, save_geom=False)
        cs = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}",
            "summary_filename": f"{cname}_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(B0_DIR),
            "s_filename": f"{cname}.s1p",
            "ports": [P1_PROBE_PORT],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 2.30,
            "f_stop_ghz": 2.60,
            "max_samples": 45,
            "farfield_freqs_ghz": [],
        })
        f, S, z0 = mp.read_touchstone(cs["s_file"])
        r = mp.find_resonance_in_window(f, S[:, 0, 0], 2.30, 2.60)
        b0p_cals.append({"y_p": yp_new, **r})
        best_b0p = min(b0p_cals, key=lambda r: r["s11_min_db"])

    locked_yp0 = float(best_b0p["y_p"])
    build_b0_probe_cell(lib, "B0_base_probe", locked_yp0, save_geom=True)
    b0p_sp = run_rfpro_job({
        "cell": "B0_base_probe",
        "analysis_name": "Mom_B0_base_probe_sp",
        "summary_filename": "B0_base_probe_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(B0_DIR),
        "s_filename": "B0_base_probe_sparam.s1p",
        "ports": [P1_PROBE_PORT],
        "feed_type": "Direct",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": 20,
        "sweep_mode": "adaptive",
        "f_start_ghz": 2.30,
        "f_stop_ghz": 2.60,
        "max_samples": 45,
        "farfield_freqs_ghz": [],
    })
    f0p, S0p, _ = mp.read_touchstone(b0p_sp["s_file"])
    r_b0p = mp.find_resonance_in_window(f0p, S0p[:, 0, 0], 2.30, 2.60)
    b0p_ff_raw = run_rfpro_job({
        "cell": "B0_base_probe",
        "analysis_name": "Mom_B0_base_probe_ff",
        "summary_filename": "B0_base_probe_ff_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(B0_DIR),
        "s_filename": "B0_base_probe_ff.s1p",
        "ports": [P1_PROBE_PORT],
        "feed_type": "Direct",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": 20,
        "sweep_mode": "single_only",
        "farfield_freqs_ghz": [round(r_b0p["f0_ghz"], 4)],
        "ff_res_deg": 2,
        "pol_axis": "y",
    })
    k0 = list(b0p_ff_raw["farfield_results"].keys())[0]
    ff_b0p = dict(b0p_ff_raw["farfield_results"][k0])
    ff_b0p.update(mp.extract_pattern_metrics(ff_b0p["E_csv"], ff_b0p["H_csv"]))
    b0p_metrics = {
        "y_p_mm": locked_yp0,
        "r_probe_mm": R_PROBE,
        "r_antipad_mm": R_ANTIPAD,
        "f0": r_b0p,
        "ff_f0": ff_b0p,
        "cal_trials": b0p_cals,
    }
    (B0_DIR / "B0_probe_metrics.json").write_text(json.dumps(b0p_metrics, indent=2), encoding="utf-8")
    b0p_bw = float(r_b0p["bw_10db_mhz"])
    target_bw = 2.0 * b0p_bw
    print(f"==> LOCKED B0_base_probe: y_p={locked_yp0:.2f}, f0={r_b0p['f0_ghz']:.4f}, S11={r_b0p['s11_min_db']:.2f} dB, BW={b0p_bw:.2f} MHz, G_real={ff_b0p['realized_gain_broadside_dBi']:.2f} dBi", flush=True)

    # ==================================================================
    # PART B: B1_slot_bw_probe (Sze & Wong 2000 WITHOUT inset reactance!)
    # ==================================================================
    print("\n=== PART B: B1_slot_bw_probe Stage 1 (8 runs) ===", flush=True)
    trials = []
    stage1_specs = [
        # Regime B: shorter l1 (l1+l2 ~ 44.5-46.0 mm) + wide U-slot
        ("s1_B_l1_8p0_ypm3", {"ra_margin": 1.0, "w_ra": 0.8, "l1": 8.0, "l2": 36.5, "y_top": 18.5, "l3": 9.0, "l4": 10.0, "w_in": 6.0, "l5": 16.0, "w_u": 1.0, "y_p": -3.0}),
        ("s1_B_l1_8p8_ypm5", {"ra_margin": 1.0, "w_ra": 0.8, "l1": 8.8, "l2": 36.5, "y_top": 18.5, "l3": 9.0, "l4": 10.0, "w_in": 6.0, "l5": 16.0, "w_u": 1.0, "y_p": -5.0}),
        ("s1_B_l1_9p5_ypm5", {"ra_margin": 1.0, "w_ra": 1.0, "l1": 9.5, "l2": 36.5, "y_top": 18.5, "l3": 8.5, "l4": 11.0, "w_in": 7.0, "l5": 18.0, "w_u": 1.0, "y_p": -5.0}),
        ("s1_B_l1_8p8_ypm7", {"ra_margin": 1.0, "w_ra": 0.8, "l1": 8.8, "l2": 36.5, "y_top": 18.5, "l3": 9.0, "l4": 10.0, "w_in": 6.0, "l5": 16.0, "w_u": 1.0, "y_p": -7.0}),
        ("s1_B_l1_9p5_w0p6_ypm3", {"ra_margin": 1.0, "w_ra": 0.6, "l1": 9.5, "l2": 36.5, "y_top": 18.5, "l3": 8.5, "l4": 10.5, "w_in": 6.0, "l5": 16.0, "w_u": 0.8, "y_p": -3.0}),
        ("s1_B_l1_8p0_l5_18_ypm5", {"ra_margin": 1.0, "w_ra": 0.8, "l1": 8.0, "l2": 36.5, "y_top": 19.0, "l3": 8.0, "l4": 11.5, "w_in": 7.0, "l5": 18.0, "w_u": 1.0, "y_p": -5.0}),
        # Regime A: A3-like long l1 leaving narrow center bottom bridge + shorter l2
        ("s1_A_l1_19p5_l2_26p5_ypm3", {"ra_margin": 1.0, "w_ra": 1.0, "l1": 19.5, "l2": 26.5, "y_top": 18.5, "l3": 9.0, "l4": 10.0, "w_in": 6.0, "l5": 16.0, "w_u": 1.0, "y_p": -3.0}),
        ("s1_A_l1_20p5_l2_25p5_ypm5", {"ra_margin": 1.0, "w_ra": 1.0, "l1": 20.5, "l2": 25.5, "y_top": 18.5, "l3": 9.0, "l4": 10.0, "w_in": 6.0, "l5": 16.0, "w_u": 1.0, "y_p": -5.0}),
    ]

    def b1p_score(tr: dict) -> tuple:
        dm = tr["metrics"]
        bb = dm["best_band"]
        bw = bb["bw_mhz"]
        sad = dm["saddle_db"] if dm["saddle_db"] is not None else 0.0
        merged_ok = 1 if (len(dm["minima"]) == 2 and sad < -10.2 and bw >= target_bw) else 0
        near_ok = 1 if (len(dm["minima"]) == 2 and sad < -10.0) else 0
        close_sep = 1 if (dm["sep_mhz"] is not None and 25.0 <= dm["sep_mhz"] <= 110.0) else 0
        return (merged_ok, near_ok, round(bw, 2), close_sep, round(-sad, 2))

    for tag, p in stage1_specs:
        tr = run_b1p_trial(lib, tag, p, 2.20, 2.70)
        trials.append(tr)

    # Stage 2: Up to 8 targeted merge sweeps around best Stage 1 dual-mode candidate
    best_s1 = max(trials, key=b1p_score)
    bb_s1 = best_s1["metrics"]["best_band"]
    if bb_s1["bw_mhz"] < target_bw or (best_s1["metrics"]["saddle_db"] or 0.0) > -10.5:
        print(f"\n=== B1_slot_bw_probe Stage 2: Targeted Merge Around {best_s1['tag']} ===", flush=True)
        bp = dict(best_s1["params"])
        s2_updates = [
            ("s2_l1_m0p8", {"l1": round(bp["l1"] - 0.8, 2)}),
            ("s2_l1_p0p8", {"l1": round(bp["l1"] + 0.8, 2)}),
            ("s2_yp_p1p5", {"y_p": round(min(bp["y_p"] + 1.5, -2.0), 2)}),
            ("s2_yp_m1p5", {"y_p": round(max(bp["y_p"] - 1.5, -9.5), 2)}),
            ("s2_l4_p1p5", {"l4": round(bp["l4"] + 1.5, 2), "l3": round(bp["l3"] - 1.0, 2)}),
            ("s2_l4_m1p5", {"l4": round(bp["l4"] - 1.5, 2), "l3": round(bp["l3"] + 1.0, 2)}),
            ("s2_wra_0p5_ypm2", {"w_ra": 0.5, "y_p": -2.0}),
            ("s2_l2_m1p5_ypm3", {"l2": round(bp["l2"] - 1.5, 2), "y_p": -3.0}),
        ]
        for tag, upd in s2_updates:
            p = {**bp, **upd}
            # Ensure bridge below U-slot
            y0 = p["y_top"] - p["l4"] - p["l3"]
            if y0 <= p["y_p"] + R_ANTIPAD + 0.9:
                p["l3"] = round(p["y_top"] - p["l4"] - (p["y_p"] + R_ANTIPAD + 1.1), 2)
            tr = run_b1p_trial(lib, tag, p, 2.20, 2.70)
            trials.append(tr)
            dm = tr["metrics"]
            if len(dm["minima"]) == 2 and (dm["saddle_db"] or 0.0) < -10.8 and dm["best_band"]["bw_mhz"] >= 75.0:
                print(f"  ==> Clean >=75 MHz merge found at {tag}!", flush=True)
                break

    winner = max(trials, key=b1p_score)
    locked_p = dict(winner["params"])
    print(f"\n==> B1_slot_bw_probe WINNER: {winner['tag']} | params={locked_p}", flush=True)

    # Canonical B1_slot_bw_probe
    patch_pts, cond_holes = build_b1_probe_cell(lib, "B1_slot_bw_probe", locked_p, save_geom=True)
    sp_sum = run_rfpro_job({
        "cell": "B1_slot_bw_probe",
        "analysis_name": "Mom_B1_slot_bw_probe_sp",
        "summary_filename": "B1_slot_bw_probe_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(B1_DIR),
        "s_filename": "B1_slot_bw_probe_sparam.s1p",
        "ports": [P1_PROBE_PORT],
        "feed_type": "Direct",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": 20,
        "sweep_mode": "adaptive",
        "f_start_ghz": 2.15,
        "f_stop_ghz": 2.75,
        "max_samples": 60,
        "farfield_freqs_ghz": [],
    })
    f_sp, S_sp, _ = mp.read_touchstone(sp_sum["s_file"])
    dm = find_dual_modes_and_bw(f_sp, S_sp[:, 0, 0], 2.15, 2.75)
    bb = dm["best_band"]
    bw_factor = round(bb["bw_mhz"] / b0p_bw, 3) if b0p_bw > 0 else 0.0

    f_lo = bb["f_low_ghz"] or 2.40
    f_hi = bb["f_high_ghz"] or 2.48
    f_c = bb["f_c_ghz"] or (0.5 * (f_lo + f_hi))
    in_mins = [m for m in dm["all_minima"] if (f_lo - 0.02) <= m["f_ghz"] <= (f_hi + 0.02)]
    if len(in_mins) >= 2:
        top2 = sorted(sorted(in_mins, key=lambda m: m["s11_db"])[:2], key=lambda m: m["f_ghz"])
        f_m1, f_m2 = top2[0]["f_ghz"], top2[1]["f_ghz"]
    else:
        f_m1 = f_lo + 0.25 * (f_hi - f_lo)
        f_m2 = f_hi - 0.25 * (f_hi - f_lo)

    ff_plan = [
        ("f_low", round(f_lo, 4)),
        ("f_TM01", round(f_m1, 4)),
        ("f_c", round(f_c, 4)),
        ("f_TM0delta", round(f_m2, 4)),
        ("f_high", round(f_hi, 4)),
    ]
    ff_res = {}
    ff_raws = {}
    for lbl, fq in ff_plan:
        raw = run_rfpro_job({
            "cell": "B1_slot_bw_probe",
            "analysis_name": f"Mom_B1p_ff_{lbl}",
            "summary_filename": f"B1_slot_bw_probe_ff_{lbl}_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(B1_DIR),
            "s_filename": f"B1_slot_bw_probe_ff_{lbl}.s1p",
            "ports": [P1_PROBE_PORT],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [fq],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
        k0 = list(raw["farfield_results"].keys())[0]
        info = dict(raw["farfield_results"][k0])
        info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
        ff_res[lbl] = info
        ff_raws[lbl] = raw

    j_stats = {}
    for lbl, fq, out_png in [
        ("f_TM01", ff_res["f_TM01"]["freq_ghz"], FIG_CURR / "B1_slot_bw_probe_Jsurf_TM01.png"),
        ("f_TM0delta", ff_res["f_TM0delta"]["freq_ghz"], FIG_CURR / "B1_slot_bw_probe_Jsurf_TM0delta.png"),
    ]:
        wd = Path(ff_raws[lbl]["sim_work_dir"])
        mesh = mcp.parse_mom_msh(wd / "proj.msh")
        actual_f, bc, _ = mcp.load_msf_branch_currents(wd / "proj.msf", fq, {1: 1.0})
        _, jm = mcp.compute_cell_jsurf(mesh, bc)
        bvals = np.array([jm[c] for c in mesh["cells"] if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5 and abs(mesh["centroids"][c][0]*1e3) < 22.0 and abs(mesh["centroids"][c][1]*1e3) < 18.0])
        vmax_b = float(np.percentile(bvals, 96.0)) if len(bvals) > 10 else None
        st = mcp.plot_jsurf_map(mesh, jm, out_png, title=f"B1_slot_bw_probe |J_surf| @ {lbl} = {fq:.3f} GHz", vmax=vmax_b, xlim_mm=(-28, 28), ylim_mm=(-24, 24), overlay_outline_polys_mm=[patch_pts, *cond_holes])
        st["actual_freq_ghz"] = round(actual_f, 5)
        j_stats[lbl] = st

    # Plot B1_probe_s11_and_patterns.png
    fig = plt.figure(figsize=(12.2, 8.6), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 1.1])
    ax_s = fig.add_subplot(gs[0, :])
    ax_s.plot(f0p / 1e9, mp.s_db(S0p[:, 0, 0]), color="#7f8c8d", linestyle="--", lw=1.7, label=f"B0_base_probe (BW={b0p_bw:.1f} MHz [{r_b0p['bw_10db_pct']:.2f}%])")
    ax_s.plot(f_sp / 1e9, mp.s_db(S_sp[:, 0, 0]), color="#1f77b4", lw=2.1, label=f"B1_slot_bw_probe (BW={bb['bw_mhz']:.1f} MHz [{bb['bw_pct']:.2f}%] = {bw_factor:.2f}×)")
    ax_s.axhline(-10.0, color="#444", linestyle=":", lw=1.0)
    if bb["f_low_ghz"] and bb["f_high_ghz"]:
        ax_s.axvspan(bb["f_low_ghz"], bb["f_high_ghz"], color="#1f77b4", alpha=0.12, label=f"Merged -10 dB band ({bb['f_low_ghz']*1e3:.0f}–{bb['f_high_ghz']*1e3:.0f} MHz)")
    ax_s.set_xlim(2.15, 2.75); ax_s.set_ylim(-35, 0.5)
    ax_s.set_xlabel("Frequency (GHz)"); ax_s.set_ylabel("|S11| (dB)")
    ax_s.set_title("B1_slot_bw_probe vs. B0_base_probe (Coaxial Probe Eliminates Inset Reactance)", fontsize=11.0, fontweight="bold")
    ax_s.grid(True, linestyle=":", alpha=0.6); ax_s.legend(fontsize=8.2, loc="lower right")

    for col_i, (lbl, tlbl) in enumerate([("f_TM01", f"TM₀₁ @ {ff_res['f_TM01']['freq_ghz']:.3f} GHz"), ("f_TM0delta", f"TM₀δ @ {ff_res['f_TM0delta']['freq_ghz']:.3f} GHz")]):
        ax_p = fig.add_subplot(gs[1, col_i], projection="polar")
        ax_p.set_theta_zero_location("N"); ax_p.set_theta_direction(-1)
        de_df = pd.read_csv(ff_res[lbl]["E_csv"])
        dh_df = pd.read_csv(ff_res[lbl]["H_csv"])
        ax_p.plot(np.deg2rad(de_df["theta_deg"]), np.maximum(de_df["gain_copol_dBi"], -35.0), color="#1f77b4", lw=1.9, label="E-plane co")
        ax_p.plot(np.deg2rad(dh_df["theta_deg"]), np.maximum(dh_df["gain_copol_dBi"], -35.0), color="#d62728", ls="--", lw=1.8, label="H-plane co")
        ax_p.plot(np.deg2rad(dh_df["theta_deg"]), np.maximum(dh_df["gain_xpol_dBi"], -35.0), color="#d62728", ls=":", lw=1.1, label="H-plane xpol")
        ax_p.set_rlim(-35, 10); ax_p.set_yticks([-30, -20, -10, 0, 10])
        ax_p.set_title(tlbl, fontsize=10.3, fontweight="bold", pad=12)
        ax_p.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.6)
    plt.tight_layout()
    fig.savefig(FIG_B / "B1_probe_s11_and_patterns.png", bbox_inches="tight")
    plt.close(fig)

    g_vals = [ff_res[lbl]["realized_gain_broadside_dBi"] for lbl, _ in ff_plan]
    b1p_metrics = {
        "locked_params_mm": locked_p,
        "winner_tag": winner["tag"],
        "b0_probe_bw_mhz": b0p_bw,
        "dual_mode_summary": dm,
        "bw_enhancement_factor": bw_factor,
        "peak_realized_gain_dBi": round(max(g_vals), 3),
        "gain_variation_dB": round(max(g_vals) - min(g_vals), 3),
        "ff_results": ff_res,
        "surface_currents": j_stats,
        "trials": [{"tag": t["tag"], "params": t["params"], "minima": t["metrics"]["minima"], "saddle_db": t["metrics"]["saddle_db"], "bw_mhz": t["metrics"]["best_band"]["bw_mhz"]} for t in trials],
        "gate_b1_probe": {
            "continuous_merge_saddle_lt_m10dB": (dm["saddle_db"] is not None and dm["saddle_db"] < -10.0) if len(dm["minima"]) == 2 else (bb["bw_mhz"] >= target_bw),
            "bw_ge_2x_B0_probe": bw_factor >= 2.0,
            "omega_ok": all(abs(v["omega_check_sr"] - 12.5664) < 0.05 for v in ff_res.values()),
        },
    }
    (B1_DIR / "B1_probe_metrics.json").write_text(json.dumps(b1p_metrics, indent=2), encoding="utf-8")

    print("\n================ B1_slot_bw_probe SUMMARY ================", flush=True)
    print(f"Winner={winner['tag']} | BW={bb['bw_mhz']:.2f} MHz ({bb['bw_pct']:.2f}%) = {bw_factor:.2f}x B0_probe | saddle={dm['saddle_db']} dB | peak G={max(g_vals):.2f} dBi", flush=True)
    print(json.dumps(b1p_metrics["gate_b1_probe"], indent=2), flush=True)


if __name__ == "__main__":
    main()
