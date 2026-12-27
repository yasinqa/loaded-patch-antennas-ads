"""Phase 6B-1: Track B1 — Slot-Loaded Bandwidth Enhancement on B0_base (Sze & Wong 2000).

90-degree rotated Sze & Wong right-angle slots + modified U-slot on exact locked
B0_base outer footprint (W=48.40, L=40.97, RT/duroid 5880 h=1.575 mm, 90x90 mm
finite cond2, W_f=4.80 mm inset TML feed).

STRICT FIX 1 orientation (rotated 90 deg because resonant current is along y):
  - Modified U-slot is OPEN-ENDED at the bottom tips (y0, facing patch center /
    inset feed) with NO connecting bar at the bottom.
  - Closed by horizontal bar (w_u) at the TOP outer radiating edge (y_top).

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

import ads_layout_utils as alu
import metrics_and_plots as mp
import mom_current_plotter as mcp
from keysight.ads import de
from keysight.ads.de.db import LayerId

WRK_PATH = ROOT / "ads_workspaces" / "TrackB_Unified245_wrk"
LIB_NAME = "TrackB_lib"
SUBST_FILE = "rt5880_1p575mm.subst"
B0_DIR = ROOT / "data" / "track_b" / "B0_base"
DATA_DIR = ROOT / "data" / "track_b" / "B1_slot_bw"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

GND_SIZE = 90.0
Pt = tuple[float, float]


def b1_right_angle_slot_pair_pts(
    W: float,
    L: float,
    ra_margin: float,
    l1: float,
    l2: float,
    w_ra: float,
) -> tuple[list[Pt], list[Pt]]:
    """Return (left_L_pts, right_L_pts) CCW 6-vertex polygons rotated 90 deg from A3."""
    x_outer = W / 2.0 - ra_margin
    y_bot = -L / 2.0 + ra_margin
    x_in = x_outer - l1
    y_top_ra = y_bot + l2
    assert x_in > 4.40, f"Right-angle slot x_in={x_in:.2f} too close to inset (need > 4.40 mm)"
    assert y_top_ra < L / 2.0 - 0.8, f"Right-angle slot y_top_ra={y_top_ra:.2f} too close to top edge"
    assert w_ra > 0.0 and l1 > w_ra and l2 > w_ra

    right_pts = [
        (x_in, y_bot),
        (x_outer, y_bot),
        (x_outer, y_top_ra),
        (x_outer - w_ra, y_top_ra),
        (x_outer - w_ra, y_bot + w_ra),
        (x_in, y_bot + w_ra),
    ]
    # Mirror across x=0 and reverse order to preserve CCW winding
    left_pts = [(-x, y) for x, y in reversed(right_pts)]
    return left_pts, right_pts


def b1_modified_u_slot_pts(
    y_top: float,
    l3: float,
    l4: float,
    w_in: float,
    l5: float,
    w_u: float,
    L: float,
    L_I: float,
) -> list[Pt]:
    """CCW 16-vertex modified U-slot rotated 90 deg (STRICT FIX 1 orientation).

    CLOSED by horizontal bar (w_u) at TOP (y = y_top).
    OPEN-ENDED at bottom tips (y = y0), facing patch center / inset feed.
    """
    y4 = y_top
    y3 = y4 - w_u
    y2 = y4 - l4
    y1 = y2 - w_u
    y0 = y2 - l3
    x1o = w_in / 2.0
    x1i = x1o - w_u
    x2o = l5 / 2.0
    x2i = x2o - w_u
    assert 0.0 < x1i < x1o < x2i < x2o, f"Invalid U-slot widths: w_in={w_in}, l5={l5}, w_u={w_u}"
    assert y0 > -L / 2.0 + L_I + 2.0, (
        f"U-slot bottom y0={y0:.2f} too close to inset tip {-L/2 + L_I:.2f} (need >= 2.0 mm bridge)"
    )
    return [
        (+x1o, y0),
        (+x1o, y1),
        (+x2o, y1),
        (+x2o, y4),
        (-x2o, y4),
        (-x2o, y1),
        (-x1o, y1),
        (-x1o, y0),
        (-x1i, y0),
        (-x1i, y2),
        (-x2i, y2),
        (-x2i, y3),
        (+x2i, y3),
        (+x2i, y2),
        (+x1i, y2),
        (+x1i, y0),
    ]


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


def build_b1_cell(
    lib: de.Library, cell_name: str, geom: dict, params: dict, save_geom: bool = False
) -> tuple[list[Pt], list[list[Pt]]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    hl_g = GND_SIZE / 2.0
    y_port = -hl_g
    patch_pts = alu.inset_patch_pts(
        W=geom["W"], L=geom["L"], W_f=geom["W_f"],
        W_I=geom["g_i"], L_I=params["L_I"], y_port=y_port,
    )
    left_l, right_l = b1_right_angle_slot_pair_pts(
        W=geom["W"], L=geom["L"],
        ra_margin=params["ra_margin"], l1=params["l1"], l2=params["l2"], w_ra=params["w_ra"],
    )
    # Guard against ADS 2027 GenPolygonWithHoles.self_intersects(30.0) false-positive bug
    x_in_ra = geom["W"] / 2.0 - params["ra_margin"] - params["l1"]
    assert x_in_ra > params["l5"] / 2.0 + 0.5, (
        f"RA slot x_in={x_in_ra:.2f} collides/too close to U-slot x2o={params['l5']/2:.2f}"
    )
    l3_use = params["l3"]
    for nudge in [0.0, 0.05, -0.05, 0.1, -0.1]:
        u_pts = b1_modified_u_slot_pts(
            y_top=params["y_top"], l3=l3_use + nudge, l4=params["l4"],
            w_in=params["w_in"], l5=params["l5"], w_u=params["w_u"],
            L=geom["L"], L_I=params["L_I"],
        )
        pwh_chk = de.GenPolygonWithHoles(None, de.GenPolygon(list(patch_pts)), [de.GenPolygon(h) for h in [left_l, right_l, u_pts]])
        if not pwh_chk.self_intersects(30.0):
            break
    cond_holes = [left_l, right_l, u_pts]
    gnd_outer = alu.rect_pts(-hl_g, -hl_g, +hl_g, +hl_g)

    alu.add_polygon_with_holes_uu(design, cond, patch_pts, cond_holes)
    alu.add_polygon_uu(design, cond2, gnd_outer)

    alu.add_pin_dot(design, cond, "sig_p1", "P1_plus", 0.0, y_port, angle=270.0)
    alu.add_pin_dot(design, cond2, "gnd", "P1_minus", 0.0, y_port, angle=270.0)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)

    if save_geom:
        pins = [
            {"name": "P1_plus", "layer": "cond", "x": 0.0, "y": y_port, "polarity": "+"},
            {"name": "P1_minus", "layer": "cond2", "x": 0.0, "y": y_port, "polarity": "-"},
        ]
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_pts], gnd_outer, [], pins,
            title=f"{cell_name} (l1={params['l1']:.1f}, l2={params['l2']:.1f}, l4={params['l4']:.1f}, LI={params['L_I']:.2f})",
            zoom_box=(-26.0, 26.0, -23.0, 23.0),
            cond_holes=cond_holes,
        )
    return patch_pts, cond_holes


def find_dual_modes_and_bw(freqs_hz: np.ndarray, s11: np.ndarray, f_min: float = 2.00, f_max: float = 2.90) -> dict:
    """Detect TM01 & TM0delta local minima, inter-mode saddle, and strict contiguous -10 dB BW."""
    fg = freqs_hz / 1e9
    sdb = mp.s_db(s11)
    mask = (fg >= f_min) & (fg <= f_max)
    fg_w = fg[mask]
    s_w = sdb[mask]

    # Contiguous -10 dB bands
    below = s_w <= -10.0
    bands = []
    i = 0
    while i < len(below):
        if below[i]:
            j = i
            while j < len(below) and below[j]:
                j += 1
            if i > 0:
                fl = fg_w[i - 1] + (-10.0 - s_w[i - 1]) * (fg_w[i] - fg_w[i - 1]) / (s_w[i] - s_w[i - 1])
            else:
                fl = fg_w[i]
            if j < len(below):
                fh = fg_w[j - 1] + (-10.0 - s_w[j - 1]) * (fg_w[j] - fg_w[j - 1]) / (s_w[j] - s_w[j - 1])
            else:
                fh = fg_w[j - 1]
            fc = 0.5 * (fl + fh)
            bands.append({
                "f_low_ghz": round(float(fl), 6),
                "f_high_ghz": round(float(fh), 6),
                "f_c_ghz": round(float(fc), 6),
                "bw_mhz": round(float((fh - fl) * 1e3), 3),
                "bw_pct": round(float(100.0 * (fh - fl) / fc), 3),
                "s11_min_db": round(float(np.min(s_w[i:j])), 3),
            })
            i = j
        else:
            i += 1

    # Local minima separated by >= 12 MHz
    minima = []
    for k in range(2, len(s_w) - 2):
        if s_w[k] < s_w[k - 1] and s_w[k] < s_w[k + 1] and s_w[k] < -3.0:
            if not minima or abs(fg_w[k] - minima[-1]["f_ghz"]) > 0.012:
                minima.append({"f_ghz": round(float(fg_w[k]), 6), "s11_db": round(float(s_w[k]), 3), "idx": k})
            elif s_w[k] < minima[-1]["s11_db"]:
                minima[-1] = {"f_ghz": round(float(fg_w[k]), 6), "s11_db": round(float(s_w[k]), 3), "idx": k}

    minima_top = sorted(sorted(minima, key=lambda m: m["s11_db"])[:2], key=lambda m: m["f_ghz"])
    saddle_db = None
    f_saddle = None
    sep_mhz = None
    if len(minima_top) == 2:
        i1, i2 = minima_top[0]["idx"], minima_top[1]["idx"]
        i_sad = i1 + int(np.argmax(s_w[i1:i2 + 1]))
        saddle_db = round(float(s_w[i_sad]), 3)
        f_saddle = round(float(fg_w[i_sad]), 6)
        sep_mhz = round(float((minima_top[1]["f_ghz"] - minima_top[0]["f_ghz"]) * 1e3), 2)

    best_band = max(bands, key=lambda b: b["bw_mhz"]) if bands else {
        "f_low_ghz": None, "f_high_ghz": None, "f_c_ghz": None,
        "bw_mhz": 0.0, "bw_pct": 0.0, "s11_min_db": round(float(np.min(s_w)), 3),
    }

    return {
        "minima": [{k: v for k, v in m.items() if k != "idx"} for m in minima_top],
        "all_minima": [{k: v for k, v in m.items() if k != "idx"} for m in minima],
        "sep_mhz": sep_mhz,
        "saddle_db": saddle_db,
        "f_saddle_ghz": f_saddle,
        "best_band": best_band,
        "n_bands_10db": len(bands),
        "bands": bands,
    }


def run_trial(
    lib: de.Library, geom: dict, p1_port: dict, tag: str, params: dict,
    f_start: float = 2.00, f_stop: float = 2.90, cpw: int = 20, max_samples: int = 55,
) -> dict:
    cname = f"B1_try_{tag}"
    sum_p = DATA_DIR / f"{cname}_summary.json"
    s1p_p = DATA_DIR / f"{cname}.s1p"
    sig_p = DATA_DIR / f"{cname}_sig.json"
    sig = {"params": params, "f_start": f_start, "f_stop": f_stop}
    if sum_p.exists() and s1p_p.exists() and sig_p.exists() and json.loads(sig_p.read_text(encoding="utf-8")) == sig:
        csum = json.loads(sum_p.read_text(encoding="utf-8"))
    else:
        build_b1_cell(lib, cname, geom, params, save_geom=False)
        csum = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}",
            "summary_filename": f"{cname}_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cname}.s1p",
            "ports": [p1_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": cpw,
            "sweep_mode": "adaptive",
            "f_start_ghz": f_start,
            "f_stop_ghz": f_stop,
            "max_samples": max_samples,
            "farfield_freqs_ghz": [],
        })
        sig_p.write_text(json.dumps(sig, indent=2), encoding="utf-8")

    f, S, _ = mp.read_touchstone(csum["s_file"])
    dm = find_dual_modes_and_bw(f, S[:, 0, 0], f_start, f_stop)
    m_str = ", ".join(f"{m['f_ghz']:.4f} ({m['s11_db']:.1f})" for m in dm["minima"])
    print(
        f"  [B1 {tag}] minima=[{m_str}] | sep={dm['sep_mhz']} MHz, saddle={dm['saddle_db']} dB | "
        f"BW(-10dB)={dm['best_band']['bw_mhz']:.2f} MHz ({dm['best_band']['bw_pct']:.2f}%) | "
        f"rt={csum['sim_runtime_s']:.1f}s",
        flush=True,
    )
    return {"tag": tag, "params": params, "metrics": dm, "s1p": csum["s_file"], "runtime_s": csum["sim_runtime_s"]}


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    b0 = json.loads((B0_DIR / "B0_metrics.json").read_text(encoding="utf-8"))
    geom = b0["locked_geom_mm"]
    b0_f0 = float(b0["resonances"]["f0"]["f0_ghz"])
    b0_bw = float(b0["resonances"]["f0"]["bw_10db_mhz"])
    target_bw = 2.0 * b0_bw  # ~67.97 MHz

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)
    p1_port = {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}

    # ------------------------------------------------------------------
    # Stage 6: High-coupling narrow w_ra (0.50-0.60 mm) critical merge
    # ------------------------------------------------------------------
    print("=== B1 Stage 6: High-Coupling Narrow w_ra Sweep ===", flush=True)
    trials = []
    nom = {
        "ra_margin": 1.0, "w_ra": 0.55, "l1": 9.0, "l2": 36.5,
        "y_top": 18.5, "l3": 8.0, "l4": 11.0, "w_in": 7.0, "l5": 18.0, "w_u": 1.0,
        "L_I": 13.5,
    }

    def trial_score(tr: dict) -> tuple:
        dm = tr["metrics"]
        bb = dm["best_band"]
        bw = bb["bw_mhz"]
        sad = dm["saddle_db"] if dm["saddle_db"] is not None else 0.0
        merged_ok = 1 if (len(dm["minima"]) == 2 and sad < -10.2 and bw >= target_bw) else 0
        near_ok = 1 if (len(dm["minima"]) == 2 and sad < -10.0) else 0
        close_modes = 1 if (dm["sep_mhz"] is not None and 20.0 <= dm["sep_mhz"] <= 140.0) else 0
        centered_pen = -abs((bb["f_c_ghz"] or 2.45) - 2.45)
        return (merged_ok, near_ok, round(bw, 2), close_modes, round(-sad, 2), round(centered_pen, 3))

    def clamp_l3_bridge(p: dict) -> dict:
        p = dict(p)
        y0 = p["y_top"] - p["l4"] - p["l3"]
        y_ins = -geom["L"] / 2.0 + p["L_I"]
        if y0 <= y_ins + 2.0:
            p["l3"] = round(p["y_top"] - p["l4"] - (y_ins + 2.2), 2)
        return p

    stage6_grid = [
        ("s6_wra0p55_l1_8p8_li13p5", {"l1": 8.8}),
        ("s6_wra0p55_l1_9p2_li13p5", {"l1": 9.2}),
        ("s6_wra0p55_l1_9p6_li13p5", {"l1": 9.6}),
        ("s6_wra0p50_l1_9p2_li12p5", {"w_ra": 0.50, "l1": 9.2, "L_I": 12.5}),
        ("s6_wra0p50_l1_9p6_li14p5", {"w_ra": 0.50, "l1": 9.6, "L_I": 14.5}),
        ("s6_wra0p55_l1_9p0_l5_15_li13p5", {"l1": 9.0, "l5": 15.0, "w_in": 6.0, "l4": 9.5, "l3": 9.5, "L_I": 13.5}),
        ("s6_wra0p50_l1_9p4_m0p8_li13p0", {"ra_margin": 0.8, "w_ra": 0.50, "l1": 9.4, "l2": 37.0, "L_I": 13.0}),
        ("s6_wra0p60_l1_8p6_l2_37p0_li13p0", {"w_ra": 0.60, "l1": 8.6, "l2": 37.0, "L_I": 13.0}),
    ]
    for tag, upd in stage6_grid:
        p = clamp_l3_bridge({**nom, **upd})
        tr = run_trial(lib, geom, p1_port, tag, p, 2.15, 2.80)
        trials.append(tr)
        dm = tr["metrics"]
        if (
            len(dm["minima"]) == 2
            and dm["saddle_db"] is not None
            and dm["saddle_db"] < -11.0
            and dm["best_band"]["bw_mhz"] >= 75.0
            and abs((dm["best_band"]["f_c_ghz"] or 9.9) - 2.45) <= 0.12
        ):
            print(f"  ==> Early clean merge found at {tag}!", flush=True)
            break

    # ------------------------------------------------------------------
    # Stage 7: Fine local polish (+/-0.4 mm l1, +/-1.0 mm L_I)
    # ------------------------------------------------------------------
    best_s6 = max(trials, key=trial_score)
    bb_s6 = best_s6["metrics"]["best_band"]
    sad_s6 = best_s6["metrics"]["saddle_db"]
    if bb_s6["bw_mhz"] < target_bw or (sad_s6 is not None and sad_s6 > -10.5):
        print(f"\n=== B1 Stage 7: Fine Local Polish Around {best_s6['tag']} ===", flush=True)
        bp = best_s6["params"]
        s7_grid = [
            ("s7_l1_m0p4", {"l1": max(round(bp["l1"] - 0.4, 2), 6.0)}),
            ("s7_l1_p0p4", {"l1": min(round(bp["l1"] + 0.4, 2), 11.5)}),
            ("s7_li_m1p0", {"L_I": max(round(bp["L_I"] - 1.0, 2), 8.0)}),
            ("s7_li_p1p0", {"L_I": min(round(bp["L_I"] + 1.0, 2), 17.5)}),
        ]
        for tag, upd in s7_grid:
            p = clamp_l3_bridge({**bp, **upd})
            trials.append(run_trial(lib, geom, p1_port, tag, p, 2.15, 2.80))

    winner = max(trials, key=trial_score)
    locked_p = dict(winner["params"])
    print(f"\n==> B1 WINNER: {winner['tag']} | params={locked_p}", flush=True)

    # ------------------------------------------------------------------
    # Stage 3: Canonical B1_slot_bw rebuild, S-param & 5-pt standalone FF
    # ------------------------------------------------------------------
    sig_path = DATA_DIR / "B1_slot_bw_config_sig.json"
    old_sig = json.loads(sig_path.read_text(encoding="utf-8")) if sig_path.exists() else None
    if old_sig != locked_p:
        for stale in ["B1_slot_bw_summary.json", "B1_slot_bw_sparam.s1p"]:
            sp = DATA_DIR / stale
            if sp.exists():
                sp.unlink()
        for old_ff in DATA_DIR.glob("B1_slot_bw_ff_*.json"):
            old_ff.unlink()
        sig_path.write_text(json.dumps(locked_p, indent=2), encoding="utf-8")

    patch_pts, cond_holes = build_b1_cell(lib, "B1_slot_bw", geom, locked_p, save_geom=True)
    sp_sum_p = DATA_DIR / "B1_slot_bw_summary.json"
    if sp_sum_p.exists() and (DATA_DIR / "B1_slot_bw_sparam.s1p").exists():
        sp_sum = json.loads(sp_sum_p.read_text(encoding="utf-8"))
    else:
        sp_sum = run_rfpro_job({
            "cell": "B1_slot_bw",
            "analysis_name": "Mom_B1_slot_bw_sp",
            "summary_filename": "B1_slot_bw_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B1_slot_bw_sparam.s1p",
            "ports": [p1_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 2.05,
            "f_stop_ghz": 2.85,
            "max_samples": 60,
            "farfield_freqs_ghz": [],
        })

    f_sp, S_sp, _ = mp.read_touchstone(sp_sum["s_file"])
    dm = find_dual_modes_and_bw(f_sp, S_sp[:, 0, 0], 2.05, 2.85)
    bb = dm["best_band"]
    bw_factor = round(bb["bw_mhz"] / b0_bw, 3) if b0_bw > 0 else 0.0

    # Determine 5 FF frequencies strictly inside the -10 dB operating band
    f_lo = bb["f_low_ghz"] or 2.42
    f_hi = bb["f_high_ghz"] or 2.48
    f_c = bb["f_c_ghz"] or (0.5 * (f_lo + f_hi))
    in_band_mins = [
        m for m in dm["all_minima"]
        if (f_lo - 0.02) <= m["f_ghz"] <= (f_hi + 0.02)
    ]
    if len(in_band_mins) >= 2:
        in_band_mins_top = sorted(sorted(in_band_mins, key=lambda m: m["s11_db"])[:2], key=lambda m: m["f_ghz"])
        f_m1 = in_band_mins_top[0]["f_ghz"]
        f_m2 = in_band_mins_top[1]["f_ghz"]
    else:
        bw_ghz = max(f_hi - f_lo, 0.02)
        f_m1 = f_lo + 0.25 * bw_ghz
        f_m2 = f_hi - 0.25 * bw_ghz

    ff_plan = [
        ("f_low", round(f_lo, 4)),
        ("f_TM01", round(f_m1, 4)),
        ("f_c", round(f_c, 4)),
        ("f_TM0delta", round(f_m2, 4)),
        ("f_high", round(f_hi, 4)),
    ]
    ff_results = {}
    ff_raws = {}
    for lbl, fq in ff_plan:
        sp_json = DATA_DIR / f"B1_slot_bw_ff_{lbl}_summary.json"
        if sp_json.exists():
            raw = json.loads(sp_json.read_text(encoding="utf-8"))
        else:
            raw = run_rfpro_job({
                "cell": "B1_slot_bw",
                "analysis_name": f"Mom_B1_ff_{lbl}",
                "summary_filename": f"B1_slot_bw_ff_{lbl}_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"B1_slot_bw_ff_{lbl}.s1p",
                "ports": [p1_port],
                "feed_type": "TML",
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
        ff_results[lbl] = info
        ff_raws[lbl] = raw

    # Headless |J_surf| maps at TM01 and TM0delta
    j_stats = {}
    for lbl, fq, out_png in [
        ("f_TM01", ff_results["f_TM01"]["freq_ghz"], FIG_CURR / "B1_slot_bw_Jsurf_TM01.png"),
        ("f_TM0delta", ff_results["f_TM0delta"]["freq_ghz"], FIG_CURR / "B1_slot_bw_Jsurf_TM0delta.png"),
    ]:
        wd = Path(ff_raws[lbl]["sim_work_dir"])
        mesh = mcp.parse_mom_msh(wd / "proj.msh")
        actual_f, bc, _ = mcp.load_msf_branch_currents(wd / "proj.msf", fq, {1: 1.0})
        _, jm = mcp.compute_cell_jsurf(mesh, bc)
        bvals = np.array([
            jm[c] for c in mesh["cells"]
            if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
            and abs(mesh["centroids"][c][0] * 1e3) < 22.0
            and -18.0 < mesh["centroids"][c][1] * 1e3 < 18.0
        ])
        vmax_b = float(np.percentile(bvals, 96.0)) if len(bvals) > 10 else None
        st = mcp.plot_jsurf_map(
            mesh, jm, out_png,
            title=f"B1_slot_bw |J_surf| @ {lbl} = {fq:.3f} GHz",
            vmax=vmax_b, xlim_mm=(-28, 28), ylim_mm=(-24, 24),
            overlay_outline_polys_mm=[patch_pts, *cond_holes],
        )
        st["actual_freq_ghz"] = round(actual_f, 5)
        j_stats[lbl] = st

    # Plots
    # 1. B1_s11_vs_B0.png
    fb0, sb0, _ = mp.read_touchstone(B0_DIR / "B0_base_sparam.s1p")
    fig, ax = plt.subplots(figsize=(9.5, 5.0), dpi=150)
    ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#7f8c8d", linestyle="--", linewidth=1.7,
            label=f"B0_base (f₀={b0_f0:.3f} GHz, BW={b0_bw:.1f} MHz [{b0['resonances']['f0']['bw_10db_pct']:.2f}%])")
    ax.plot(f_sp / 1e9, mp.s_db(S_sp[:, 0, 0]), color="#1f77b4", linewidth=2.1,
            label=f"B1_slot_bw (BW={bb['bw_mhz']:.1f} MHz [{bb['bw_pct']:.2f}%] = {bw_factor:.2f}× B0)")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    if bb["f_low_ghz"] and bb["f_high_ghz"]:
        ax.axvspan(bb["f_low_ghz"], bb["f_high_ghz"], color="#1f77b4", alpha=0.10,
                   label=f"Continuous -10 dB band ({bb['f_low_ghz']*1e3:.0f}–{bb['f_high_ghz']*1e3:.0f} MHz)")
    ax.set_title(f"B1_slot_bw vs. B0_base (Sze & Wong 2000 Concept): |S11| & Bandwidth Enhancement", fontsize=11.0, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(2.10, 2.80)
    ax.set_ylim(-35, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.0)
    plt.tight_layout()
    fig.savefig(FIG_B / "B1_s11_vs_B0.png", bbox_inches="tight")
    plt.close(fig)

    # 2. B1_gain_and_patterns.png
    fig = plt.figure(figsize=(12.2, 8.6), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.85, 1.15])
    ax_g = fig.add_subplot(gs[0, :])
    g_freqs = [ff_results[lbl]["freq_ghz"] for lbl, _ in ff_plan]
    g_real = [ff_results[lbl]["realized_gain_broadside_dBi"] for lbl, _ in ff_plan]
    g_ieee = [ff_results[lbl]["ieee_gain_broadside_dBi"] for lbl, _ in ff_plan]
    ax_g.plot(g_freqs, g_real, "o-", color="#1f77b4", linewidth=2.0, markersize=7, label="Realized Gain G_real(0)")
    ax_g.plot(g_freqs, g_ieee, "s--", color="#2ca02c", linewidth=1.6, markersize=6, label="IEEE Gain G_ieee(0)")
    if bb["f_low_ghz"] and bb["f_high_ghz"]:
        ax_g.axvspan(bb["f_low_ghz"], bb["f_high_ghz"], color="#1f77b4", alpha=0.10, label="-10 dB operating BW")
    ax_g.axhline(float(b0.get("ff_f0_exact", b0["ff_f0"])["realized_gain_broadside_dBi"]), color="#7f8c8d", linestyle=":", linewidth=1.2, label="B0_base G_real(f₀) = 7.67 dBi")
    ax_g.set_xlabel("Frequency (GHz)")
    ax_g.set_ylabel("Broadside Gain (dBi)")
    ax_g.set_title("B1_slot_bw: Broadside Gain Across -10 dB Operating Bandwidth", fontsize=11.0, fontweight="bold")
    ax_g.set_ylim(min(min(g_real) - 1.5, 4.0), max(max(g_ieee) + 1.0, 8.5))
    ax_g.grid(True, linestyle=":", alpha=0.6)
    ax_g.legend(fontsize=8.2, loc="lower right")

    for col_i, (lbl, title_lbl) in enumerate([("f_TM01", f"TM₀₁ @ {ff_results['f_TM01']['freq_ghz']:.3f} GHz"), ("f_TM0delta", f"TM₀δ @ {ff_results['f_TM0delta']['freq_ghz']:.3f} GHz")]):
        ax_p = fig.add_subplot(gs[1, col_i], projection="polar")
        ax_p.set_theta_zero_location("N")
        ax_p.set_theta_direction(-1)
        de_df = pd.read_csv(ff_results[lbl]["E_csv"])
        dh_df = pd.read_csv(ff_results[lbl]["H_csv"])
        ax_p.plot(np.deg2rad(de_df["theta_deg"]), np.maximum(de_df["gain_copol_dBi"], -35.0), color="#1f77b4", linewidth=1.9, label="E-plane co")
        ax_p.plot(np.deg2rad(dh_df["theta_deg"]), np.maximum(dh_df["gain_copol_dBi"], -35.0), color="#d62728", linestyle="--", linewidth=1.8, label="H-plane co")
        ax_p.plot(np.deg2rad(dh_df["theta_deg"]), np.maximum(dh_df["gain_xpol_dBi"], -35.0), color="#d62728", linestyle=":", linewidth=1.1, label="H-plane xpol")
        ax_p.set_rlim(-35, 10)
        ax_p.set_yticks([-30, -20, -10, 0, 10])
        ax_p.set_title(title_lbl, fontsize=10.5, fontweight="bold", pad=12)
        ax_p.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.8)
    plt.tight_layout()
    fig.savefig(FIG_B / "B1_gain_and_patterns.png", bbox_inches="tight")
    plt.close(fig)

    peak_gain = max(g_real)
    gain_var = max(g_real) - min(g_real)
    metrics = {
        "locked_top_cu_outer_mm": {"W": geom["W"], "L": geom["L"], "W_f": geom["W_f"], "g_i": geom["g_i"]},
        "locked_params_mm": locked_p,
        "winner_tag": winner["tag"],
        "dual_mode_summary": dm,
        "b0_bw_10db_mhz": b0_bw,
        "bw_enhancement_factor": bw_factor,
        "peak_realized_gain_dBi": round(peak_gain, 3),
        "gain_variation_across_bw_dB": round(gain_var, 3),
        "ff_results": ff_results,
        "surface_currents": j_stats,
        "trials": [{"tag": t["tag"], "params": t["params"], "minima": t["metrics"]["minima"], "saddle_db": t["metrics"]["saddle_db"], "bw_mhz": t["metrics"]["best_band"]["bw_mhz"], "f_c_ghz": t["metrics"]["best_band"]["f_c_ghz"]} for t in trials],
        "gate_6b_b1": {
            "continuous_merge_saddle_lt_m10dB": (dm["saddle_db"] is not None and dm["saddle_db"] < -10.0) if len(dm["minima"]) == 2 else (bb["bw_mhz"] >= target_bw),
            "bw_ge_2x_B0": bw_factor >= 2.0,
            "omega_ok": all(abs(v["omega_check_sr"] - 12.5664) < 0.05 for v in ff_results.values()),
            "broadside_positive_gain": all(v["realized_gain_broadside_dBi"] > 4.0 for v in ff_results.values()),
        },
    }
    (DATA_DIR / "B1_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 6B — B1_slot_bw SUMMARY ================", flush=True)
    print(f"Winner={winner['tag']} | params={locked_p}", flush=True)
    print(f"BW(-10dB)={bb['bw_mhz']:.2f} MHz ({bb['bw_pct']:.2f}%) = {bw_factor:.2f}x B0 | saddle={dm['saddle_db']} dB | f_c={bb['f_c_ghz']}", flush=True)
    print(f"Gain across BW: peak={peak_gain:.2f} dBi, var={gain_var:.2f} dB", flush=True)
    print(json.dumps(metrics["gate_6b_b1"], indent=2), flush=True)


if __name__ == "__main__":
    main()
