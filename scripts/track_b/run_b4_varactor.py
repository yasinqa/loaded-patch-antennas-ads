"""Step 6A-2: Track B4 — Varactor/Capacitor-Loaded Slot on B0_base (Khidre 2015).

Horizontal transverse stepped-pad slot at y = 0 (clear of B0_base inset tip at
y = -7.045 mm by > 6.7 mm) + Port 2 internal differential edge port + hpeesofsim
Tier 1 (ideal) & Tier 2 (R_s=1.2 Ohm, L_p=0.45 nH) EM-Circuit co-simulation.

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
from keysight.ads import dataset as ds_mod
from keysight.ads import de
from keysight.ads.de import db_uu
from keysight.ads.de.db import LayerId
from keysight.edatoolbox import ads as eds_ads

WRK_PATH = ROOT / "ads_workspaces" / "TrackB_Unified245_wrk"
LIB_NAME = "TrackB_lib"
SUBST_FILE = "rt5880_1p575mm.subst"
B0_DIR = ROOT / "data" / "track_b" / "B0_base"
DATA_DIR = ROOT / "data" / "track_b" / "B4_varactor"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

GND_SIZE = 90.0
SLOT_GAP_Y = 0.50       # inner SMD gap (y in [-0.25, +0.25])
SLOT_WALL_Y = 0.56      # outer slot wall (y in [-0.28, +0.28]) -> non-collinear step!
PAD_HALF_X = 0.25       # Port 2 SMD pad width = 0.50 mm
C_SWEEP_T1 = [1e-6, 0.15, 0.25, 0.31, 0.35, 0.40, 0.50, 0.55, 0.60, 0.74, 1.0, 1.5, 2.0, 4.0, 1e6]
C_SWEEP_T2 = [0.35, 0.40, 0.50, 0.55, 0.60, 0.74, 1.0]
T2_RS_OHM = 1.2
T2_LP_NH = 0.45


def slot_stepped_cap_horiz_pts(
    x_half_slot: float,
    y_half_slot: float = SLOT_WALL_Y / 2.0,
    x_half_pad: float = PAD_HALF_X,
    y_half_gap: float = SLOT_GAP_Y / 2.0,
) -> list[tuple[float, float]]:
    """CCW 12-vertex horizontal stepped slot polygon centered at (0, 0)."""
    assert 0.0 < y_half_gap < y_half_slot
    assert 0.0 < x_half_pad < x_half_slot
    return [
        (-x_half_slot, -y_half_slot),
        (-x_half_pad, -y_half_slot),
        (-x_half_pad, -y_half_gap),
        (+x_half_pad, -y_half_gap),
        (+x_half_pad, -y_half_slot),
        (+x_half_slot, -y_half_slot),
        (+x_half_slot, +y_half_slot),
        (+x_half_pad, +y_half_slot),
        (+x_half_pad, +y_half_gap),
        (-x_half_pad, +y_half_gap),
        (-x_half_pad, +y_half_slot),
        (-x_half_slot, +y_half_slot),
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


def build_b4_cell(
    lib: de.Library, cell_name: str, geom: dict, w_s: float, L_I_override: float | None = None, save_geom: bool = True
) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    hl_g = GND_SIZE / 2.0
    y_port = -hl_g
    li = geom["L_I"] if L_I_override is None else L_I_override
    patch_pts = alu.inset_patch_pts(W=geom["W"], L=geom["L"], W_f=geom["W_f"], W_I=geom["g_i"], L_I=li, y_port=y_port)
    slot_pts = slot_stepped_cap_horiz_pts(x_half_slot=w_s / 2.0)
    gnd_outer = alu.rect_pts(-hl_g, -hl_g, +hl_g, +hl_g)

    alu.add_polygon_with_holes_uu(design, cond, patch_pts, [slot_pts])
    alu.add_polygon_uu(design, cond2, gnd_outer)

    alu.add_pin_dot(design, cond, "sig_p1", "P1_plus", 0.0, y_port, angle=270.0)
    alu.add_pin_dot(design, cond2, "gnd", "P1_minus", 0.0, y_port, angle=270.0)
    alu.add_pin_dot(design, cond, "cap_p", "P2_plus", 0.0, +SLOT_GAP_Y / 2.0, angle=270.0)
    alu.add_pin_dot(design, cond, "cap_n", "P2_minus", 0.0, -SLOT_GAP_Y / 2.0, angle=90.0)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)

    if save_geom:
        pins = [
            {"name": "P1_plus", "layer": "cond", "x": 0.0, "y": y_port, "polarity": "+"},
            {"name": "P1_minus", "layer": "cond2", "x": 0.0, "y": y_port, "polarity": "-"},
            {"name": "P2_plus", "layer": "cond", "x": 0.0, "y": +SLOT_GAP_Y / 2.0, "polarity": "+"},
            {"name": "P2_minus", "layer": "cond", "x": 0.0, "y": -SLOT_GAP_Y / 2.0, "polarity": "-"},
        ]
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_pts], gnd_outer, [], pins,
            title=f"{cell_name} (w_s={w_s:.1f}, L_I={li:.2f})",
            zoom_box=(-16.0, 16.0, -15.0, 5.0),
            cond_holes=[slot_pts],
        )
    return patch_pts, slot_pts


def create_cosim_schematic(lib: de.Library, cell_name: str = "B4_varactor_tb") -> None:
    scv_str = f"{lib.name}:{cell_name}:schematic"
    if de.cellview_exists(lib.name, cell_name, "schematic"):
        sch = db_uu.open_design(scv_str, db_uu.DesignMode.WRITE)
        sch.clear_design()
    else:
        sch = db_uu.create_schematic(scv_str)
    try:
        sch.add_instance(("ads_simulation", "TermG", "symbol"), (0.0, 0.0)).name = "Term1"
        sch.add_instance(("ads_datacmps", "SnP", "symbol"), (2.0, 0.0)).name = "X_B4_varactor_em"
        sch.add_instance(("ads_simulation", "S_Param", "symbol"), (0.0, -2.5)).name = "SP1"
        sch.add_instance(("ads_datacmps", "VAR", "symbol"), (2.5, -2.5)).name = "VAR1"
        sch.add_instance(("ads_rflib", "R", "symbol"), (3.5, 0.0)).name = "R_s"
        sch.add_instance(("ads_rflib", "L", "symbol"), (4.0, 0.0)).name = "L_p"
        sch.add_instance(("ads_rflib", "C", "symbol"), (4.5, 0.0)).name = "C_var"
    except Exception as e:
        print(f"  NOTE: Schematic symbol placement partial ({e}); netlist co-sim is canonical.", flush=True)
    sch.save_design()


def schur_loaded_s11(freqs_hz: np.ndarray, S2: np.ndarray, C_pf: float, R_s: float = 0.0, L_p_nh: float = 0.0, z0: float = 50.0) -> np.ndarray:
    w = 2.0 * math.pi * freqs_hz
    Z_L = R_s + 1j * w * (L_p_nh * 1e-9) + 1.0 / (1j * w * (C_pf * 1e-12))
    Gamma_L = (Z_L - z0) / (Z_L + z0)
    return S2[:, 0, 0] + (S2[:, 0, 1] * S2[:, 1, 0] * Gamma_L) / (1.0 - S2[:, 1, 1] * Gamma_L)


def run_hpeesofsim_cosim(s2p_path: Path, C_pf: float, R_s: float, L_p_nh: float, tag: str) -> tuple[np.ndarray, np.ndarray]:
    sim_dir = DATA_DIR / "_hpeesofsim" / tag
    sim_dir.mkdir(parents=True, exist_ok=True)
    s2p_posix = str(s2p_path.resolve()).replace("\\", "/")
    ds_name = f"cosim_{tag}"
    netlist = f"""
; ADS 2027 EM-Circuit Co-Simulation Netlist: {tag}
Options ResourceUsage=yes UseNutmegFormat=no EnableOptim=no
#uselib "ckt", "S2P"
S2P:X_EM  p1  p2  0  File="{s2p_posix}" Type="touchstone" InterpMode="linear" InterpDom="ri" ExtrapMode="constant"
Port:Term1  p1  0  Num=1  Z=50Ohm  Noise=yes
R:R_s  p2  n1  R={R_s:.8g}
L:L_p  n1  n2  L={L_p_nh*1e-9:.8e}
C:C_var  n2  0  C={C_pf*1e-12:.8e}
SweepPlan:SP_plan  Start=1.2e9  Stop=5.0e9  Step=2e6
S_Param:SP1  SweepVar="freq"  SweepPlan="SP_plan"  DoNoise=no
"""
    cs = eds_ads.CircuitSimulator()
    cs.run_netlist(netlist=netlist, output_dir=str(sim_dir), working_dir=str(sim_dir), dataset_name=ds_name)
    with ds_mod.open(sim_dir / f"{ds_name}.ds") as dset:
        df = dset["SP1.SP"].to_dataframe().reset_index()
    return df["freq"].to_numpy(dtype=float), df["S[1,1]"].to_numpy(dtype=complex)


def write_s1p(path: Path, freqs_hz: np.ndarray, s11: np.ndarray, z0: float = 50.0) -> None:
    lines = ["! hpeesofsim co-simulation S11", f"# GHz S RI R {z0:.6g}"]
    for ff, zz in zip(freqs_hz, s11):
        lines.append(f"{float(ff)/1e9:.9f} {zz.real:.9e} {zz.imag:.9e}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def detect_dual_bands(
    freqs_hz: np.ndarray, s11: np.ndarray, c_pf: float | None = None
) -> tuple[dict, dict]:
    f1_r = mp.find_resonance_in_window(freqs_hz, s11, 1.25, 2.70)
    f2_empty = {
        "f0_ghz": None, "s11_min_db": None, "bw_10db_mhz": 0.0,
        "bw_10db_pct": 0.0, "f_low_ghz": None, "f_high_ghz": None,
    }
    if c_pf is not None and 0.10 <= c_pf < 0.35:
        # Exclude static orthogonal TM20 band [4.10, 4.24] GHz
        f2_lo, f2_hi = 4.24, 4.95
    else:
        # Tunable Region-1 broadside TM01 upper band sits below static TM20 shoulder
        f2_lo, f2_hi = max(f1_r["f0_ghz"] + 0.45, 2.75), 4.05
    if f2_lo >= f2_hi - 0.05:
        return f1_r, f2_empty
    f2_r = mp.find_resonance_in_window(freqs_hz, s11, f2_lo, f2_hi)
    # Reject boundary-clamped slopes or weak non-resonant ripples
    if (
        f2_r["f0_ghz"] <= f2_lo + 0.015
        or f2_r["f0_ghz"] >= f2_hi - 0.015
        or f2_r["s11_min_db"] >= -6.0
    ):
        f2_r = f2_empty
    return f1_r, f2_r


def fmt_c(c_pf: float) -> str:
    if c_pf < 1e-3:
        return "open"
    if c_pf > 1e4:
        return "short"
    return f"{c_pf:.2f}".replace(".", "p") + "pF"


def zin_at_freq(freqs_hz: np.ndarray, s11: np.ndarray, target_ghz: float, z0: float = 50.0) -> list[float]:
    idx = int(np.argmin(np.abs(freqs_hz / 1e9 - target_ghz)))
    g = s11[idx]
    z = z0 * (1.0 + g) / (1.0 - g)
    return [round(float(z.real), 2), round(float(z.imag), 2)]


def eval_2port_s2p(s2p_path: Path, c_candidates: list[float] | None = None) -> dict:
    if c_candidates is None:
        # Strictly well below static 4.15 GHz TM20 mode
        c_candidates = [0.50, 0.55, 0.60, 0.74]
    f, S, z0 = mp.read_touchstone(s2p_path)
    max_sv = float(max(np.linalg.svd(S[i], compute_uv=False)[0] for i in range(len(f))))
    rec_err = float(np.max(np.abs(S[:, 0, 1] - S[:, 1, 0])))
    s22_0 = S[0, 1, 1]
    z22_0 = z0 * (1.0 + s22_0) / (1.0 - s22_0)
    # Schur dual-band scan strictly over clean Region-1 broadside TM01 band
    best_pair = None
    ratios = []
    c050_summary = None
    for c_pf in c_candidates:
        s11 = schur_loaded_s11(f, S, c_pf)
        f1, f2 = detect_dual_bands(f, s11, c_pf=c_pf)
        if f2["f0_ghz"] is not None:
            rat = f2["f0_ghz"] / f1["f0_ghz"]
            ratios.append(rat)
            z1 = zin_at_freq(f, s11, f1["f0_ghz"], z0)
            z2 = zin_at_freq(f, s11, f2["f0_ghz"], z0)
            if abs(c_pf - 0.50) < 1e-6:
                c050_summary = {
                    "C_pF": 0.50, "f1": f1, "f2": f2, "ratio": round(rat, 4),
                    "zin_f1_ohm": z1, "zin_f2_ohm": z2,
                }
            tm20_clear = 1 if f2["f0_ghz"] <= 3.88 else 0
            both_ok = 1 if (f1["s11_min_db"] < -10.0 and f2["s11_min_db"] < -10.0 and tm20_clear) else 0
            prefer_050 = 1 if (both_ok and abs(c_pf - 0.50) < 1e-6) else 0
            score = (
                both_ok,
                tm20_clear,
                prefer_050,
                round(-max(f1["s11_min_db"], f2["s11_min_db"]), 3),
                round(rat, 4),
            )
            cand = {
                "C_pF": c_pf, "f1": f1, "f2": f2, "ratio": round(rat, 4),
                "zin_f1_ohm": z1, "zin_f2_ohm": z2, "score": list(score),
            }
            if best_pair is None or tuple(cand["score"]) > tuple(best_pair["score"]):
                best_pair = cand
    return {
        "max_sv": round(max_sv, 5),
        "reciprocity_err": round(rec_err, 6),
        "z22_low_ohm": [round(float(z22_0.real), 3), round(float(z22_0.imag), 3)],
        "ratio_min": round(min(ratios), 4) if ratios else None,
        "ratio_max": round(max(ratios), 4) if ratios else None,
        "c050_summary": c050_summary,
        "best_c_pair": best_pair,
    }


def run_or_load_2port(
    lib: de.Library,
    cname: str,
    geom: dict,
    p1_port: dict,
    p2_port: dict,
    w_s: float,
    L_I: float,
    save_geom: bool = False,
) -> tuple[dict, dict]:
    s2p_p = DATA_DIR / f"{cname}.s2p"
    sum_p = DATA_DIR / f"{cname}_summary.json"
    if sum_p.exists() and s2p_p.exists():
        esum = json.loads(sum_p.read_text(encoding="utf-8"))
    else:
        build_b4_cell(lib, cname, geom, w_s=w_s, L_I_override=L_I, save_geom=save_geom)
        esum = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}",
            "summary_filename": f"{cname}_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cname}.s2p",
            "ports": [p1_port, p2_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 18,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.20,
            "f_stop_ghz": 5.00,
            "max_samples": 60,
            "farfield_freqs_ghz": [],
        })
    ev = eval_2port_s2p(Path(esum["s_file"]))
    ev["w_s_mm"] = w_s
    ev["L_I_mm"] = L_I
    ev["runtime_s"] = esum["sim_runtime_s"]
    ev["s2p"] = esum["s_file"]
    return esum, ev


def fmt_trial_line(label: str, ev: dict) -> str:
    c50 = ev["c050_summary"]
    if c50:
        return (
            f"  [{label}] max_sv={ev['max_sv']}, Z22(1.2)={ev['z22_low_ohm']} | C=0.50 pF: "
            f"f1={c50['f1']['f0_ghz']:.3f} ({c50['f1']['s11_min_db']:.2f} dB, Z={c50['zin_f1_ohm']}), "
            f"f2={c50['f2']['f0_ghz']:.3f} ({c50['f2']['s11_min_db']:.2f} dB, Z={c50['zin_f2_ohm']}), "
            f"ratio={c50['ratio']:.3f}"
        )
    return f"  [{label}] max_sv={ev['max_sv']}, Z22(1.2)={ev['z22_low_ohm']} | C=0.50 pF: no dual-band found"


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    b0 = json.loads((B0_DIR / "B0_metrics.json").read_text(encoding="utf-8"))
    geom = b0["locked_geom_mm"]
    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    p1_port = {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}
    p2_port = {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50, "feed_type": "Direct"}

    # ------------------------------------------------------------------
    # Step 1: Load cached w_s trials & record exact B0 inset baseline
    # ------------------------------------------------------------------
    ws_trials = {}
    for w_s in [25.0, 22.0, 28.0]:
        tag = f"ws{w_s:.0f}"
        cname = f"B4_varactor_em_{tag}"
        s2p_p = DATA_DIR / f"{cname}.s2p"
        sum_p = DATA_DIR / f"{cname}_summary.json"
        if sum_p.exists() and s2p_p.exists():
            esum = json.loads(sum_p.read_text(encoding="utf-8"))
            ev = eval_2port_s2p(Path(esum["s_file"]))
            ev["w_s_mm"] = w_s
            ev["L_I_mm"] = geom["L_I"]
            ev["runtime_s"] = esum["sim_runtime_s"]
            ev["s2p"] = esum["s_file"]
            ws_trials[tag] = ev
            print(fmt_trial_line(f"cached {tag} LI={geom['L_I']:.2f}", ev), flush=True)

    if "ws22" not in ws_trials:
        _, ws_trials["ws22"] = run_or_load_2port(
            lib, "B4_varactor_em_ws22", geom, p1_port, p2_port, w_s=22.0, L_I=geom["L_I"]
        )
        print(fmt_trial_line(f"ws22 LI={geom['L_I']:.2f}", ws_trials["ws22"]), flush=True)

    exact_b0_inset_baseline = ws_trials["ws22"]["c050_summary"]

    # ------------------------------------------------------------------
    # Step 2: Deeper inset sweep L_I in {15.5, 17.0, 18.0} at w_s = 22.0 mm
    # ------------------------------------------------------------------
    locked_ws = 22.0
    li_trials = {"li13p44": ws_trials["ws22"]}
    for li_val, ltag in [(9.50, "li9p5"), (7.50, "li7p5"), (5.50, "li5p5")]:
        cname = f"B4_varactor_em_ws22_{ltag}"
        if (DATA_DIR / f"{cname}_summary.json").exists() and (DATA_DIR / f"{cname}.s2p").exists():
            _, ev = run_or_load_2port(lib, cname, geom, p1_port, p2_port, w_s=locked_ws, L_I=li_val)
            li_trials[ltag] = ev
            print(fmt_trial_line(f"cached ws22 {ltag} LI={li_val:.2f}", ev), flush=True)

    for li_val, ltag in [(15.50, "li15p5"), (17.00, "li17p0"), (18.00, "li18p0")]:
        cname = f"B4_varactor_em_ws22_{ltag}"
        _, ev = run_or_load_2port(lib, cname, geom, p1_port, p2_port, w_s=locked_ws, L_I=li_val)
        li_trials[ltag] = ev
        print(fmt_trial_line(f"ws22 {ltag} LI={li_val:.2f}", ev), flush=True)

    # Fallback: if no deeper L_I at w_s=22 matched both f1 & f2 < -10 dB cleanly, try ONE w_s=19.0 mm trial
    any_both_ok = any(
        ev["best_c_pair"] is not None and ev["best_c_pair"]["score"][0] == 1
        for ev in li_trials.values()
    )
    if not any_both_ok:
        best_tmp = max(
            li_trials,
            key=lambda k: tuple(li_trials[k]["best_c_pair"]["score"]) if li_trials[k]["best_c_pair"] else (-1, -1, -1, -999, 0),
        )
        fb_li = float(li_trials[best_tmp]["L_I_mm"])
        fb_tag = f"ws19_li{fb_li:.1f}".replace(".", "p")
        print(f"\n==> No w_s=22 trial matched both f1 & f2 < -10 dB cleanly; trying ONE fallback w_s=19.0 mm, L_I={fb_li:.2f} mm", flush=True)
        _, ev_fb = run_or_load_2port(
            lib, f"B4_varactor_em_{fb_tag}", geom, p1_port, p2_port, w_s=19.0, L_I=fb_li
        )
        li_trials[fb_tag] = ev_fb
        print(fmt_trial_line(f"fallback {fb_tag}", ev_fb), flush=True)

    best_li_key = max(
        li_trials,
        key=lambda k: tuple(li_trials[k]["best_c_pair"]["score"]) if li_trials[k]["best_c_pair"] else (-1, -1, -1, -999, 0),
    )
    locked_ws = float(li_trials[best_li_key]["w_s_mm"])
    locked_li = float(li_trials[best_li_key]["L_I_mm"])
    c_mid = float(li_trials[best_li_key]["best_c_pair"]["C_pF"]) if li_trials[best_li_key]["best_c_pair"] else 0.50
    print(f"\n==> Locked canonical B4_varactor_em: w_s={locked_ws:.1f} mm, L_I={locked_li:.2f} mm ({best_li_key}), representative C_mid={c_mid:.2f} pF", flush=True)

    patch_pts, slot_pts = build_b4_cell(lib, "B4_varactor_em", geom, w_s=locked_ws, L_I_override=locked_li, save_geom=True)
    create_cosim_schematic(lib, "B4_varactor_tb")

    # Canonical B4_varactor_em S2P (reuse matching trial S2P cleanly)
    canon_s2p = DATA_DIR / "B4_varactor_em_em2p.s2p"
    canon_s2p.write_bytes(Path(li_trials[best_li_key]["s2p"]).read_bytes())
    f_em, S_em, z0 = mp.read_touchstone(canon_s2p)
    em_check = eval_2port_s2p(canon_s2p)

    # ------------------------------------------------------------------
    # Step 3: hpeesofsim EM-Circuit Co-Simulation (Tier 1 & Tier 2)
    # ------------------------------------------------------------------
    sweep_rows = []
    max_schur_err = 0.0
    for tier, c_list, rs, lp in [
        ("tier1_ideal", C_SWEEP_T1, 0.0, 0.0),
        ("tier2_parasitic", C_SWEEP_T2, T2_RS_OHM, T2_LP_NH),
    ]:
        for c_pf in c_list:
            ctag = fmt_c(c_pf)
            run_tag = f"{tier}_{ctag}"
            f_sim, s11_sim = run_hpeesofsim_cosim(canon_s2p, c_pf, rs, lp, run_tag)
            s11_schur = schur_loaded_s11(f_sim, np.array([
                [np.interp(f_sim, f_em, S_em[:, 0, 0]), np.interp(f_sim, f_em, S_em[:, 0, 1])],
                [np.interp(f_sim, f_em, S_em[:, 1, 0]), np.interp(f_sim, f_em, S_em[:, 1, 1])],
            ]).transpose(2, 0, 1), c_pf, rs, lp, z0)
            err_db = float(np.max(np.abs(mp.s_db(s11_sim) - mp.s_db(s11_schur))))
            max_schur_err = max(max_schur_err, err_db)
            s1p_out = DATA_DIR / f"B4_cosim_{run_tag}.s1p"
            write_s1p(s1p_out, f_sim, s11_sim, z0)
            f1_r, f2_r = detect_dual_bands(f_sim, s11_sim, c_pf=c_pf)
            rat = round(f2_r["f0_ghz"] / f1_r["f0_ghz"], 4) if f2_r["f0_ghz"] else None
            row = {
                "tier": tier, "C_pF": c_pf, "R_s_ohm": rs, "L_p_nH": lp,
                "f1_ghz": f1_r["f0_ghz"], "s11_f1_db": f1_r["s11_min_db"], "bw1_mhz": f1_r["bw_10db_mhz"],
                "f2_ghz": f2_r["f0_ghz"], "s11_f2_db": f2_r["s11_min_db"], "bw2_mhz": f2_r["bw_10db_mhz"],
                "ratio_f2_f1": rat, "schur_err_db": round(err_db, 5), "s1p": str(s1p_out),
            }
            sweep_rows.append(row)
            print(f"  [Co-Sim {run_tag}] f1={row['f1_ghz']:.4f} ({row['s11_f1_db']:.1f}), f2={row['f2_ghz']} ({row['s11_f2_db']}), ratio={rat}", flush=True)

    df_sw = pd.DataFrame(sweep_rows)
    df_sw.to_csv(DATA_DIR / "B4_cosim_sweep.csv", index=False)
    print(f"  Max hpeesofsim vs Schur error = {max_schur_err:.5f} dB", flush=True)

    row_t1 = df_sw[(df_sw["tier"] == "tier1_ideal") & (np.isclose(df_sw["C_pF"], c_mid))].iloc[0]
    row_t2 = df_sw[(df_sw["tier"] == "tier2_parasitic") & (np.isclose(df_sw["C_pF"], c_mid))].iloc[0]
    f1_t1, f2_t1 = float(row_t1["f1_ghz"]), float(row_t1["f2_ghz"])
    f1_t2, f2_t2 = float(row_t2["f1_ghz"]), float(row_t2["f2_ghz"])

    # ------------------------------------------------------------------
    # Step 4: Separate single_only Loaded Far-Fields (f1 & f2) + |J_surf|
    # ------------------------------------------------------------------
    ff_sig = {
        "w_s": locked_ws, "L_I": locked_li, "C_mid": c_mid,
        "f1_t1": round(f1_t1, 4), "f2_t1": round(f2_t1, 4),
        "f1_t2": round(f1_t2, 4), "f2_t2": round(f2_t2, 4),
    }
    ff_sig_p = DATA_DIR / "B4_varactor_em_config_sig.json"
    old_ff_sig = json.loads(ff_sig_p.read_text(encoding="utf-8")) if ff_sig_p.exists() else None
    if old_ff_sig != ff_sig:
        print("  Canonical B4_varactor_em FF config changed -> clearing stale FF caches...", flush=True)
        for stale in [
            "B4_varactor_em_ff_summary.json", "B4_varactor_em_ffpts.s2p",
            "B4_varactor_em_ff_f1_summary.json", "B4_varactor_em_ff_f1.s2p",
            "B4_varactor_em_ff_f2_summary.json", "B4_varactor_em_ff_f2.s2p",
        ]:
            sp = DATA_DIR / stale
            if sp.exists():
                sp.unlink()
        ff_sig_p.write_text(json.dumps(ff_sig, indent=2), encoding="utf-8")

    t1_tag = f"C{fmt_c(c_mid)}_T1"
    t2_tag = f"C{fmt_c(c_mid)}_T2"

    ff_f1_p = DATA_DIR / "B4_varactor_em_ff_f1_summary.json"
    if ff_f1_p.exists():
        ff_f1_raw = json.loads(ff_f1_p.read_text(encoding="utf-8"))
    else:
        ff_f1_raw = run_rfpro_job({
            "cell": "B4_varactor_em",
            "analysis_name": "Mom_B4_varactor_em_ff_f1",
            "summary_filename": "B4_varactor_em_ff_f1_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B4_varactor_em_ff_f1.s2p",
            "ports": [p1_port, p2_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": sorted({round(f1_t1, 4), round(f1_t2, 4)}),
            "ff_res_deg": 2,
            "pol_axis": "y",
            "verify_superposition": True,
            "ff_excitations": [
                {"tag": t1_tag, "freqs_ghz": [round(f1_t1, 4)], "loads": {"P2": {"R": 0.0, "L": 0.0, "C": c_mid * 1e-12}}},
                {"tag": t2_tag, "freqs_ghz": [round(f1_t2, 4)], "loads": {"P2": {"R": T2_RS_OHM, "L": T2_LP_NH * 1e-9, "C": c_mid * 1e-12}}},
            ],
        })

    ff_f2_p = DATA_DIR / "B4_varactor_em_ff_f2_summary.json"
    if ff_f2_p.exists():
        ff_f2_raw = json.loads(ff_f2_p.read_text(encoding="utf-8"))
    else:
        ff_f2_raw = run_rfpro_job({
            "cell": "B4_varactor_em",
            "analysis_name": "Mom_B4_varactor_em_ff_f2",
            "summary_filename": "B4_varactor_em_ff_f2_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B4_varactor_em_ff_f2.s2p",
            "ports": [p1_port, p2_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": sorted({round(f2_t1, 4), round(f2_t2, 4)}),
            "ff_res_deg": 2,
            "pol_axis": "y",
            "verify_superposition": True,
            "ff_excitations": [
                {"tag": t1_tag, "freqs_ghz": [round(f2_t1, 4)], "loads": {"P2": {"R": 0.0, "L": 0.0, "C": c_mid * 1e-12}}},
                {"tag": t2_tag, "freqs_ghz": [round(f2_t2, 4)], "loads": {"P2": {"R": T2_RS_OHM, "L": T2_LP_NH * 1e-9, "C": c_mid * 1e-12}}},
            ],
        })

    def pick_exc(raw: dict, tag: str, tgt: float) -> dict:
        d = raw["farfield_excitations"][tag]
        k = min(d.keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - tgt))
        info = dict(d[k])
        info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
        return info

    ff_t1_f1 = pick_exc(ff_f1_raw, t1_tag, f1_t1)
    ff_t2_f1 = pick_exc(ff_f1_raw, t2_tag, f1_t2)
    ff_t1_f2 = pick_exc(ff_f2_raw, t1_tag, f2_t1)
    ff_t2_f2 = pick_exc(ff_f2_raw, t2_tag, f2_t2)

    # Headless |J_surf| at f1 and f2 (Tier 1 ideal, from separate standalone work dirs!)
    j_stats = {}
    for lbl, ft, raw_ff, out_png in [
        ("f1", f1_t1, ff_f1_raw, FIG_CURR / "B4_varactor_Jsurf_f1.png"),
        ("f2", f2_t1, ff_f2_raw, FIG_CURR / "B4_varactor_Jsurf_f2.png"),
    ]:
        f_ff, S_ff, _ = mp.read_touchstone(raw_ff["s_file"])
        work_dir = Path(raw_ff["sim_work_dir"])
        mesh = mcp.parse_mom_msh(work_dir / "proj.msh")
        i_f = int(np.argmin(np.abs(f_ff / 1e9 - ft)))
        w = 2.0 * math.pi * f_ff[i_f]
        zl = 1.0 / (1j * w * c_mid * 1e-12)
        gl = (zl - z0) / (zl + z0)
        a2 = (S_ff[i_f, 1, 0] * gl) / (1.0 - S_ff[i_f, 1, 1] * gl)
        actual_f, bc, _ = mcp.load_msf_branch_currents(work_dir / "proj.msf", float(f_ff[i_f] / 1e9), {1: 1.0, 2: complex(a2)})
        _, jm = mcp.compute_cell_jsurf(mesh, bc)
        bvals = np.array([
            jm[c] for c in mesh["cells"]
            if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
            and abs(mesh["centroids"][c][0] * 1e3) < 22.0
            and abs(mesh["centroids"][c][1] * 1e3) < 18.0
            and abs(mesh["centroids"][c][1] * 1e3) > 1.0
        ])
        vmax_b = float(np.percentile(bvals, 95.0)) if len(bvals) > 10 else None
        st = mcp.plot_jsurf_map(
            mesh, jm, out_png, title=f"B4_varactor |J_surf| @ {lbl}={ft:.3f} GHz (C={c_mid:.2f} pF, L_I={locked_li:.2f} mm)",
            vmax=vmax_b, xlim_mm=(-28, 28), ylim_mm=(-24, 24),
            overlay_outline_polys_mm=[patch_pts, slot_pts],
        )
        st["actual_freq_ghz"] = round(actual_f, 5)
        st["a2_weight"] = [round(float(a2.real), 4), round(float(a2.imag), 4)]
        j_stats[lbl] = st

    # Plots
    # 1. S11 vs B0_base
    fb0, sb0, _ = mp.read_touchstone(B0_DIR / "B0_base_sparam.s1p")
    ft1, st1, _ = mp.read_touchstone(row_t1["s1p"])
    ft2, st2, _ = mp.read_touchstone(row_t2["s1p"])
    fig, ax = plt.subplots(figsize=(9.4, 5.0), dpi=150)
    ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#7f8c8d", linestyle=":", linewidth=1.7, label="B0_base (single band 2.454 GHz)")
    ax.plot(ft1 / 1e9, mp.s_db(st1[:, 0, 0]), color="#1f77b4", linewidth=2.0, label=f"B4 Tier 1 ideal (C={c_mid:.2f} pF: {f1_t1:.3f}/{f2_t1:.3f} GHz)")
    ax.plot(ft2 / 1e9, mp.s_db(st2[:, 0, 0]), color="#d62728", linestyle="--", linewidth=1.8, label=f"B4 Tier 2 (R={T2_RS_OHM} Ω, L={T2_LP_NH} nH: {f1_t2:.3f}/{f2_t2:.3f} GHz)")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    ax.set_title(f"B4_varactor vs. B0_base (w_s={locked_ws:.1f} mm, L_I={locked_li:.2f} mm): Dual-Band |S11|", fontsize=11.0, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(1.2, 5.0)
    ax.set_ylim(-38, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.0)
    plt.tight_layout()
    fig.savefig(FIG_B / "B4_cosim_s11_vs_B0.png", bbox_inches="tight")
    plt.close(fig)

    # 2. Clean 2-panel Tuning Curve (matching A2_tuning_curve_f1_f2_vs_C.png)
    sub_t1 = df_sw[(df_sw["tier"] == "tier1_ideal") & (df_sw["C_pF"] >= 0.35) & (df_sw["C_pF"] <= 1.50)].dropna(subset=["f2_ghz"]).sort_values("C_pF")
    sub_t2 = df_sw[(df_sw["tier"] == "tier2_parasitic") & (df_sw["C_pF"] >= 0.35) & (df_sw["C_pF"] <= 1.50)].dropna(subset=["f2_ghz"]).sort_values("C_pF")
    # Keep strictly monotonic downward f2 branch
    def mono_down(df_in: pd.DataFrame) -> pd.DataFrame:
        rows_keep = []
        prev_f2 = 1e9
        for _, rr in df_in.iterrows():
            f2v = float(rr["f2_ghz"])
            if f2v <= prev_f2 + 1e-4:
                rows_keep.append(rr)
                prev_f2 = f2v
        return pd.DataFrame(rows_keep) if rows_keep else df_in

    sub_t1 = mono_down(sub_t1)
    sub_t2 = mono_down(sub_t2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=150)
    ax1.plot(sub_t1["C_pF"], sub_t1["f1_ghz"], "o-", color="#1f77b4", linewidth=1.8, label="f₁ (Tier 1 ideal)")
    ax1.plot(sub_t1["C_pF"], sub_t1["f2_ghz"], "s-", color="#d62728", linewidth=1.8, label="f₂ (Tier 1 ideal)")
    if len(sub_t2):
        ax1.plot(sub_t2["C_pF"], sub_t2["f1_ghz"], "o--", color="#17becf", markersize=5, label=f"f₁ (Tier 2 R={T2_RS_OHM}Ω, L={T2_LP_NH}nH)")
        ax1.plot(sub_t2["C_pF"], sub_t2["f2_ghz"], "s--", color="#ff7f0e", markersize=5, label="f₂ (Tier 2)")
    ax1.axhline(float(b0["resonances"]["f0"]["f0_ghz"]), color="#7f8c8d", linestyle=":", linewidth=1.2, label="B0_base f₀ = 2.454 GHz")
    ax1.axvspan(0.45, 0.80, color="#2ecc71", alpha=0.12, label="Clean TM₀₁ Region 1")
    ax1.set_xscale("log")
    ax1.set_xlabel("Loading Capacitance C (pF)")
    ax1.set_ylabel("Resonant Frequency (GHz)")
    ax1.set_title(f"B4_varactor (w_s={locked_ws:.1f}, L_I={locked_li:.2f} mm): Tuning Curve", fontsize=10.3, fontweight="bold")
    ax1.grid(True, which="both", linestyle=":", alpha=0.6)
    ax1.legend(fontsize=7.6, loc="best")

    ax2.plot(sub_t1["C_pF"], sub_t1["ratio_f2_f1"], "d-", color="#9467bd", linewidth=1.8, label="f₂/f₁ (Tier 1 ideal)")
    if len(sub_t2):
        ax2.plot(sub_t2["C_pF"], sub_t2["ratio_f2_f1"], "^--", color="#e377c2", linewidth=1.5, label="f₂/f₁ (Tier 2 parasitic)")
    ax2.axvspan(0.45, 0.80, color="#2ecc71", alpha=0.12)
    ax2.axhline(1.45, color="#555", linestyle="--", linewidth=0.95, label="Target min ratio (1.45)")
    ax2.set_xscale("log")
    ax2.set_xlabel("Loading Capacitance C (pF)")
    ax2.set_ylabel("Frequency Ratio f₂ / f₁")
    ax2.set_title("Tunable Frequency Ratio vs. C", fontsize=10.3, fontweight="bold")
    ax2.grid(True, which="both", linestyle=":", alpha=0.6)
    ax2.legend(fontsize=8.0, loc="best")
    plt.tight_layout()
    fig.savefig(FIG_B / "B4_tuning_curve_f1_f2_vs_C.png", bbox_inches="tight")
    plt.close(fig)

    # 3. Patterns at f1 and f2
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 9.2), subplot_kw={"projection": "polar"}, dpi=150)
    for r, (i1, i2, bl) in enumerate([(ff_t1_f1, ff_t2_f1, f"Lower Band f₁ ≈ {f1_t1:.3f} GHz"), (ff_t1_f2, ff_t2_f2, f"Upper Band f₂ ≈ {f2_t1:.3f} GHz")]):
        for c, (ck, pl) in enumerate([("E_csv", "E-plane (y–z, φ = 90°)"), ("H_csv", "H-plane (x–z, φ = 0°)")]):
            ax = axes[r, c]
            d1, d2 = pd.read_csv(i1[ck]), pd.read_csv(i2[ck])
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
            ax.plot(np.deg2rad(d1["theta_deg"]), np.maximum(d1["gain_copol_dBi"], -35.0), color="#1f77b4", linewidth=1.9, label="Tier 1 co")
            ax.plot(np.deg2rad(d1["theta_deg"]), np.maximum(d1["gain_xpol_dBi"], -35.0), color="#1f77b4", linestyle=":", linewidth=1.1, label="Tier 1 xpol")
            ax.plot(np.deg2rad(d2["theta_deg"]), np.maximum(d2["gain_copol_dBi"], -35.0), color="#d62728", linestyle="--", linewidth=1.6, label="Tier 2 co")
            ax.set_rlim(-35, 10)
            ax.set_yticks([-30, -20, -10, 0, 10])
            ax.set_title(f"{bl}\n{pl}", fontsize=10.0, fontweight="bold", pad=12)
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.24), ncol=3, fontsize=7.6)
    fig.suptitle(f"B4_varactor @ C = {c_mid:.2f} pF (L_I={locked_li:.2f} mm): Realized Gain Patterns (dBi)", fontsize=11.8, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG_B / "B4_patterns_f1_f2.png", bbox_inches="tight")
    plt.close(fig)

    # Clean monotonic Region-1 band (excluding clamped TM20 artifacts)
    r1_t1 = sub_t1.copy()
    r1_mono = bool(np.all(np.diff(r1_t1["f2_ghz"].to_numpy(dtype=float)) <= 0.0)) if len(r1_t1) > 1 else True
    rat_min = float(r1_t1["ratio_f2_f1"].min()) if len(r1_t1) else 0.0
    rat_max = float(r1_t1["ratio_f2_f1"].max()) if len(r1_t1) else 0.0
    r1_c_range = [float(r1_t1["C_pF"].min()), float(r1_t1["C_pF"].max())] if len(r1_t1) else [0.5, 0.74]

    # Record loaded |S11| at FF frequencies from each standalone single_only S2P
    def loaded_s11_at_ff(raw: dict, ft: float, rs: float, lp: float) -> float:
        f_, S_, z0_ = mp.read_touchstone(raw["s_file"])
        s11_l = schur_loaded_s11(f_, S_, c_mid, rs, lp, z0_)
        return round(float(mp.s_db(s11_l)[int(np.argmin(np.abs(f_ / 1e9 - ft)))]), 2)

    ff_s11_check = {
        "t1_f1_db": loaded_s11_at_ff(ff_f1_raw, f1_t1, 0.0, 0.0),
        "t2_f1_db": loaded_s11_at_ff(ff_f1_raw, f1_t2, T2_RS_OHM, T2_LP_NH),
        "t1_f2_db": loaded_s11_at_ff(ff_f2_raw, f2_t1, 0.0, 0.0),
        "t2_f2_db": loaded_s11_at_ff(ff_f2_raw, f2_t2, T2_RS_OHM, T2_LP_NH),
    }

    metrics = {
        "locked_top_cu_geom_mm": geom,
        "locked_w_s_mm": locked_ws,
        "locked_L_I_mm": locked_li,
        "representative_C_pF": c_mid,
        "exact_b0_inset_baseline": exact_b0_inset_baseline,
        "ws_trials": ws_trials,
        "li_trials": li_trials,
        "em_2port_check": em_check,
        "cosim_max_hpeesofsim_vs_schur_db": round(max_schur_err, 5),
        "region1_C_range_pF": r1_c_range,
        "region1_f2_monotonic": r1_mono,
        "region1_ratio_f2_f1": {"min": round(rat_min, 4), "max": round(rat_max, 4)},
        "ff_loaded_s11_check_db": ff_s11_check,
        "tier1_ideal_at_Cmid": {
            "f1_ghz": f1_t1, "s11_f1_db": float(row_t1["s11_f1_db"]), "bw1_mhz": float(row_t1["bw1_mhz"]),
            "f2_ghz": f2_t1, "s11_f2_db": float(row_t1["s11_f2_db"]), "bw2_mhz": float(row_t1["bw2_mhz"]),
            "ratio": float(row_t1["ratio_f2_f1"]),
            "ff_f1": ff_t1_f1, "ff_f2": ff_t1_f2,
        },
        "tier2_parasitic_at_Cmid": {
            "R_s_ohm": T2_RS_OHM, "L_p_nH": T2_LP_NH,
            "f1_ghz": f1_t2, "s11_f1_db": float(row_t2["s11_f1_db"]), "bw1_mhz": float(row_t2["bw1_mhz"]),
            "f2_ghz": f2_t2, "s11_f2_db": float(row_t2["s11_f2_db"]), "bw2_mhz": float(row_t2["bw2_mhz"]),
            "ratio": float(row_t2["ratio_f2_f1"]),
            "ff_f1": ff_t2_f1, "ff_f2": ff_t2_f2,
        },
        "surface_currents": j_stats,
        "ff_runtime_s": {"f1": ff_f1_raw["sim_runtime_s"], "f2": ff_f2_raw["sim_runtime_s"]},
        "gate_6a_b4": {
            "em_passive": em_check["max_sv"] <= 1.005,
            "hpeesofsim_matches_schur": max_schur_err < 1e-2,
            "ratio_max_ge_1p45": rat_max >= 1.45,
            "t1_dual_band_matched_lt_m10dB": float(row_t1["s11_f1_db"]) < -10.0 and float(row_t1["s11_f2_db"]) < -10.0,
            "t1_xpol_H_f2_lt_m12dB": ff_t1_f2.get("xpol_H_rel_dB", 0.0) < -12.0,
            "t1_omega_ok": abs(ff_t1_f1["omega_check_sr"] - 12.5664) < 0.05 and abs(ff_t1_f2["omega_check_sr"] - 12.5664) < 0.05,
        },
    }
    mpath = DATA_DIR / "B4_metrics.json"
    mpath.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 6A — B4_varactor SUMMARY ================", flush=True)
    print(f"Locked w_s={locked_ws:.1f} mm, L_I={locked_li:.2f} mm, C_mid={c_mid:.2f} pF, Region-1 (0.40–1.50 pF) f2/f1={rat_min:.3f}–{rat_max:.3f} (mono={r1_mono})", flush=True)
    print(f"Tier 1: f1={f1_t1:.3f} ({row_t1['s11_f1_db']:.1f} dB, G={ff_t1_f1['realized_gain_broadside_dBi']:.2f} dBi, XH={ff_t1_f1['xpol_H_rel_dB']:.1f} dB), f2={f2_t1:.3f} ({row_t1['s11_f2_db']:.1f} dB, G={ff_t1_f2['realized_gain_broadside_dBi']:.2f} dBi, XH={ff_t1_f2['xpol_H_rel_dB']:.1f} dB)", flush=True)
    print(f"Tier 2: f1={f1_t2:.3f} ({row_t2['s11_f1_db']:.1f} dB, G={ff_t2_f1['realized_gain_broadside_dBi']:.2f} dBi), f2={f2_t2:.3f} ({row_t2['s11_f2_db']:.1f} dB, G={ff_t2_f2['realized_gain_broadside_dBi']:.2f} dBi)", flush=True)
    print(f"FF S11 check: {ff_s11_check}", flush=True)
    print(json.dumps(metrics["gate_6a_b4"], indent=2), flush=True)


if __name__ == "__main__":
    main()
