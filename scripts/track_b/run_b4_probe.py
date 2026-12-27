"""Step 3: Coaxial-Probe-Fed B4_varactor_probe (Khidre 2015 Concept on B0 Footprint).

Creates NEW cells in TrackB_Unified245_wrk / TrackB_lib (NEVER modifies locked
inset-fed B4_varactor!). Exact 48.40 x 40.97 mm patch, RT/duroid 5880 h=1.575 mm,
90x90 mm finite cond2, stepped 12-vertex SMD pad slot at y=0 (Port 2 Direct),
and 12-gon circular anti-pad coaxial probe feed at (0, y_p) (Port 1 Direct).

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
from run_b4_varactor import (
    C_SWEEP_T1,
    C_SWEEP_T2,
    PAD_HALF_X,
    SLOT_GAP_Y,
    SLOT_WALL_Y,
    T2_LP_NH,
    T2_RS_OHM,
    detect_dual_bands,
    fmt_c,
    run_hpeesofsim_cosim,
    schur_loaded_s11,
    slot_stepped_cap_horiz_pts,
    write_s1p,
    zin_at_freq,
)
from keysight.ads import de
from keysight.ads.de.db import LayerId

WRK_PATH = ROOT / "ads_workspaces" / "TrackB_Unified245_wrk"
LIB_NAME = "TrackB_lib"
SUBST_FILE = "rt5880_1p575mm.subst"
B0_DIR = ROOT / "data" / "track_b" / "B0_base"
DATA_DIR = ROOT / "data" / "track_b" / "B4_varactor"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs_probe"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

PATCH_W = 48.40
PATCH_L = 40.97
GND_SIZE = 90.0
R_PROBE = 0.635
R_PAD = 0.70
R_ANTIPAD = 1.25

P1_PROBE_PORT = {
    "name": "P1",
    "plus": "P1_plus",
    "minus": ["P1_minus_W", "P1_minus_E", "P1_minus_S", "P1_minus_N"],
    "z0_ohm": 50,
    "feed_type": "Direct",
}
P2_GAP_PORT = {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50, "feed_type": "Direct"}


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


def build_b4_probe_cell(lib: de.Library, cell_name: str, w_s: float, y_p: float, save_geom: bool = False) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
    assert y_p <= -2.5, f"Probe y_p={y_p:.2f} too close to central slot (-0.28 mm)"
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    patch_outer = alu.rect_pts(-PATCH_W / 2.0, -PATCH_L / 2.0, +PATCH_W / 2.0, +PATCH_L / 2.0)
    slot_pts = slot_stepped_cap_horiz_pts(x_half_slot=w_s / 2.0)
    gnd_outer = alu.rect_pts(-GND_SIZE / 2.0, -GND_SIZE / 2.0, +GND_SIZE / 2.0, +GND_SIZE / 2.0)

    alu.add_polygon_with_holes_uu(design, cond, patch_outer, [slot_pts])

    # Guard against ADS 2027 GenPolygonWithHoles.self_intersects(30.0) false-positive bug
    antipad_pts = None
    y_use = y_p
    for dy in [0.0, 0.02, -0.02, 0.05, -0.05, 0.08, -0.08]:
        ap_try = alu.circle_pts(0.0, y_p + dy, R_ANTIPAD, n_pts=12, phase_rad=math.pi / 12.0)
        pwh = de.GenPolygonWithHoles(None, de.GenPolygon(list(gnd_outer)), [de.GenPolygon(ap_try)])
        if not pwh.self_intersects(30.0):
            antipad_pts = ap_try
            y_use = y_p + dy
            break
    assert antipad_pts is not None, f"Could not avoid false self_intersects at y_p={y_p}"
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [antipad_pts])
    pad_pts = alu.circle_pts(0.0, y_use, R_PAD, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, cond2, pad_pts)
    via_pts = alu.circle_pts(0.0, y_use, R_PROBE, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, hole, via_pts)

    r_mid = R_ANTIPAD * math.cos(math.pi / 12.0)
    alu.add_pin_dot(design, cond2, "sig_p1", "P1_plus", 0.0, y_use, angle=0.0)
    minus_coords = [
        (-r_mid, y_use, 0.0, "P1_minus_W"),
        (+r_mid, y_use, 180.0, "P1_minus_E"),
        (0.0, y_use - r_mid, 90.0, "P1_minus_S"),
        (0.0, y_use + r_mid, 270.0, "P1_minus_N"),
    ]
    for mx, my, ma, mn in minus_coords:
        alu.add_pin_dot(design, cond2, "gnd", mn, mx, my, angle=ma)

    alu.add_pin_dot(design, cond, "cap_p", "P2_plus", 0.0, +SLOT_GAP_Y / 2.0, angle=270.0)
    alu.add_pin_dot(design, cond, "cap_n", "P2_minus", 0.0, -SLOT_GAP_Y / 2.0, angle=90.0)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)

    if save_geom:
        pins_plot = [
            {"name": "P1_plus", "layer": "cond2", "x": 0.0, "y": y_p, "polarity": "+"},
            *[{"name": mn, "layer": "cond2", "x": mx, "y": my, "polarity": "-"} for mx, my, _, mn in minus_coords],
            {"name": "P2_plus", "layer": "cond", "x": 0.0, "y": +SLOT_GAP_Y / 2.0, "polarity": "+"},
            {"name": "P2_minus", "layer": "cond", "x": 0.0, "y": -SLOT_GAP_Y / 2.0, "polarity": "-"},
        ]
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_outer], gnd_outer, [antipad_pts], pins_plot,
            title=f"{cell_name} (w_s={w_s:.1f} mm, y_p={y_p:.2f} mm)",
            zoom_box=(-16.0, 16.0, -10.0, 6.0),
            cond_holes=[slot_pts],
            vias=[{"x": 0.0, "y": y_p, "r": R_PROBE, "label": "probe via (hole)"}],
        )
    return patch_outer, slot_pts


def eval_b4p_s2p(s2p_path: Path) -> dict:
    f, S, z0 = mp.read_touchstone(s2p_path)
    max_sv = float(max(np.linalg.svd(S[i], compute_uv=False)[0] for i in range(len(f))))
    rec_err = float(np.max(np.abs(S[:, 0, 1] - S[:, 1, 0])))
    s22_0 = S[0, 1, 1]
    z22_0 = z0 * (1.0 + s22_0) / (1.0 - s22_0)

    cands = [0.40, 0.50, 0.55, 0.60, 0.74]
    best = None
    ratios = []
    for c_pf in cands:
        s11 = schur_loaded_s11(f, S, c_pf)
        f1, f2 = detect_dual_bands(f, s11, c_pf=c_pf)
        if f2["f0_ghz"] is not None:
            rat = f2["f0_ghz"] / f1["f0_ghz"]
            ratios.append(rat)
            z1 = zin_at_freq(f, s11, f1["f0_ghz"], z0)
            z2 = zin_at_freq(f, s11, f2["f0_ghz"], z0)
            tm20_clear = 1 if f2["f0_ghz"] <= 3.90 else 0
            both_ok = 1 if (f1["s11_min_db"] < -10.0 and f2["s11_min_db"] < -10.0 and tm20_clear) else 0
            pref_mid = 1 if (both_ok and c_pf in (0.50, 0.55, 0.60)) else 0
            score = [both_ok, tm20_clear, pref_mid, round(-max(f1["s11_min_db"], f2["s11_min_db"]), 3), round(rat, 4)]
            item = {"C_pF": c_pf, "f1": f1, "f2": f2, "ratio": round(rat, 4), "zin_f1": z1, "zin_f2": z2, "score": score}
            if best is None or tuple(item["score"]) > tuple(best["score"]):
                best = item
    return {
        "max_sv": round(max_sv, 5),
        "reciprocity_err": round(rec_err, 6),
        "z22_low_ohm": [round(float(z22_0.real), 3), round(float(z22_0.imag), 3)],
        "ratio_min": round(min(ratios), 4) if ratios else None,
        "ratio_max": round(max(ratios), 4) if ratios else None,
        "best_c_pair": best,
    }


def run_b4p_trial(lib: de.Library, w_s: float, y_p: float) -> tuple[str, dict]:
    tag = f"ws{w_s:.0f}_yp{abs(y_p):.1f}".replace(".", "p")
    cname = f"B4p_em_{tag}"
    sum_p = DATA_DIR / f"{cname}_summary.json"
    s2p_p = DATA_DIR / f"{cname}.s2p"
    if sum_p.exists() and s2p_p.exists():
        es = json.loads(sum_p.read_text(encoding="utf-8"))
    else:
        build_b4_probe_cell(lib, cname, w_s=w_s, y_p=y_p, save_geom=False)
        es = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}",
            "summary_filename": f"{cname}_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cname}.s2p",
            "ports": [P1_PROBE_PORT, P2_GAP_PORT],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 18,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.20,
            "f_stop_ghz": 5.00,
            "max_samples": 60,
            "farfield_freqs_ghz": [],
        })
    ev = eval_b4p_s2p(Path(es["s_file"]))
    ev["w_s_mm"] = w_s
    ev["y_p_mm"] = y_p
    ev["s2p"] = es["s_file"]
    ev["runtime_s"] = es["sim_runtime_s"]
    bp = ev["best_c_pair"]
    if bp:
        print(f"  [B4p {tag}] max_sv={ev['max_sv']}, Z22={ev['z22_low_ohm']} | best C={bp['C_pF']}: f1={bp['f1']['f0_ghz']:.3f} ({bp['f1']['s11_min_db']:.1f}, Z={bp['zin_f1']}), f2={bp['f2']['f0_ghz']:.3f} ({bp['f2']['s11_min_db']:.1f}, Z={bp['zin_f2']}), r={bp['ratio']:.3f}", flush=True)
    else:
        print(f"  [B4p {tag}] no clean dual-band", flush=True)
    return tag, ev


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    b0 = json.loads((B0_DIR / "B0_metrics.json").read_text(encoding="utf-8"))
    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    print("=== B4_varactor_probe 2-Port EM Screen ===", flush=True)
    trials = {}
    for w_s, y_p in [(22.0, -3.5), (22.0, -5.0), (25.0, -4.0)]:
        t, ev = run_b4p_trial(lib, w_s, y_p)
        trials[t] = ev

    any_both_ok = any(ev["best_c_pair"] and ev["best_c_pair"]["score"][0] == 1 for ev in trials.values())
    if not any_both_ok:
        best_tmp = max(trials, key=lambda k: tuple(trials[k]["best_c_pair"]["score"]) if trials[k]["best_c_pair"] else (-1, -1, -1, -999, 0))
        bt = trials[best_tmp]
        bp = bt["best_c_pair"]
        # One targeted refinement based on Zin(f1)
        if bp and bp["zin_f1"][0] > 65.0:
            new_yp = round(min(bt["y_p_mm"] + 1.0, -2.5), 1)
            new_ws = 20.0 if abs(new_yp - bt["y_p_mm"]) < 0.2 else bt["w_s_mm"]
        else:
            new_yp = round(bt["y_p_mm"] - 1.5, 1)
            new_ws = 20.0
        print(f"\n==> Running 1 targeted refinement: w_s={new_ws}, y_p={new_yp}", flush=True)
        t_r, ev_r = run_b4p_trial(lib, new_ws, new_yp)
        trials[t_r] = ev_r

    best_key = max(trials, key=lambda k: tuple(trials[k]["best_c_pair"]["score"]) if trials[k]["best_c_pair"] else (-1, -1, -1, -999, 0))
    locked_ws = float(trials[best_key]["w_s_mm"])
    locked_yp = float(trials[best_key]["y_p_mm"])
    c_mid = float(trials[best_key]["best_c_pair"]["C_pF"]) if trials[best_key]["best_c_pair"] else 0.50
    print(f"\n==> LOCKED B4_varactor_probe: w_s={locked_ws:.1f}, y_p={locked_yp:.2f}, C_mid={c_mid:.2f} pF ({best_key})", flush=True)

    patch_pts, slot_pts = build_b4_probe_cell(lib, "B4_varactor_probe", locked_ws, locked_yp, save_geom=True)
    canon_s2p = DATA_DIR / "B4_varactor_probe_em2p.s2p"
    canon_s2p.write_bytes(Path(trials[best_key]["s2p"]).read_bytes())
    f_em, S_em, z0 = mp.read_touchstone(canon_s2p)
    em_chk = eval_b4p_s2p(canon_s2p)

    # hpeesofsim co-simulation Tier 1 & Tier 2
    sweep_rows = []
    max_err = 0.0
    for tier, c_list, rs, lp in [
        ("tier1_ideal", C_SWEEP_T1, 0.0, 0.0),
        ("tier2_parasitic", C_SWEEP_T2, T2_RS_OHM, T2_LP_NH),
    ]:
        for c_pf in c_list:
            ctag = fmt_c(c_pf)
            run_tag = f"probe_{tier}_{ctag}"
            f_sim, s11_sim = run_hpeesofsim_cosim(canon_s2p, c_pf, rs, lp, run_tag)
            s11_schur = schur_loaded_s11(f_sim, np.array([
                [np.interp(f_sim, f_em, S_em[:, 0, 0]), np.interp(f_sim, f_em, S_em[:, 0, 1])],
                [np.interp(f_sim, f_em, S_em[:, 1, 0]), np.interp(f_sim, f_em, S_em[:, 1, 1])],
            ]).transpose(2, 0, 1), c_pf, rs, lp, z0)
            err = float(np.max(np.abs(mp.s_db(s11_sim) - mp.s_db(s11_schur))))
            max_err = max(max_err, err)
            s1p_out = DATA_DIR / f"B4_probe_cosim_{tier}_{ctag}.s1p"
            write_s1p(s1p_out, f_sim, s11_sim, z0)
            f1_r, f2_r = detect_dual_bands(f_sim, s11_sim, c_pf=c_pf)
            rat = round(f2_r["f0_ghz"] / f1_r["f0_ghz"], 4) if f2_r["f0_ghz"] else None
            sweep_rows.append({
                "tier": tier, "C_pF": c_pf, "R_s_ohm": rs, "L_p_nH": lp,
                "f1_ghz": f1_r["f0_ghz"], "s11_f1_db": f1_r["s11_min_db"], "bw1_mhz": f1_r["bw_10db_mhz"],
                "f2_ghz": f2_r["f0_ghz"], "s11_f2_db": f2_r["s11_min_db"], "bw2_mhz": f2_r["bw_10db_mhz"],
                "ratio_f2_f1": rat, "schur_err_db": round(err, 5), "s1p": str(s1p_out),
            })
    df_sw = pd.DataFrame(sweep_rows)
    df_sw.to_csv(DATA_DIR / "B4_probe_cosim_sweep.csv", index=False)
    print(f"  Max hpeesofsim vs Schur error = {max_err:.5f} dB", flush=True)

    row_t1 = df_sw[(df_sw["tier"] == "tier1_ideal") & (np.isclose(df_sw["C_pF"], c_mid))].iloc[0]
    row_t2 = df_sw[(df_sw["tier"] == "tier2_parasitic") & (np.isclose(df_sw["C_pF"], c_mid))].iloc[0]
    f1_t1, f2_t1 = float(row_t1["f1_ghz"]), float(row_t1["f2_ghz"])
    f1_t2, f2_t2 = float(row_t2["f1_ghz"]), float(row_t2["f2_ghz"])

    # Separate standalone single_only loaded FF jobs (f1 and f2)
    t1_tag = f"C{fmt_c(c_mid)}_T1"
    t2_tag = f"C{fmt_c(c_mid)}_T2"
    ff_f1_raw = run_rfpro_job({
        "cell": "B4_varactor_probe",
        "analysis_name": "Mom_B4p_ff_f1",
        "summary_filename": "B4_varactor_probe_ff_f1_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": "B4_varactor_probe_ff_f1.s2p",
        "ports": [P1_PROBE_PORT, P2_GAP_PORT],
        "feed_type": "Direct",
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
    ff_f2_raw = run_rfpro_job({
        "cell": "B4_varactor_probe",
        "analysis_name": "Mom_B4p_ff_f2",
        "summary_filename": "B4_varactor_probe_ff_f2_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": "B4_varactor_probe_ff_f2.s2p",
        "ports": [P1_PROBE_PORT, P2_GAP_PORT],
        "feed_type": "Direct",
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

    # Headless |J_surf| at f1 and f2
    j_stats = {}
    for lbl, ft, raw_ff, out_png in [
        ("f1", f1_t1, ff_f1_raw, FIG_CURR / "B4_varactor_probe_Jsurf_f1.png"),
        ("f2", f2_t1, ff_f2_raw, FIG_CURR / "B4_varactor_probe_Jsurf_f2.png"),
    ]:
        f_ff, S_ff, _ = mp.read_touchstone(raw_ff["s_file"])
        wd = Path(raw_ff["sim_work_dir"])
        mesh = mcp.parse_mom_msh(wd / "proj.msh")
        i_f = int(np.argmin(np.abs(f_ff / 1e9 - ft)))
        zl = 1.0 / (1j * 2.0 * math.pi * f_ff[i_f] * c_mid * 1e-12)
        gl = (zl - z0) / (zl + z0)
        a2 = (S_ff[i_f, 1, 0] * gl) / (1.0 - S_ff[i_f, 1, 1] * gl)
        actual_f, bc, _ = mcp.load_msf_branch_currents(wd / "proj.msf", float(f_ff[i_f] / 1e9), {1: 1.0, 2: complex(a2)})
        _, jm = mcp.compute_cell_jsurf(mesh, bc)
        bvals = np.array([jm[c] for c in mesh["cells"] if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5 and abs(mesh["centroids"][c][0]*1e3) < 22.0 and 1.0 < abs(mesh["centroids"][c][1]*1e3) < 18.0])
        vmax_b = float(np.percentile(bvals, 95.0)) if len(bvals) > 10 else None
        st = mcp.plot_jsurf_map(mesh, jm, out_png, title=f"B4_varactor_probe |J_surf| @ {lbl}={ft:.3f} GHz (C={c_mid:.2f} pF)", vmax=vmax_b, xlim_mm=(-28, 28), ylim_mm=(-24, 24), overlay_outline_polys_mm=[patch_pts, slot_pts])
        st["actual_freq_ghz"] = round(actual_f, 5)
        j_stats[lbl] = st

    # 2-panel Tuning Curve
    def mono_down(df_in: pd.DataFrame) -> pd.DataFrame:
        rows_k, prev = [], 1e9
        for _, rr in df_in.iterrows():
            if float(rr["f2_ghz"]) <= prev + 1e-4:
                rows_k.append(rr); prev = float(rr["f2_ghz"])
        return pd.DataFrame(rows_k) if rows_k else df_in

    sub_t1 = mono_down(df_sw[(df_sw["tier"] == "tier1_ideal") & (df_sw["C_pF"] >= 0.35) & (df_sw["C_pF"] <= 1.50)].dropna(subset=["f2_ghz"]).sort_values("C_pF"))
    sub_t2 = mono_down(df_sw[(df_sw["tier"] == "tier2_parasitic") & (df_sw["C_pF"] >= 0.35) & (df_sw["C_pF"] <= 1.50)].dropna(subset=["f2_ghz"]).sort_values("C_pF"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=150)
    ax1.plot(sub_t1["C_pF"], sub_t1["f1_ghz"], "o-", color="#1f77b4", lw=1.8, label="f₁ (Tier 1 ideal)")
    ax1.plot(sub_t1["C_pF"], sub_t1["f2_ghz"], "s-", color="#d62728", lw=1.8, label="f₂ (Tier 1 ideal)")
    if len(sub_t2):
        ax1.plot(sub_t2["C_pF"], sub_t2["f1_ghz"], "o--", color="#17becf", ms=5, label=f"f₁ (Tier 2 R={T2_RS_OHM}Ω, L={T2_LP_NH}nH)")
        ax1.plot(sub_t2["C_pF"], sub_t2["f2_ghz"], "s--", color="#ff7f0e", ms=5, label="f₂ (Tier 2)")
    ax1.axhline(float(b0["resonances"]["f0"]["f0_ghz"]), color="#7f8c8d", ls=":", lw=1.2, label="B0_base f₀")
    ax1.set_xscale("log"); ax1.set_xlabel("Loading Capacitance C (pF)"); ax1.set_ylabel("Resonant Frequency (GHz)")
    ax1.set_title(f"B4_varactor_probe (w_s={locked_ws:.1f}, y_p={locked_yp:.2f} mm): Tuning Curve", fontsize=10.3, fontweight="bold")
    ax1.grid(True, which="both", ls=":", alpha=0.6); ax1.legend(fontsize=7.6)

    ax2.plot(sub_t1["C_pF"], sub_t1["ratio_f2_f1"], "d-", color="#9467bd", lw=1.8, label="f₂/f₁ (Tier 1 ideal)")
    if len(sub_t2):
        ax2.plot(sub_t2["C_pF"], sub_t2["ratio_f2_f1"], "^--", color="#e377c2", lw=1.5, label="f₂/f₁ (Tier 2)")
    ax2.axhline(1.45, color="#555", ls="--", lw=0.95, label="Target min (1.45)")
    ax2.set_xscale("log"); ax2.set_xlabel("Loading Capacitance C (pF)"); ax2.set_ylabel("Frequency Ratio f₂ / f₁")
    ax2.set_title("Tunable Frequency Ratio vs. C", fontsize=10.3, fontweight="bold")
    ax2.grid(True, which="both", ls=":", alpha=0.6); ax2.legend(fontsize=8.0)
    plt.tight_layout()
    fig.savefig(FIG_B / "B4_probe_tuning_curve.png", bbox_inches="tight")
    plt.close(fig)

    # Patterns at f1 and f2
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 9.2), subplot_kw={"projection": "polar"}, dpi=150)
    for r, (i1, i2, bl) in enumerate([(ff_t1_f1, ff_t2_f1, f"Lower Band f₁ ≈ {f1_t1:.3f} GHz"), (ff_t1_f2, ff_t2_f2, f"Upper Band f₂ ≈ {f2_t1:.3f} GHz")]):
        for c, (ck, pl) in enumerate([("E_csv", "E-plane (y–z, φ = 90°)"), ("H_csv", "H-plane (x–z, φ = 0°)")]):
            ax = axes[r, c]
            d1, d2 = pd.read_csv(i1[ck]), pd.read_csv(i2[ck])
            ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)
            ax.plot(np.deg2rad(d1["theta_deg"]), np.maximum(d1["gain_copol_dBi"], -35.0), color="#1f77b4", lw=1.9, label="Tier 1 co")
            ax.plot(np.deg2rad(d1["theta_deg"]), np.maximum(d1["gain_xpol_dBi"], -35.0), color="#1f77b4", ls=":", lw=1.1, label="Tier 1 xpol")
            ax.plot(np.deg2rad(d2["theta_deg"]), np.maximum(d2["gain_copol_dBi"], -35.0), color="#d62728", ls="--", lw=1.6, label="Tier 2 co")
            ax.set_rlim(-35, 10); ax.set_yticks([-30, -20, -10, 0, 10])
            ax.set_title(f"{bl}\n{pl}", fontsize=10.0, fontweight="bold", pad=12)
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.24), ncol=3, fontsize=7.6)
    fig.suptitle(f"B4_varactor_probe @ C = {c_mid:.2f} pF (y_p={locked_yp:.2f} mm): Realized Gain (dBi)", fontsize=11.8, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG_B / "B4_probe_patterns_f1_f2.png", bbox_inches="tight")
    plt.close(fig)

    rat_min = float(sub_t1["ratio_f2_f1"].min()) if len(sub_t1) else 0.0
    rat_max = float(sub_t1["ratio_f2_f1"].max()) if len(sub_t1) else 0.0
    metrics = {
        "locked_w_s_mm": locked_ws,
        "locked_y_p_mm": locked_yp,
        "representative_C_pF": c_mid,
        "em_2port_check": em_chk,
        "trials": trials,
        "cosim_max_hpeesofsim_vs_schur_db": round(max_err, 5),
        "region1_ratio_f2_f1": {"min": round(rat_min, 4), "max": round(rat_max, 4)},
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
        "gate_b4_probe": {
            "em_passive": em_chk["max_sv"] <= 1.005,
            "hpeesofsim_matches_schur": max_err < 1e-2,
            "dual_band_matched_lt_m10dB": float(row_t1["s11_f1_db"]) < -10.0 and float(row_t1["s11_f2_db"]) < -10.0,
            "ratio_max_ge_1p45": rat_max >= 1.45,
            "xpol_H_f2_lt_m12dB": ff_t1_f2.get("xpol_H_rel_dB", 0.0) < -12.0,
            "omega_ok": abs(ff_t1_f1["omega_check_sr"] - 12.5664) < 0.05 and abs(ff_t1_f2["omega_check_sr"] - 12.5664) < 0.05,
        },
    }
    (DATA_DIR / "B4_probe_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ B4_varactor_probe SUMMARY ================", flush=True)
    print(f"Locked w_s={locked_ws:.1f}, y_p={locked_yp:.2f}, C_mid={c_mid:.2f} pF, f2/f1={rat_min:.3f}-{rat_max:.3f}", flush=True)
    print(f"T1: f1={f1_t1:.3f} ({row_t1['s11_f1_db']:.1f} dB, G={ff_t1_f1['realized_gain_broadside_dBi']:.2f} dBi, XH={ff_t1_f1['xpol_H_rel_dB']:.1f}), f2={f2_t1:.3f} ({row_t1['s11_f2_db']:.1f} dB, G={ff_t1_f2['realized_gain_broadside_dBi']:.2f} dBi, XH={ff_t1_f2['xpol_H_rel_dB']:.1f})", flush=True)
    print(f"T2: f1={f1_t2:.3f} ({row_t2['s11_f1_db']:.1f} dB, G={ff_t2_f1['realized_gain_broadside_dBi']:.2f} dBi), f2={f2_t2:.3f} ({row_t2['s11_f2_db']:.1f} dB, G={ff_t2_f2['realized_gain_broadside_dBi']:.2f} dBi, eta={ff_t2_f2['rad_efficiency_pct']:.1f}%)", flush=True)
    print(json.dumps(metrics["gate_b4_probe"], indent=2), flush=True)


if __name__ == "__main__":
    main()
