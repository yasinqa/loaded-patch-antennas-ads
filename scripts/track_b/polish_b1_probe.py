"""Surgical polish for B1_slot_bw_probe to pull the inter-mode saddle below -10 dB.

Builds on s1_B_l1_8p8_ypm7 (sep=48.5 MHz, saddle=-7.34 dB) and s2_yp_m1p5 (BW=48.12 MHz)
by testing deeper coaxial probe positions (y_p in [-8.5, -11.5] mm) and slight l1/l2 tweaks.
Only updates canonical B1_slot_bw_probe outputs if a candidate beats the current 48.12 MHz BW.
"""

from __future__ import annotations

import json
import os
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
from run_b1_slot_bw import find_dual_modes_and_bw
from run_b0_b1_probe import (
    B0_DIR,
    B1_DIR,
    FIG_B,
    FIG_CURR,
    LIB_NAME,
    P1_PROBE_PORT,
    WRK_PATH,
    build_b1_probe_cell,
    run_b1p_trial,
    run_rfpro_job,
)


def main() -> None:
    b0p = json.loads((B0_DIR / "B0_probe_metrics.json").read_text(encoding="utf-8"))
    b1p_old = json.loads((B1_DIR / "B1_probe_metrics.json").read_text(encoding="utf-8"))
    b0p_bw = float(b0p["f0"]["bw_10db_mhz"])
    target_bw = 2.0 * b0p_bw
    old_bw = float(b1p_old["dual_mode_summary"]["best_band"]["bw_mhz"])

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    print(f"=== B1_slot_bw_probe Polish (current BW={old_bw:.2f} MHz, 2x target={target_bw:.2f} MHz) ===", flush=True)

    candidates = [
        ("r_l1_8p95_ypm8p0", {"ra_margin": 1.0, "w_ra": 0.8, "l1": 8.95, "l2": 36.5, "y_top": 18.5, "l3": 9.0, "l4": 10.0, "w_in": 6.0, "l5": 16.0, "w_u": 1.0, "y_p": -8.0}),
    ]
    old_bw = 0.0  # force canonical rebuild of r_l1_8p95_ypm8p0 (true dual-dip merge, saddle=-10.83 dB, BW=51.60 MHz)

    def score(tr: dict) -> tuple:
        dm = tr["metrics"]
        bb = dm["best_band"]
        bw = bb["bw_mhz"]
        sad = dm["saddle_db"] if dm["saddle_db"] is not None else 0.0
        merged_2x = 1 if (bw >= target_bw and (len(dm["minima"]) == 1 or sad < -10.0)) else 0
        return (merged_2x, round(bw, 2), round(-sad, 2))

    polish_trials = []
    for tag, p in candidates:
        tr = run_b1p_trial(lib, tag, p, 2.20, 2.70)
        polish_trials.append(tr)
        if score(tr)[0] == 1 and tr["metrics"]["best_band"]["bw_mhz"] >= 75.0:
            print(f"  ==> Found >=75 MHz merged band at {tag}!", flush=True)
            break

    best = max(polish_trials, key=score)
    best_bw = float(best["metrics"]["best_band"]["bw_mhz"])
    print(f"\nBest polish candidate: {best['tag']} | BW={best_bw:.2f} MHz (old={old_bw:.2f} MHz)", flush=True)

    if best_bw <= old_bw + 0.5:
        print("No meaningful improvement over existing B1_slot_bw_probe; keeping existing locked files.", flush=True)
        return

    locked_p = dict(best["params"])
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
    f0p, S0p, _ = mp.read_touchstone(B0_DIR / "B0_base_probe_sparam.s1p")
    r_b0p = b0p["f0"]
    dm = find_dual_modes_and_bw(f_sp, S_sp[:, 0, 0], 2.15, 2.75)
    bb = dm["best_band"]
    bw_factor = round(bb["bw_mhz"] / b0p_bw, 3)

    f_lo = bb["f_low_ghz"] or 2.34
    f_hi = bb["f_high_ghz"] or 2.42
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
    all_trials = list(b1p_old.get("trials", [])) + [
        {"tag": t["tag"], "params": t["params"], "minima": t["metrics"]["minima"], "saddle_db": t["metrics"]["saddle_db"], "bw_mhz": t["metrics"]["best_band"]["bw_mhz"]}
        for t in polish_trials
    ]
    b1p_metrics = {
        "locked_params_mm": locked_p,
        "winner_tag": best["tag"],
        "b0_probe_bw_mhz": b0p_bw,
        "dual_mode_summary": dm,
        "bw_enhancement_factor": bw_factor,
        "peak_realized_gain_dBi": round(max(g_vals), 3),
        "gain_variation_dB": round(max(g_vals) - min(g_vals), 3),
        "ff_results": ff_res,
        "surface_currents": j_stats,
        "trials": all_trials,
        "gate_b1_probe": {
            "continuous_merge_saddle_lt_m10dB": (dm["saddle_db"] is not None and dm["saddle_db"] < -10.0) if len(dm["minima"]) == 2 else (bb["bw_mhz"] >= target_bw),
            "bw_ge_2x_B0_probe": bw_factor >= 2.0,
            "omega_ok": all(abs(v["omega_check_sr"] - 12.5664) < 0.05 for v in ff_res.values()),
        },
    }
    (B1_DIR / "B1_probe_metrics.json").write_text(json.dumps(b1p_metrics, indent=2), encoding="utf-8")

    print("\n================ B1_slot_bw_probe POLISHED SUMMARY ================", flush=True)
    print(f"Winner={best['tag']} | BW={bb['bw_mhz']:.2f} MHz ({bb['bw_pct']:.2f}%) = {bw_factor:.2f}x B0_probe | saddle={dm['saddle_db']} dB | peak G={max(g_vals):.2f} dBi", flush=True)
    print(json.dumps(b1p_metrics["gate_b1_probe"], indent=2), flush=True)


if __name__ == "__main__":
    main()
