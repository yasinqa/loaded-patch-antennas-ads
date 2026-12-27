"""Step 1: Fix B2_via_gap_mini standalone FF frequency-mesh alignment.

Does NOT modify B2_via_gap_mini layout geometry. Finds exact |S11| minimum
of the cpw=32 mesh over 1.71-1.78 GHz, extracts standalone single_only FF
at that exact resonance (with automatic +/-4 MHz bracket fallback), appends
`ff_f0_exact` to B2_metrics.json, and refreshes B2_patterns_vs_B0.png.
"""

from __future__ import annotations

import json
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
import metrics_and_plots as mp

WRK_PATH = ROOT / "ads_workspaces" / "TrackB_Unified245_wrk"
LIB_NAME = "TrackB_lib"
B0_DIR = ROOT / "data" / "track_b" / "B0_base"
DATA_DIR = ROOT / "data" / "track_b" / "B2_via_gap_mini"
FIG_B = ROOT / "figures" / "track_b"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"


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


def main() -> None:
    p1_port = {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}

    # 1. Fast narrowband sweep on existing B2_via_gap_mini at cpw=32 to locate exact FF mesh minimum
    nb = run_rfpro_job({
        "cell": "B2_via_gap_mini",
        "analysis_name": "Mom_B2_via_gap_mini_nb32",
        "summary_filename": "B2_via_gap_mini_nb32_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": "B2_via_gap_mini_nb32.s1p",
        "ports": [p1_port],
        "feed_type": "TML",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": 32,
        "sweep_mode": "adaptive",
        "f_start_ghz": 1.71,
        "f_stop_ghz": 1.78,
        "max_samples": 25,
        "farfield_freqs_ghz": [],
    })
    f_nb, S_nb, _ = mp.read_touchstone(nb["s_file"])
    r_nb = mp.find_resonance_in_window(f_nb, S_nb[:, 0, 0], 1.71, 1.78)
    f0_ff = round(float(r_nb["f0_ghz"]), 4)
    print(f"  [B2 nb32] exact minimum = {f0_ff:.4f} GHz ({r_nb['s11_min_db']:.2f} dB, BW={r_nb['bw_10db_mhz']:.2f} MHz)", flush=True)

    # 2. Standalone single_only FF at exact f0_ff
    ff_raw = run_rfpro_job({
        "cell": "B2_via_gap_mini",
        "analysis_name": "Mom_B2_via_gap_mini_ff_exact",
        "summary_filename": "B2_via_gap_mini_ff_exact_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": "B2_via_gap_mini_ff_exact.s1p",
        "ports": [p1_port],
        "feed_type": "TML",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": 32,
        "sweep_mode": "single_only",
        "farfield_freqs_ghz": [f0_ff],
        "ff_res_deg": 2,
        "pol_axis": "y",
    })
    f_ff, S_ff, _ = mp.read_touchstone(ff_raw["s_file"])
    s11_at_ff = float(mp.s_db(S_ff[0, 0, 0]))
    k0 = list(ff_raw["farfield_results"].keys())[0]
    ff_best = dict(ff_raw["farfield_results"][k0])
    ff_best.update(mp.extract_pattern_metrics(ff_best["E_csv"], ff_best["H_csv"]))
    ff_best["s11_at_ff_db"] = round(s11_at_ff, 3)
    ff_best["ff_runtime_s"] = ff_raw["sim_runtime_s"]
    print(f"  [B2 ff_exact] @ {f0_ff:.4f} GHz: S11={s11_at_ff:.2f} dB, G_real={ff_best['realized_gain_broadside_dBi']:.2f} dBi, eta_tot={ff_best['tot_efficiency_pct']:.1f}%", flush=True)

    # Bracket fallback if still > -18 dB
    if s11_at_ff > -18.0:
        cand_freqs = [round(f0_ff - 0.004, 4), round(f0_ff + 0.004, 4)]
        ff_br = run_rfpro_job({
            "cell": "B2_via_gap_mini",
            "analysis_name": "Mom_B2_via_gap_mini_ff_bracket",
            "summary_filename": "B2_via_gap_mini_ff_bracket_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B2_via_gap_mini_ff_bracket.s1p",
            "ports": [p1_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 32,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": cand_freqs,
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
        fb, Sb, _ = mp.read_touchstone(ff_br["s_file"])
        idx_min = int(np.argmin(mp.s_db(Sb[:, 0, 0])))
        s11_br = float(mp.s_db(Sb[idx_min, 0, 0]))
        if s11_br < s11_at_ff:
            f_pick = float(fb[idx_min] / 1e9)
            kb = min(ff_br["farfield_results"].keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - f_pick))
            ff_best = dict(ff_br["farfield_results"][kb])
            ff_best.update(mp.extract_pattern_metrics(ff_best["E_csv"], ff_best["H_csv"]))
            ff_best["s11_at_ff_db"] = round(s11_br, 3)
            ff_best["ff_runtime_s"] = ff_br["sim_runtime_s"]
            print(f"  [B2 ff_bracket WINNER] @ {f_pick:.4f} GHz: S11={s11_br:.2f} dB, G_real={ff_best['realized_gain_broadside_dBi']:.2f} dBi, eta_tot={ff_best['tot_efficiency_pct']:.1f}%", flush=True)

    # 3. Update B2_metrics.json (keeping original ff_f0 untouched) & refresh B2_patterns_vs_B0.png
    mpath = DATA_DIR / "B2_metrics.json"
    b2 = json.loads(mpath.read_text(encoding="utf-8"))
    b2["ff_f0_exact"] = ff_best
    b2["nb32_exact_res"] = r_nb
    mpath.write_text(json.dumps(b2, indent=2), encoding="utf-8")

    b0 = json.loads((B0_DIR / "B0_metrics.json").read_text(encoding="utf-8"))
    b0_ff_f0 = b0.get("ff_f0_exact", b0["ff_f0"])
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 5.2), subplot_kw={"projection": "polar"}, dpi=150)
    for c, (ck, pl) in enumerate([("E_csv", "E-plane (y–z, φ = 90°)"), ("H_csv", "H-plane (x–z, φ = 0°)")]):
        ax = axes[c]
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        d0 = pd.read_csv(b0_ff_f0[ck])
        d2 = pd.read_csv(ff_best[ck])
        ax.plot(np.deg2rad(d0["theta_deg"]), np.maximum(d0["gain_copol_dBi"], -40.0), color="#7f8c8d", linestyle="--", linewidth=1.6, label="B0_base co (2.45 GHz)")
        ax.plot(np.deg2rad(d2["theta_deg"]), np.maximum(d2["gain_copol_dBi"], -40.0), color="#9467bd", linewidth=2.0, label=f"B2 co ({ff_best['freq_ghz']:.3f} GHz)")
        ax.plot(np.deg2rad(d2["theta_deg"]), np.maximum(d2["gain_xpol_dBi"], -40.0), color="#9467bd", linestyle=":", linewidth=1.2, label="B2 xpol")
        ax.set_rlim(-40, 10)
        ax.set_yticks([-40, -30, -20, -10, 0, 10])
        ax.set_title(pl, fontsize=10.5, fontweight="bold", pad=12)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.6)
    fig.suptitle(
        f"B2_via_gap_mini @ {ff_best['freq_ghz']:.3f} GHz (Exact Match: S11={ff_best['s11_at_ff_db']:.1f} dB) vs. B0_base (dBi)",
        fontsize=11.3, fontweight="bold", y=1.01,
    )
    plt.tight_layout()
    fig.savefig(FIG_B / "B2_patterns_vs_B0.png", bbox_inches="tight")
    plt.close(fig)

    print("\n=== B2 EXACT-RESONANCE FF SAVED ===", flush=True)
    print(json.dumps({k: ff_best[k] for k in [
        "freq_ghz", "s11_at_ff_db", "directivity_broadside_dBi", "ieee_gain_broadside_dBi",
        "realized_gain_broadside_dBi", "rad_efficiency_pct", "tot_efficiency_pct",
        "fb_ratio_dB", "xpol_E_rel_dB", "xpol_H_rel_dB", "omega_check_sr",
    ]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
