"""Step 6A-0: Standalone single-frequency FF alignment on B0_base @ f0."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("HPEESOF_DIR", r"G:\Program Files\Keysight\ADS2027")

ROOT = Path(r"g:\uni\MicroWave and antena\project")
sys.path.insert(0, str(ROOT / "scripts" / "common"))

import metrics_and_plots as mp

WRK_PATH = ROOT / "ads_workspaces" / "TrackB_Unified245_wrk"
LIB_NAME = "TrackB_lib"
DATA_DIR = ROOT / "data" / "track_b" / "B0_base"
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
    print(f">>> Launching RFPro (Momentum Microwave): {tag} ...", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if res.stdout:
        print(res.stdout, flush=True)
    if res.returncode != 0:
        print("STDERR:", res.stderr, flush=True)
        raise RuntimeError(f"RFPro job failed for {tag} (exit {res.returncode})")
    return json.loads((Path(job["output_dir"]) / sum_name).read_text(encoding="utf-8"))


def main() -> None:
    mpath = DATA_DIR / "B0_metrics.json"
    metrics = json.loads(mpath.read_text(encoding="utf-8"))
    f0_target = round(float(metrics["resonances"]["f0"]["f0_ghz"]), 4)
    p1_port = [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}]

    ff_raw = run_rfpro_job({
        "cell": "B0_base",
        "analysis_name": "Mom_B0_base_ff_f0_exact",
        "summary_filename": "B0_base_ff_f0_exact_summary.json",
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": "B0_base_ff_f0_exact.s1p",
        "ports": p1_port,
        "feed_type": "TML",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": 20,
        "sweep_mode": "single_only",
        "farfield_freqs_ghz": [f0_target],
        "ff_res_deg": 2,
        "pol_axis": "y",
    })
    f_pt, s_pt, _ = mp.read_touchstone(ff_raw["s_file"])
    s11_db = float(mp.s_db(s_pt[:, 0, 0])[0])
    print(f"  [B0_base ff_f0_exact] @ {f_pt[0]/1e9:.4f} GHz: |S11| = {s11_db:.2f} dB", flush=True)

    # If mesh shift pushed |S11| > -18 dB, sweep 2.42-2.48 GHz at same single-band mesh and re-run FF at exact min
    if s11_db > -18.0:
        print("  |S11| > -18 dB; finding exact single-band resonance in 2.42-2.48 GHz...", flush=True)
        sw = run_rfpro_job({
            "cell": "B0_base",
            "analysis_name": "Mom_B0_base_ff_cal",
            "summary_filename": "B0_base_ff_cal_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B0_base_ff_cal.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 2.42,
            "f_stop_ghz": 2.48,
            "max_samples": 30,
            "farfield_freqs_ghz": [],
        })
        fs, ss, _ = mp.read_touchstone(sw["s_file"])
        r_sw = mp.find_resonance_in_window(fs, ss[:, 0, 0], 2.42, 2.48)
        f0_target = round(r_sw["f0_ghz"], 4)
        print(f"  Exact mesh resonance: {f0_target:.4f} GHz ({r_sw['s11_min_db']:.2f} dB)", flush=True)
        ff_raw = run_rfpro_job({
            "cell": "B0_base",
            "analysis_name": "Mom_B0_base_ff_f0_exact",
            "summary_filename": "B0_base_ff_f0_exact_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B0_base_ff_f0_exact.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [f0_target],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
        f_pt, s_pt, _ = mp.read_touchstone(ff_raw["s_file"])
        s11_db = float(mp.s_db(s_pt[:, 0, 0])[0])
        print(f"  [B0_base ff_f0_exact retry] @ {f_pt[0]/1e9:.4f} GHz: |S11| = {s11_db:.2f} dB", flush=True)

    k = list(ff_raw["farfield_results"].keys())[0]
    info = dict(ff_raw["farfield_results"][k])
    info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
    info["s11_at_ff_db"] = round(s11_db, 3)
    info["ff_runtime_s"] = ff_raw["sim_runtime_s"]

    metrics["ff_f0_exact"] = info
    mpath.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    print(
        f"\n==> SAVED ff_f0_exact @ {info['freq_ghz']:.4f} GHz: S11={s11_db:.2f} dB, "
        f"G_real={info['realized_gain_broadside_dBi']:.2f} dBi, G_ieee={info['ieee_gain_broadside_dBi']:.2f} dBi, "
        f"eta_rad={info['rad_efficiency_pct']:.1f}%, eta_tot={info['tot_efficiency_pct']:.1f}%, "
        f"FB={info['fb_ratio_dB']:.2f} dB, omega={info['omega_check_sr']:.4f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
