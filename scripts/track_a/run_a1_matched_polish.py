"""Part 1 Polish: Track A1 Matched-Inset Variant + Headless Surface Current Maps.

Preserves all exact-paper A1_base / A1_dgs results untouched.
Sweeps ONLY inset depth L_I (fixing W=L=52, W_f=1.565, W_I=2.0, er=2.2, h=0.508 mm,
and exact H-DGS L_d=20, W_d=2.0, g=0.2, d=0.1 mm) to achieve:
  - |S11(f0)| < -15 dB on A1_base_matched
  - |S11(f0)| < -10 dB on A1_dgs_matched
  - Realized gain drop at f0 < 0.5 dB
  - 2nd-harmonic suppression >= 15 dB
Also exports headless |J_surf| maps at 2*f0 on a shared color scale.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("HPEESOF_DIR", r"G:\Program Files\Keysight\ADS2027")

import numpy as np

ROOT = Path(r"g:\uni\MicroWave and antena\project")
sys.path.insert(0, str(ROOT / "scripts" / "common"))

import ads_layout_utils as alu
import metrics_and_plots as mp
import mom_current_plotter as mcp
from keysight.ads import de
from keysight.ads.de.db import LayerId

WRK_PATH = ROOT / "ads_workspaces" / "TrackA_Validation_wrk"
LIB_NAME = "A1_Sung2003_lib"
SUBST_FILE = "rt5880_0p508mm.subst"
DATA_DIR = ROOT / "data" / "track_a" / "A1_Sung2003"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_A = ROOT / "figures" / "track_a"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

GND_SIZE = 80.0
BASE_GEOM = {"W": 52.0, "L": 52.0, "W_f": 1.565, "W_I": 2.0}
DGS_CFG = {"L_d": 20.0, "W_d": 2.0, "W_inner": 1.565, "g": 0.2, "d": 0.1}


def run_rfpro_job(job: dict) -> dict:
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    tag = job.get("analysis_name", job["cell"])
    job_file = JOBS_DIR / f"{tag}_job.json"
    job_file.write_text(json.dumps(job, indent=2), encoding="utf-8")
    sum_name = job.get("summary_filename", f"{job['cell']}_rfpro_summary.json")
    env = os.environ.copy()
    env["HPEESOF_DIR"] = r"G:\Program Files\Keysight\ADS2027"
    cmd = [EMPRO_BAT, "--silent", "python", str(RFPRO_RUNNER), str(job_file)]
    print(f"\n>>> Launching RFPro Momentum: {tag} ...", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if res.stdout:
        print(res.stdout, flush=True)
    if res.returncode != 0:
        print("STDERR:", res.stderr, flush=True)
        raise RuntimeError(f"RFPro job failed for {tag} (exit {res.returncode})")
    return json.loads((Path(job["output_dir"]) / sum_name).read_text(encoding="utf-8"))


def build_a1_cell(lib: de.Library, cell_name: str, L_I: float, dgs: dict | None = None, save_geom: bool = False) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    y_port = -GND_SIZE / 2.0
    patch_pts = alu.inset_patch_pts(
        W=BASE_GEOM["W"], L=BASE_GEOM["L"], W_f=BASE_GEOM["W_f"],
        W_I=BASE_GEOM["W_I"], L_I=L_I, y_port=y_port,
    )
    gnd_outer = alu.rect_pts(-GND_SIZE / 2.0, -GND_SIZE / 2.0, +GND_SIZE / 2.0, +GND_SIZE / 2.0)
    gnd_holes = []
    if dgs is not None:
        h_pts = alu.h_dgs_slot_pts(
            x_center=0.0, y_bottom=-BASE_GEOM["L"] / 2.0 - dgs["d"],
            L_d=dgs["L_d"], W_d=dgs["W_d"], W_inner=dgs["W_inner"], g=dgs["g"],
        )
        gnd_holes.append(h_pts)

    alu.add_polygon_uu(design, cond, patch_pts)
    if gnd_holes:
        alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, gnd_holes)
    else:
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
            [patch_pts], gnd_outer, gnd_holes, pins,
            title=f"{cell_name} (L_I={L_I:.2f} mm)",
            zoom_box=(-8.0, 8.0, -30.0, -3.0),
        )


def narrow_check(lib: de.Library, L_I: float, with_dgs: bool) -> dict:
    li_tag = f"{L_I:.1f}".replace(".", "p")
    cname = f"A1_cal_{'dgs' if with_dgs else 'base'}_LI{li_tag}"
    sum_path = DATA_DIR / f"{cname}_nar_summary.json"
    s1p_path = DATA_DIR / f"{cname}_narrow.s1p"
    if sum_path.exists() and s1p_path.exists():
        s_sum = json.loads(sum_path.read_text(encoding="utf-8"))
    else:
        build_a1_cell(lib, cname, L_I=L_I, dgs=DGS_CFG if with_dgs else None, save_geom=False)
        s_sum = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}",
            "summary_filename": f"{cname}_nar_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cname}_narrow.s1p",
            "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.85,
            "f_stop_ghz": 2.02,
            "max_samples": 25,
            "farfield_freqs_ghz": [],
        })
    f, s, _ = mp.read_touchstone(s_sum["s_file"])
    res = mp.find_resonance_in_window(f, s[:, 0, 0], 1.85, 2.02)
    res["L_I_mm"] = L_I
    res["runtime_s"] = s_sum["sim_runtime_s"]
    print(f"  [Cal {'DGS' if with_dgs else 'Base'} L_I={L_I:.2f}] f0={res['f0_ghz']:.4f} GHz, S11={res['s11_min_db']:.2f} dB, BW={res['bw_10db_mhz']:.2f} MHz ({res['runtime_s']:.1f}s)", flush=True)
    return res


def _ff_valid(path: Path) -> dict | None:
    if not path.exists():
        return None
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
        ff = d.get("farfield_results", {})
        if not ff:
            return None
        for info in ff.values():
            if not Path(info["E_csv"]).exists() or not Path(info["H_csv"]).exists():
                return None
        if not (Path(d.get("sim_work_dir", "")) / "proj.msf").exists():
            return None
        return d
    except Exception:
        return None


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    # 1. Fast narrowband L_I calibration on A1_base (1.85-2.02 GHz)
    base_candidates = {}
    for li in [10.0, 12.0, 13.5, 15.0]:
        base_candidates[li] = narrow_check(lib, li, with_dgs=False)

    # Also test intermediate point around the best base L_I if needed
    best_li = min(base_candidates, key=lambda k: base_candidates[k]["s11_min_db"])
    dgs_candidates = {}
    dgs_candidates[best_li] = narrow_check(lib, best_li, with_dgs=True)

    # Check if both meet base < -15 dB and dgs < -10 dB; if not, test neighboring L_I values
    trial_lis = [11.0, 12.5, 13.0, 14.0, 14.5, 16.0]
    for li in trial_lis:
        b_ok = base_candidates[best_li]["s11_min_db"] < -15.0
        d_ok = dgs_candidates[best_li]["s11_min_db"] < -10.0
        if b_ok and d_ok:
            break
        if li not in base_candidates:
            base_candidates[li] = narrow_check(lib, li, with_dgs=False)
        if base_candidates[li]["s11_min_db"] < -15.0:
            if li not in dgs_candidates:
                dgs_candidates[li] = narrow_check(lib, li, with_dgs=True)
            if dgs_candidates[li]["s11_min_db"] < -10.0:
                best_li = li
                break
            # Keep best joint compromise
            if dgs_candidates[li]["s11_min_db"] < dgs_candidates[best_li]["s11_min_db"]:
                best_li = li

    # Final pick: among L_I with base < -15 dB and dgs < -10 dB, pick deepest base S11
    both_pass = [
        li for li in dgs_candidates
        if base_candidates[li]["s11_min_db"] < -15.0 and dgs_candidates[li]["s11_min_db"] < -10.0
    ]
    if both_pass:
        best_li = min(both_pass, key=lambda k: base_candidates[k]["s11_min_db"] + 0.5 * dgs_candidates[k]["s11_min_db"])
    print(f"\n==> Selected matched inset L_I = {best_li:.2f} mm (base={base_candidates[best_li]['s11_min_db']:.2f} dB, dgs={dgs_candidates[best_li]['s11_min_db']:.2f} dB)", flush=True)

    # 2. Full broadband (1.5-6.5 GHz) + discrete FF ([f0, 2*f0]) for A1_base_matched and A1_dgs_matched
    def run_full_pair(cell_name: str, dgs: dict | None, ff_freqs_override: list[float] | None = None) -> tuple[dict, dict, dict, dict, dict]:
        sp_path = DATA_DIR / f"{cell_name}_sp_summary.json"
        s1p_path = DATA_DIR / f"{cell_name}_sparam.s1p"
        if sp_path.exists() and s1p_path.exists():
            sp_sum = json.loads(sp_path.read_text(encoding="utf-8"))
        else:
            build_a1_cell(lib, cell_name, L_I=best_li, dgs=dgs, save_geom=True)
            sp_sum = run_rfpro_job({
                "cell": cell_name,
                "analysis_name": f"Mom_{cell_name}_sp",
                "summary_filename": f"{cell_name}_sp_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"{cell_name}_sparam.s1p",
                "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
                "feed_type": "TML",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "adaptive",
                "f_start_ghz": 1.5,
                "f_stop_ghz": 6.5,
                "max_samples": 55,
                "farfield_freqs_ghz": [],
            })
        f_arr, s_arr, _ = mp.read_touchstone(sp_sum["s_file"])
        r_f0 = mp.find_resonance_in_window(f_arr, s_arr[:, 0, 0], 1.80, 2.02)
        r_2f0 = mp.find_resonance_in_window(f_arr, s_arr[:, 0, 0], 3.30, 4.05)
        r_3f0 = mp.find_resonance_in_window(f_arr, s_arr[:, 0, 0], 5.00, 6.20)
        ff_pts = ff_freqs_override if ff_freqs_override is not None else [round(r_f0["f0_ghz"], 4), round(r_2f0["f0_ghz"], 4)]

        ff_path = DATA_DIR / f"{cell_name}_ff_summary.json"
        ff_sum = _ff_valid(ff_path)
        if ff_sum is None:
            ff_sum = run_rfpro_job({
                "cell": cell_name,
                "analysis_name": f"Mom_{cell_name}_ff",
                "summary_filename": f"{cell_name}_ff_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"{cell_name}_ffpts.s1p",
                "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
                "feed_type": "TML",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "single_only",
                "farfield_freqs_ghz": ff_pts,
                "ff_res_deg": 2,
                "pol_axis": "y",
            })
        return sp_sum, ff_sum, r_f0, r_2f0, r_3f0

    b_sp, b_ff, b_f0, b_2f0, b_3f0 = run_full_pair("A1_base_matched", dgs=None)
    d_sp, d_ff, d_f0, d_2f0, d_3f0 = run_full_pair(
        "A1_dgs_matched", dgs=DGS_CFG,
        ff_freqs_override=[round(b_f0["f0_ghz"], 4), round(b_2f0["f0_ghz"], 4)],
    )

    bk = sorted(b_ff["farfield_results"].keys(), key=lambda k: float(k.replace("MHz", "")))
    dk = sorted(d_ff["farfield_results"].keys(), key=lambda k: float(k.replace("MHz", "")))
    b_ff0, b_ff2 = b_ff["farfield_results"][bk[0]], b_ff["farfield_results"][bk[1]]
    d_ff0, d_ff2 = d_ff["farfield_results"][dk[0]], d_ff["farfield_results"][dk[1]]
    b_p0 = mp.extract_pattern_metrics(b_ff0["E_csv"], b_ff0["H_csv"])
    b_p2 = mp.extract_pattern_metrics(b_ff2["E_csv"], b_ff2["H_csv"])
    d_p0 = mp.extract_pattern_metrics(d_ff0["E_csv"], d_ff0["H_csv"])
    d_p2 = mp.extract_pattern_metrics(d_ff2["E_csv"], d_ff2["H_csv"])

    # Also grab |S11| on DGS at base 2f0
    fd, sd, _ = mp.read_touchstone(d_sp["s_file"])
    i_d2 = int(np.argmin(np.abs(fd / 1e9 - b_2f0["f0_ghz"])))
    s11_dgs_at_b2f0 = round(float(mp.s_db(sd[i_d2 : i_d2 + 1, 0, 0])[0]), 3)

    rad_supp = round(10.0 * np.log10(max(b_ff2["radiated_power_W"], 1e-30) / max(d_ff2["radiated_power_W"], 1e-30)), 3)
    bs_supp = round(b_p2["gain_broadside_dBi"] - d_p2["gain_broadside_dBi"], 3)
    epk_supp = round(b_p2["gain_peak_E_dBi"] - d_p2["gain_peak_E_dBi"], 3)
    gain_drop = round(b_p0["gain_broadside_dBi"] - d_p0["gain_broadside_dBi"], 3)
    f0_shift = round(100.0 * (d_f0["f0_ghz"] - b_f0["f0_ghz"]) / b_f0["f0_ghz"], 3)

    # 3. Headless surface current |J_surf| maps at 2*f0 on a SHARED color scale
    b_work = Path(b_ff["sim_work_dir"])
    d_work = Path(d_ff["sim_work_dir"])
    f2_ghz = b_2f0["f0_ghz"]

    b_mesh = mcp.parse_mom_msh(b_work / "proj.msh")
    _, b_bc, _ = mcp.load_msf_branch_currents(b_work / "proj.msf", f2_ghz, {1: 1.0})
    _, b_jmag = mcp.compute_cell_jsurf(b_mesh, b_bc)
    top_vals_b = np.array([b_jmag[c] for c in b_mesh["cells"] if abs(b_mesh["cell_z"][c] - b_mesh["z_max"]) < 1e-5])
    shared_vmax = float(np.percentile(top_vals_b, 98.5))

    j_base_stats = mcp.plot_jsurf_map(
        b_mesh, b_jmag, FIG_CURR / "A1_base_matched_Jsurf_2f0.png",
        title=f"A1_base_matched |J_surf| @ {f2_ghz:.3f} GHz (2f₀, L_I={best_li:.1f} mm)",
        vmax=shared_vmax, xlim_mm=(-32, 32), ylim_mm=(-42, 32),
    )
    j_dgs_stats = mcp.export_jsurf_from_work_dir(
        d_work, f2_ghz, FIG_CURR / "A1_dgs_matched_Jsurf_2f0.png",
        title=f"A1_dgs_matched |J_surf| @ {f2_ghz:.3f} GHz (2f₀, H-DGS, L_I={best_li:.1f} mm)",
        vmax=shared_vmax, xlim_mm=(-32, 32), ylim_mm=(-42, 32),
        overlay_outline_polys_mm=[
            alu.h_dgs_slot_pts(0.0, -BASE_GEOM["L"] / 2.0 - DGS_CFG["d"], DGS_CFG["L_d"], DGS_CFG["W_d"], DGS_CFG["W_inner"], DGS_CFG["g"])
        ],
    )
    print(f"\n  [|J_surf| @ 2f0] Base p98={j_base_stats['j_p98_A_per_m']:.2f} A/m, DGS p98={j_dgs_stats['j_p98_A_per_m']:.2f} A/m (shared vmax={shared_vmax:.2f} A/m)", flush=True)

    # 4. Plots
    mp.plot_a1_s11_comparison(
        DATA_DIR / "A1_base_matched_sparam.s1p",
        DATA_DIR / "A1_dgs_matched_sparam.s1p",
        FIG_A / "A1_matched_s11_comparison.png",
        f0_ghz=b_f0["f0_ghz"],
    )
    mp.plot_a1_patterns(
        b_ff0["E_csv"], b_ff0["H_csv"],
        d_ff0["E_csv"], d_ff0["H_csv"],
        b_ff2["E_csv"], b_ff2["H_csv"],
        d_ff2["E_csv"], d_ff2["H_csv"],
        f0_ghz=b_f0["f0_ghz"],
        f2_ghz=b_2f0["f0_ghz"],
        out_png=FIG_A / "A1_matched_patterns_f0_2f0.png",
    )

    # 5. Append into existing A1_metrics.json (keeping exact-paper results untouched!)
    metrics_path = DATA_DIR / "A1_metrics.json"
    metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
    matched_block = {
        "L_I_matched_mm": best_li,
        "cal_sweep_base": {str(k): v for k, v in sorted(base_candidates.items())},
        "cal_sweep_dgs": {str(k): v for k, v in sorted(dgs_candidates.items())},
        "A1_base_matched": {
            "f0": b_f0, "2f0": b_2f0, "3f0": b_3f0,
            "ff_f0": {**b_ff0, **b_p0}, "ff_2f0": {**b_ff2, **b_p2},
            "sp_runtime_s": b_sp["sim_runtime_s"], "ff_runtime_s": b_ff["sim_runtime_s"],
        },
        "A1_dgs_matched": {
            "f0": d_f0, "2f0_window": d_2f0, "s11_at_base_2f0_db": s11_dgs_at_b2f0,
            "ff_f0": {**d_ff0, **d_p0}, "ff_2f0": {**d_ff2, **d_p2},
            "sp_runtime_s": d_sp["sim_runtime_s"], "ff_runtime_s": d_ff["sim_runtime_s"],
        },
        "comparison": {
            "f0_shift_pct": f0_shift,
            "gain_drop_f0_dB": gain_drop,
            "second_harmonic_rad_power_suppression_dB": rad_supp,
            "second_harmonic_broadside_gain_suppression_dB": bs_supp,
            "second_harmonic_Epeak_gain_suppression_dB": epk_supp,
        },
        "surface_currents_2f0": {
            "base": j_base_stats,
            "dgs": j_dgs_stats,
            "shared_vmax_A_per_m": round(shared_vmax, 4),
            "p98_ratio_dB": round(20.0 * np.log10(max(j_base_stats["j_p98_A_per_m"], 1e-9) / max(j_dgs_stats["j_p98_A_per_m"], 1e-9)), 3),
        },
        "gate_1_matched": {
            "base_s11_lt_m15dB": b_f0["s11_min_db"] < -15.0,
            "dgs_s11_lt_m10dB": d_f0["s11_min_db"] < -10.0,
            "dgs_f0_shift_lt_2pct": abs(f0_shift) < 2.0,
            "dgs_gain_drop_lt_0p5dB": gain_drop < 0.5,
            "dgs_2f0_supp_ge_15dB": max(rad_supp, bs_supp, epk_supp) >= 15.0,
            "dgs_fb_ge_10dB": d_p0["fb_ratio_dB"] >= 10.0,
        },
    }
    metrics["matched_inset_variant"] = matched_block
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ A1 MATCHED-INSET POLISH SUMMARY ================", flush=True)
    print(f"L_I_matched = {best_li:.2f} mm", flush=True)
    print(json.dumps(matched_block["comparison"], indent=2), flush=True)
    print(json.dumps(matched_block["gate_1_matched"], indent=2), flush=True)


if __name__ == "__main__":
    main()
