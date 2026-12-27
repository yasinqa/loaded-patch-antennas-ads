"""Step 6A-1: Track B3 — H-Shaped DGS on B0_base (Sung 2003 concept).

Keeps locked B0_base top copper 100% identical (W=48.40, L=40.97, W_f=4.80,
g_i=1.00, L_I=13.44 mm) on finite 90x90 mm cond2 (RT/duroid 5880 h=1.575 mm).
Tunes H-DGS stopband around B0_base's actual 2nd harmonic (4.658 GHz).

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
DATA_DIR = ROOT / "data" / "track_b" / "B3_h_dgs"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

GND_SIZE = 90.0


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


def build_dgs_line_cell(lib: de.Library, cell_name: str, W_f: float, dgs: dict, gnd_size: float = 60.0) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hl = gnd_size / 2.0
    line_poly = alu.rect_pts(-W_f / 2.0, -hl, +W_f / 2.0, +hl)
    gnd_outer = alu.rect_pts(-hl, -hl, +hl, +hl)
    h_pts = alu.h_dgs_slot_pts(
        x_center=0.0, y_bottom=-dgs["L_d"] / 2.0,
        L_d=dgs["L_d"], W_d=dgs["W_d"], W_inner=dgs["W_inner"], g=dgs["g"],
    )
    alu.add_polygon_uu(design, cond, line_poly)
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [h_pts])
    alu.add_pin_dot(design, cond, "sig_p1", "P1_plus", 0.0, -hl, angle=270.0)
    alu.add_pin_dot(design, cond2, "gnd", "P1_minus", 0.0, -hl, angle=270.0)
    alu.add_pin_dot(design, cond, "sig_p2", "P2_plus", 0.0, +hl, angle=90.0)
    alu.add_pin_dot(design, cond2, "gnd", "P2_minus", 0.0, +hl, angle=90.0)
    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)


def build_b3_patch_cell(
    lib: de.Library,
    cell_name: str,
    geom: dict,
    dgs: dict,
    d_offset: float,
    placement_mode: str = "below",
    L_I_override: float | None = None,
    save_geom: bool = True,
) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    hl_g = GND_SIZE / 2.0
    y_port = -hl_g
    li = geom["L_I"] if L_I_override is None else L_I_override
    patch_pts = alu.inset_patch_pts(W=geom["W"], L=geom["L"], W_f=geom["W_f"], W_I=geom["g_i"], L_I=li, y_port=y_port)
    gnd_outer = alu.rect_pts(-hl_g, -hl_g, +hl_g, +hl_g)
    if placement_mode == "under_inset":
        # Sung 2003 exact placement tucked under the inset feedline
        y_dgs_bot = -geom["L"] / 2.0 - d_offset
        y_dgs_top = y_dgs_bot + dgs["L_d"]
        assert y_dgs_top < -2.0, f"under_inset H-DGS top {y_dgs_top:.2f} too close to patch center"
        assert y_dgs_bot > y_port + 2.0, f"under_inset H-DGS bottom {y_dgs_bot:.2f} too close to y_port={y_port:.2f}"
    elif placement_mode == "below":
        y_dgs_top = -geom["L"] / 2.0 - d_offset
        y_dgs_bot = y_dgs_top - dgs["L_d"]
        assert y_dgs_bot > y_port + 2.0, f"H-DGS bottom {y_dgs_bot:.2f} too close to y_port={y_port:.2f}"
    else:
        raise ValueError(f"Unknown placement_mode: {placement_mode}")
    h_pts = alu.h_dgs_slot_pts(
        x_center=0.0, y_bottom=y_dgs_bot,
        L_d=dgs["L_d"], W_d=dgs["W_d"], W_inner=dgs["W_inner"], g=dgs["g"],
    )
    alu.add_polygon_uu(design, cond, patch_pts)
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [h_pts])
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
            [patch_pts], gnd_outer, [h_pts], pins,
            title=f"{cell_name} [{placement_mode}] (Ld={dgs['L_d']:.2f}, Wd={dgs['W_d']:.2f}, g={dgs['g']:.2f}, d={d_offset:.1f})",
            zoom_box=(-16.0, 16.0, -44.0, -2.0),
        )
    return patch_pts, h_pts


def stitch_s1p(bb_path: Path, nb_path: Path, out_path: Path, f_lo_ghz: float = 2.30, f_hi_ghz: float = 2.60) -> tuple[np.ndarray, np.ndarray]:
    fb, sb, z0 = mp.read_touchstone(bb_path)
    fn, sn, _ = mp.read_touchstone(nb_path)
    mask_out = (fb / 1e9 < f_lo_ghz) | (fb / 1e9 > f_hi_ghz)
    f_all = np.concatenate([fb[mask_out], fn])
    s_all = np.concatenate([sb[mask_out, 0, 0], sn[:, 0, 0]])
    order = np.argsort(f_all)
    f_all, s_all = f_all[order], s_all[order]
    lines = ["! Stitched broadband + narrowband (B3_h_dgs)", f"# GHz S RI R {z0:.6g}"]
    for ff, zz in zip(f_all, s_all):
        lines.append(f"{float(ff)/1e9:.9f} {zz.real:.9e} {zz.imag:.9e}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return f_all, s_all


def pick_ff(ff_dict: dict, target_ghz: float) -> dict:
    k = min(ff_dict.keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - target_ghz))
    info = dict(ff_dict[k])
    info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
    return info


def plot_b3_s11(b0_s1p: Path, b3_s1p: Path, b3_f0: dict, f_2f0: float, s11_2f0_b3: float, out_png: Path) -> None:
    fb, sb, _ = mp.read_touchstone(b0_s1p)
    f3, s3, _ = mp.read_touchstone(b3_s1p)
    fig, ax = plt.subplots(figsize=(9.6, 5.0), dpi=150)
    ax.plot(fb / 1e9, mp.s_db(sb[:, 0, 0]), color="#1f77b4", linestyle="--", linewidth=1.7, label="B0_base (solid ground)")
    ax.plot(f3 / 1e9, mp.s_db(s3[:, 0, 0]), color="#d62728", linewidth=2.0, label=f"B3_h_dgs (f₀={b3_f0['f0_ghz']:.3f} GHz, {b3_f0['s11_min_db']:.1f} dB)")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    ax.axvline(f_2f0, color="#e67e22", linestyle="-.", linewidth=1.1, alpha=0.7, label=f"2f₀ = {f_2f0:.3f} GHz (B3 |S11|={s11_2f0_b3:.2f} dB)")
    ax.set_title("B3_h_dgs vs. B0_base (RT/duroid 5880 h=1.575 mm): Broadband |S11|", fontsize=11.2, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(1.2, 8.0)
    ax.set_ylim(-38, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.3)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def plot_b3_patterns(b0_f0: dict, b3_f0: dict, b0_2f0: dict, b3_2f0: dict, out_png: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 9.2), subplot_kw={"projection": "polar"}, dpi=150)
    for row_i, (i0, i3, lbl) in enumerate([
        (b0_f0, b3_f0, f"Fundamental f₀ ≈ {b3_f0['freq_ghz']:.3f} GHz"),
        (b0_2f0, b3_2f0, f"2nd Harmonic 2f₀ = {b0_2f0['freq_ghz']:.3f} GHz"),
    ]):
        for col_i, (ck, plbl) in enumerate([("E_csv", "E-plane (y–z, φ = 90°)"), ("H_csv", "H-plane (x–z, φ = 0°)")]):
            ax = axes[row_i, col_i]
            d0 = pd.read_csv(i0[ck])
            d3 = pd.read_csv(i3[ck])
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
            ax.plot(np.deg2rad(d0["theta_deg"]), np.maximum(d0["gain_copol_dBi"], -35.0), color="#1f77b4", linestyle="--", linewidth=1.7, label="B0_base co")
            ax.plot(np.deg2rad(d3["theta_deg"]), np.maximum(d3["gain_copol_dBi"], -35.0), color="#d62728", linewidth=2.0, label="B3_h_dgs co")
            ax.plot(np.deg2rad(d3["theta_deg"]), np.maximum(d3["gain_xpol_dBi"], -35.0), color="#d62728", linestyle=":", linewidth=1.1, label="B3_h_dgs xpol")
            ax.set_rlim(-35, 10)
            ax.set_yticks([-30, -20, -10, 0, 10])
            ax.set_title(f"{lbl}\n{plbl}", fontsize=10.0, fontweight="bold", pad=12)
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.24), ncol=3, fontsize=7.6)
    fig.suptitle("B3_h_dgs vs. B0_base: Realized Gain Patterns @ f₀ & 2f₀ (dBi)", fontsize=12.0, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def calibrate_dgs_2port(
    lib: de.Library,
    geom: dict,
    b0_f0_ghz: float,
    b0_2f0_ghz: float,
    p2_ports: list[dict],
    init_dgs: dict,
    prefix: str,
    max_iters: int = 3,
) -> tuple[dict, list[dict]]:
    dgs = dict(init_dgs)
    cal_hist = []
    for it in range(1, max_iters + 1):
        cname = f"{prefix}_iter{it}"
        sum_p = DATA_DIR / f"{cname}_summary.json"
        s2p_p = DATA_DIR / f"{cname}.s2p"
        meta_p = DATA_DIR / f"{cname}_meta.json"
        if sum_p.exists() and s2p_p.exists() and meta_p.exists():
            saved_meta = json.loads(meta_p.read_text(encoding="utf-8"))
            if (
                abs(saved_meta.get("W_d", -1) - init_dgs["W_d"]) < 1e-6
                and abs(saved_meta.get("g", -1) - init_dgs["g"]) < 1e-6
            ):
                csum = json.loads(sum_p.read_text(encoding="utf-8"))
                dgs = saved_meta
            else:
                csum = None
        else:
            csum = None
        if csum is None:
            build_dgs_line_cell(lib, cname, W_f=geom["W_f"], dgs=dgs, gnd_size=60.0)
            csum = run_rfpro_job({
                "cell": cname,
                "analysis_name": f"Mom_{cname}",
                "summary_filename": f"{cname}_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"{cname}.s2p",
                "ports": p2_ports,
                "feed_type": "TML",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 16,
                "sweep_mode": "adaptive",
                "f_start_ghz": 1.5,
                "f_stop_ghz": 6.5,
                "max_samples": 45,
                "farfield_freqs_ghz": [],
            })
            meta_p.write_text(json.dumps(dgs, indent=2), encoding="utf-8")

        fc, Sc, _ = mp.read_touchstone(csum["s_file"])
        fg = fc / 1e9
        s21_db = mp.s_db(Sc[:, 1, 0])
        i_min = int(np.argmin(s21_db))
        f_notch = float(fg[i_min])
        s21_min = float(s21_db[i_min])
        s21_f0 = float(s21_db[int(np.argmin(np.abs(fg - b0_f0_ghz)))])
        s21_2f0 = float(s21_db[int(np.argmin(np.abs(fg - b0_2f0_ghz)))])
        rec = {
            "iter": it, **dgs,
            "f_notch_ghz": round(f_notch, 4),
            "s21_min_db": round(s21_min, 2),
            "s21_at_f0_db": round(s21_f0, 2),
            "s21_at_2f0_db": round(s21_2f0, 2),
            "runtime_s": csum["sim_runtime_s"],
        }
        cal_hist.append(rec)
        print(
            f"  [DGS Cal {prefix} {it}] Ld={dgs['L_d']:.2f}, Wd={dgs['W_d']:.2f}, g={dgs['g']:.2f}"
            f" -> notch={f_notch:.3f} GHz ({s21_min:.1f} dB), S21(2f0)={s21_2f0:.1f} dB, S21(f0)={s21_f0:.2f} dB",
            flush=True,
        )
        if s21_2f0 < -20.0 and s21_f0 > -1.0:
            break
        # Scale ONLY L_d toward 4.658 GHz notch (keep W_d, g fixed!)
        scale = min(max(f_notch / b0_2f0_ghz, 0.55), 1.65)
        new_ld = round(dgs["L_d"] * scale, 2)
        if abs(new_ld - dgs["L_d"]) < 0.05:
            break
        dgs = {"L_d": min(max(new_ld, 6.0), 21.0), "W_d": init_dgs["W_d"], "W_inner": geom["W_f"], "g": init_dgs["g"]}

    best_rec = min(cal_hist, key=lambda r: r["s21_at_2f0_db"])
    return {k: best_rec[k] for k in ["L_d", "W_d", "W_inner", "g"]}, cal_hist


def run_placement_trial(
    lib: de.Library,
    geom: dict,
    p1_port: list[dict],
    tag: str,
    dgs: dict,
    placement_mode: str,
    d_offset: float,
    b0_f0_ghz: float,
    b0_2f0_ghz: float,
    b0_ff_2f0: dict,
) -> dict:
    cname = f"B3_h_dgs_try_{tag}"
    sig = {"dgs": dgs, "placement_mode": placement_mode, "d_offset": d_offset}
    sig_p = DATA_DIR / f"{cname}_sig.json"
    nb_sum_p = DATA_DIR / f"{cname}_nb_summary.json"
    ff2_sum_p = DATA_DIR / f"{cname}_ff2_summary.json"
    reuse = (
        sig_p.exists()
        and nb_sum_p.exists()
        and ff2_sum_p.exists()
        and json.loads(sig_p.read_text(encoding="utf-8")) == sig
    )
    if reuse:
        nb_sum = json.loads(nb_sum_p.read_text(encoding="utf-8"))
        ff2_raw = json.loads(ff2_sum_p.read_text(encoding="utf-8"))
    else:
        build_b3_patch_cell(
            lib, cname, geom, dgs, d_offset=d_offset,
            placement_mode=placement_mode, save_geom=False,
        )
        nb_sum = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}_nb",
            "summary_filename": f"{cname}_nb_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cname}_nb.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 2.30,
            "f_stop_ghz": 2.60,
            "max_samples": 45,
            "farfield_freqs_ghz": [],
        })
        ff2_raw = run_rfpro_job({
            "cell": cname,
            "analysis_name": f"Mom_{cname}_ff2",
            "summary_filename": f"{cname}_ff2_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cname}_ff2.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(b0_2f0_ghz, 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
        sig_p.write_text(json.dumps(sig, indent=2), encoding="utf-8")

    fn, sn, _ = mp.read_touchstone(nb_sum["s_file"])
    r_nb = mp.find_resonance_in_window(fn, sn[:, 0, 0], 2.30, 2.60)
    ff2 = pick_ff(ff2_raw["farfield_results"], b0_2f0_ghz)
    f2, s2, _ = mp.read_touchstone(ff2_raw["s_file"])
    s11_2f0_db = float(mp.s_db(s2[:, 0, 0])[int(np.argmin(np.abs(f2 / 1e9 - b0_2f0_ghz)))])
    f0_shift_pct = round(100.0 * (r_nb["f0_ghz"] - b0_f0_ghz) / b0_f0_ghz, 3)
    prad_supp_db = round(float(10.0 * math.log10(max(b0_ff_2f0["radiated_power_W"], 1e-30) / max(ff2["radiated_power_W"], 1e-30))), 3)
    epeak_supp_db = round(float(b0_ff_2f0["gain_peak_E_dBi"] - ff2["gain_peak_E_dBi"]), 3)
    passes_f0_s11 = (abs(f0_shift_pct) <= 1.5) and (r_nb["s11_min_db"] < -12.0)
    passes_supp = (prad_supp_db >= 15.0) and (epeak_supp_db >= 15.0)
    rec = {
        "tag": tag,
        "dgs": dgs,
        "placement_mode": placement_mode,
        "d_offset_mm": d_offset,
        "f0_ghz": r_nb["f0_ghz"],
        "f0_shift_pct": f0_shift_pct,
        "s11_f0_db": r_nb["s11_min_db"],
        "bw_10db_mhz": r_nb["bw_10db_mhz"],
        "s11_2f0_db": round(s11_2f0_db, 3),
        "prad_supp_db": prad_supp_db,
        "epeak_supp_db": epeak_supp_db,
        "passes_f0_and_s11": passes_f0_s11,
        "passes_supp_15dB": passes_supp,
        "rank_tuple": [int(passes_f0_s11), int(passes_supp), round(min(prad_supp_db, epeak_supp_db), 3)],
        "runtime_nb_s": nb_sum["sim_runtime_s"],
        "runtime_ff2_s": ff2_raw["sim_runtime_s"],
    }
    print(
        f"  [Trial {tag}] mode={placement_mode} d={d_offset:.1f} Wd={dgs['W_d']:.2f} Ld={dgs['L_d']:.2f} "
        f"| f0={r_nb['f0_ghz']:.4f} ({f0_shift_pct:+.2f}%) S11={r_nb['s11_min_db']:.2f} dB "
        f"| 2f0: S11={s11_2f0_db:.2f} dB, Prad_supp={prad_supp_db:.2f} dB, Epeak_supp={epeak_supp_db:.2f} dB",
        flush=True,
    )
    return rec


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    b0 = json.loads((B0_DIR / "B0_metrics.json").read_text(encoding="utf-8"))
    geom = b0["locked_geom_mm"]
    b0_f0_ghz = float(b0["resonances"]["f0"]["f0_ghz"])
    b0_2f0_ghz = float(b0["resonances"]["2f0"]["f0_ghz"])
    b0_ff_f0 = b0.get("ff_f0_exact", b0["ff_f0"])
    b0_ff_2f0 = b0["ff_2f0"]
    shared_vmax = float(b0["surface_currents"]["2f0"]["clim_vmax_A_per_m"])

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    # ------------------------------------------------------------------
    # Step 1: Narrow H-DGS 2-port pre-calibration (A1 proportions)
    # ------------------------------------------------------------------
    p2_ports = [
        {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"},
        {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50, "feed_type": "TML"},
    ]
    init_narrow = {"L_d": 14.5, "W_d": 1.80, "W_inner": geom["W_f"], "g": 0.20}
    dgs_narrow, cal_hist = calibrate_dgs_2port(
        lib, geom, b0_f0_ghz, b0_2f0_ghz, p2_ports,
        init_dgs=init_narrow, prefix="B3_h_dgs_cal_narrow", max_iters=3,
    )
    print(f"\n==> Locked Narrow H-DGS (2-port cal): {dgs_narrow}", flush=True)

    # ------------------------------------------------------------------
    # Step 2: Fast 3-way placement screen (BEFORE slow broadband)
    # ------------------------------------------------------------------
    p1_port = [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}]
    placement_trials = []
    for tag, pmode, doff in [
        ("under_inset_d0p1", "under_inset", 0.1),
        ("below_d1p0", "below", 1.0),
        ("below_d3p0", "below", 3.0),
    ]:
        if pmode == "under_inset" and (-geom["L"] / 2.0 - doff + dgs_narrow["L_d"]) >= -2.0:
            print(f"  [Trial {tag}] SKIPPED (y_dgs_top={-geom['L']/2 - doff + dgs_narrow['L_d']:.2f} >= -2.0 mm)", flush=True)
            continue
        tr = run_placement_trial(
            lib, geom, p1_port, tag, dgs_narrow, pmode, doff,
            b0_f0_ghz, b0_2f0_ghz, b0_ff_2f0,
        )
        placement_trials.append(tr)

    # Fallback: if best W_d=1.80, g=0.20 trial has Prad supp in [12, 15) dB, try ONE ultra-narrow slot
    max_prad = max(t["prad_supp_db"] for t in placement_trials)
    if 12.0 <= max_prad < 15.0:
        best_so_far = max(placement_trials, key=lambda t: tuple(t["rank_tuple"]))
        print(f"\n==> Best narrow Prad supp = {max_prad:.2f} dB (< 15 dB); running W_d=1.20, g=0.15 fallback...", flush=True)
        init_ultra = {"L_d": dgs_narrow["L_d"], "W_d": 1.20, "W_inner": geom["W_f"], "g": 0.15}
        dgs_ultra, cal_ultra = calibrate_dgs_2port(
            lib, geom, b0_f0_ghz, b0_2f0_ghz, p2_ports,
            init_dgs=init_ultra, prefix="B3_h_dgs_cal_ultra", max_iters=3,
        )
        cal_hist.extend(cal_ultra)
        tr_u = run_placement_trial(
            lib, geom, p1_port, f"ultra_{best_so_far['tag']}", dgs_ultra,
            best_so_far["placement_mode"], best_so_far["d_offset_mm"],
            b0_f0_ghz, b0_2f0_ghz, b0_ff_2f0,
        )
        placement_trials.append(tr_u)

    winner = max(placement_trials, key=lambda t: tuple(t["rank_tuple"]))
    dgs_locked = dict(winner["dgs"])
    placement_mode = winner["placement_mode"]
    d_offset = float(winner["d_offset_mm"])
    print(f"\n==> WINNER: {winner['tag']} | mode={placement_mode}, d={d_offset:.1f} mm, dgs={dgs_locked}", flush=True)

    # ------------------------------------------------------------------
    # Step 3: Canonical B3_h_dgs rebuild & cache invalidation
    # ------------------------------------------------------------------
    config_sig = {"dgs": dgs_locked, "placement_mode": placement_mode, "d_offset": d_offset}
    sig_path = DATA_DIR / "B3_h_dgs_config_sig.json"
    old_sig = json.loads(sig_path.read_text(encoding="utf-8")) if sig_path.exists() else None
    if old_sig != config_sig:
        print("  Canonical B3_h_dgs config changed -> clearing stale cached files...", flush=True)
        for stale in [
            "B3_h_dgs_nb_summary.json", "B3_h_dgs_narrow.s1p",
            "B3_h_dgs_h2_summary.json", "B3_h_dgs_h2.s1p",
            "B3_h_dgs_bb_summary.json", "B3_h_dgs_broadband_raw.s1p",
            "B3_h_dgs_ff_f0_summary.json", "B3_h_dgs_ff_f0.s1p",
            "B3_h_dgs_ff_2f0_summary.json", "B3_h_dgs_ff_2f0.s1p",
        ]:
            sp = DATA_DIR / stale
            if sp.exists():
                sp.unlink()
        sig_path.write_text(json.dumps(config_sig, indent=2), encoding="utf-8")

    patch_pts, h_pts = build_b3_patch_cell(
        lib, "B3_h_dgs", geom, dgs_locked, d_offset=d_offset,
        placement_mode=placement_mode, save_geom=True,
    )

    nb_sum_p = DATA_DIR / "B3_h_dgs_nb_summary.json"
    nb_s1p_p = DATA_DIR / "B3_h_dgs_narrow.s1p"
    if nb_sum_p.exists() and nb_s1p_p.exists():
        nb_sum = json.loads(nb_sum_p.read_text(encoding="utf-8"))
    else:
        nb_sum = run_rfpro_job({
            "cell": "B3_h_dgs",
            "analysis_name": "Mom_B3_h_dgs_nb",
            "summary_filename": "B3_h_dgs_nb_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B3_h_dgs_narrow.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 2.30,
            "f_stop_ghz": 2.60,
            "max_samples": 45,
            "farfield_freqs_ghz": [],
        })
    fn, sn, _ = mp.read_touchstone(nb_sum["s_file"])
    r_nb = mp.find_resonance_in_window(fn, sn[:, 0, 0], 2.30, 2.60)
    print(f"  [B3 canonical NB] f0={r_nb['f0_ghz']:.4f} GHz, S11={r_nb['s11_min_db']:.2f} dB, BW={r_nb['bw_10db_mhz']:.2f} MHz", flush=True)

    # Full broadband sweep 1.2-8.0 GHz + stitch
    bb_sum_p = DATA_DIR / "B3_h_dgs_bb_summary.json"
    bb_s1p_p = DATA_DIR / "B3_h_dgs_broadband_raw.s1p"
    if bb_sum_p.exists() and bb_s1p_p.exists():
        bb_sum = json.loads(bb_sum_p.read_text(encoding="utf-8"))
    else:
        bb_sum = run_rfpro_job({
            "cell": "B3_h_dgs",
            "analysis_name": "Mom_B3_h_dgs_bb",
            "summary_filename": "B3_h_dgs_bb_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B3_h_dgs_broadband_raw.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 16,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.20,
            "f_stop_ghz": 8.00,
            "max_samples": 65,
            "farfield_freqs_ghz": [],
        })

    s1p_out = DATA_DIR / "B3_h_dgs_sparam.s1p"
    f_all, s_all = stitch_s1p(bb_s1p_p, nb_s1p_p, s1p_out, 2.30, 2.60)
    res_f0 = mp.find_resonance_in_window(f_all, s_all, 2.30, 2.60)
    s11_2f0_b3 = float(mp.s_db(s_all)[int(np.argmin(np.abs(f_all / 1e9 - b0_2f0_ghz)))])
    f0_shift_pct = round(100.0 * (res_f0["f0_ghz"] - b0_f0_ghz) / b0_f0_ghz, 3)

    # Separate standalone single_only FF at f0 and 2f0 (matches B0_base ff_f0_exact mesh!)
    ff0_p = DATA_DIR / "B3_h_dgs_ff_f0_summary.json"
    if ff0_p.exists():
        ff0_raw = json.loads(ff0_p.read_text(encoding="utf-8"))
    else:
        ff0_raw = run_rfpro_job({
            "cell": "B3_h_dgs",
            "analysis_name": "Mom_B3_h_dgs_ff_f0",
            "summary_filename": "B3_h_dgs_ff_f0_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B3_h_dgs_ff_f0.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(res_f0["f0_ghz"], 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
    ff2_p = DATA_DIR / "B3_h_dgs_ff_2f0_summary.json"
    if ff2_p.exists():
        ff2_raw = json.loads(ff2_p.read_text(encoding="utf-8"))
    else:
        ff2_raw = run_rfpro_job({
            "cell": "B3_h_dgs",
            "analysis_name": "Mom_B3_h_dgs_ff_2f0",
            "summary_filename": "B3_h_dgs_ff_2f0_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B3_h_dgs_ff_2f0.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(b0_2f0_ghz, 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })

    ff_f0 = pick_ff(ff0_raw["farfield_results"], res_f0["f0_ghz"])
    ff_2f0 = pick_ff(ff2_raw["farfield_results"], b0_2f0_ghz)

    # Compute suppressions vs B0_base
    gain_drop_f0 = round(float(b0_ff_f0["realized_gain_broadside_dBi"] - ff_f0["realized_gain_broadside_dBi"]), 3)
    prad_supp_db = round(float(10.0 * math.log10(max(b0_ff_2f0["radiated_power_W"], 1e-30) / max(ff_2f0["radiated_power_W"], 1e-30))), 3)
    epeak_supp_db = round(float(b0_ff_2f0["gain_peak_E_dBi"] - ff_2f0["gain_peak_E_dBi"]), 3)

    # Surface current @ 2f0 on EXACT B0_base colorbar scale
    work_dir_2f0 = Path(ff2_raw["sim_work_dir"])
    mesh = mcp.parse_mom_msh(work_dir_2f0 / "proj.msh")
    actual_f, bc, _ = mcp.load_msf_branch_currents(work_dir_2f0 / "proj.msf", b0_2f0_ghz, {1: 1.0})
    _, jm = mcp.compute_cell_jsurf(mesh, bc)
    body_b3 = np.array([
        jm[c] for c in mesh["cells"]
        if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
        and abs(mesh["centroids"][c][0] * 1e3) < 22.0
        and -18.0 < mesh["centroids"][c][1] * 1e3 < 18.0
    ])
    j_p98_b3 = float(np.percentile(body_b3, 98.0)) if len(body_b3) else 0.0
    j_mean_b3 = float(np.mean(body_b3)) if len(body_b3) else 0.0
    j_stat = mcp.plot_jsurf_map(
        mesh, jm, FIG_CURR / "B3_h_dgs_Jsurf_2f0.png",
        title=f"B3_h_dgs [{placement_mode}] |J_surf| @ {b0_2f0_ghz:.3f} GHz (Shared B0 Scale)",
        vmax=shared_vmax, xlim_mm=(-30, 30), ylim_mm=(-35, 25),
        overlay_outline_polys_mm=[patch_pts],
    )
    j_stat["patch_body_p98_A_per_m"] = round(j_p98_b3, 2)
    j_stat["patch_body_mean_A_per_m"] = round(j_mean_b3, 2)
    b0_j_mean = float(b0["surface_currents"]["2f0"]["j_mean_A_per_m"])
    b0_j_p98 = float(b0["surface_currents"]["2f0"]["j_p98_A_per_m"])
    j_stat["body_mean_supp_dB"] = round(float(20.0 * math.log10(max(b0_j_mean, 1e-12) / max(j_mean_b3, 1e-12))), 2)
    j_stat["body_p98_supp_dB"] = round(float(20.0 * math.log10(max(b0_j_p98, 1e-12) / max(j_p98_b3, 1e-12))), 2)

    plot_b3_s11(B0_DIR / "B0_base_sparam.s1p", s1p_out, res_f0, b0_2f0_ghz, s11_2f0_b3, FIG_B / "B3_s11_vs_B0.png")
    plot_b3_patterns(b0_ff_f0, ff_f0, b0_ff_2f0, ff_2f0, FIG_B / "B3_patterns_vs_B0.png")

    metrics = {
        "locked_top_cu_geom_mm": geom,
        "locked_dgs_mm": dgs_locked,
        "placement_mode": placement_mode,
        "d_offset_mm": d_offset,
        "winner_tag": winner["tag"],
        "dgs_2port_cal": cal_hist,
        "placement_trials": placement_trials,
        "f0": res_f0,
        "f0_shift_pct_vs_B0": f0_shift_pct,
        "s11_at_B0_2f0_db": round(s11_2f0_b3, 3),
        "ff_f0": ff_f0,
        "ff_2f0": ff_2f0,
        "comparison_vs_B0": {
            "b0_ff_f0_used": "ff_f0_exact" if "ff_f0_exact" in b0 else "ff_f0",
            "b0_gain_f0_dBi": b0_ff_f0["realized_gain_broadside_dBi"],
            "gain_drop_f0_dB": gain_drop_f0,
            "second_harmonic_prad_supp_dB": prad_supp_db,
            "second_harmonic_Epeak_supp_dB": epeak_supp_db,
            "jsurf_body_mean_supp_dB": j_stat["body_mean_supp_dB"],
            "jsurf_body_p98_supp_dB": j_stat["body_p98_supp_dB"],
        },
        "surface_current_2f0": j_stat,
        "runtimes_s": {
            "nb": nb_sum["sim_runtime_s"],
            "bb": bb_sum["sim_runtime_s"],
            "ff_f0": ff0_raw["sim_runtime_s"],
            "ff_2f0": ff2_raw["sim_runtime_s"],
        },
        "gate_6a_b3": {
            "f0_within_1p5pct": abs(f0_shift_pct) <= 1.5,
            "s11_f0_lt_m12dB": res_f0["s11_min_db"] < -12.0,
            "s11_2f0_gt_m2dB": s11_2f0_b3 > -2.0,
            "gain_drop_lt_0p5dB": gain_drop_f0 < 0.5,
            "prad_supp_ge_15dB": prad_supp_db >= 15.0,
            "epeak_supp_ge_15dB": epeak_supp_db >= 15.0,
            "fb_ge_12dB": ff_f0["fb_ratio_dB"] >= 12.0,
        },
    }
    mpath = DATA_DIR / "B3_metrics.json"
    mpath.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 6A — B3_h_dgs SUMMARY ================", flush=True)
    print(f"Winner={winner['tag']} ({placement_mode}, d={d_offset:.1f} mm, Wd={dgs_locked['W_d']:.2f}, Ld={dgs_locked['L_d']:.2f}, g={dgs_locked['g']:.2f})", flush=True)
    print(f"f0={res_f0['f0_ghz']:.4f} GHz ({f0_shift_pct:+.2f}%), S11={res_f0['s11_min_db']:.2f} dB, BW={res_f0['bw_10db_mhz']:.2f} MHz", flush=True)
    print(f"G_real(f0)={ff_f0['realized_gain_broadside_dBi']:.2f} dBi (drop={gain_drop_f0:+.3f} dB vs B0), FB={ff_f0['fb_ratio_dB']:.2f} dB", flush=True)
    print(f"2f0 ({b0_2f0_ghz:.3f} GHz): S11={s11_2f0_b3:.2f} dB, P_rad supp={prad_supp_db:.2f} dB, E-peak supp={epeak_supp_db:.2f} dB", flush=True)
    print(json.dumps(metrics["gate_6a_b3"], indent=2), flush=True)


if __name__ == "__main__":
    main()
