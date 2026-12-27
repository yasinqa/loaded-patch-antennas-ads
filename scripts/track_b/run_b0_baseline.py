"""Phase 5 Orchestrator: Track B Unified Baseline (B0_base @ 2.45 GHz).

Common Rogers RT/duroid 5880 (er=2.2, h=1.575 mm, tan_delta=0.0009),
sheet Cu (5.8e7 S/m), finite 90x90 mm cond2 ground (NO bottom cover).
Calibrates (W=48.40 mm, L, W_f, g_i=1.00 mm, L_I) to f0=2.450 +- 0.005 GHz
and |S11(f0)| < -20 dB, then runs broadband 1.20-8.00 GHz + stitched narrowband
+ far-fields at f0 and 2f0 + headless |J_surf| maps.

Runs under ADS 2027 embedded Python (3.14.6).
STOPS AT GATE 5.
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
SUBST_NAME = "rt5880_1p575mm"
SUBST_FILE = f"{SUBST_NAME}.subst"
DATA_DIR = ROOT / "data" / "track_b" / "B0_base"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

# Fixed unified Track B parameters (mm)
PATCH_W = 48.40
GND_SIZE = 90.0
G_I = 1.00         # inset gap width
W_F_NOM = 4.85     # analytical 50-ohm width on er=2.2, h=1.575 mm (4.853 mm)
L_START = 40.50
LI_START = 13.00
TARGET_F0 = 2.450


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


def build_line50_cell(lib: de.Library, cell_name: str, W_f: float, gnd_size: float = 60.0) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    hl = gnd_size / 2.0
    hw = gnd_size / 2.0
    line_poly = alu.rect_pts(-W_f / 2.0, -hl, +W_f / 2.0, +hl)
    gnd_outer = alu.rect_pts(-hw, -hl, +hw, +hl)
    alu.add_polygon_uu(design, cond, line_poly)
    alu.add_polygon_uu(design, cond2, gnd_outer)

    alu.add_pin_dot(design, cond, "sig_p1", "P1_plus", 0.0, -hl, angle=270.0)
    alu.add_pin_dot(design, cond2, "gnd", "P1_minus", 0.0, -hl, angle=270.0)
    alu.add_pin_dot(design, cond, "sig_p2", "P2_plus", 0.0, +hl, angle=90.0)
    alu.add_pin_dot(design, cond2, "gnd", "P2_minus", 0.0, +hl, angle=90.0)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)


def build_b0_patch_cell(
    lib: de.Library, cell_name: str, W: float, L: float, W_f: float, g_i: float, L_I: float, save_geom: bool = False
) -> list[tuple[float, float]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    hl_g = GND_SIZE / 2.0
    y_port = -hl_g
    patch_pts = alu.inset_patch_pts(W=W, L=L, W_f=W_f, W_I=g_i, L_I=L_I, y_port=y_port)
    gnd_outer = alu.rect_pts(-hl_g, -hl_g, +hl_g, +hl_g)

    alu.add_polygon_uu(design, cond, patch_pts)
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
            title=f"{cell_name} (W={W:.2f}, L={L:.2f}, Wf={W_f:.2f}, LI={L_I:.2f})",
            zoom_box=(-12.0, 12.0, -46.0, 2.0),
        )
    return patch_pts


def stitch_s1p(bb_path: Path, nb_path: Path, out_path: Path, f_lo_ghz: float = 2.30, f_hi_ghz: float = 2.60) -> tuple[np.ndarray, np.ndarray]:
    fb, sb, z0 = mp.read_touchstone(bb_path)
    fn, sn, _ = mp.read_touchstone(nb_path)
    mask_out = (fb / 1e9 < f_lo_ghz) | (fb / 1e9 > f_hi_ghz)
    f_all = np.concatenate([fb[mask_out], fn])
    s_all = np.concatenate([sb[mask_out, 0, 0], sn[:, 0, 0]])
    order = np.argsort(f_all)
    f_all = f_all[order]
    s_all = s_all[order]

    lines = [
        "! Stitched broadband + narrowband (B0_base, ADS 2027 RFPro Momentum)",
        f"# GHz S RI R {z0:.6g}",
    ]
    for ff, zz in zip(f_all, s_all):
        lines.append(f"{float(ff)/1e9:.9f} {zz.real:.9e} {zz.imag:.9e}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return f_all, s_all


def plot_b0_s11(freqs_hz: np.ndarray, s11: np.ndarray, res_f0: dict, res_2f0: dict, res_3f0: dict, out_png: Path) -> None:
    fg = freqs_hz / 1e9
    sdb = mp.s_db(s11)
    fig, ax = plt.subplots(figsize=(9.6, 5.0), dpi=150)
    ax.plot(fg, sdb, color="#1f77b4", linewidth=1.9, label=f"B0_base (f₀={res_f0['f0_ghz']:.3f} GHz, BW={res_f0['bw_10db_mhz']:.1f} MHz [{res_f0['bw_10db_pct']:.2f}%])")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    for lbl, r, col in [
        (f"f₀={res_f0['f0_ghz']:.3f} GHz\n({res_f0['s11_min_db']:.1f} dB)", res_f0, "#d62728"),
        (f"2f₀={res_2f0['f0_ghz']:.3f} GHz\n({res_2f0['s11_min_db']:.1f} dB)", res_2f0, "#e67e22"),
        (f"3f₀={res_3f0['f0_ghz']:.3f} GHz\n({res_3f0['s11_min_db']:.1f} dB)", res_3f0, "#8e44ad"),
    ]:
        ax.plot(r["f0_ghz"], r["s11_min_db"], "o", color=col, markersize=6)
        ax.annotate(lbl, xy=(r["f0_ghz"], r["s11_min_db"]), xytext=(r["f0_ghz"] + 0.12, min(r["s11_min_db"] + 4.0, -3.0)),
                    fontsize=8.0, color=col, fontweight="bold",
                    arrowprops=dict(arrowstyle="->", color=col, lw=0.8))
    ax.set_title("B0_base (Track B Unified Baseline, RT/duroid 5880 h=1.575 mm): Broadband |S11|", fontsize=11.2, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(1.2, 8.0)
    ax.set_ylim(-38, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.4)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def plot_b0_patterns(ff_f0: dict, ff_2f0: dict, out_png: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 9.2), subplot_kw={"projection": "polar"}, dpi=150)
    for row_i, (info, lbl) in enumerate([(ff_f0, f"Fundamental f₀ = {ff_f0['freq_ghz']:.3f} GHz"), (ff_2f0, f"2nd Harmonic 2f₀ = {ff_2f0['freq_ghz']:.3f} GHz")]):
        for col_i, (ck, plane_lbl, xk) in enumerate([
            ("E_csv", "E-plane (y–z, φ = 90°)", "xpol_E_rel_dB"),
            ("H_csv", "H-plane (x–z, φ = 0°)", "xpol_H_rel_dB"),
        ]):
            ax = axes[row_i, col_i]
            df = pd.read_csv(info[ck])
            th = np.deg2rad(df["theta_deg"].to_numpy())
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
            ax.plot(th, np.maximum(df["gain_copol_dBi"].to_numpy(), -35.0), color="#1f77b4", linewidth=1.9, label="Co-pol")
            ax.plot(th, np.maximum(df["gain_xpol_dBi"].to_numpy(), -35.0), color="#d62728", linestyle="--", linewidth=1.4, label="X-pol")
            ax.set_rlim(-35, 10)
            ax.set_yticks([-30, -20, -10, 0, 10])
            ax.set_title(f"{lbl}\n{plane_lbl}", fontsize=10.0, fontweight="bold", pad=12)
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=8.0)
    fig.suptitle("B0_base (2.45 GHz Unified Baseline): Radiation Patterns @ f₀ & 2f₀", fontsize=12.2, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def pick_ff(ff_dict: dict, target_ghz: float) -> dict:
    k = min(ff_dict.keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - target_ghz))
    info = dict(ff_dict[k])
    info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
    return info


def export_jsurf(work_dir: Path, f_ghz: float, out_png: Path, title: str, outline: list[tuple[float, float]]) -> dict:
    mesh = mcp.parse_mom_msh(work_dir / "proj.msh")
    actual_f, bc, _ = mcp.load_msf_branch_currents(work_dir / "proj.msf", f_ghz, {1: 1.0})
    _, jm = mcp.compute_cell_jsurf(mesh, bc)
    body_vals = np.array([
        jm[c] for c in mesh["cells"]
        if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
        and abs(mesh["centroids"][c][0] * 1e3) < 22.0
        and abs(mesh["centroids"][c][1] * 1e3) < 18.0
    ])
    if len(body_vals) < 10:
        body_vals = np.array([jm[c] for c in mesh["cells"] if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5])
    vmax_b = float(np.percentile(body_vals, 95.0))
    st = mcp.plot_jsurf_map(
        mesh, jm, out_png, title=title, vmax=vmax_b,
        xlim_mm=(-30, 30), ylim_mm=(-35, 25),
        overlay_outline_polys_mm=[outline],
    )
    st["actual_freq_ghz"] = round(actual_f, 5)
    return st


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib_existed = (WRK_PATH / LIB_NAME / "materials.matdb").exists()
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)
    alu.create_finite_ground_substrate(
        lib=lib,
        subst_name=SUBST_NAME,
        dielec_name="RT5880_B",
        er=2.2,
        tan_delta=0.0009,
        h_mm=1.575,
        metal_name="Copper_58M",
        sigma=5.8e7,
        metal_t_um=35.0,
        sheet=True,
    )
    if not lib_existed:
        print("  Reopening workspace once to register newly created RT5880_B material...", flush=True)
        de.close_workspace()
        wrk = alu.open_or_create_workspace(WRK_PATH)
        lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    # ------------------------------------------------------------------
    # STEP 5a: 50-ohm finite-ground through-line calibration (1.2-8.0 GHz)
    # ------------------------------------------------------------------
    p2_ports = [
        {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"},
        {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50, "feed_type": "TML"},
    ]
    line_results = {}
    wf_locked = W_F_NOM
    for wf_try in [W_F_NOM, 4.80, 4.90]:
        tag = f"wf{wf_try:.2f}".replace(".", "p")
        cname = f"B0_line50_{tag}"
        sum_p = DATA_DIR / f"{cname}_summary.json"
        s2p_p = DATA_DIR / f"{cname}.s2p"
        if sum_p.exists() and s2p_p.exists():
            lsum = json.loads(sum_p.read_text(encoding="utf-8"))
            print(f"  [CACHED] {cname}", flush=True)
        else:
            build_line50_cell(lib, cname, W_f=wf_try, gnd_size=60.0)
            lsum = run_rfpro_job({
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
                "cells_per_wavelength": 20,
                "sweep_mode": "adaptive",
                "f_start_ghz": 1.2,
                "f_stop_ghz": 8.0,
                "max_samples": 50,
                "farfield_freqs_ghz": [],
            })
        fl, Sl, _ = mp.read_touchstone(lsum["s_file"])
        max_s11 = float(np.max(mp.s_db(Sl[:, 0, 0])))
        min_s21 = float(np.min(mp.s_db(Sl[:, 1, 0])))
        line_results[str(wf_try)] = {"W_f_mm": wf_try, "max_s11_db": round(max_s11, 3), "min_s21_db": round(min_s21, 3), "runtime_s": lsum["sim_runtime_s"]}
        print(f"  [Line50 W_f={wf_try:.2f}] max|S11|={max_s11:.2f} dB, min|S21|={min_s21:.3f} dB", flush=True)
        if wf_try == W_F_NOM and max_s11 < -25.0:
            break

    best_wf_rec = min(line_results.values(), key=lambda x: x["max_s11_db"])
    wf_locked = best_wf_rec["W_f_mm"]
    print(f"\n==> Locked 50-ohm line width W_f = {wf_locked:.2f} mm (max|S11|={best_wf_rec['max_s11_db']:.2f} dB)", flush=True)

    # ------------------------------------------------------------------
    # STEP 5b: Parametric (L, L_I) calibration to 2.450 +- 0.005 GHz
    # ------------------------------------------------------------------
    p1_port = [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}]
    cal_history = []
    L_cur = L_START
    LI_cur = LI_START

    for it in range(1, 5):
        cname = f"B0_cal_iter{it}"
        sum_p = DATA_DIR / f"{cname}_summary.json"
        s1p_p = DATA_DIR / f"{cname}.s1p"
        meta_p = DATA_DIR / f"{cname}_meta.json"
        if sum_p.exists() and s1p_p.exists() and meta_p.exists():
            csum = json.loads(sum_p.read_text(encoding="utf-8"))
            cmeta = json.loads(meta_p.read_text(encoding="utf-8"))
            L_cur, LI_cur = cmeta["L_mm"], cmeta["L_I_mm"]
            print(f"  [CACHED] {cname} (L={L_cur:.2f}, LI={LI_cur:.2f})", flush=True)
        else:
            build_b0_patch_cell(lib, cname, W=PATCH_W, L=L_cur, W_f=wf_locked, g_i=G_I, L_I=LI_cur, save_geom=False)
            csum = run_rfpro_job({
                "cell": cname,
                "analysis_name": f"Mom_{cname}",
                "summary_filename": f"{cname}_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"{cname}.s1p",
                "ports": p1_port,
                "feed_type": "TML",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "adaptive",
                "f_start_ghz": 2.20,
                "f_stop_ghz": 2.70,
                "max_samples": 40,
                "farfield_freqs_ghz": [],
            })
            meta_p.write_text(json.dumps({"L_mm": L_cur, "L_I_mm": LI_cur}, indent=2), encoding="utf-8")

        fc, sc, z0 = mp.read_touchstone(csum["s_file"])
        rc = mp.find_resonance_in_window(fc, sc[:, 0, 0], 2.20, 2.70)
        i_f0 = int(np.argmin(np.abs(fc / 1e9 - rc["f0_ghz"])))
        zin = z0 * (1.0 + sc[i_f0, 0, 0]) / (1.0 - sc[i_f0, 0, 0])
        clr = L_cur / 2.0 - LI_cur
        rec = {
            "iter": it,
            "L_mm": L_cur,
            "L_I_mm": LI_cur,
            "clearance_to_center_mm": round(clr, 3),
            "f0_ghz": rc["f0_ghz"],
            "s11_min_db": rc["s11_min_db"],
            "bw_10db_mhz": rc["bw_10db_mhz"],
            "zin_real_ohm": round(float(zin.real), 2),
            "zin_imag_ohm": round(float(zin.imag), 2),
            "runtime_s": csum["sim_runtime_s"],
        }
        cal_history.append(rec)
        print(f"  [Cal iter {it}] L={L_cur:.2f}, LI={LI_cur:.2f}, clr={clr:.2f} mm -> f0={rc['f0_ghz']:.4f} GHz, S11={rc['s11_min_db']:.2f} dB, Zin={zin.real:.1f}{zin.imag:+.1f}j Ω", flush=True)

        if abs(rc["f0_ghz"] - TARGET_F0) <= 0.005 and rc["s11_min_db"] < -20.0 and clr >= 6.0:
            print(f"  ==> CONVERGED at iter {it}!", flush=True)
            break

        # Analytical update for next iteration
        L_next = round(L_cur * (rc["f0_ghz"] / TARGET_F0), 2)
        c_val = max(math.cos(math.pi * LI_cur / L_cur), 0.1)
        r_edge = max(float(zin.real), 1.0) / (c_val ** 2)
        ratio = min(max(50.0 / r_edge, 0.05), 0.95)
        LI_next = round((L_next / math.pi) * math.acos(math.sqrt(ratio)), 2)
        LI_next = min(max(LI_next, 8.0), min(14.2, L_next / 2.0 - 6.0))
        if (L_next, LI_next) == (L_cur, LI_cur):
            # Small nudge if rounded back to same values
            if abs(rc["f0_ghz"] - TARGET_F0) > 0.005:
                L_next = round(L_cur + (0.05 if rc["f0_ghz"] > TARGET_F0 else -0.05), 2)
            if rc["s11_min_db"] >= -20.0:
                LI_next = round(LI_cur + (0.25 if zin.real > 50.0 else -0.25), 2)
        L_cur, LI_cur = L_next, LI_next

    best_cal = min(
        cal_history,
        key=lambda r: (0 if (abs(r["f0_ghz"] - TARGET_F0) <= 0.005 and r["s11_min_db"] < -20.0 and r["clearance_to_center_mm"] >= 6.0) else 1,
                       abs(r["f0_ghz"] - TARGET_F0), max(0.0, r["s11_min_db"] + 20.0)),
    )
    L_cal = best_cal["L_mm"]
    LI_cal = best_cal["L_I_mm"]
    clr_cal = round(L_cal / 2.0 - LI_cal, 3)
    print(f"\n==> LOCKED B0_base: W={PATCH_W:.2f}, L={L_cal:.2f}, W_f={wf_locked:.2f}, g_i={G_I:.2f}, L_I={LI_cal:.2f}, clearance={clr_cal:.2f} mm", flush=True)

    # ------------------------------------------------------------------
    # STEP 5c: Canonical B0_base broadband (1.2-8.0 GHz) + narrow stitch
    # ------------------------------------------------------------------
    patch_pts = build_b0_patch_cell(lib, "B0_base", W=PATCH_W, L=L_cal, W_f=wf_locked, g_i=G_I, L_I=LI_cal, save_geom=True)

    bb_sum_p = DATA_DIR / "B0_base_bb_summary.json"
    bb_s1p_p = DATA_DIR / "B0_base_broadband_raw.s1p"
    if bb_sum_p.exists() and bb_s1p_p.exists():
        bb_sum = json.loads(bb_sum_p.read_text(encoding="utf-8"))
        print("  [CACHED] B0_base broadband raw", flush=True)
    else:
        bb_sum = run_rfpro_job({
            "cell": "B0_base",
            "analysis_name": "Mom_B0_base_bb",
            "summary_filename": "B0_base_bb_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B0_base_broadband_raw.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 18,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.20,
            "f_stop_ghz": 8.00,
            "max_samples": 75,
            "farfield_freqs_ghz": [],
        })

    nb_sum_p = DATA_DIR / "B0_base_nb_summary.json"
    nb_s1p_p = DATA_DIR / "B0_base_narrow.s1p"
    if nb_sum_p.exists() and nb_s1p_p.exists():
        nb_sum = json.loads(nb_sum_p.read_text(encoding="utf-8"))
        print("  [CACHED] B0_base narrowband stitch", flush=True)
    else:
        nb_sum = run_rfpro_job({
            "cell": "B0_base",
            "analysis_name": "Mom_B0_base_nb",
            "summary_filename": "B0_base_nb_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B0_base_narrow.s1p",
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

    s1p_out = DATA_DIR / "B0_base_sparam.s1p"
    f_all, s_all = stitch_s1p(bb_s1p_p, nb_s1p_p, s1p_out, 2.30, 2.60)
    res_f0 = mp.find_resonance_in_window(f_all, s_all, 2.20, 2.70)
    res_2f0 = mp.find_resonance_in_window(f_all, s_all, 4.40, 5.40)
    res_3f0 = mp.find_resonance_in_window(f_all, s_all, 6.80, 7.80)
    print(f"  [B0_base] f0={res_f0['f0_ghz']:.4f} GHz ({res_f0['s11_min_db']:.2f} dB, BW={res_f0['bw_10db_mhz']:.2f} MHz [{res_f0['bw_10db_pct']:.2f}%])", flush=True)
    print(f"  [B0_base] 2f0={res_2f0['f0_ghz']:.4f} GHz ({res_2f0['s11_min_db']:.2f} dB), 3f0={res_3f0['f0_ghz']:.4f} GHz ({res_3f0['s11_min_db']:.2f} dB)", flush=True)

    # ------------------------------------------------------------------
    # STEP 5d: Far-fields & |J_surf| at f0 and 2f0
    # ------------------------------------------------------------------
    ff_sum_p = DATA_DIR / "B0_base_ff_summary.json"
    if ff_sum_p.exists():
        ff_raw = json.loads(ff_sum_p.read_text(encoding="utf-8"))
        print("  [CACHED] B0_base FF", flush=True)
    else:
        ff_raw = run_rfpro_job({
            "cell": "B0_base",
            "analysis_name": "Mom_B0_base_ff",
            "summary_filename": "B0_base_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B0_base_ffpts.s1p",
            "ports": p1_port,
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(res_f0["f0_ghz"], 4), round(res_2f0["f0_ghz"], 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })

    ff_f0 = pick_ff(ff_raw["farfield_results"], res_f0["f0_ghz"])
    ff_2f0 = pick_ff(ff_raw["farfield_results"], res_2f0["f0_ghz"])

    work_dir = Path(ff_raw["sim_work_dir"])
    j_stats = {
        "f0": export_jsurf(work_dir, res_f0["f0_ghz"], FIG_CURR / "B0_base_Jsurf_f0.png", f"B0_base |J_surf| @ {res_f0['f0_ghz']:.3f} GHz (TM₀₁)", patch_pts),
        "2f0": export_jsurf(work_dir, res_2f0["f0_ghz"], FIG_CURR / "B0_base_Jsurf_2f0.png", f"B0_base |J_surf| @ {res_2f0['f0_ghz']:.3f} GHz (2nd Harmonic)", patch_pts),
    }

    plot_b0_s11(f_all, s_all, res_f0, res_2f0, res_3f0, FIG_B / "B0_base_s11_broadband.png")
    plot_b0_patterns(ff_f0, ff_2f0, FIG_B / "B0_base_patterns.png")

    metrics = {
        "substrate": {"name": "Rogers RT/duroid 5880", "er": 2.2, "h_mm": 1.575, "tan_delta": 0.0009, "sheet_cu_sigma": 5.8e7, "ground_mm": [GND_SIZE, GND_SIZE]},
        "line50_cal": line_results,
        "locked_geom_mm": {
            "W": PATCH_W,
            "L": L_cal,
            "W_f": wf_locked,
            "g_i": G_I,
            "L_I": LI_cal,
            "feed_cut_total_width": round(wf_locked + 2.0 * G_I, 3),
            "inset_clearance_to_center_y0": clr_cal,
            "fits_B2_center_strip_9p2mm": (wf_locked + 2.0 * G_I) < 9.2,
        },
        "calibration_history": cal_history,
        "resonances": {"f0": res_f0, "2f0": res_2f0, "3f0": res_3f0},
        "ff_f0": ff_f0,
        "ff_2f0": ff_2f0,
        "surface_currents": j_stats,
        "runtimes_s": {"broadband": bb_sum["sim_runtime_s"], "narrowband": nb_sum["sim_runtime_s"], "ff": ff_raw["sim_runtime_s"]},
        "gate_5": {
            "line50_max_s11_lt_m25dB": best_wf_rec["max_s11_db"] < -25.0,
            "f0_in_2p445_2p455": 2.445 <= res_f0["f0_ghz"] <= 2.455,
            "s11_f0_lt_m20dB": res_f0["s11_min_db"] < -20.0,
            "clearance_ge_6mm": clr_cal >= 6.0,
            "omega_check_ok": abs(ff_f0["omega_check_sr"] - 12.5664) < 0.05 and abs(ff_2f0["omega_check_sr"] - 12.5664) < 0.05,
        },
    }
    mpath = DATA_DIR / "B0_metrics.json"
    mpath.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 5 SUMMARY (TRACK B — B0_base) ================", flush=True)
    print(f"Geom: W={PATCH_W:.2f}, L={L_cal:.2f}, W_f={wf_locked:.2f}, g_i={G_I:.2f}, L_I={LI_cal:.2f}, clr={clr_cal:.2f} mm", flush=True)
    print(f"f0={res_f0['f0_ghz']:.4f} GHz, S11={res_f0['s11_min_db']:.2f} dB, BW={res_f0['bw_10db_mhz']:.2f} MHz ({res_f0['bw_10db_pct']:.2f}%)", flush=True)
    print(f"2f0={res_2f0['f0_ghz']:.4f} GHz ({res_2f0['s11_min_db']:.2f} dB), 3f0={res_3f0['f0_ghz']:.4f} GHz ({res_3f0['s11_min_db']:.2f} dB)", flush=True)
    print(f"FF@f0:  G_real={ff_f0['realized_gain_broadside_dBi']:.2f} dBi, eta={ff_f0['rad_efficiency_pct']:.1f}%, FB={ff_f0['fb_ratio_dB']:.2f} dB, X_E={ff_f0['xpol_E_rel_dB']:.1f}, X_H={ff_f0['xpol_H_rel_dB']:.1f} dB", flush=True)
    print(f"FF@2f0: P_rad={ff_2f0['radiated_power_W']*1e3:.4f} mW, G_real(0)={ff_2f0['realized_gain_broadside_dBi']:.2f} dBi, G_peak_E={ff_2f0['gain_peak_E_dBi']:.2f} dBi", flush=True)
    print(json.dumps(metrics["gate_5"], indent=2), flush=True)
    print(f"Metrics saved to: {mpath}", flush=True)


if __name__ == "__main__":
    main()
