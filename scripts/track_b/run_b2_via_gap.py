"""Phase 6B-2: Track B2 — Shorting Vias + Coupled-Gap Slow-Wave Miniaturization on B0_base.

Nguyen-Huy et al. (PLOS One 2026) concept scaled onto exact locked B0_base outer
footprint (W=48.40, L=40.97, RT/duroid 5880 h=1.575 mm, 90x90 mm finite cond2).

5-column layout enforcing w1 + 2*w2 + 2*w3 + 4*g = 48.40 mm exact:
  - Col 0 (center): continuous inset-fed strip w1=9.40 mm (1.30 mm side rails).
  - Col +-1: horizontally split at y=0 by gap g, with 4 corner shorting vias.
  - Col +-2: continuous outer strips, NO split, NO vias.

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
DATA_DIR = ROOT / "data" / "track_b" / "B2_via_gap_mini"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_B = ROOT / "figures" / "track_b"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

GND_SIZE = 90.0
Pt = tuple[float, float]


def b2_strip_geometry(W: float, L: float, w1: float, g: float, d_v: float, with_vias: bool) -> dict:
    w2 = (W - w1 - 4.0 * g) / 4.0
    w3 = w2
    assert abs((w1 + 2 * w2 + 2 * w3 + 4 * g) - W) < 1e-6
    hl = L / 2.0
    yg = g / 2.0
    x1 = w1 / 2.0
    x2_in = x1 + g
    x2_out = x2_in + w2
    x3_in = x2_out + g
    x3_out = x3_in + w3
    assert abs(x3_out - W / 2.0) < 1e-6

    side_polys = [
        # Col -1 split
        alu.rect_pts(-x2_out, +yg, -x2_in, +hl),
        alu.rect_pts(-x2_out, -hl, -x2_in, -yg),
        # Col +1 split
        alu.rect_pts(+x2_in, +yg, +x2_out, +hl),
        alu.rect_pts(+x2_in, -hl, +x2_out, -yg),
        # Col -2 & +2 continuous (NO split, NO vias)
        alu.rect_pts(-x3_out, -hl, -x3_in, +hl),
        alu.rect_pts(+x3_in, -hl, +x3_out, +hl),
    ]
    vias = []
    if with_vias:
        xv = 0.5 * (x2_in + x2_out)
        yv = hl - d_v
        vias = [(-xv, +yv), (-xv, -yv), (+xv, +yv), (+xv, -yv)]
    return {"w1": w1, "w2": round(w2, 4), "w3": round(w3, 4), "g": g, "side_polys": side_polys, "vias": vias}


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


def build_b2_cell(
    lib: de.Library, cell_name: str, geom: dict, params: dict, with_vias: bool = True, save_geom: bool = False
) -> tuple[list[list[Pt]], list[Pt]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    hl_g = GND_SIZE / 2.0
    y_port = -hl_g
    center_poly = alu.inset_patch_pts(
        W=params["w1"], L=geom["L"], W_f=geom["W_f"], W_I=geom["g_i"], L_I=params["L_I"], y_port=y_port
    )
    sg = b2_strip_geometry(geom["W"], geom["L"], params["w1"], params["g"], params["d_v"], with_vias=with_vias)
    all_cond = [center_poly, *sg["side_polys"]]
    for p in all_cond:
        alu.add_polygon_uu(design, cond, p)

    # 4 corner shorting vias on hole (NO anti-pad in cond2)
    for vx, vy in sg["vias"]:
        alu.add_polygon_uu(design, hole, alu.circle_pts(vx, vy, params["r_v"], n_pts=12, phase_rad=math.pi / 12.0))

    gnd_outer = alu.rect_pts(-hl_g, -hl_g, +hl_g, +hl_g)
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
        vias_plot = [{"x": vx, "y": vy, "r": params["r_v"], "label": "short via (hole)"} for vx, vy in sg["vias"]]
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            all_cond, gnd_outer, [], pins,
            title=f"{cell_name} (w1={params['w1']:.2f}, w2=w3={sg['w2']:.2f}, g={params['g']:.2f}, dv={params['d_v']:.2f}, LI={params['L_I']:.2f})",
            zoom_box=(-26.0, 26.0, -23.0, 23.0),
            vias=vias_plot if vias_plot else None,
        )
    return all_cond, sg["vias"]


def run_b2_trial(
    lib: de.Library, geom: dict, p1_port: dict, tag: str, params: dict, with_vias: bool,
    f_start: float, f_stop: float, cpw: int = 28, max_samples: int = 55,
) -> dict:
    cname = f"B2_try_{tag}"
    sig = {"params": params, "with_vias": with_vias, "f_start": f_start, "f_stop": f_stop}
    sig_p = DATA_DIR / f"{cname}_sig.json"
    sum_p = DATA_DIR / f"{cname}_summary.json"
    s1p_p = DATA_DIR / f"{cname}.s1p"
    if sum_p.exists() and s1p_p.exists() and sig_p.exists() and json.loads(sig_p.read_text(encoding="utf-8")) == sig:
        csum = json.loads(sum_p.read_text(encoding="utf-8"))
    else:
        build_b2_cell(lib, cname, geom, params, with_vias=with_vias, save_geom=False)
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

    f, S, z0 = mp.read_touchstone(csum["s_file"])
    res = mp.find_resonance_in_window(f, S[:, 0, 0], f_start, f_stop)
    idx0 = int(np.argmin(np.abs(f / 1e9 - res["f0_ghz"])))
    g0 = S[idx0, 0, 0]
    zin = z0 * (1.0 + g0) / (1.0 - g0)
    print(
        f"  [B2 {tag}] f0={res['f0_ghz']:.4f} GHz, S11={res['s11_min_db']:.2f} dB, "
        f"Zin={zin.real:.1f}{zin.imag:+.1f}j Ohm, BW={res['bw_10db_mhz']:.2f} MHz, rt={csum['sim_runtime_s']:.1f}s",
        flush=True,
    )
    return {"tag": tag, "params": params, "with_vias": with_vias, "res": res, "zin_ohm": [round(float(zin.real), 2), round(float(zin.imag), 2)], "s1p": csum["s_file"], "runtime_s": csum["sim_runtime_s"]}


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_B.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    b0 = json.loads((B0_DIR / "B0_metrics.json").read_text(encoding="utf-8"))
    geom = b0["locked_geom_mm"]
    b0_f0 = float(b0["resonances"]["f0"]["f0_ghz"])
    b0_ff_f0 = b0.get("ff_f0_exact", b0["ff_f0"])

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)
    p1_port = {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50, "feed_type": "TML"}

    # ------------------------------------------------------------------
    # Control: B2_gaps_only (NO vias -> proves vias activate miniaturization)
    # ------------------------------------------------------------------
    base_p = {"w1": 9.40, "g": 0.25, "d_v": 1.80, "r_v": 0.55, "L_I": 13.44}
    print("=== B2 Control: B2_gaps_only (no vias) ===", flush=True)
    tr_gaps = run_b2_trial(lib, geom, p1_port, "gaps_only", base_p, with_vias=False, f_start=1.80, f_stop=2.70, cpw=25)
    # Save canonical gaps_only S1P
    (DATA_DIR / "B2_gaps_only_sparam.s1p").write_bytes(Path(tr_gaps["s1p"]).read_bytes())

    # ------------------------------------------------------------------
    # Tuning: B2_via_gap_mini (4 corner shorting vias + coupled gaps)
    # ------------------------------------------------------------------
    print("\n=== B2 Tuning: B2_via_gap_mini (with 4 vias) ===", flush=True)
    trials = []
    tr0 = run_b2_trial(lib, geom, p1_port, "v_g0p25_dv1p8_li13p44", base_p, with_vias=True, f_start=1.10, f_stop=2.40, cpw=28)
    trials.append(tr0)

    # Focused v2 grid: tighter gap (0.10-0.14 mm), smaller via radius (higher L_v), deeper inset L_I
    tune_specs = [
        ("v2_g0p14_rv0p35_dv1p3_li18p0", {"w1": 9.40, "g": 0.14, "d_v": 1.30, "r_v": 0.35, "L_I": 18.0}),
        ("v2_g0p12_rv0p30_dv1p2_li18p0", {"w1": 9.40, "g": 0.12, "d_v": 1.20, "r_v": 0.30, "L_I": 18.0}),
        ("v2_g0p12_rv0p30_dv1p2_li19p2", {"w1": 9.40, "g": 0.12, "d_v": 1.20, "r_v": 0.30, "L_I": 19.2}),
        ("v2_g0p10_rv0p25_dv1p1_li18p5", {"w1": 9.40, "g": 0.10, "d_v": 1.10, "r_v": 0.25, "L_I": 18.5}),
        ("v2_g0p14_rv0p30_dv1p2_li19p2", {"w1": 9.40, "g": 0.14, "d_v": 1.20, "r_v": 0.30, "L_I": 19.2}),
    ]

    for tag, p in tune_specs:
        tr = run_b2_trial(lib, geom, p1_port, tag, p, with_vias=True, f_start=1.10, f_stop=2.40, cpw=28)
        trials.append(tr)

    # Score: prefer |S11| < -15 dB, then >=25% freq reduction, then lowest f0 (max miniaturization)
    def score_b2(tr: dict) -> tuple:
        f0 = tr["res"]["f0_ghz"]
        s11 = tr["res"]["s11_min_db"]
        red = 100.0 * (b0_f0 - f0) / b0_f0
        ok_s11 = 1 if s11 < -15.0 else 0
        ok_red = 1 if red >= 25.0 else 0
        return (ok_s11, ok_red, round(red, 2), round(-s11, 2))

    # Optional 1 extra run if best has S11 >= -15 dB (FIXED sign: deeper L_I raises R_in!)
    best_pre = max(trials, key=score_b2)
    if best_pre["res"]["s11_min_db"] >= -15.0:
        bp = dict(best_pre["params"])
        if best_pre["zin_ohm"][0] < 45.0:
            new_li = min(round(bp["L_I"] + 1.0, 2), 20.0)
        else:
            new_li = max(round(bp["L_I"] - 1.2, 2), 13.0)
        if abs(new_li - bp["L_I"]) >= 0.4:
            p_ex = dict(bp, L_I=new_li)
            trials.append(run_b2_trial(lib, geom, p1_port, f"v2_refine_li{new_li:.1f}".replace(".", "p"), p_ex, with_vias=True, f_start=1.10, f_stop=2.40, cpw=28))

    winner = max(trials, key=score_b2)
    locked_p = dict(winner["params"])
    print(f"\n==> B2 WINNER: {winner['tag']} | params={locked_p}", flush=True)

    # ------------------------------------------------------------------
    # Canonical B2_via_gap_mini rebuild, S-param & standalone FF
    # ------------------------------------------------------------------
    sig_path = DATA_DIR / "B2_via_gap_mini_config_sig.json"
    old_sig = json.loads(sig_path.read_text(encoding="utf-8")) if sig_path.exists() else None
    if old_sig != locked_p:
        for stale in ["B2_via_gap_mini_summary.json", "B2_via_gap_mini_sparam.s1p", "B2_via_gap_mini_ff_summary.json", "B2_via_gap_mini_ff.s1p"]:
            sp = DATA_DIR / stale
            if sp.exists():
                sp.unlink()
        sig_path.write_text(json.dumps(locked_p, indent=2), encoding="utf-8")

    all_cond, vias = build_b2_cell(lib, "B2_via_gap_mini", geom, locked_p, with_vias=True, save_geom=True)
    sp_sum_p = DATA_DIR / "B2_via_gap_mini_summary.json"
    if sp_sum_p.exists() and (DATA_DIR / "B2_via_gap_mini_sparam.s1p").exists():
        sp_sum = json.loads(sp_sum_p.read_text(encoding="utf-8"))
    else:
        sp_sum = run_rfpro_job({
            "cell": "B2_via_gap_mini",
            "analysis_name": "Mom_B2_via_gap_mini_sp",
            "summary_filename": "B2_via_gap_mini_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B2_via_gap_mini_sparam.s1p",
            "ports": [p1_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 30,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.10,
            "f_stop_ghz": 2.65,
            "max_samples": 60,
            "farfield_freqs_ghz": [],
        })

    f_sp, S_sp, _ = mp.read_touchstone(sp_sum["s_file"])
    res_b2 = mp.find_resonance_in_window(f_sp, S_sp[:, 0, 0], 1.10, 2.40)
    f_red_pct = round(100.0 * (b0_f0 - res_b2["f0_ghz"]) / b0_f0, 3)
    area_mini_pct = round(100.0 * (1.0 - (res_b2["f0_ghz"] / b0_f0) ** 2), 2)

    ff_p = DATA_DIR / "B2_via_gap_mini_ff_summary.json"
    if ff_p.exists():
        ff_raw = json.loads(ff_p.read_text(encoding="utf-8"))
    else:
        ff_raw = run_rfpro_job({
            "cell": "B2_via_gap_mini",
            "analysis_name": "Mom_B2_via_gap_mini_ff",
            "summary_filename": "B2_via_gap_mini_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "B2_via_gap_mini_ff.s1p",
            "ports": [p1_port],
            "feed_type": "TML",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 32,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(res_b2["f0_ghz"], 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
    k0 = list(ff_raw["farfield_results"].keys())[0]
    ff_b2 = dict(ff_raw["farfield_results"][k0])
    ff_b2.update(mp.extract_pattern_metrics(ff_b2["E_csv"], ff_b2["H_csv"]))

    # Headless |J_surf| map @ f0
    wd = Path(ff_raw["sim_work_dir"])
    mesh = mcp.parse_mom_msh(wd / "proj.msh")
    actual_f, bc, _ = mcp.load_msf_branch_currents(wd / "proj.msf", ff_b2["freq_ghz"], {1: 1.0})
    _, jm = mcp.compute_cell_jsurf(mesh, bc)
    bvals = np.array([
        jm[c] for c in mesh["cells"]
        if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
        and abs(mesh["centroids"][c][0] * 1e3) < 23.0
        and -19.0 < mesh["centroids"][c][1] * 1e3 < 19.0
    ])
    vmax_b = float(np.percentile(bvals, 96.0)) if len(bvals) > 10 else None
    j_stat = mcp.plot_jsurf_map(
        mesh, jm, FIG_CURR / "B2_via_gap_mini_Jsurf_f0.png",
        title=f"B2_via_gap_mini |J_surf| @ f₀ = {ff_b2['freq_ghz']:.3f} GHz",
        vmax=vmax_b, xlim_mm=(-28, 28), ylim_mm=(-24, 24),
        overlay_outline_polys_mm=all_cond,
    )
    j_stat["actual_freq_ghz"] = round(actual_f, 5)

    # Plots
    # 1. B2_s11_vs_B0.png
    fb0, sb0, _ = mp.read_touchstone(B0_DIR / "B0_base_sparam.s1p")
    fg, sg, _ = mp.read_touchstone(DATA_DIR / "B2_gaps_only_sparam.s1p")
    fig, ax = plt.subplots(figsize=(9.5, 5.0), dpi=150)
    ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#7f8c8d", linestyle="--", linewidth=1.7,
            label=f"B0_base (f₀={b0_f0:.3f} GHz, solid 48.4×41.0 mm)")
    ax.plot(fg / 1e9, mp.s_db(sg[:, 0, 0]), color="#2ca02c", linestyle="-.", linewidth=1.7,
            label=f"B2_gaps_only (no vias: f₀={tr_gaps['res']['f0_ghz']:.3f} GHz)")
    ax.plot(f_sp / 1e9, mp.s_db(S_sp[:, 0, 0]), color="#9467bd", linewidth=2.1,
            label=f"B2_via_gap_mini (f₀={res_b2['f0_ghz']:.3f} GHz, -{f_red_pct:.1f}% freq / {area_mini_pct:.1f}% area)")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    ax.annotate(
        f"Δf = -{f_red_pct:.1f}%\nEquiv. area -{area_mini_pct:.1f}%",
        xy=(res_b2["f0_ghz"], max(res_b2["s11_min_db"], -28.0)),
        xytext=(res_b2["f0_ghz"] + 0.18, -22.0),
        arrowprops=dict(arrowstyle="->", color="#9467bd", lw=1.3),
        fontsize=8.8, fontweight="bold", color="#6c3483",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#9467bd", alpha=0.9),
    )
    ax.set_title("B2_via_gap_mini vs. B0_base (Nguyen-Huy 2026 Concept): Slow-Wave Miniaturization", fontsize=10.8, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(1.10, 2.70)
    ax.set_ylim(-35, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.0)
    plt.tight_layout()
    fig.savefig(FIG_B / "B2_s11_vs_B0.png", bbox_inches="tight")
    plt.close(fig)

    # 2. B2_patterns_vs_B0.png
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 5.2), subplot_kw={"projection": "polar"}, dpi=150)
    for c, (ck, pl) in enumerate([("E_csv", "E-plane (y–z, φ = 90°)"), ("H_csv", "H-plane (x–z, φ = 0°)")]):
        ax = axes[c]
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        d0 = pd.read_csv(b0_ff_f0[ck])
        d2 = pd.read_csv(ff_b2[ck])
        ax.plot(np.deg2rad(d0["theta_deg"]), np.maximum(d0["gain_copol_dBi"], -40.0), color="#7f8c8d", linestyle="--", linewidth=1.6, label="B0_base co (2.45 GHz)")
        ax.plot(np.deg2rad(d2["theta_deg"]), np.maximum(d2["gain_copol_dBi"], -40.0), color="#9467bd", linewidth=2.0, label=f"B2 co ({ff_b2['freq_ghz']:.2f} GHz)")
        ax.plot(np.deg2rad(d2["theta_deg"]), np.maximum(d2["gain_xpol_dBi"], -40.0), color="#9467bd", linestyle=":", linewidth=1.2, label="B2 xpol")
        ax.set_rlim(-40, 10)
        ax.set_yticks([-40, -30, -20, -10, 0, 10])
        ax.set_title(pl, fontsize=10.5, fontweight="bold", pad=12)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.6)
    fig.suptitle(f"B2_via_gap_mini @ {ff_b2['freq_ghz']:.3f} GHz vs. B0_base: Realized Gain Patterns (dBi)", fontsize=11.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG_B / "B2_patterns_vs_B0.png", bbox_inches="tight")
    plt.close(fig)

    sg_lock = b2_strip_geometry(geom["W"], geom["L"], locked_p["w1"], locked_p["g"], locked_p["d_v"], with_vias=True)
    metrics = {
        "locked_top_cu_outer_mm": {"W": geom["W"], "L": geom["L"], "W_f": geom["W_f"], "g_i": geom["g_i"]},
        "locked_params_mm": {**locked_p, "w2": sg_lock["w2"], "w3": sg_lock["w3"]},
        "winner_tag": winner["tag"],
        "gaps_only_control": tr_gaps["res"],
        "f0": res_b2,
        "freq_reduction_pct": f_red_pct,
        "equiv_area_miniaturization_pct": area_mini_pct,
        "ff_f0": ff_b2,
        "surface_current_f0": j_stat,
        "trials": [{"tag": t["tag"], "params": t["params"], "res": t["res"], "zin_ohm": t["zin_ohm"]} for t in trials],
        "gate_6b_b2": {
            "s11_lt_m15dB": res_b2["s11_min_db"] < -15.0,
            "freq_red_ge_25pct": f_red_pct >= 25.0,
            "area_mini_ge_44pct": area_mini_pct >= 44.0,
            "xpol_E_lt_m30dB": ff_b2["xpol_E_rel_dB"] < -30.0,
            "xpol_H_lt_m30dB": ff_b2["xpol_H_rel_dB"] < -30.0,
            "omega_ok": abs(ff_b2["omega_check_sr"] - 12.5664) < 0.05,
        },
    }
    (DATA_DIR / "B2_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 6B — B2_via_gap_mini SUMMARY ================", flush=True)
    print(f"Winner={winner['tag']} | params={metrics['locked_params_mm']}", flush=True)
    print(f"gaps_only f0={tr_gaps['res']['f0_ghz']:.4f} GHz -> B2_via_gap_mini f0={res_b2['f0_ghz']:.4f} GHz (-{f_red_pct:.2f}% freq / {area_mini_pct:.2f}% equiv. area)", flush=True)
    print(f"S11={res_b2['s11_min_db']:.2f} dB, BW={res_b2['bw_10db_mhz']:.2f} MHz, G_real={ff_b2['realized_gain_broadside_dBi']:.2f} dBi, eta_rad={ff_b2['rad_efficiency_pct']:.1f}%, XE={ff_b2['xpol_E_rel_dB']:.1f} dB, XH={ff_b2['xpol_H_rel_dB']:.1f} dB", flush=True)
    print(json.dumps(metrics["gate_6b_b2"], indent=2), flush=True)


if __name__ == "__main__":
    main()
