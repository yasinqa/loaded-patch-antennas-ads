"""Phase 4 Orchestrator: Track A4 — Nguyen-Huy et al. (PLOS One, Feb. 2026).

Shorting Vias + Coupled Gaps Miniaturized Low-X-Pol Microstrip Patch Antenna
(Taconic RF-35, er=3.5, tan_delta=0.0018, 30x30 mm finite ground, sheet Cu).
Reproduces ALL 4 evolutionary stages: Ant #1 -> Ant #2 -> Ant #3 -> Ant #4.

Runs under ADS 2027 embedded Python (3.14.6).
STOPS AT GATE 4.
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

WRK_PATH = ROOT / "ads_workspaces" / "TrackA_Validation_wrk"
LIB_NAME = "A4_NguyenHuy2026_lib"
DATA_DIR = ROOT / "data" / "track_a" / "A4_NguyenHuy2026"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_A = ROOT / "figures" / "track_a"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

# Nguyen-Huy et al. (PLOS One 2026, Table 1 & Fig. 1) dimensions (mm)
PATCH_L = 9.80       # along y (resonant direction -> E-plane = y-z phi=90, H-plane = x-z phi=0)
ANT1_W = 6.80        # along x
GND_L = 30.0
GND_W = 30.0
GAP_G = 0.14         # inter-strip and central gap
W1 = 1.80            # center continuous strip
W2_ANT23 = 2.00      # Ant #2 & #3 outer split strips
W2_ANT4 = 1.86       # Ant #4 inner split strips (with 4 corner vias)
W3_ANT4 = 1.86       # Ant #4 outer continuous strips (NO split, NO vias)
D_V = 0.50           # via offset from top/bottom radiating edges (y = +-4.40)
R_V = 0.20           # shorting via radius

# Compact coaxial probe feed (fits cleanly inside w1=1.80 mm strip)
R_PROBE = 0.30
R_PAD = 0.35
R_ANTIPAD = 0.95

# Paper reference targets (PLOS One 2026, Figs. 2, 13-15, Table 2)
PAPER_F0 = {
    "ant1": 7.50,
    "ant2": 7.85,
    "ant3": 5.00,
    "ant4": 4.50,
}
PAPER_ANT4_BW_SIM_MHZ = 80.0     # 4.48-4.56 GHz simulated
PAPER_ANT4_BW_MEA_MHZ = 40.0     # 4.48-4.52 GHz measured
PAPER_ANT4_GAIN_DBI = 5.1        # simulated/measured ~5.0-5.1 dBi (Table 2: 5.1 dBi)
PAPER_ANT4_FB_DB = 13.0
PAPER_ANT4_XPOL_DB = -40.0       # < -40 dB measured, < -45 dB simulated


def run_rfpro_job(job: dict) -> dict:
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    tag = job.get("analysis_name", job["cell"])
    job_file = JOBS_DIR / f"{tag}_job.json"
    job_file.write_text(json.dumps(job, indent=2), encoding="utf-8")
    sum_name = job.get("summary_filename", f"{job['cell']}_rfpro_summary.json")
    env = os.environ.copy()
    env["HPEESOF_DIR"] = r"G:\Program Files\Keysight\ADS2027"
    cmd = [EMPRO_BAT, "--silent", "python", str(RFPRO_RUNNER), str(job_file)]
    print(f"\n>>> Launching RFPro ({job.get('preset', 'Momentum Microwave')}): {tag} ...", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if res.stdout:
        print(res.stdout, flush=True)
    if res.returncode != 0:
        print("STDERR:", res.stderr, flush=True)
        raise RuntimeError(f"RFPro job failed for {tag} (exit {res.returncode})")
    return json.loads((Path(job["output_dir"]) / sum_name).read_text(encoding="utf-8"))


def stage_geometry(stage: str, s_len: float | None = None) -> tuple[list[list[tuple[float, float]]], list[tuple[float, float]]]:
    """Return (cond_polys, shorting_via_centers) in mm for stages ant1..ant4."""
    hl = PATCH_L / 2.0  # 4.90 mm
    if s_len is None:
        # Flush outer edge: central gap = GAP_G (0.14 mm) -> s_eff = 4.83 mm
        y_gap = GAP_G / 2.0  # 0.07 mm
    else:
        # Explicit strip length s from outer radiating edges +-hl
        y_gap = hl - s_len   # for s=4.80 -> 0.10 mm (central gap 0.20 mm)
    assert 0.0 < y_gap < hl

    if stage == "ant1":
        hw = ANT1_W / 2.0
        return [alu.rect_pts(-hw, -hl, +hw, +hl)], []

    if stage in ("ant2", "ant3"):
        x_w1 = W1 / 2.0                         # 0.90
        x_w2_in = x_w1 + GAP_G                  # 1.04
        x_w2_out = x_w2_in + W2_ANT23           # 3.04
        polys = [
            alu.rect_pts(-x_w1, -hl, +x_w1, +hl),
            alu.rect_pts(-x_w2_out, +y_gap, -x_w2_in, +hl),
            alu.rect_pts(-x_w2_out, -hl, -x_w2_in, -y_gap),
            alu.rect_pts(+x_w2_in, +y_gap, +x_w2_out, +hl),
            alu.rect_pts(+x_w2_in, -hl, +x_w2_out, -y_gap),
        ]
        vias = []
        if stage == "ant3":
            xv = 0.5 * (x_w2_in + x_w2_out)     # 2.04
            yv = hl - D_V                       # 4.40
            vias = [(-xv, +yv), (-xv, -yv), (+xv, +yv), (+xv, -yv)]
        return polys, vias

    if stage == "ant4":
        x_w1 = W1 / 2.0                         # 0.90
        x_w2_in = x_w1 + GAP_G                  # 1.04
        x_w2_out = x_w2_in + W2_ANT4            # 2.90
        x_w3_in = x_w2_out + GAP_G              # 3.04
        x_w3_out = x_w3_in + W3_ANT4            # 4.90
        polys = [
            # Center w1 (continuous)
            alu.rect_pts(-x_w1, -hl, +x_w1, +hl),
            # Inner w2 (split by central gap)
            alu.rect_pts(-x_w2_out, +y_gap, -x_w2_in, +hl),
            alu.rect_pts(-x_w2_out, -hl, -x_w2_in, -y_gap),
            alu.rect_pts(+x_w2_in, +y_gap, +x_w2_out, +hl),
            alu.rect_pts(+x_w2_in, -hl, +x_w2_out, -y_gap),
            # Outer w3 (CONTINUOUS, NO split, NO vias)
            alu.rect_pts(-x_w3_out, -hl, -x_w3_in, +hl),
            alu.rect_pts(+x_w3_in, -hl, +x_w3_out, +hl),
        ]
        xv = 0.5 * (x_w2_in + x_w2_out)         # 1.97
        yv = hl - D_V                           # 4.40
        vias = [(-xv, +yv), (-xv, -yv), (+xv, +yv), (+xv, -yv)]
        return polys, vias

    raise ValueError(f"Unknown stage: {stage}")


def build_a4_cell(
    lib: de.Library,
    cell_name: str,
    stage: str,
    probe_d: float,
    subst_file: str,
    s_len: float | None = None,
    save_geom: bool = True,
) -> tuple[list[list[tuple[float, float]]], list[tuple[float, float]]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    cond_polys, short_vias = stage_geometry(stage, s_len=s_len)
    for p in cond_polys:
        alu.add_polygon_uu(design, cond, p)

    # 4 corner shorting vias on hole (cond <-> cond2, NO anti-pad)
    for vx, vy in short_vias:
        alu.add_polygon_uu(design, hole, alu.circle_pts(vx, vy, R_V, n_pts=12, phase_rad=math.pi / 12.0))

    # Finite 30x30 mm cond2 ground with rotated 12-gon anti-pad around coaxial probe at (0, -d)
    probe_y = -probe_d
    gnd_outer = alu.rect_pts(-GND_L / 2.0, -GND_W / 2.0, +GND_L / 2.0, +GND_W / 2.0)
    antipad_pts = alu.circle_pts(0.0, probe_y, R_ANTIPAD, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [antipad_pts])

    pad_pts = alu.circle_pts(0.0, probe_y, R_PAD, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, cond2, pad_pts)

    probe_via_pts = alu.circle_pts(0.0, probe_y, R_PROBE, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, hole, probe_via_pts)

    r_mid = R_ANTIPAD * math.cos(math.pi / 12.0)
    alu.add_pin_dot(design, cond2, "sig_p1", "P1_plus", 0.0, probe_y, angle=0.0)
    minus_coords = [
        (-r_mid, probe_y, 0.0, "P1_minus_W"),
        (+r_mid, probe_y, 180.0, "P1_minus_E"),
        (0.0, probe_y - r_mid, 90.0, "P1_minus_S"),
        (0.0, probe_y + r_mid, 270.0, "P1_minus_N"),
    ]
    for mx, my, ma, mn in minus_coords:
        alu.add_pin_dot(design, cond2, "gnd", mn, mx, my, angle=ma)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, subst_file)

    if save_geom:
        pins_plot = [
            {"name": "P1_plus", "layer": "cond2", "x": 0.0, "y": probe_y, "polarity": "+"},
            *[{"name": mn, "layer": "cond2", "x": mx, "y": my, "polarity": "-"} for mx, my, _, mn in minus_coords],
        ]
        vias_plot = [
            {"x": 0.0, "y": probe_y, "r": R_PROBE, "label": "probe / short vias (hole)"},
            *[{"x": vx, "y": vy, "r": R_V, "label": "short via"} for vx, vy in short_vias],
        ]
        s_lbl = "flush (4.83)" if s_len is None else f"{s_len:.2f}"
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            cond_polys, gnd_outer, [antipad_pts], pins_plot,
            title=f"{cell_name} (d={probe_d:.2f}, s={s_lbl})",
            zoom_box=(-6.0, 6.0, -6.0, 6.0),
            vias=vias_plot,
        )
    return cond_polys, short_vias


def _ff_cache_ok(path: Path) -> dict | None:
    if not path.exists():
        return None
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
        if not d.get("farfield_results"):
            return None
        for info in d["farfield_results"].values():
            if not Path(info["E_csv"]).exists() or not Path(info["H_csv"]).exists():
                return None
        if not (Path(d.get("sim_work_dir", "")) / "proj.msf").exists():
            return None
        return d
    except Exception:
        return None


def run_sp_cached(
    lib: de.Library, cell_name: str, s1p_name: str, sum_name: str,
    f_start: float, f_stop: float, max_samples: int, cpw: int,
    p1_port: dict, stage: str, probe_d: float, subst_file: str,
    s_len: float | None = None, save_geom: bool = False,
) -> dict:
    sum_path = DATA_DIR / sum_name
    s1p_path = DATA_DIR / s1p_name
    if sum_path.exists() and s1p_path.exists():
        print(f"  [CACHED] {cell_name}: reusing {s1p_name}", flush=True)
        return json.loads(sum_path.read_text(encoding="utf-8"))
    build_a4_cell(lib, cell_name, stage=stage, probe_d=probe_d, subst_file=subst_file, s_len=s_len, save_geom=save_geom)
    return run_rfpro_job({
        "cell": cell_name,
        "analysis_name": f"Mom_{cell_name}_sp",
        "summary_filename": sum_name,
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": s1p_name,
        "ports": [p1_port],
        "feed_type": "Direct",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": cpw,
        "sweep_mode": "adaptive",
        "f_start_ghz": f_start,
        "f_stop_ghz": f_stop,
        "max_samples": max_samples,
        "farfield_freqs_ghz": [],
    })


def run_ff_cached(
    cell_name: str, sum_name: str, s1p_name: str, f_ghz: float, cpw: int, p1_port: dict
) -> dict:
    p = DATA_DIR / sum_name
    cached = _ff_cache_ok(p)
    if cached is not None:
        print(f"  [CACHED FF] {cell_name} @ {f_ghz:.4f} GHz", flush=True)
        return cached
    return run_rfpro_job({
        "cell": cell_name,
        "analysis_name": f"Mom_{cell_name}_ff",
        "summary_filename": sum_name,
        "library": LIB_NAME,
        "workspace_dir": str(WRK_PATH),
        "output_dir": str(DATA_DIR),
        "s_filename": s1p_name,
        "ports": [p1_port],
        "feed_type": "Direct",
        "edge_mesh": "Automatic",
        "cells_per_wavelength": cpw,
        "sweep_mode": "single_only",
        "farfield_freqs_ghz": [round(f_ghz, 4)],
        "ff_res_deg": 2,
        "pol_axis": "y",
    })


def pick_ff(ff_dict: dict, target_ghz: float) -> dict:
    k = min(ff_dict.keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - target_ghz))
    info = dict(ff_dict[k])
    info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
    return info


def export_strip_jsurf(work_dir: Path, f_ghz: float, out_png: Path, title: str, probe_y: float, vias: list[tuple[float, float]], outlines: list[list[tuple[float, float]]]) -> dict:
    mesh = mcp.parse_mom_msh(work_dir / "proj.msh")
    actual_f, bc, _ = mcp.load_msf_branch_currents(work_dir / "proj.msf", f_ghz, {1: 1.0})
    _, jm = mcp.compute_cell_jsurf(mesh, bc)
    body_vals = np.array([
        jm[c] for c in mesh["cells"]
        if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
        and math.hypot(mesh["centroids"][c][0] * 1e3, mesh["centroids"][c][1] * 1e3 - probe_y) > 0.70
        and all(math.hypot(mesh["centroids"][c][0] * 1e3 - vx, mesh["centroids"][c][1] * 1e3 - vy) > 0.45 for vx, vy in vias)
    ])
    if len(body_vals) < 10:
        body_vals = np.array([jm[c] for c in mesh["cells"] if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5])
    vmax_b = float(np.percentile(body_vals, 95.0))
    st = mcp.plot_jsurf_map(
        mesh, jm, out_png, title=title, vmax=vmax_b,
        xlim_mm=(-6.0, 6.0), ylim_mm=(-6.0, 6.0),
        overlay_outline_polys_mm=outlines,
    )
    st["actual_freq_ghz"] = round(actual_f, 5)
    return st


def plot_a4_evolution(stage_curves: list[tuple[str, Path, str, str, dict]], out_png: Path) -> None:
    fig, ax = plt.subplots(figsize=(9.2, 5.1), dpi=150)
    for label, s_path, color, ls, res in stage_curves:
        f, s, _ = mp.read_touchstone(s_path)
        ax.plot(f / 1e9, mp.s_db(s[:, 0, 0]), color=color, linestyle=ls, linewidth=2.0,
                label=f"{label} (f₀={res['f0_ghz']:.3f} GHz, {res['s11_min_db']:.1f} dB)")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    for name, fref, col in [("Ant #1 (~7.5)", 7.50, "#e74c3c"), ("Ant #3 (~5.0)", 5.00, "#34495e"), ("Ant #4 (4.50)", 4.50, "#1f77b4")]:
        ax.axvline(fref, color=col, linestyle="-.", linewidth=0.8, alpha=0.35)
    ax.set_title("A4 (Nguyen-Huy et al., PLOS One 2026): Evolutionary |S11| (Fig. 2a)", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(3.5, 8.6)
    ax.set_ylim(-35, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.3)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def plot_a4_patterns(ff_ant4: dict, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.1), subplot_kw={"projection": "polar"}, dpi=150)
    f_ghz = ff_ant4["freq_ghz"]
    for ax, csv_key, title, xrel_key in [
        (axes[0], "E_csv", f"E-plane (y–z, φ = 90°) @ {f_ghz:.3f} GHz", "xpol_E_rel_dB"),
        (axes[1], "H_csv", f"H-plane (x–z, φ = 0°) @ {f_ghz:.3f} GHz", "xpol_H_rel_dB"),
    ]:
        df = pd.read_csv(ff_ant4[csv_key])
        th = np.deg2rad(df["theta_deg"].to_numpy())
        co = np.maximum(df["gain_copol_dBi"].to_numpy(), -60.0)
        xp = np.maximum(df["gain_xpol_dBi"].to_numpy(), -60.0)
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.plot(th, co, color="#1f77b4", linewidth=2.0, label="Co-pol")
        ax.plot(th, xp, color="#d62728", linestyle="--", linewidth=1.6, label=f"X-pol (rel {ff_ant4[xrel_key]:.1f} dB)")
        ax.set_rlim(-60, 10)
        ax.set_yticks([-50, -40, -30, -20, -10, 0, 10])
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=14)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=8.5)
    fig.suptitle("A4_ant4_final (Nguyen-Huy 2026, Fig. 15): Co-pol vs. X-pol Radiation Patterns", fontsize=12, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_A.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib_existed = (WRK_PATH / LIB_NAME / "materials.matdb").exists()
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    for sname, h_mm in [("rf35_1p520mm", 1.520), ("rf35_1p270mm", 1.270)]:
        alu.create_finite_ground_substrate(
            lib=lib,
            subst_name=sname,
            dielec_name="RF35_A4",
            er=3.5,
            tan_delta=0.0018,
            h_mm=h_mm,
            metal_name="Copper_58M",
            sigma=5.8e7,
            metal_t_um=35.0,
            sheet=True,
        )
    if not lib_existed:
        print("  Reopening workspace once to register newly created RF35_A4 material...", flush=True)
        de.close_workspace()
        wrk = alu.open_or_create_workspace(WRK_PATH)
        lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    p1_port = {"name": "P1", "plus": "P1_plus", "minus": ["P1_minus_W", "P1_minus_E", "P1_minus_S", "P1_minus_N"], "z0_ohm": 50, "feed_type": "Direct"}

    # ------------------------------------------------------------------
    # STEP 4a: Substrate thickness h calibration on A4_ant1_base (7.5 GHz)
    # ------------------------------------------------------------------
    h_cal = {}
    for tag, h_mm, subst_f in [("h1p52", 1.520, "rf35_1p520mm.subst"), ("h1p27", 1.270, "rf35_1p270mm.subst")]:
        cname = f"A4_ant1_{tag}"
        s_sum = run_sp_cached(
            lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
            f_start=6.0, f_stop=8.5, max_samples=50, cpw=30,
            p1_port=p1_port, stage="ant1", probe_d=2.0, subst_file=subst_f,
            save_geom=False,
        )
        f, s, z0 = mp.read_touchstone(s_sum["s_file"])
        zin0 = z0 * (1.0 + s[0, 0, 0]) / (1.0 - s[0, 0, 0])
        if abs(zin0) < 5.0:
            raise RuntimeError(f"Probe short on {cname}! |Zin|={abs(zin0):.2f} Ohm")
        r = mp.find_resonance_in_window(f, s[:, 0, 0], 6.0, 8.5)
        r["h_mm"] = h_mm
        r["subst_file"] = subst_f
        r["zin_f0_ohm_mag"] = round(float(abs(zin0)), 2)
        r["runtime_s"] = s_sum["sim_runtime_s"]
        h_cal[tag] = r
        print(f"  [h Cal {tag} ({h_mm:.3f} mm)] f0={r['f0_ghz']:.4f} GHz, S11={r['s11_min_db']:.2f} dB, BW={r['bw_10db_mhz']:.1f} MHz", flush=True)

    best_h_key = min(h_cal, key=lambda k: abs(h_cal[k]["f0_ghz"] - PAPER_F0["ant1"]))
    locked_h = h_cal[best_h_key]["h_mm"]
    locked_subst = h_cal[best_h_key]["subst_file"]
    print(f"\n==> Locked Taconic RF-35 thickness: h = {locked_h:.3f} mm ({locked_subst})", flush=True)

    # ------------------------------------------------------------------
    # STEP 4b: All 4 evolutionary stages (cpw=35, Edge Mesh=Automatic)
    # ------------------------------------------------------------------
    stage_specs = [
        ("ant1", "A4_ant1_base",  2.0, 6.0, 8.5, 55, True),
        ("ant2", "A4_ant2_gaps",  0.8, 6.0, 8.5, 55, False),
        ("ant3", "A4_ant3_vias",  1.0, 4.2, 6.0, 55, False),
        ("ant4", "A4_ant4_final", 1.8, 3.8, 5.2, 60, True),
    ]
    sp_res = {}
    sp_sum = {}
    stage_polys = {}
    stage_vias = {}
    stage_d_locked = {}
    stage_s_locked = {}

    for stg, cname, d_nom, fs, fe, ms, sg in stage_specs:
        polys, vias = build_a4_cell(lib, cname, stage=stg, probe_d=d_nom, subst_file=locked_subst, s_len=None, save_geom=sg)
        stage_polys[stg] = polys
        stage_vias[stg] = vias
        stage_d_locked[stg] = d_nom
        stage_s_locked[stg] = None
        s_sum = run_sp_cached(
            lib, cname, f"{cname}_sparam.s1p", f"{cname}_sp_summary.json",
            f_start=fs, f_stop=fe, max_samples=ms, cpw=35,
            p1_port=p1_port, stage=stg, probe_d=d_nom, subst_file=locked_subst,
            save_geom=False,
        )
        f, s, _ = mp.read_touchstone(s_sum["s_file"])
        r = mp.find_resonance_in_window(f, s[:, 0, 0], fs, fe)
        r["runtime_s"] = s_sum["sim_runtime_s"]
        r["s_file"] = s_sum["s_file"]
        sp_res[stg] = r
        sp_sum[stg] = s_sum
        print(f"  [{cname}] f0={r['f0_ghz']:.4f} GHz (paper {PAPER_F0[stg]:.2f}), S11={r['s11_min_db']:.2f} dB, BW={r['bw_10db_mhz']:.2f} MHz ({r['bw_10db_pct']:.2f}%)", flush=True)

    # Optional s=4.80 mm sensitivity check on Ant #4 if flush s_eff=4.83 lands >1% off 4.50 GHz
    ant4_sens = {}
    if abs(sp_res["ant4"]["f0_ghz"] - 4.50) / 4.50 > 0.01:
        print("\n  [Ant #4 s=4.80 mm check] Flush f0 > 1% from 4.50 GHz; checking explicit s=4.80 mm...", flush=True)
        c_s48 = "A4_ant4_s4p80"
        s_sum48 = run_sp_cached(
            lib, c_s48, f"{c_s48}.s1p", f"{c_s48}_summary.json",
            f_start=3.8, f_stop=5.2, max_samples=60, cpw=35,
            p1_port=p1_port, stage="ant4", probe_d=1.8, subst_file=locked_subst,
            s_len=4.80, save_geom=False,
        )
        f48, s48, _ = mp.read_touchstone(s_sum48["s_file"])
        r48 = mp.find_resonance_in_window(f48, s48[:, 0, 0], 3.8, 5.2)
        r48["runtime_s"] = s_sum48["sim_runtime_s"]
        r48["s_file"] = s_sum48["s_file"]
        ant4_sens["s_4p80_d_1p80"] = r48
        print(f"  [Ant #4 s=4.80, d=1.80] f0={r48['f0_ghz']:.4f} GHz, S11={r48['s11_min_db']:.2f} dB, BW={r48['bw_10db_mhz']:.2f} MHz", flush=True)
        if abs(r48["f0_ghz"] - 4.50) < abs(sp_res["ant4"]["f0_ghz"] - 4.50):
            print("  ==> Locking s=4.80 mm into canonical A4_ant4_final!", flush=True)
            stage_s_locked["ant4"] = 4.80
            polys, vias = build_a4_cell(lib, "A4_ant4_final", stage="ant4", probe_d=1.8, subst_file=locked_subst, s_len=4.80, save_geom=True)
            stage_polys["ant4"] = polys
            stage_vias["ant4"] = vias
            for stale in list(DATA_DIR.glob("A4_ant4_final_sp*")) + list(DATA_DIR.glob("A4_ant4_final_ff*")):
                if stale.is_file():
                    stale.unlink()
            s_sum4 = run_sp_cached(
                lib, "A4_ant4_final", "A4_ant4_final_sparam.s1p", "A4_ant4_final_sp_summary.json",
                f_start=3.8, f_stop=5.2, max_samples=60, cpw=35,
                p1_port=p1_port, stage="ant4", probe_d=1.8, subst_file=locked_subst,
                s_len=4.80, save_geom=False,
            )
            f4, s4, _ = mp.read_touchstone(s_sum4["s_file"])
            r4 = mp.find_resonance_in_window(f4, s4[:, 0, 0], 3.8, 5.2)
            r4["runtime_s"] = s_sum4["sim_runtime_s"]
            r4["s_file"] = s_sum4["s_file"]
            sp_res["ant4"] = r4
            sp_sum["ant4"] = s_sum4

    # Optional probe d check if |S11(f0)| > -10 dB at exact d=1.8 mm
    if sp_res["ant4"]["s11_min_db"] > -10.0:
        print("\n  [Ant #4 probe d check] |S11| > -10 dB at d=1.8; checking d in {1.4, 2.2}...", flush=True)
        for d_try in [1.4, 2.2]:
            dtag = f"d{d_try:.1f}".replace(".", "p")
            cd = f"A4_ant4_{dtag}"
            sd_sum = run_sp_cached(
                lib, cd, f"{cd}.s1p", f"{cd}_summary.json",
                f_start=3.8, f_stop=5.2, max_samples=55, cpw=35,
                p1_port=p1_port, stage="ant4", probe_d=d_try, subst_file=locked_subst,
                s_len=stage_s_locked["ant4"], save_geom=False,
            )
            fd, sd, _ = mp.read_touchstone(sd_sum["s_file"])
            rd = mp.find_resonance_in_window(fd, sd[:, 0, 0], 3.8, 5.2)
            rd["runtime_s"] = sd_sum["sim_runtime_s"]
            rd["s_file"] = sd_sum["s_file"]
            rd["d_mm"] = d_try
            ant4_sens[f"d_{d_try:.1f}"] = rd
            print(f"  [Ant #4 d={d_try:.1f}] f0={rd['f0_ghz']:.4f} GHz, S11={rd['s11_min_db']:.2f} dB, BW={rd['bw_10db_mhz']:.2f} MHz", flush=True)

    # ------------------------------------------------------------------
    # STEP 4c: Far-fields (all 4 stages at f0) & surface currents
    # ------------------------------------------------------------------
    ff_res = {}
    ff_raw = {}
    for stg, cname, _, _, _, _, _ in stage_specs:
        f0 = sp_res[stg]["f0_ghz"]
        raw = run_ff_cached(cname, f"{cname}_ff_summary.json", f"{cname}_ffpts.s1p", f0, cpw=35, p1_port=p1_port)
        ff_raw[stg] = raw
        ff_info = pick_ff(raw["farfield_results"], f0)
        ff_info["ff_runtime_s"] = raw["sim_runtime_s"]
        ff_res[stg] = ff_info
        print(
            f"  [FF {cname} @ {ff_info['freq_ghz']:.4f} GHz] G_real={ff_info['realized_gain_broadside_dBi']:.2f} dBi, "
            f"eta={ff_info['rad_efficiency_pct']:.1f}%, FB={ff_info['fb_ratio_dB']:.2f} dB, "
            f"X_E={ff_info['xpol_E_rel_dB']:.1f} dB, X_H={ff_info['xpol_H_rel_dB']:.1f} dB, omega={ff_info['omega_check_sr']:.4f}",
            flush=True,
        )

    # Headless |J_surf| maps (Ant #2, Ant #3, Ant #4)
    j_stats = {}
    for stg, cname, title_lbl, out_name in [
        ("ant2", "A4_ant2_gaps",  f"A4_ant2_gaps |J_surf| @ {sp_res['ant2']['f0_ghz']:.3f} GHz (Uncoupled Gaps)", "A4_ant2_gaps_Jsurf.png"),
        ("ant3", "A4_ant3_vias",  f"A4_ant3_vias |J_surf| @ {sp_res['ant3']['f0_ghz']:.3f} GHz (Coupled Gaps + 4 Vias)", "A4_ant3_vias_Jsurf.png"),
        ("ant4", "A4_ant4_final", f"A4_ant4_final |J_surf| @ {sp_res['ant4']['f0_ghz']:.3f} GHz (5-Strip Coupled + 4 Vias)", "A4_ant4_final_Jsurf.png"),
    ]:
        j_stats[stg] = export_strip_jsurf(
            Path(ff_raw[stg]["sim_work_dir"]), sp_res[stg]["f0_ghz"],
            FIG_CURR / out_name, title_lbl,
            probe_y=-stage_d_locked[stg],
            vias=stage_vias[stg],
            outlines=stage_polys[stg],
        )

    # ------------------------------------------------------------------
    # STEP 4d: Conditional 3D FEM spot-check on A4_ant4_final
    # ------------------------------------------------------------------
    fem_check = None
    f4_err_pct = 100.0 * (sp_res["ant4"]["f0_ghz"] - PAPER_F0["ant4"]) / PAPER_F0["ant4"]
    x4_worst = max(ff_res["ant4"]["xpol_E_rel_dB"], ff_res["ant4"]["xpol_H_rel_dB"])
    if abs(f4_err_pct) > 3.0 or x4_worst > -35.0:
        print(f"\n  [Conditional 3D FEM Spot-Check] Triggered (f4_err={f4_err_pct:+.2f}%, worst_Xpol={x4_worst:.1f} dB)...", flush=True)
        fem_dir = DATA_DIR / "fem"
        fem_dir.mkdir(parents=True, exist_ok=True)
        fem_sum_path = fem_dir / "A4_ant4_fem_summary.json"
        if fem_sum_path.exists() and (fem_dir / "A4_ant4_fem.s1p").exists():
            fem_raw = json.loads(fem_sum_path.read_text(encoding="utf-8"))
        else:
            fem_raw = run_rfpro_job({
                "cell": "A4_ant4_final",
                "analysis_name": "FEM_A4_ant4_check",
                "summary_filename": "A4_ant4_fem_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(fem_dir),
                "s_filename": "A4_ant4_fem.s1p",
                "ports": [p1_port],
                "feed_type": "Direct",
                "preset": "FEM",
                "sweep_mode": "adaptive",
                "f_start_ghz": 3.8,
                "f_stop_ghz": 5.2,
                "max_samples": 40,
                "farfield_freqs_ghz": [round(sp_res["ant4"]["f0_ghz"], 4)],
                "ff_res_deg": 2,
                "pol_axis": "y",
            })
        ffem, sfem, _ = mp.read_touchstone(fem_dir / "A4_ant4_fem.s1p")
        fem_res = mp.find_resonance_in_window(ffem, sfem[:, 0, 0], 3.8, 5.2)
        fem_ff = pick_ff(fem_raw["farfield_results"], fem_res["f0_ghz"]) if (fem_raw.get("farfield_results") and all(Path(v["E_csv"]).exists() for v in fem_raw["farfield_results"].values())) else None
        fem_check = {"s_param": fem_res, "ff": fem_ff, "runtime_s": fem_raw["sim_runtime_s"]}
        print(f"  [3D FEM A4_ant4] f0={fem_res['f0_ghz']:.4f} GHz, S11={fem_res['s11_min_db']:.2f} dB, BW={fem_res['bw_10db_mhz']:.1f} MHz", flush=True)

    # ------------------------------------------------------------------
    # STEP 4e: Plots & Metrics JSON
    # ------------------------------------------------------------------
    plot_a4_evolution([
        ("Ant #1 (Base)",              Path(sp_res["ant1"]["s_file"]), "#e74c3c", "--", sp_res["ant1"]),
        ("Ant #2 (Gaps only)",         Path(sp_res["ant2"]["s_file"]), "#27ae60", "-.", sp_res["ant2"]),
        ("Ant #3 (Gaps + 4 Vias)",     Path(sp_res["ant3"]["s_file"]), "#2c3e50", ":",  sp_res["ant3"]),
        ("Ant #4 (5-Strip + 4 Vias)",  Path(sp_res["ant4"]["s_file"]), "#1f77b4", "-",  sp_res["ant4"]),
    ], FIG_A / "A4_evolution_s11.png")

    plot_a4_patterns(ff_res["ant4"], FIG_A / "A4_ant4_patterns_copol_xpol.png")

    f1 = sp_res["ant1"]["f0_ghz"]
    evolution = {}
    for stg, cname, _, _, _, _, _ in stage_specs:
        f0 = sp_res[stg]["f0_ghz"]
        evolution[stg] = {
            "cell": cname,
            "probe_d_mm": stage_d_locked[stg],
            "s_param_mm": stage_s_locked[stg] if stage_s_locked[stg] is not None else 4.83,
            "f0": sp_res[stg],
            "freq_reduction_pct_vs_ant1": round(100.0 * (f1 - f0) / f1, 2),
            "area_miniaturization_pct_vs_ant1": round(100.0 * (1.0 - (f0 / f1) ** 2), 2),
            "paper_f0_ghz": PAPER_F0[stg],
            "f0_err_vs_paper_pct": round(100.0 * (f0 - PAPER_F0[stg]) / PAPER_F0[stg], 2),
            "ff": ff_res[stg],
        }

    # ------------------------------------------------------------------
    # STEP 4f: Matched-probe presentation variants (Ant #1 & Ant #4)
    # ------------------------------------------------------------------
    print("\n  [Step 4f: Matched-Probe Variants] Sweeping d on A4_ant1 & A4_ant4...", flush=True)
    ant1_m_sweep = {}
    for d_try in [1.0, 1.25, 1.5]:
        dtag = f"d{d_try:.2f}".replace(".", "p").rstrip("0") if f"{d_try:.2f}".endswith("0") else f"d{d_try:.2f}".replace(".", "p")
        cd = f"A4_ant1_m_{dtag}"
        sm = run_sp_cached(
            lib, cd, f"{cd}.s1p", f"{cd}_summary.json",
            f_start=6.0, f_stop=8.5, max_samples=55, cpw=35,
            p1_port=p1_port, stage="ant1", probe_d=d_try, subst_file=locked_subst,
            save_geom=False,
        )
        fm, smat, _ = mp.read_touchstone(sm["s_file"])
        rm = mp.find_resonance_in_window(fm, smat[:, 0, 0], 6.0, 8.5)
        rm["d_mm"] = d_try
        rm["s_file"] = sm["s_file"]
        rm["runtime_s"] = sm["sim_runtime_s"]
        ant1_m_sweep[str(d_try)] = rm
        print(f"  [Ant #1 matched d={d_try:.2f}] f0={rm['f0_ghz']:.4f} GHz, S11={rm['s11_min_db']:.2f} dB, BW={rm['bw_10db_mhz']:.1f} MHz", flush=True)

    best_d1 = min(ant1_m_sweep.values(), key=lambda x: x["s11_min_db"])["d_mm"]
    build_a4_cell(lib, "A4_ant1_base_matched", stage="ant1", probe_d=best_d1, subst_file=locked_subst, s_len=None, save_geom=False)
    ant1_m_sp = run_sp_cached(
        lib, "A4_ant1_base_matched", "A4_ant1_base_matched_sparam.s1p", "A4_ant1_base_matched_sp_summary.json",
        f_start=6.0, f_stop=8.5, max_samples=55, cpw=35,
        p1_port=p1_port, stage="ant1", probe_d=best_d1, subst_file=locked_subst,
        save_geom=False,
    )
    f1m, s1m, _ = mp.read_touchstone(ant1_m_sp["s_file"])
    r1m = mp.find_resonance_in_window(f1m, s1m[:, 0, 0], 6.0, 8.5)
    r1m["d_mm"] = best_d1
    r1m["s_file"] = ant1_m_sp["s_file"]
    ant1_m_ff_raw = run_ff_cached("A4_ant1_base_matched", "A4_ant1_base_matched_ff_summary.json", "A4_ant1_base_matched_ffpts.s1p", r1m["f0_ghz"], cpw=35, p1_port=p1_port)
    ant1_m_ff = pick_ff(ant1_m_ff_raw["farfield_results"], r1m["f0_ghz"])
    print(f"  ==> Locked A4_ant1_base_matched (d={best_d1:.2f}): f0={r1m['f0_ghz']:.4f} GHz, S11={r1m['s11_min_db']:.2f} dB, BW={r1m['bw_10db_mhz']:.1f} MHz, G={ant1_m_ff['realized_gain_broadside_dBi']:.2f} dBi", flush=True)

    ant4_m_sweep = {}
    for d_try in [0.8, 1.0, 1.2]:
        dtag = f"d{d_try:.1f}".replace(".", "p")
        cd = f"A4_ant4_m_{dtag}"
        sm = run_sp_cached(
            lib, cd, f"{cd}.s1p", f"{cd}_summary.json",
            f_start=3.8, f_stop=5.2, max_samples=60, cpw=35,
            p1_port=p1_port, stage="ant4", probe_d=d_try, subst_file=locked_subst,
            s_len=stage_s_locked["ant4"], save_geom=False,
        )
        fm, smat, _ = mp.read_touchstone(sm["s_file"])
        rm = mp.find_resonance_in_window(fm, smat[:, 0, 0], 3.8, 5.2)
        rm["d_mm"] = d_try
        rm["s_file"] = sm["s_file"]
        rm["runtime_s"] = sm["sim_runtime_s"]
        ant4_m_sweep[str(d_try)] = rm
        print(f"  [Ant #4 matched d={d_try:.2f}] f0={rm['f0_ghz']:.4f} GHz, S11={rm['s11_min_db']:.2f} dB, BW={rm['bw_10db_mhz']:.1f} MHz", flush=True)

    best_d4 = min(ant4_m_sweep.values(), key=lambda x: x["s11_min_db"])["d_mm"]
    build_a4_cell(lib, "A4_ant4_final_matched", stage="ant4", probe_d=best_d4, subst_file=locked_subst, s_len=stage_s_locked["ant4"], save_geom=True)
    ant4_m_sp = run_sp_cached(
        lib, "A4_ant4_final_matched", "A4_ant4_final_matched_sparam.s1p", "A4_ant4_final_matched_sp_summary.json",
        f_start=3.8, f_stop=5.2, max_samples=60, cpw=35,
        p1_port=p1_port, stage="ant4", probe_d=best_d4, subst_file=locked_subst,
        s_len=stage_s_locked["ant4"], save_geom=False,
    )
    f4m, s4m, _ = mp.read_touchstone(ant4_m_sp["s_file"])
    r4m = mp.find_resonance_in_window(f4m, s4m[:, 0, 0], 3.8, 5.2)
    r4m["d_mm"] = best_d4
    r4m["s_file"] = ant4_m_sp["s_file"]
    ant4_m_ff_raw = run_ff_cached("A4_ant4_final_matched", "A4_ant4_final_matched_ff_summary.json", "A4_ant4_final_matched_ffpts.s1p", r4m["f0_ghz"], cpw=35, p1_port=p1_port)
    ant4_m_ff = pick_ff(ant4_m_ff_raw["farfield_results"], r4m["f0_ghz"])
    print(
        f"  ==> Locked A4_ant4_final_matched (d={best_d4:.2f}): f0={r4m['f0_ghz']:.4f} GHz, "
        f"S11={r4m['s11_min_db']:.2f} dB, BW={r4m['bw_10db_mhz']:.1f} MHz ({r4m['bw_10db_pct']:.2f}%), "
        f"G_real={ant4_m_ff['realized_gain_broadside_dBi']:.2f} dBi, eta={ant4_m_ff['rad_efficiency_pct']:.1f}%, "
        f"FB={ant4_m_ff['fb_ratio_dB']:.2f} dB, X_E={ant4_m_ff['xpol_E_rel_dB']:.1f}, X_H={ant4_m_ff['xpol_H_rel_dB']:.1f} dB, "
        f"omega={ant4_m_ff['omega_check_sr']:.4f}",
        flush=True,
    )

    # Save matched-probe evolution & Ant #4 matched pattern figures
    plot_a4_evolution([
        (f"Ant #1 Matched (d={best_d1:.2f} mm)",  Path(r1m["s_file"]), "#e74c3c", "--", r1m),
        ("Ant #2 (Gaps only, d=0.80 mm)",         Path(sp_res["ant2"]["s_file"]), "#27ae60", "-.", sp_res["ant2"]),
        ("Ant #3 (Gaps + 4 Vias, d=1.00 mm)",     Path(sp_res["ant3"]["s_file"]), "#2c3e50", ":",  sp_res["ant3"]),
        (f"Ant #4 Matched (d={best_d4:.2f} mm)",  Path(r4m["s_file"]), "#1f77b4", "-",  r4m),
    ], FIG_A / "A4_matched_evolution_s11.png")

    plot_a4_patterns(ant4_m_ff, FIG_A / "A4_matched_ant4_patterns_copol_xpol.png")

    f1m_ghz = r1m["f0_ghz"]
    matched_variants = {
        "ant1_sweep": ant1_m_sweep,
        "ant4_sweep": ant4_m_sweep,
        "A4_ant1_base_matched": {
            "d_mm": best_d1,
            "f0": r1m,
            "ff": ant1_m_ff,
            "sp_runtime_s": ant1_m_sp["sim_runtime_s"],
            "ff_runtime_s": ant1_m_ff_raw["sim_runtime_s"],
        },
        "A4_ant4_final_matched": {
            "d_mm": best_d4,
            "f0": r4m,
            "freq_reduction_pct_vs_ant1_matched": round(100.0 * (f1m_ghz - r4m["f0_ghz"]) / f1m_ghz, 2),
            "area_miniaturization_pct_vs_ant1_matched": round(100.0 * (1.0 - (r4m["f0_ghz"] / f1m_ghz) ** 2), 2),
            "ff": ant4_m_ff,
            "sp_runtime_s": ant4_m_sp["sim_runtime_s"],
            "ff_runtime_s": ant4_m_ff_raw["sim_runtime_s"],
        },
    }
    gate_4_matched = {
        "ant1_matched_s11_lt_m15dB": r1m["s11_min_db"] < -15.0,
        "ant4_matched_s11_lt_m12dB": r4m["s11_min_db"] < -12.0,
        "ant4_matched_gain_ge_5p0dBi": ant4_m_ff["realized_gain_broadside_dBi"] >= 5.0,
        "ant4_matched_xpol_lt_m38dB": max(ant4_m_ff["xpol_E_rel_dB"], ant4_m_ff["xpol_H_rel_dB"]) < -38.0,
        "ant4_matched_freq_red_ge_38pct": matched_variants["A4_ant4_final_matched"]["freq_reduction_pct_vs_ant1_matched"] >= 38.0,
    }

    metrics = {
        "substrate": {"name": "Taconic RF-35", "er": 3.5, "tan_delta": 0.0018, "h_mm_locked": locked_h, "subst_file": locked_subst, "ground_mm": [GND_L, GND_W], "sheet_cu_sigma": 5.8e7},
        "h_calibration": h_cal,
        "probe_geometry_mm": {"r_probe": R_PROBE, "r_pad": R_PAD, "r_antipad": R_ANTIPAD},
        "evolution": evolution,
        "ant4_sensitivity": ant4_sens,
        "surface_currents": j_stats,
        "fem_spot_check": fem_check,
        "matched_variants": matched_variants,
        "paper_targets": {
            "f0_ghz": PAPER_F0,
            "ant4_bw_sim_mhz": PAPER_ANT4_BW_SIM_MHZ,
            "ant4_bw_mea_mhz": PAPER_ANT4_BW_MEA_MHZ,
            "ant4_gain_dBi": PAPER_ANT4_GAIN_DBI,
            "ant4_fb_dB": PAPER_ANT4_FB_DB,
            "ant4_xpol_dB": PAPER_ANT4_XPOL_DB,
        },
        "gate_4": {
            "ant1_f0_within_5pct_7p5": abs(evolution["ant1"]["f0_err_vs_paper_pct"]) <= 5.0,
            "ant2_stays_near_ant1": evolution["ant2"]["f0"]["f0_ghz"] >= 0.90 * f1,
            "ant3_drops_near_5p0": abs(evolution["ant3"]["f0_err_vs_paper_pct"]) <= 6.0,
            "ant4_f0_within_3pct_4p5": abs(evolution["ant4"]["f0_err_vs_paper_pct"]) <= 3.0,
            "ant4_xpol_lt_m35dB": max(ff_res["ant4"]["xpol_E_rel_dB"], ff_res["ant4"]["xpol_H_rel_dB"]) < -35.0,
            "ant4_gain_ge_4p0dBi": ff_res["ant4"]["realized_gain_broadside_dBi"] >= 4.0,
        },
        "gate_4_matched": gate_4_matched,
    }
    mpath = DATA_DIR / "A4_metrics.json"
    mpath.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 4 SUMMARY (A4 — NGUYEN-HUY 2026) ================", flush=True)
    for stg in ["ant1", "ant2", "ant3", "ant4"]:
        e = evolution[stg]
        print(
            f"  {stg.upper()}: f0={e['f0']['f0_ghz']:.4f} GHz ({e['freq_reduction_pct_vs_ant1']:+.1f}% vs Ant#1), "
            f"S11={e['f0']['s11_min_db']:.2f} dB, BW={e['f0']['bw_10db_mhz']:.1f} MHz, "
            f"G={e['ff']['realized_gain_broadside_dBi']:.2f} dBi, eta={e['ff']['rad_efficiency_pct']:.1f}%, "
            f"X_E={e['ff']['xpol_E_rel_dB']:.1f}, X_H={e['ff']['xpol_H_rel_dB']:.1f} dB",
            flush=True,
        )
    print(json.dumps(metrics["gate_4"], indent=2), flush=True)
    print(f"Metrics saved to: {mpath}", flush=True)


if __name__ == "__main__":
    main()
