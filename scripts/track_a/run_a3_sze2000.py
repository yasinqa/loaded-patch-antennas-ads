"""Phase 3 Orchestrator: Track A3 — Sze & Wong (IEEE TAP, Aug. 2000).

Right-Angle Slots + Modified U-Slot Microstrip Patch Antenna (Rogers RO3003, Fig. 5).
FIX 1 orientation strictly enforced: modified U-slot is OPEN-ENDED on the left
(facing patch center / feed) and CLOSED by vertical bar on the right outer edge.

Runs under ADS 2027 embedded Python (3.14.6).
STOPS AT GATE 3.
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
LIB_NAME = "A3_Sze2000_lib"
SUBST_NAME = "ro3003_1p524mm"
SUBST_FILE = f"{SUBST_NAME}.subst"
DATA_DIR = ROOT / "data" / "track_a" / "A3_Sze2000"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_A = ROOT / "figures" / "track_a"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

# Sze & Wong (IEEE TAP, Aug. 2000) RO3003 Fig. 5 dimensions (mm)
PATCH_L = 37.30    # along x (resonant direction -> E-plane = phi=0 x-z, H-plane = phi=90 y-z)
PATCH_W = 24.87    # along y
GND_L = 60.0
GND_W = 50.0
RA_MARGIN = 1.0    # 1.0 mm from left & top/bottom patch edges
RA_L1 = 10.4       # vertical arm length
RA_L2 = 33.9       # horizontal arm length (Antenna 2)
U_L3 = 11.0        # inner horizontal arms (3.0 mm outer span, open-ended left)
U_L4 = 7.0         # outer horizontal arms (8.0 mm outer span, closed right)
U_INNER_SPAN = 3.0
U_L5_SPAN = 8.0
U_WS = 0.5
XP_NOM = -9.40     # Fig. 5 exact probe position

R_PROBE = 0.635
R_PAD = 0.70
R_ANTIPAD = 1.65

# Paper reference values (Fig. 5)
PAPER_BASE_FLOW = 2.247
PAPER_BASE_FHIGH = 2.272
PAPER_BASE_BW_PCT = 1.1
PAPER_SLOT_FLOW = 2.197
PAPER_SLOT_FHIGH = 2.250
PAPER_SLOT_FC = 2.224
PAPER_SLOT_BW_MHZ = 53.0
PAPER_SLOT_BW_PCT = 2.4
PAPER_GAIN_DBI = 5.3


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


def build_a3_cell(
    lib: de.Library,
    cell_name: str,
    probe_x: float = XP_NOM,
    slotted: bool = False,
    w_s_ra: float = 1.0,
    x_right_u: float = 17.65,
    u_l4: float = U_L4,
    u_l3: float = U_L3,
    ra_l2: float = RA_L2,
    u_l5: float = U_L5_SPAN,
    u_ws: float = U_WS,
    r_probe: float = R_PROBE,
    r_pad: float = R_PAD,
    r_antipad: float = R_ANTIPAD,
    save_geom: bool = True,
) -> list[list[tuple[float, float]]]:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    patch_outer = alu.rect_pts(-PATCH_L / 2.0, -PATCH_W / 2.0, +PATCH_L / 2.0, +PATCH_W / 2.0)
    cond_holes: list[list[tuple[float, float]]] = []
    if slotted:
        top_l, bot_l = alu.right_angle_slot_pair_pts(
            x_left=-PATCH_L / 2.0 + RA_MARGIN,
            y_outer=+PATCH_W / 2.0 - RA_MARGIN,
            l1=RA_L1,
            l2=ra_l2,
            w_s=w_s_ra,
        )
        u_pts = alu.modified_u_slot_pts(
            x_right=x_right_u,
            l3=u_l3,
            l4=u_l4,
            w_inner_span=U_INNER_SPAN,
            l5_outer_span=u_l5,
            w_s=u_ws,
        )
        cond_holes = [top_l, bot_l, u_pts]
        alu.add_polygon_with_holes_uu(design, cond, patch_outer, cond_holes)
    else:
        alu.add_polygon_uu(design, cond, patch_outer)

    # Finite 60x50 mm cond2 ground with rotated 12-gon anti-pad around probe (FIX 2)
    gnd_outer = alu.rect_pts(-GND_L / 2.0, -GND_W / 2.0, +GND_L / 2.0, +GND_W / 2.0)
    antipad_pts = alu.circle_pts(probe_x, 0.0, r_antipad, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [antipad_pts])

    pad_pts = alu.circle_pts(probe_x, 0.0, r_pad, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, cond2, pad_pts)

    via_pts = alu.circle_pts(probe_x, 0.0, r_probe, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, hole, via_pts)

    r_mid = r_antipad * math.cos(math.pi / 12.0)
    alu.add_pin_dot(design, cond2, "sig_p1", "P1_plus", probe_x, 0.0, angle=0.0)
    minus_coords = [
        (probe_x - r_mid, 0.0, 0.0, "P1_minus_W"),
        (probe_x + r_mid, 0.0, 180.0, "P1_minus_E"),
        (probe_x, -r_mid, 90.0, "P1_minus_S"),
        (probe_x, +r_mid, 270.0, "P1_minus_N"),
    ]
    for mx, my, ma, mn in minus_coords:
        alu.add_pin_dot(design, cond2, "gnd", mn, mx, my, angle=ma)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)

    if save_geom:
        pins_plot = [
            {"name": "P1_plus", "layer": "cond2", "x": probe_x, "y": 0.0, "polarity": "+"},
            *[{"name": mn, "layer": "cond2", "x": mx, "y": my, "polarity": "-"} for mx, my, _, mn in minus_coords],
        ]
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_outer], gnd_outer, [antipad_pts], pins_plot,
            title=f"{cell_name} (xp={probe_x:.2f}, wRA={w_s_ra:.1f}, xR={x_right_u:.2f}, l3={u_l3:.1f}, l4={u_l4:.1f}, l2={ra_l2:.1f})",
            zoom_box=(-19.5, 19.5, -13.5, 13.5),
            cond_holes=cond_holes if cond_holes else None,
            vias=[{"x": probe_x, "y": 0.0, "r": r_probe, "label": "probe via (hole)"}],
        )
    return cond_holes


def find_dual_modes_and_bw(freqs_hz: np.ndarray, s11: np.ndarray, f_min: float = 2.05, f_max: float = 2.42) -> dict:
    """Detect TM10 & TM_delta0 local minima and the widest contiguous -10 dB BW."""
    fg = freqs_hz / 1e9
    sdb = mp.s_db(s11)
    mask = (fg >= f_min) & (fg <= f_max)
    fg_w = fg[mask]
    s_w = sdb[mask]

    # Contiguous -10 dB bands
    below = s_w <= -10.0
    bands = []
    i = 0
    while i < len(below):
        if below[i]:
            j = i
            while j < len(below) and below[j]:
                j += 1
            # Linear interpolate crossings
            if i > 0:
                fl = fg_w[i - 1] + (-10.0 - s_w[i - 1]) * (fg_w[i] - fg_w[i - 1]) / (s_w[i] - s_w[i - 1])
            else:
                fl = fg_w[i]
            if j < len(below):
                fh = fg_w[j - 1] + (-10.0 - s_w[j - 1]) * (fg_w[j] - fg_w[j - 1]) / (s_w[j] - s_w[j - 1])
            else:
                fh = fg_w[j - 1]
            fc = 0.5 * (fl + fh)
            bands.append({
                "f_low_ghz": round(float(fl), 6),
                "f_high_ghz": round(float(fh), 6),
                "f_c_ghz": round(float(fc), 6),
                "bw_mhz": round(float((fh - fl) * 1e3), 3),
                "bw_pct": round(float(100.0 * (fh - fl) / fc), 3),
                "s11_min_db": round(float(np.min(s_w[i:j])), 3),
            })
            i = j
        else:
            i += 1
    best_band = max(bands, key=lambda b: b["bw_mhz"]) if bands else {
        "f_low_ghz": None, "f_high_ghz": None, "f_c_ghz": None, "bw_mhz": 0.0, "bw_pct": 0.0,
        "s11_min_db": round(float(np.min(s_w)), 3),
    }

    # Local minima below -2.5 dB separated by >= 10 MHz
    raw_mins = []
    for k in range(2, len(s_w) - 2):
        if s_w[k] < s_w[k - 1] and s_w[k] <= s_w[k + 1] and s_w[k] < -2.5:
            raw_mins.append((float(s_w[k]), float(fg_w[k])))
    raw_mins.sort()
    modes = []
    for val, fr in raw_mins:
        if all(abs(fr - mfr) >= 0.010 for _, mfr in modes):
            modes.append((val, fr))
        if len(modes) == 2:
            break
    modes.sort(key=lambda x: x[1])

    f_tm10 = round(modes[0][1], 5) if len(modes) >= 1 else None
    s_tm10 = round(modes[0][0], 3) if len(modes) >= 1 else None
    f_tmd = round(modes[1][1], 5) if len(modes) >= 2 else None
    s_tmd = round(modes[1][0], 3) if len(modes) >= 2 else None
    mode_ratio = round(f_tmd / f_tm10, 4) if (f_tm10 and f_tmd) else None
    delta_f_mhz = round((f_tmd - f_tm10) * 1e3, 2) if (f_tm10 and f_tmd) else None
    saddle_s11_db = None
    saddle_f_ghz = None
    if f_tm10 and f_tmd:
        smask = (fg_w >= f_tm10) & (fg_w <= f_tmd)
        if np.any(smask):
            idx_max = int(np.argmax(s_w[smask]))
            saddle_s11_db = round(float(s_w[smask][idx_max]), 3)
            saddle_f_ghz = round(float(fg_w[smask][idx_max]), 5)

    return {
        "best_band": best_band,
        "n_bands_10db": len(bands),
        "f_tm10_ghz": f_tm10,
        "s11_tm10_db": s_tm10,
        "f_tmdelta0_ghz": f_tmd,
        "s11_tmdelta0_db": s_tmd,
        "delta_f_mhz": delta_f_mhz,
        "saddle_f_ghz": saddle_f_ghz,
        "saddle_s11_db": saddle_s11_db,
        "mode_ratio": mode_ratio,
    }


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


def run_sp_cached(lib: de.Library, cell_name: str, s1p_name: str, sum_name: str,
                  f_start: float, f_stop: float, max_samples: int, p1_port: dict,
                  **build_kwargs) -> dict:
    sum_path = DATA_DIR / sum_name
    s1p_path = DATA_DIR / s1p_name
    if sum_path.exists() and s1p_path.exists():
        d = json.loads(sum_path.read_text(encoding="utf-8"))
        print(f"  [CACHED] {cell_name}: reusing {s1p_name}", flush=True)
        return d
    build_a3_cell(lib, cell_name, **build_kwargs)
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
        "cells_per_wavelength": 25,
        "sweep_mode": "adaptive",
        "f_start_ghz": f_start,
        "f_stop_ghz": f_stop,
        "max_samples": max_samples,
        "farfield_freqs_ghz": [],
    })


def plot_a3_s11(base_s1p: Path, slot_s1p: Path, base_res: dict, slot_res: dict, out_png: Path, extra_nom: tuple[str, Path] | None = None, bw_enh: float | None = None) -> None:
    fb, sb, _ = mp.read_touchstone(base_s1p)
    fs, ss, _ = mp.read_touchstone(slot_s1p)

    fig, ax = plt.subplots(figsize=(9.0, 5.1), dpi=150)
    ax.plot(fb / 1e6, mp.s_db(sb[:, 0, 0]), label=f"A3_base (BW = {base_res['bw_10db_mhz']:.1f} MHz, {base_res['bw_10db_pct']:.2f}%)", color="#1f77b4", linewidth=1.8, linestyle="--")
    bb = slot_res["best_band"]
    if bw_enh is None:
        bw_enh = bb["bw_mhz"] / max(base_res["bw_10db_mhz"], 1e-6)
    ax.plot(
        fs / 1e6, mp.s_db(ss[:, 0, 0]),
        label=f"A3_slotted (BW = {bb['bw_mhz']:.1f} MHz, {bb['bw_pct']:.2f}%, {bw_enh:.2f}×)",
        color="#d62728", linewidth=2.1,
    )
    if extra_nom is not None and extra_nom[1].exists():
        fe, se, _ = mp.read_touchstone(extra_nom[1])
        ax.plot(fe / 1e6, mp.s_db(se[:, 0, 0]), label=extra_nom[0], color="#7f8c8d", linewidth=1.3, linestyle=":")

    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    ax.axvspan(PAPER_SLOT_FLOW * 1e3, PAPER_SLOT_FHIGH * 1e3, color="#2ecc71", alpha=0.10, label="Paper Fig. 5a BW (2197–2250 MHz)")
    if bb["f_low_ghz"] and bb["f_high_ghz"]:
        ax.axvspan(bb["f_low_ghz"] * 1e3, bb["f_high_ghz"] * 1e3, color="#d62728", alpha=0.07)
        ax.annotate(
            f"{bb['f_low_ghz']*1e3:.0f}–{bb['f_high_ghz']*1e3:.0f} MHz\n({bb['bw_mhz']:.1f} MHz, {bw_enh:.2f}×)",
            xy=(bb["f_c_ghz"] * 1e3, -10.0),
            xytext=(bb["f_c_ghz"] * 1e3 + 12, -5.0),
            fontsize=8.3, color="#a93226", fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="#a93226", lw=0.9),
        )
    ax.set_title("A3 (Sze & Wong, IEEE TAP 2000, RO3003 Fig. 5): |S11| Comparison", fontsize=11, fontweight="bold")
    ax.set_xlabel("Frequency (MHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(2150, 2380)
    ax.set_ylim(-35, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower left", fontsize=8.1)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def plot_a3_gain_and_patterns(gain_curve: list[dict], ff_tm10: dict, ff_tmd: dict, out_png: Path, band_mhz: tuple[float, float] | None = None) -> None:
    fig = plt.figure(figsize=(13.2, 5.2), dpi=150)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.0])

    # Panel 1: Gain vs Frequency (Sze Fig. 5b, zoomed to -10 dB band)
    ax_g = fig.add_subplot(gs[0, 0])
    freqs_mhz = [g["freq_ghz"] * 1e3 for g in gain_curve]
    g_real = [g["realized_gain_broadside_dBi"] for g in gain_curve]
    g_ieee = [g["ieee_gain_broadside_dBi"] for g in gain_curve]
    if band_mhz is not None:
        ax_g.axvspan(band_mhz[0], band_mhz[1], color="#d62728", alpha=0.08, label=f"-10 dB BW ({band_mhz[1]-band_mhz[0]:.1f} MHz)")
    if freqs_mhz:
        ax_g.set_xlim(min(freqs_mhz) - 2.5, max(freqs_mhz) + 2.5)
    elif band_mhz is not None:
        ax_g.set_xlim(band_mhz[0] - 3.0, band_mhz[1] + 3.0)
    ax_g.plot(freqs_mhz, g_real, "o-", color="#d62728", linewidth=1.9, label="Realized Gain (broadside)")
    ax_g.plot(freqs_mhz, g_ieee, "s--", color="#1f77b4", linewidth=1.5, label="IEEE Gain (broadside)")
    ax_g.axhline(PAPER_GAIN_DBI, color="#27ae60", linestyle=":", linewidth=1.2, label=f"Paper peak ({PAPER_GAIN_DBI} dBi)")
    ax_g.set_xlabel("Frequency (MHz)")
    ax_g.set_ylabel("Broadside Gain (dBi)")
    ax_g.set_title("Gain vs. Frequency (Fig. 5b)", fontsize=10.5, fontweight="bold")
    g_min = min(g_real) if g_real else 3.0
    ax_g.set_ylim(min(3.0, math.floor(g_min * 2.0) / 2.0 - 0.5), 7.0)
    ax_g.grid(True, linestyle=":", alpha=0.6)
    ax_g.legend(fontsize=7.8, loc="lower right")

    # Panels 2 & 3: E-plane and H-plane patterns at TM10 & TM_delta0 (Sze Fig. 3)
    for ci, (p_key, p_lbl) in enumerate([("E_csv", "E-plane (x–z, φ = 0°)"), ("H_csv", "H-plane (y–z, φ = 90°)")]):
        ax = fig.add_subplot(gs[0, ci + 1], projection="polar")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        for info, lbl, color, ls in [
            (ff_tm10, f"TM₁₀ ({ff_tm10['freq_ghz']*1e3:.0f} MHz)", "#1f77b4", "-"),
            (ff_tmd, f"TMδ₀ ({ff_tmd['freq_ghz']*1e3:.0f} MHz)", "#d62728", "--"),
        ]:
            df = pd.read_csv(info[p_key])
            th = np.deg2rad(df["theta_deg"].to_numpy())
            ax.plot(th, np.maximum(df["gain_copol_dBi"].to_numpy(), -35.0), color=color, linestyle=ls, linewidth=1.8, label=f"{lbl} co")
            ax.plot(th, np.maximum(df["gain_xpol_dBi"].to_numpy(), -35.0), color=color, linestyle=":", linewidth=1.1, label=f"{lbl} xpol")
        ax.set_rlim(-35, 10)
        ax.set_yticks([-30, -20, -10, 0, 10])
        ax.set_title(p_lbl, fontsize=10.5, fontweight="bold", pad=14)
        if ci == 1:
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.27), ncol=2, fontsize=7.6)
        else:
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.27), ncol=2, fontsize=7.6)

    fig.suptitle("A3 (Sze & Wong 2000, RO3003): Gain Bandwidth & Dual-Mode Patterns", fontsize=12, fontweight="bold", y=1.02)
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
    alu.create_finite_ground_substrate(
        lib=lib,
        subst_name=SUBST_NAME,
        dielec_name="RO3003_A3",
        er=3.0,
        tan_delta=0.0013,
        h_mm=1.524,
        metal_name="Copper_58M",
        sigma=5.8e7,
        metal_t_um=35.0,
        sheet=True,
    )
    if not lib_existed:
        print("  Reopening workspace once to register newly created RO3003_A3 material...", flush=True)
        de.close_workspace()
        wrk = alu.open_or_create_workspace(WRK_PATH)
        lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)

    p1_port = {"name": "P1", "plus": "P1_plus", "minus": ["P1_minus_W", "P1_minus_E", "P1_minus_S", "P1_minus_N"], "z0_ohm": 50, "feed_type": "Direct"}

    # ------------------------------------------------------------------
    # STEP 3a: A3_base probe calibration & canonical baseline
    # ------------------------------------------------------------------
    base_cal = {}
    for xp in [-4.5, -6.0, -7.5, -9.4]:
        tag = f"m{abs(xp):.1f}".replace(".", "p")
        cname = f"A3_base_xp{tag}"
        s_sum = run_sp_cached(
            lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
            f_start=2.05, f_stop=2.40, max_samples=30, p1_port=p1_port,
            probe_x=xp, slotted=False, save_geom=False,
        )
        fb, sb, z0 = mp.read_touchstone(s_sum["s_file"])
        zin0 = z0 * (1.0 + sb[0, 0, 0]) / (1.0 - sb[0, 0, 0])
        if abs(zin0) < 5.0:
            raise RuntimeError(f"Probe short on {cname}! |Zin|={abs(zin0):.2f} Ohm")
        r = mp.find_resonance_in_window(fb, sb[:, 0, 0], 2.05, 2.40)
        r["x_p_mm"] = xp
        r["runtime_s"] = s_sum["sim_runtime_s"]
        base_cal[str(xp)] = r
        print(f"  [Base Cal x_p={xp:.1f}] f0={r['f0_ghz']:.4f} GHz, S11={r['s11_min_db']:.2f} dB, BW={r['bw_10db_mhz']:.2f} MHz ({r['bw_10db_pct']:.2f}%)", flush=True)

    best_xp_base = min(base_cal.values(), key=lambda r: r["s11_min_db"])["x_p_mm"]
    print(f"\n==> Locked canonical A3_base probe offset x_p = {best_xp_base:.2f} mm", flush=True)

    base_sp = run_sp_cached(
        lib, "A3_base", "A3_base_sparam.s1p", "A3_base_sp_summary.json",
        f_start=2.00, f_stop=2.45, max_samples=55, p1_port=p1_port,
        probe_x=best_xp_base, slotted=False, save_geom=True,
    )
    fb, sb, _ = mp.read_touchstone(base_sp["s_file"])
    b_res = mp.find_resonance_in_window(fb, sb[:, 0, 0], 2.05, 2.42)
    print(f"  [A3_base] f0={b_res['f0_ghz']:.4f} GHz, S11={b_res['s11_min_db']:.2f} dB, BW={b_res['bw_10db_mhz']:.2f} MHz ({b_res['bw_10db_pct']:.2f}%)", flush=True)

    base_ff_path = DATA_DIR / "A3_base_ff_summary.json"
    base_ff = _ff_cache_ok(base_ff_path)
    if base_ff is None:
        base_ff = run_rfpro_job({
            "cell": "A3_base",
            "analysis_name": "Mom_A3_base_ff",
            "summary_filename": "A3_base_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A3_base_ffpts.s1p",
            "ports": [p1_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 25,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(b_res["f0_ghz"], 4)],
            "ff_res_deg": 2,
            "pol_axis": "x",
        })

    # ------------------------------------------------------------------
    # STEP 3b: A3_slotted 2x2 sensitivity matrix (x_p = -9.40 mm exact)
    # ------------------------------------------------------------------
    sens_specs = [
        ("RA1p0_xR17p65", 1.0, 17.65, U_L4, XP_NOM),
        ("RA0p5_xR17p65", 0.5, 17.65, U_L4, XP_NOM),
        ("RA1p0_xR16p25", 1.0, 16.25, U_L4, XP_NOM),
        ("RA0p5_xR16p25", 0.5, 16.25, U_L4, XP_NOM),
    ]
    sens_results = {}
    for stag, w_ra, x_r, l4_v, xp_v in sens_specs:
        cname = f"A3_sens_{stag}"
        s_sum = run_sp_cached(
            lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
            f_start=2.00, f_stop=2.45, max_samples=55, p1_port=p1_port,
            probe_x=xp_v, slotted=True, w_s_ra=w_ra, x_right_u=x_r, u_l4=l4_v,
            save_geom=(stag == "RA1p0_xR17p65"),
        )
        fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
        d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.02, 2.43)
        bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
        sens_results[stag] = {
            "w_s_ra_mm": w_ra, "x_right_u_mm": x_r, "u_l4_mm": l4_v, "x_p_mm": xp_v,
            **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
            "runtime_s": s_sum["sim_runtime_s"],
        }
        print(
            f"  [2x2 {stag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
            f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
            f"ratio={d_res['mode_ratio']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
            flush=True,
        )

    best_nom_key = max(sens_results, key=lambda k: (sens_results[k]["best_band"]["bw_mhz"], -abs((sens_results[k]["mode_ratio"] or 1.5) - 1.03)))
    best_nom = sens_results[best_nom_key]
    print(f"\n==> Best nominal 2x2 variant: {best_nom_key} (BW={best_nom['best_band']['bw_mhz']:.1f} MHz, {best_nom['bw_ratio_vs_base']:.2f}x)", flush=True)

    # Targeted alignment check ONLY if best nominal has BW_ratio < 2.0 or unmerged modes
    align_results = {}
    stage_a_results = {}
    stage_b_results = {}
    stage_c_results = {}
    stage_d_results = {}
    stage_e_results = {}
    stage_f_results = {}
    stage_g_results = {}
    fem_spot_check = None
    chosen_cfg = {
        "tag": best_nom_key,
        "w_s_ra": best_nom["w_s_ra_mm"],
        "x_right_u": best_nom["x_right_u_mm"],
        "u_l4": best_nom["u_l4_mm"],
        "u_l3": U_L3,
        "ra_l2": RA_L2,
        "u_l5": U_L5_SPAN,
        "u_ws": U_WS,
        "probe_x": best_nom["x_p_mm"],
        "r_probe": R_PROBE,
        "r_pad": R_PAD,
        "r_antipad": R_ANTIPAD,
        "is_nominal": True,
    }
    if best_nom["bw_ratio_vs_base"] < 2.0 or best_nom["n_bands_10db"] > 1:
        print("\n  [Impedance-Guided Inward x_p Sweep] Testing x_p in [-3,-4,-5,-6] on Antenna-2 w_s_RA=1.0 mm...", flush=True)
        trials = []
        for x_r_t in [16.25, 17.65]:
            x_tag = f"xR{x_r_t:.2f}".replace(".", "p")
            for xp_t in [-3.0, -4.0, -5.0, -6.0]:
                xp_tag = f"m{abs(xp_t):.1f}".replace(".", "p")
                trials.append((f"{x_tag}_xp{xp_tag}", 1.0, x_r_t, U_L4, xp_t))
        for atag, w_ra, x_r, l4_v, xp_v in trials:
            cname = f"A3_align_{atag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.10, f_stop=2.45, max_samples=55, p1_port=p1_port,
                probe_x=xp_v, slotted=True, w_s_ra=w_ra, x_right_u=x_r, u_l4=l4_v,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.10, 2.43)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            align_results[atag] = {
                "w_s_ra_mm": w_ra, "x_right_u_mm": x_r, "u_l4_mm": l4_v, "x_p_mm": xp_v,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(f"  [Align {atag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), df={d_res['delta_f_mhz']}, saddle={d_res['saddle_s11_db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)", flush=True)

        best_al_key = max(align_results, key=lambda k: align_results[k]["best_band"]["bw_mhz"])
        ba = align_results[best_al_key]

        # Fine-tuning step (cached from previous run)
        if ba["bw_ratio_vs_base"] < 2.0:
            for l4_ft in [ba["u_l4_mm"] - 0.5, ba["u_l4_mm"] + 0.5]:
                atag = f"ft_{best_al_key}_l4_{l4_ft:.1f}".replace(".", "p")
                cname = f"A3_align_{atag}"
                s_sum = run_sp_cached(
                    lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                    f_start=2.10, f_stop=2.45, max_samples=55, p1_port=p1_port,
                    probe_x=ba["x_p_mm"], slotted=True, w_s_ra=ba["w_s_ra_mm"],
                    x_right_u=ba["x_right_u_mm"], u_l4=l4_ft, save_geom=False,
                )
                fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
                d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.10, 2.43)
                bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
                align_results[atag] = {
                    "w_s_ra_mm": ba["w_s_ra_mm"], "x_right_u_mm": ba["x_right_u_mm"],
                    "u_l4_mm": l4_ft, "x_p_mm": ba["x_p_mm"],
                    **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                    "runtime_s": s_sum["sim_runtime_s"],
                }
                print(f"  [Fine {atag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), df={d_res['delta_f_mhz']}, saddle={d_res['saddle_s11_db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)", flush=True)
            best_al_key = max(align_results, key=lambda k: align_results[k]["best_band"]["bw_mhz"])
            ba = align_results[best_al_key]

        # ------------------------------------------------------------------
        # Stage A: Tighten mode spacing df from ~60 MHz -> ~35-42 MHz
        # (w_s_RA=1.0 mm, x_p=-3.0 mm, 2.15-2.42 GHz, cpw=25)
        # ------------------------------------------------------------------
        print("\n  [Stage A: Dual-Mode Spacing Tightening] w_s_RA=1.0, x_p=-3.0 mm (2.15-2.42 GHz)...", flush=True)
        stage_a_specs = [
            ("xR16p25_l4_7p5", 16.25, 7.5, 10.5, RA_L2),
            ("xR16p25_l4_8p0", 16.25, 8.0, 10.0, RA_L2),
            ("xR16p80_l4_7p0", 16.80, 7.0, 11.0, RA_L2),
            ("xR17p15_l4_7p0", 17.15, 7.0, 11.0, RA_L2),
            ("xR16p25_l2_34p5", 16.25, 7.0, 11.0, 34.5),
        ]
        for stag, x_r, l4_v, l3_v, l2_v in stage_a_specs:
            cname = f"A3_stageA_{stag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=-3.0, slotted=True, w_s_ra=1.0,
                x_right_u=x_r, u_l4=l4_v, u_l3=l3_v, ra_l2=l2_v,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_a_results[stag] = {
                "w_s_ra_mm": 1.0, "x_right_u_mm": x_r, "u_l4_mm": l4_v,
                "u_l3_mm": l3_v, "ra_l2_mm": l2_v, "x_p_mm": -3.0,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage A {stag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # Include baseline xR16p25_xpm3p0 reference in Stage-A ranking if present
        a_pool = dict(stage_a_results)
        if "xR16p25_xpm3p0" in align_results:
            ref = dict(align_results["xR16p25_xpm3p0"])
            ref.setdefault("u_l3_mm", U_L3)
            ref.setdefault("ra_l2_mm", RA_L2)
            a_pool["ref_xR16p25_l4_7p0"] = ref

        def _stage_a_score(item):
            k, v = item
            df = v.get("delta_f_mhz")
            in_target = 1 if (df is not None and 25.0 <= df <= 50.0) else 0
            bw = v["best_band"]["bw_mhz"]
            sad = -(v["saddle_s11_db"] if v.get("saddle_s11_db") is not None else 0.0)
            dist = -abs((df if df is not None else 200.0) - 38.0)
            return (in_target, round(bw, 1), sad, dist)

        best_sa_key, best_sa = max(a_pool.items(), key=_stage_a_score)
        print(
            f"\n==> Stage A winner: {best_sa_key} "
            f"(xR={best_sa['x_right_u_mm']}, l3={best_sa['u_l3_mm']}, l4={best_sa['u_l4_mm']}, l2={best_sa['ra_l2_mm']}, "
            f"df={best_sa.get('delta_f_mhz')} MHz, saddle={best_sa.get('saddle_s11_db')} dB, "
            f"BW={best_sa['best_band']['bw_mhz']:.1f} MHz)",
            flush=True,
        )

        # ------------------------------------------------------------------
        # Stage B: Match merged dual-mode loop onto 50 Ohm
        # ------------------------------------------------------------------
        print("\n  [Stage B: Probe Matching Sweep] Testing x_p in [-2.5, -2.0, -3.5, +2.0] mm...", flush=True)
        for xp_t in [-2.5, -2.0, -3.5, +2.0]:
            if xp_t > -2.4:
                rp_v, rpad_v, rap_v = 0.40, 0.45, 1.10
            else:
                rp_v, rpad_v, rap_v = R_PROBE, R_PAD, R_ANTIPAD
            xp_tag = f"p{abs(xp_t):.1f}".replace(".", "p") if xp_t >= 0 else f"m{abs(xp_t):.1f}".replace(".", "p")
            btag = f"{best_sa_key}_xp{xp_tag}"
            cname = f"A3_stageB_{btag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=xp_t, slotted=True, w_s_ra=1.0,
                x_right_u=best_sa["x_right_u_mm"],
                u_l4=best_sa["u_l4_mm"],
                u_l3=best_sa["u_l3_mm"],
                ra_l2=best_sa["ra_l2_mm"],
                r_probe=rp_v, r_pad=rpad_v, r_antipad=rap_v,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_b_results[btag] = {
                "w_s_ra_mm": 1.0,
                "x_right_u_mm": best_sa["x_right_u_mm"],
                "u_l4_mm": best_sa["u_l4_mm"],
                "u_l3_mm": best_sa["u_l3_mm"],
                "ra_l2_mm": best_sa["ra_l2_mm"],
                "x_p_mm": xp_t,
                "r_probe_mm": rp_v,
                "r_pad_mm": rpad_v,
                "r_antipad_mm": rap_v,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage B {btag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Stage C: Pull saddle below -10 dB via ra_l2 critical-coupling knob
        # (d(df)/d(ra_l2) ~= +24 MHz/mm; avoids (-1.5, 1.65) GenPolygon quirk)
        # ------------------------------------------------------------------
        print("\n  [Stage C: Critical-Coupling Merge Sweep] w_s_RA=1.0, xR=16.25 (2.15-2.42 GHz)...", flush=True)
        stage_c_specs = [
            ("l4_8p0_l2_33p6_thin", 8.0, 10.0, 33.6, -2.0, 0.40,    0.45,  1.10),
            ("l4_8p0_l2_33p4_thin", 8.0, 10.0, 33.4, -2.0, 0.40,    0.45,  1.10),
            ("l4_8p0_l2_33p2_thin", 8.0, 10.0, 33.2, -2.0, 0.40,    0.45,  1.10),
            ("l4_8p0_xpm1p5_thin",  8.0, 10.0, 33.9, -1.5, 0.40,    0.45,  1.10),
            ("l4_8p5_xpm2p0_thin",  8.5,  9.5, 33.9, -2.0, 0.40,    0.45,  1.10),
            ("l4_8p0_l2_33p0_sma",  8.0, 10.0, 33.0, -2.0, R_PROBE, R_PAD, R_ANTIPAD),
        ]
        for ctag, l4_v, l3_v, l2_v, xp_t, rp_v, rpad_v, rap_v in stage_c_specs:
            cname = f"A3_stageC_{ctag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=xp_t, slotted=True, w_s_ra=1.0,
                x_right_u=16.25, u_l4=l4_v, u_l3=l3_v, ra_l2=l2_v,
                r_probe=rp_v, r_pad=rpad_v, r_antipad=rap_v,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_c_results[ctag] = {
                "w_s_ra_mm": 1.0,
                "x_right_u_mm": 16.25,
                "u_l4_mm": l4_v,
                "u_l3_mm": l3_v,
                "ra_l2_mm": l2_v,
                "x_p_mm": xp_t,
                "r_probe_mm": rp_v,
                "r_pad_mm": rpad_v,
                "r_antipad_mm": rap_v,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage C {ctag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"n_bands={d_res['n_bands_10db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Stage D: Leftward x_p sweep with FIXED thin probe (0.40/0.45/1.10)
        # ------------------------------------------------------------------
        print("\n  [Stage D: Thin-Probe Leftward x_p Sweep] w_s_RA=1.0, xR=16.25, l2=33.9 (2.15-2.42 GHz)...", flush=True)
        stage_d_specs = [
            ("l4_8p0_xpm2p4_thin", 8.0, 10.0, -2.4),
            ("l4_8p0_xpm2p7_thin", 8.0, 10.0, -2.7),
            ("l4_8p0_xpm3p0_thin", 8.0, 10.0, -3.0),
            ("l4_8p5_xpm2p5_thin", 8.5,  9.5, -2.5),
            ("l4_8p5_xpm2p8_thin", 8.5,  9.5, -2.8),
        ]
        for dtag, l4_v, l3_v, xp_t in stage_d_specs:
            cname = f"A3_stageD_{dtag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=xp_t, slotted=True, w_s_ra=1.0,
                x_right_u=16.25, u_l4=l4_v, u_l3=l3_v, ra_l2=RA_L2,
                r_probe=0.40, r_pad=0.45, r_antipad=1.10,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_d_results[dtag] = {
                "w_s_ra_mm": 1.0,
                "x_right_u_mm": 16.25,
                "u_l4_mm": l4_v,
                "u_l3_mm": l3_v,
                "ra_l2_mm": RA_L2,
                "x_p_mm": xp_t,
                "r_probe_mm": 0.40,
                "r_pad_mm": 0.45,
                "r_antipad_mm": 1.10,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage D {dtag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"n_bands={d_res['n_bands_10db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Stage E: Final merge sweep (u_l4=9.0/9.5 & SMA pin w/ r_ap=1.10)
        # ------------------------------------------------------------------
        print("\n  [Stage E: Final Saddle Closure Sweep] w_s_RA=1.0, xR=16.25, l2=33.9, r_ap=1.10 (2.15-2.42 GHz)...", flush=True)
        stage_e_specs = [
            ("l4_9p0_xpm2p5_thin",  9.0, 9.0, -2.5, 0.40,  0.45, 1.10),
            ("l4_9p5_xpm2p5_thin",  9.5, 8.5, -2.5, 0.40,  0.45, 1.10),
            ("l4_9p0_xpm2p3_thin",  9.0, 9.0, -2.3, 0.40,  0.45, 1.10),
            ("l4_9p5_xpm2p3_thin",  9.5, 8.5, -2.3, 0.40,  0.45, 1.10),
            ("l4_8p5_xpm2p5_sma11", 8.5, 9.5, -2.5, 0.635, 0.70, 1.10),
            ("l4_9p0_xpm2p3_sma11", 9.0, 9.0, -2.3, 0.635, 0.70, 1.10),
        ]
        for etag, l4_v, l3_v, xp_t, rp_v, rpad_v, rap_v in stage_e_specs:
            cname = f"A3_stageE_{etag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=xp_t, slotted=True, w_s_ra=1.0,
                x_right_u=16.25, u_l4=l4_v, u_l3=l3_v, ra_l2=RA_L2,
                r_probe=rp_v, r_pad=rpad_v, r_antipad=rap_v,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_e_results[etag] = {
                "w_s_ra_mm": 1.0,
                "x_right_u_mm": 16.25,
                "u_l4_mm": l4_v,
                "u_l3_mm": l3_v,
                "ra_l2_mm": RA_L2,
                "x_p_mm": xp_t,
                "r_probe_mm": rp_v,
                "r_pad_mm": rpad_v,
                "r_antipad_mm": rap_v,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage E {etag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"n_bands={d_res['n_bands_10db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Stage F: Micro-polish sweep to push saddle < -10.2 dB continuously
        # ------------------------------------------------------------------
        print("\n  [Stage F: Saddle Micro-Polish Sweep] w_s_RA=1.0, xR=16.25, l2=33.9, SMA r_ap=1.10 (2.15-2.42 GHz)...", flush=True)
        stage_f_specs = [
            ("l4_9p00_xpm2p15_sma11", 9.00, 9.00, -2.15),
            ("l4_9p00_xpm2p00_sma11", 9.00, 9.00, -2.00),
            ("l4_9p25_xpm2p30_sma11", 9.25, 8.75, -2.30),
            ("l4_9p25_xpm2p15_sma11", 9.25, 8.75, -2.15),
            ("l4_9p25_xpm2p00_sma11", 9.25, 8.75, -2.00),
            ("l4_9p50_xpm2p15_sma11", 9.50, 8.50, -2.15),
        ]
        for ftag, l4_v, l3_v, xp_t in stage_f_specs:
            cname = f"A3_stageF_{ftag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=xp_t, slotted=True, w_s_ra=1.0,
                x_right_u=16.25, u_l4=l4_v, u_l3=l3_v, ra_l2=RA_L2,
                r_probe=R_PROBE, r_pad=R_PAD, r_antipad=1.10,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_f_results[ftag] = {
                "w_s_ra_mm": 1.0,
                "x_right_u_mm": 16.25,
                "u_l4_mm": l4_v,
                "u_l3_mm": l3_v,
                "ra_l2_mm": RA_L2,
                "x_p_mm": xp_t,
                "r_probe_mm": R_PROBE,
                "r_pad_mm": R_PAD,
                "r_antipad_mm": 1.10,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage F {ftag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"n_bands={d_res['n_bands_10db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Stage G: Untried physical levers (w_s_RA=0.5, xR=16.50, l3=8, l5=9.5, ws=0.8)
        # ------------------------------------------------------------------
        print("\n  [Stage G: Physical Lever Sweep] testing w_s_RA=0.5, xR=16.50, l3=8, l5=9.5, u_ws=0.8 (2.15-2.42 GHz)...", flush=True)
        stage_g_specs = [
            ("wRA0p5_xR16p25_l4_9p0_xpm2p3", 0.5, 16.25, 9.0,  9.0, 8.0, 0.5, -2.30),
            ("wRA0p5_xR16p25_l4_7p0_xpm3p0", 0.5, 16.25, 7.0, 11.0, 8.0, 0.5, -3.00),
            ("wRA1p0_xR16p50_l4_9p0_xpm2p3", 1.0, 16.50, 9.0,  9.0, 8.0, 0.5, -2.30),
            ("wRA1p0_xR16p25_l4_9p0_l3_8p0", 1.0, 16.25, 9.0,  8.0, 8.0, 0.5, -2.30),
            ("wRA1p0_xR16p25_l4_9p0_l5_9p5", 1.0, 16.25, 9.0,  9.0, 9.5, 0.5, -2.30),
            ("wRA1p0_xR16p25_l4_9p0_ws0p8",  1.0, 16.25, 9.0,  9.0, 8.0, 0.8, -2.30),
        ]
        for gtag, w_ra_v, x_r_v, l4_v, l3_v, l5_v, ws_v, xp_t in stage_g_specs:
            cname = f"A3_stageG_{gtag}"
            s_sum = run_sp_cached(
                lib, cname, f"{cname}.s1p", f"{cname}_summary.json",
                f_start=2.15, f_stop=2.42, max_samples=55, p1_port=p1_port,
                probe_x=xp_t, slotted=True, w_s_ra=w_ra_v,
                x_right_u=x_r_v, u_l4=l4_v, u_l3=l3_v, ra_l2=RA_L2,
                u_l5=l5_v, u_ws=ws_v,
                r_probe=R_PROBE, r_pad=R_PAD, r_antipad=1.10,
                save_geom=False,
            )
            fs, ss, _ = mp.read_touchstone(s_sum["s_file"])
            d_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.15, 2.42)
            bw_rat = round(d_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
            stage_g_results[gtag] = {
                "w_s_ra_mm": w_ra_v,
                "x_right_u_mm": x_r_v,
                "u_l4_mm": l4_v,
                "u_l3_mm": l3_v,
                "ra_l2_mm": RA_L2,
                "u_l5_mm": l5_v,
                "u_ws_mm": ws_v,
                "x_p_mm": xp_t,
                "r_probe_mm": R_PROBE,
                "r_pad_mm": R_PAD,
                "r_antipad_mm": 1.10,
                **d_res, "bw_ratio_vs_base": bw_rat, "s_file": s_sum["s_file"],
                "runtime_s": s_sum["sim_runtime_s"],
            }
            print(
                f"  [Stage G {gtag}] TM10={d_res['f_tm10_ghz']} ({d_res['s11_tm10_db']}), "
                f"TMd0={d_res['f_tmdelta0_ghz']} ({d_res['s11_tmdelta0_db']}), "
                f"df={d_res['delta_f_mhz']} MHz, saddle={d_res['saddle_s11_db']} dB, "
                f"n_bands={d_res['n_bands_10db']}, BW={d_res['best_band']['bw_mhz']:.1f} MHz ({bw_rat:.2f}x)",
                flush=True,
            )

        # Pick best candidate across Stage A pool, B, C, D, E, F, and G
        all_merged = {}
        for k, v in a_pool.items():
            vv = dict(v)
            vv.setdefault("r_probe_mm", R_PROBE)
            vv.setdefault("r_pad_mm", R_PAD)
            vv.setdefault("r_antipad_mm", R_ANTIPAD)
            vv.setdefault("u_l5_mm", U_L5_SPAN)
            vv.setdefault("u_ws_mm", U_WS)
            all_merged[f"stageA_{k}"] = vv
        for prefix, bucket in [("stageB_", stage_b_results), ("stageC_", stage_c_results), ("stageD_", stage_d_results), ("stageE_", stage_e_results), ("stageF_", stage_f_results), ("stageG_", stage_g_results)]:
            for k, v in bucket.items():
                vv = dict(v)
                vv.setdefault("u_l5_mm", U_L5_SPAN)
                vv.setdefault("u_ws_mm", U_WS)
                all_merged[f"{prefix}{k}"] = vv

        # Prefer single contiguous -10 dB band >= 44.0 MHz (>= 2.0x A3_base)
        continuous_winners = [
            (k, v) for k, v in all_merged.items()
            if v.get("n_bands_10db") == 1 and v["best_band"]["bw_mhz"] >= 44.0
        ]
        if not continuous_winners:
            continuous_winners = [
                (k, v) for k, v in all_merged.items()
                if v.get("n_bands_10db") == 1 and v["best_band"]["bw_mhz"] >= 35.0
            ]
        if continuous_winners:
            best_ab_key, best_ab = max(
                continuous_winners,
                key=lambda item: (item[1]["best_band"]["bw_mhz"], -(item[1].get("saddle_s11_db") or 0.0)),
            )
            print(
                f"\n==> Best CONTINUOUS merged candidate: {best_ab_key} "
                f"(BW={best_ab['best_band']['bw_mhz']:.2f} MHz, {best_ab['bw_ratio_vs_base']:.2f}x, "
                f"df={best_ab.get('delta_f_mhz')} MHz, saddle={best_ab.get('saddle_s11_db')} dB)",
                flush=True,
            )
        else:
            dual_pool = [
                (k, v) for k, v in all_merged.items()
                if v.get("f_tm10_ghz") is not None and v.get("f_tmdelta0_ghz") is not None and v.get("saddle_s11_db") is not None
            ]
            best_ab_key, best_ab = max(
                dual_pool,
                key=lambda item: (-item[1]["saddle_s11_db"], item[1]["best_band"]["bw_mhz"]),
            )
            print(
                f"\n==> Best near-merged dual-mode candidate (deepest saddle): {best_ab_key} "
                f"(saddle={best_ab.get('saddle_s11_db')} dB, df={best_ab.get('delta_f_mhz')} MHz, "
                f"best_subband_BW={best_ab['best_band']['bw_mhz']:.2f} MHz, n_bands={best_ab.get('n_bands_10db')})",
                flush=True,
            )

        chosen_cfg = {
            "tag": best_ab_key,
            "w_s_ra": best_ab["w_s_ra_mm"],
            "x_right_u": best_ab["x_right_u_mm"],
            "u_l4": best_ab["u_l4_mm"],
            "u_l3": best_ab["u_l3_mm"],
            "ra_l2": best_ab["ra_l2_mm"],
            "u_l5": best_ab["u_l5_mm"],
            "u_ws": best_ab["u_ws_mm"],
            "probe_x": best_ab["x_p_mm"],
            "r_probe": best_ab["r_probe_mm"],
            "r_pad": best_ab["r_pad_mm"],
            "r_antipad": best_ab["r_antipad_mm"],
            "is_nominal": False,
        }

    print(f"\n==> Locked canonical A3_slotted = {chosen_cfg}", flush=True)
    # Remove stale A3_slotted_sp* / A3_slotted_ff* files before canonical run
    for stale in list(DATA_DIR.glob("A3_slotted_sp*")) + list(DATA_DIR.glob("A3_slotted_ff*")):
        if stale.is_file():
            stale.unlink()
    slot_holes = build_a3_cell(
        lib, "A3_slotted",
        probe_x=chosen_cfg["probe_x"],
        slotted=True,
        w_s_ra=chosen_cfg["w_s_ra"],
        x_right_u=chosen_cfg["x_right_u"],
        u_l4=chosen_cfg["u_l4"],
        u_l3=chosen_cfg["u_l3"],
        ra_l2=chosen_cfg["ra_l2"],
        u_l5=chosen_cfg["u_l5"],
        u_ws=chosen_cfg["u_ws"],
        r_probe=chosen_cfg["r_probe"],
        r_pad=chosen_cfg["r_pad"],
        r_antipad=chosen_cfg["r_antipad"],
        save_geom=True,
    )
    slot_sp = run_sp_cached(
        lib, "A3_slotted", "A3_slotted_sparam.s1p", "A3_slotted_sp_summary.json",
        f_start=2.00, f_stop=2.45, max_samples=60, p1_port=p1_port,
        probe_x=chosen_cfg["probe_x"], slotted=True,
        w_s_ra=chosen_cfg["w_s_ra"], x_right_u=chosen_cfg["x_right_u"],
        u_l4=chosen_cfg["u_l4"], u_l3=chosen_cfg["u_l3"], ra_l2=chosen_cfg["ra_l2"],
        u_l5=chosen_cfg["u_l5"], u_ws=chosen_cfg["u_ws"],
        r_probe=chosen_cfg["r_probe"], r_pad=chosen_cfg["r_pad"], r_antipad=chosen_cfg["r_antipad"],
        save_geom=False,
    )
    fs, ss, _ = mp.read_touchstone(slot_sp["s_file"])
    s_res = find_dual_modes_and_bw(fs, ss[:, 0, 0], 2.02, 2.43)
    bb = s_res["best_band"]
    bw_enhancement = round(bb["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
    print(f"  [A3_slotted] TM10={s_res['f_tm10_ghz']} GHz, TMd0={s_res['f_tmdelta0_ghz']} GHz, BW={bb['bw_mhz']:.2f} MHz ({bb['bw_pct']:.2f}%), factor={bw_enhancement:.2f}x", flush=True)

    # Conditional 3D FEM spot-check ONLY if Momentum fails single continuous -10 dB BW >= 44 MHz
    fem_sum_path = DATA_DIR / "A3_slotted_fem_summary.json"
    fem_s1p_path = DATA_DIR / "A3_slotted_fem_check.s1p"
    if not (s_res["n_bands_10db"] == 1 and bb["bw_mhz"] >= 44.0):
        if fem_sum_path.exists() and fem_s1p_path.exists() and chosen_cfg["tag"] == "stageE_l4_9p0_xpm2p3_sma11":
            print("  [CACHED FEM] Reusing A3_slotted_fem_check.s1p", flush=True)
            fem_sum = json.loads(fem_sum_path.read_text(encoding="utf-8"))
        else:
            print("\n  [Conditional 3D FEM Spot-Check] Running FEM on locked A3_slotted (2.20-2.38 GHz)...", flush=True)
            fem_sum = run_rfpro_job({
                "cell": "A3_slotted",
                "analysis_name": "FEM_A3_slotted_check",
                "summary_filename": "A3_slotted_fem_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": "A3_slotted_fem_check.s1p",
                "ports": [p1_port],
                "feed_type": "Direct",
                "preset": "FEM",
                "sweep_mode": "adaptive",
                "f_start_ghz": 2.20,
                "f_stop_ghz": 2.38,
                "max_samples": 40,
                "farfield_freqs_ghz": [],
            })
        ffem, sfem, _ = mp.read_touchstone(fem_sum["s_file"])
        fem_res = find_dual_modes_and_bw(ffem, sfem[:, 0, 0], 2.20, 2.38)
        fem_res["bw_ratio_vs_base"] = round(fem_res["best_band"]["bw_mhz"] / max(b_res["bw_10db_mhz"], 1e-6), 3)
        fem_res["runtime_s"] = fem_sum["sim_runtime_s"]
        fem_spot_check = fem_res
        print(f"  [FEM Spot-Check] TM10={fem_res['f_tm10_ghz']} ({fem_res['s11_tm10_db']}), TMd0={fem_res['f_tmdelta0_ghz']} ({fem_res['s11_tmdelta0_db']}), saddle={fem_res['saddle_s11_db']} dB, n_bands={fem_res['n_bands_10db']}, BW={fem_res['best_band']['bw_mhz']:.2f} MHz ({fem_res['bw_ratio_vs_base']:.2f}x)", flush=True)

    # ------------------------------------------------------------------
    # STEP 3c: Far-field gain curve STRICTLY inside -10 dB band
    # ------------------------------------------------------------------
    f_m1 = s_res["f_tm10_ghz"] or (bb["f_low_ghz"] or 2.27)
    f_m2 = s_res["f_tmdelta0_ghz"] or (bb["f_high_ghz"] or 2.31)
    if s_res["n_bands_10db"] == 1 and bb["f_low_ghz"] and bb["f_high_ghz"]:
        f_lo = bb["f_low_ghz"]
        f_hi = bb["f_high_ghz"]
        f_c = 0.5 * (f_lo + f_hi)
        raw_pts = [f_lo, f_m1, 0.5 * (f_lo + f_c), f_c, 0.5 * (f_c + f_hi), f_m2, f_hi]
        ff_pts = sorted({round(min(max(x, f_lo), f_hi), 4) for x in raw_pts})
    else:
        f_lo = min(bb["f_low_ghz"] or f_m1, f_m1)
        f_hi = max(bb["f_high_ghz"] or f_m2, f_m2)
        f_c = 0.5 * (f_lo + f_hi)
        ff_pts = sorted({round(x, 4) for x in [f_lo, f_m1, 0.5 * (f_lo + f_c), f_c, 0.5 * (f_c + f_hi), f_m2, f_hi]})

    slot_ff_path = DATA_DIR / "A3_slotted_ff_summary.json"
    slot_ff = _ff_cache_ok(slot_ff_path)
    if slot_ff is None:
        slot_ff = run_rfpro_job({
            "cell": "A3_slotted",
            "analysis_name": "Mom_A3_slotted_ff",
            "summary_filename": "A3_slotted_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A3_slotted_ffpts.s1p",
            "ports": [p1_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 25,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": ff_pts,
            "ff_res_deg": 2,
            "pol_axis": "x",
        })

    def pick_ff(ff_dict: dict, target_ghz: float) -> dict:
        k = min(ff_dict.keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - target_ghz))
        info = dict(ff_dict[k])
        info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
        return info

    ff_base = pick_ff(base_ff["farfield_results"], b_res["f0_ghz"])
    ff_tm10 = pick_ff(slot_ff["farfield_results"], f_m1)
    ff_fc = pick_ff(slot_ff["farfield_results"], f_c)
    ff_tmd = pick_ff(slot_ff["farfield_results"], f_m2)

    gain_curve = sorted(
        [
            {
                "freq_ghz": v["freq_ghz"],
                "realized_gain_broadside_dBi": v["realized_gain_broadside_dBi"],
                "ieee_gain_broadside_dBi": v["ieee_gain_broadside_dBi"],
                "rad_efficiency_pct": v["rad_efficiency_pct"],
            }
            for v in slot_ff["farfield_results"].values()
        ],
        key=lambda x: x["freq_ghz"],
    )
    g_vals = [g["realized_gain_broadside_dBi"] for g in gain_curve]
    peak_gain_dbi = round(float(max(g_vals)), 3)
    gain_var_db = round(float(max(g_vals) - min(g_vals)), 3)

    # ------------------------------------------------------------------
    # STEP 3d: Headless surface current maps (patch-body scale)
    # ------------------------------------------------------------------
    def export_body_jsurf(work_dir: Path, f_ghz: float, out_png: Path, title: str, probe_x: float, outlines=None) -> dict:
        mesh = mcp.parse_mom_msh(work_dir / "proj.msh")
        actual_f, bc, _ = mcp.load_msf_branch_currents(work_dir / "proj.msf", f_ghz, {1: 1.0})
        _, jm = mcp.compute_cell_jsurf(mesh, bc)
        body_vals = np.array([
            jm[c] for c in mesh["cells"]
            if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5
            and math.hypot(mesh["centroids"][c][0] * 1e3 - probe_x, mesh["centroids"][c][1] * 1e3) > 1.5
            and abs(mesh["centroids"][c][1] * 1e3) < 10.2
            and abs(mesh["centroids"][c][0] * 1e3) < 16.0
        ])
        if len(body_vals) < 10:
            body_vals = np.array([jm[c] for c in mesh["cells"] if abs(mesh["cell_z"][c] - mesh["z_max"]) < 1e-5])
        vmax_b = float(np.percentile(body_vals, 93.0))
        st = mcp.plot_jsurf_map(
            mesh, jm, out_png, title=title, vmax=vmax_b,
            xlim_mm=(-21, 21), ylim_mm=(-15, 15),
            overlay_outline_polys_mm=outlines,
        )
        st["actual_freq_ghz"] = round(actual_f, 5)
        return st

    j_stats = {
        "base_f0": export_body_jsurf(
            Path(base_ff["sim_work_dir"]), b_res["f0_ghz"],
            FIG_CURR / "A3_base_Jsurf_f0.png",
            f"A3_base |J_surf| @ {b_res['f0_ghz']*1e3:.0f} MHz (TM₁₀)",
            probe_x=best_xp_base,
        ),
        "slotted_TM10": export_body_jsurf(
            Path(slot_ff["sim_work_dir"]), f_m1,
            FIG_CURR / "A3_slotted_Jsurf_TM10.png",
            f"A3_slotted |J_surf| @ {f_m1*1e3:.0f} MHz (TM₁₀)",
            probe_x=chosen_cfg["probe_x"], outlines=slot_holes,
        ),
        "slotted_TMdelta0": export_body_jsurf(
            Path(slot_ff["sim_work_dir"]), f_m2,
            FIG_CURR / "A3_slotted_Jsurf_TMdelta0.png",
            f"A3_slotted |J_surf| @ {f_m2*1e3:.0f} MHz (TMδ₀)",
            probe_x=chosen_cfg["probe_x"], outlines=slot_holes,
        ),
    }

    # ------------------------------------------------------------------
    # STEP 3e: Plots & Metrics JSON
    # ------------------------------------------------------------------
    extra_nom = None
    if not chosen_cfg["is_nominal"]:
        extra_nom = (f"Nominal {best_nom_key} (x_p=-9.4 mm)", Path(best_nom["s_file"]))
    plot_a3_s11(
        DATA_DIR / "A3_base_sparam.s1p",
        DATA_DIR / "A3_slotted_sparam.s1p",
        b_res, s_res,
        FIG_A / "A3_s11_comparison.png",
        extra_nom=extra_nom,
        bw_enh=bw_enhancement,
    )
    band_mhz = (bb["f_low_ghz"] * 1e3, bb["f_high_ghz"] * 1e3) if (bb["f_low_ghz"] and bb["f_high_ghz"]) else (f_lo * 1e3, f_hi * 1e3)
    plot_a3_gain_and_patterns(gain_curve, ff_tm10, ff_tmd, FIG_A / "A3_gain_and_patterns.png", band_mhz=band_mhz)

    metrics = {
        "substrate": {"er": 3.0, "h_mm": 1.524, "tan_delta": 0.0013, "ground_mm": [GND_L, GND_W]},
        "base_probe_cal": base_cal,
        "A3_base": {
            "x_p_mm": best_xp_base,
            "f0": b_res,
            "ff_f0": ff_base,
            "sp_runtime_s": base_sp["sim_runtime_s"],
            "ff_runtime_s": base_ff["sim_runtime_s"],
        },
        "sensitivity_2x2_nominal": sens_results,
        "best_nominal_key": best_nom_key,
        "alignment_check": align_results,
        "stage_a_merger": stage_a_results,
        "stage_b_match": stage_b_results,
        "stage_c_merge": stage_c_results,
        "stage_d_merge": stage_d_results,
        "stage_e_merge": stage_e_results,
        "stage_f_micro": stage_f_results,
        "stage_g_levers": stage_g_results,
        "fem_spot_check": fem_spot_check,
        "locked_slotted_cfg": chosen_cfg,
        "A3_slotted": {
            "dual_mode_and_bw": s_res,
            "bw_enhancement_factor": bw_enhancement,
            "peak_realized_gain_dBi": peak_gain_dbi,
            "gain_variation_across_bw_dB": gain_var_db,
            "gain_vs_freq": gain_curve,
            "ff_TM10": ff_tm10,
            "ff_fc": ff_fc,
            "ff_TMdelta0": ff_tmd,
            "sp_runtime_s": slot_sp["sim_runtime_s"],
            "ff_runtime_s": slot_ff["sim_runtime_s"],
        },
        "surface_currents": j_stats,
        "paper_targets": {
            "base_f_low_high_ghz": [PAPER_BASE_FLOW, PAPER_BASE_FHIGH],
            "base_bw_pct": PAPER_BASE_BW_PCT,
            "slotted_f_low_high_ghz": [PAPER_SLOT_FLOW, PAPER_SLOT_FHIGH],
            "slotted_bw_mhz": PAPER_SLOT_BW_MHZ,
            "slotted_bw_pct": PAPER_SLOT_BW_PCT,
            "peak_gain_dBi": PAPER_GAIN_DBI,
        },
        "gate_3": {
            "base_f0_in_2p22_2p30": 2.22 <= b_res["f0_ghz"] <= 2.30,
            "base_bw_pct_in_0p9_1p4": 0.9 <= b_res["bw_10db_pct"] <= 1.4,
            "slotted_bw_enhancement_ge_2p0": bw_enhancement >= 2.0,
            "slotted_continuous_single_band": s_res["n_bands_10db"] == 1 and bb["bw_mhz"] >= 40.0,
            "slotted_peak_gain_ge_4p8dBi": peak_gain_dbi >= 4.8,
        },
    }
    metrics_path = DATA_DIR / "A3_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 3 SUMMARY (A3 — SZE & WONG 2000) ================", flush=True)
    print(f"Base:    f0={b_res['f0_ghz']:.4f} GHz, BW={b_res['bw_10db_mhz']:.2f} MHz ({b_res['bw_10db_pct']:.2f}%), G={ff_base['realized_gain_broadside_dBi']:.2f} dBi", flush=True)
    print(f"Slotted: TM10={s_res['f_tm10_ghz']}, TMd0={s_res['f_tmdelta0_ghz']}, BW={bb['bw_mhz']:.2f} MHz ({bb['bw_pct']:.2f}%), Enhancement={bw_enhancement:.2f}x", flush=True)
    print(f"Gain:    peak={peak_gain_dbi:.2f} dBi, variation={gain_var_db:.2f} dB", flush=True)
    print(json.dumps(metrics["gate_3"], indent=2), flush=True)
    print(f"Metrics saved to: {metrics_path}", flush=True)


if __name__ == "__main__":
    main()
