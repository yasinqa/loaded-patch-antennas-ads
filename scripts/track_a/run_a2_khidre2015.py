"""Phase 2 Orchestrator: Track A2 — Khidre, Yang, & Elsherbeni (IEEE TAP, 2015).

Varactor/Capacitor-Loaded Slot Patch Antenna (Reconfigurable Dual-Band).
Runs under ADS 2027 embedded Python (3.14.6).

Steps:
  2a. A2_base (+ A2_base_optfeed): Coaxial probe feed anti-pad sanity check & 2.45 GHz baseline
  2b. A2_slot_em: 2-port Momentum extraction (P1=probe via w/ anti-pad, P2=internal diff slot port)
  2c. A2_cosim_tb: EM-Circuit co-simulation via hpeesofsim.exe (Tier 1 ideal + Tier 2 parasitic R_s, L_p)
  2d. Loaded far-fields @ C=0.50 pF (Tier 1 & Tier 2) + superposition check + direct RFPro lumped-C
      cross-check + headless |J_surf| maps (f1, f2) + conditional 3D FEM spot-check if >3% off paper.

STOPS AT GATE 2.
"""

from __future__ import annotations

import csv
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
from keysight.ads import dataset as ds_mod
from keysight.ads import de
from keysight.ads.de import db_uu
from keysight.ads.de.db import LayerId
from keysight.edatoolbox import ads as eds_ads

WRK_PATH = ROOT / "ads_workspaces" / "TrackA_Validation_wrk"
LIB_NAME = "A2_Khidre2015_lib"
SUBST_NAME = "rt5880_3p175mm"
SUBST_FILE = f"{SUBST_NAME}.subst"
DATA_DIR = ROOT / "data" / "track_a" / "A2_Khidre2015"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_A = ROOT / "figures" / "track_a"
FIG_CURR = ROOT / "figures" / "currents"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

# Khidre et al. (IEEE TAP, 2015) exact dimensions (mm)
PATCH_L = 38.0   # along x (resonant direction -> E-plane = phi=0 x-z, H-plane = phi=90 y-z)
PATCH_W = 38.0   # along y
GND_L = 100.0
GND_W = 100.0
SLOT_LS = 0.50   # along x
SLOT_WS = 20.0   # along y
PROBE_X = -3.0   # y_f = 16 mm from left edge (-19 + 16 = -3.0 mm)
PROBE_Y = 0.0
R_PROBE = 0.635  # 1.27 mm SMA center pin diameter
R_PAD = 0.70     # isolated landing pad on cond2 inside anti-pad
R_ANTIPAD = 1.65 # anti-pad clearance in cond2 (FIX 2: avoids shorting probe to cond2)

# Published validation targets (HFSS)
PAPER_F0 = 2.45
PAPER_F1_0P5 = 2.275
PAPER_F2_0P5 = 3.95
PAPER_RATIO_MIN = 1.45
PAPER_RATIO_MAX = 1.93

# Capacitance sweeps (pF)
C_SWEEP_T1_PF = [1e-6, 0.15, 0.25, 0.31, 0.40, 0.50, 0.60, 0.74, 1.0, 1.5, 2.0, 4.0, 1e6]
C_SWEEP_T2_PF = [0.31, 0.40, 0.50, 0.60, 0.74]
T2_RS_OHM = 1.2
T2_LP_NH = 0.45


def run_rfpro_job(job: dict) -> dict:
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    tag = job.get("analysis_name", job["cell"])
    job_file = JOBS_DIR / f"{tag}_job.json"
    job_file.write_text(json.dumps(job, indent=2), encoding="utf-8")
    sum_name = job.get("summary_filename", f"{job['cell']}_rfpro_summary.json")
    env = os.environ.copy()
    env["HPEESOF_DIR"] = r"G:\Program Files\Keysight\ADS2027"
    cmd = [EMPRO_BAT, "--silent", "python", str(RFPRO_RUNNER), str(job_file)]
    print(f"\n>>> Launching RFPro ({job.get('preset','Momentum Microwave')}): {tag} ...", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=True)
    if res.stdout:
        print(res.stdout, flush=True)
    if res.returncode != 0:
        print("STDERR:", res.stderr, flush=True)
        raise RuntimeError(f"RFPro job failed for {tag} (exit {res.returncode})")
    return json.loads((Path(job["output_dir"]) / sum_name).read_text(encoding="utf-8"))


def build_a2_cell(
    lib: de.Library,
    cell_name: str,
    probe_x: float = PROBE_X,
    with_slot: bool = False,
    with_p2_pins: bool = False,
    save_geom: bool = True,
) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")
    hole = LayerId.from_name(lib, "hole", "drawing")

    patch_outer = alu.rect_pts(-PATCH_L / 2.0, -PATCH_W / 2.0, +PATCH_L / 2.0, +PATCH_W / 2.0)
    cond_holes = []
    if with_slot:
        # Stepped 12-vertex slot so MomEngine cannot merge center 0.50 mm cap pad edges with 20 mm slot wall
        slot_pts = alu.slot_stepped_cap_pts(
            x_half_slot=0.28,
            y_half_slot=SLOT_WS / 2.0,
            x_half_gap=SLOT_LS / 2.0,
            y_half_pad=0.25,
        )
        cond_holes.append(slot_pts)
        alu.add_polygon_with_holes_uu(design, cond, patch_outer, cond_holes)
    else:
        alu.add_polygon_uu(design, cond, patch_outer)

    # Finite 100x100 mm cond2 ground with rotated 12-gon anti-pad around coaxial probe (FIX 2)
    # Rotating by pi/12 places cardinal P1_minus pins on flat edge midpoints (no multi-edge warnings).
    gnd_outer = alu.rect_pts(-GND_L / 2.0, -GND_W / 2.0, +GND_L / 2.0, +GND_W / 2.0)
    antipad_pts = alu.circle_pts(probe_x, PROBE_Y, R_ANTIPAD, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, [antipad_pts])

    # Isolated landing pad on cond2 inside the anti-pad (no contact with cond2 ground!)
    pad_pts = alu.circle_pts(probe_x, PROBE_Y, R_PAD, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, cond2, pad_pts)

    # Conducting probe via on hole layer connecting cond patch to isolated cond2 pad
    via_pts = alu.circle_pts(probe_x, PROBE_Y, R_PROBE, n_pts=12, phase_rad=math.pi / 12.0)
    alu.add_polygon_uu(design, hole, via_pts)

    # Port 1 pins: P1_plus on isolated pad, 4 symmetric P1_minus pins on flat anti-pad edge midpoints
    r_mid = R_ANTIPAD * math.cos(math.pi / 12.0)
    alu.add_pin_dot(design, cond2, "sig_p1", "P1_plus", probe_x, PROBE_Y, angle=0.0)
    minus_coords = [
        (probe_x - r_mid, PROBE_Y, 0.0, "P1_minus_W"),
        (probe_x + r_mid, PROBE_Y, 180.0, "P1_minus_E"),
        (probe_x, PROBE_Y - r_mid, 90.0, "P1_minus_S"),
        (probe_x, PROBE_Y + r_mid, 270.0, "P1_minus_N"),
    ]
    for mx, my, ma, mn in minus_coords:
        alu.add_pin_dot(design, cond2, "gnd", mn, mx, my, angle=ma)

    pins_plot = [
        {"name": "P1_plus", "layer": "cond2", "x": probe_x, "y": PROBE_Y, "polarity": "+"},
        *[{"name": mn, "layer": "cond2", "x": mx, "y": my, "polarity": "-"} for mx, my, _, mn in minus_coords],
    ]

    if with_p2_pins:
        alu.add_pin_dot(design, cond, "cap_p", "P2_plus", -SLOT_LS / 2.0, 0.0, angle=0.0)
        alu.add_pin_dot(design, cond, "cap_n", "P2_minus", +SLOT_LS / 2.0, 0.0, angle=180.0)
        pins_plot.extend([
            {"name": "P2_plus", "layer": "cond", "x": -SLOT_LS / 2.0, "y": 0.0, "polarity": "+"},
            {"name": "P2_minus", "layer": "cond", "x": +SLOT_LS / 2.0, "y": 0.0, "polarity": "-"},
        ])

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)

    if save_geom:
        alu.plot_geometry_check(
            FIG_GEOM / f"geom_check_{cell_name}.png",
            [patch_outer], gnd_outer, [antipad_pts], pins_plot,
            title=cell_name,
            zoom_box=(-6.0, 2.5, -3.5, 3.5),
            cond_holes=cond_holes if cond_holes else None,
            vias=[{"x": probe_x, "y": PROBE_Y, "r": R_PROBE, "label": "probe via (hole)"}],
        )


def schur_loaded_s11(freqs_hz: np.ndarray, S2: np.ndarray, C_pf: float, R_s: float = 0.0, L_p_nh: float = 0.0, z0: float = 50.0) -> np.ndarray:
    """Analytical 2-port Schur complement for Port 2 terminated in series (R_s + jwL_p + 1/jwC)."""
    w = 2.0 * math.pi * freqs_hz
    C_f = C_pf * 1e-12
    L_h = L_p_nh * 1e-9
    Z_L = R_s + 1j * w * L_h + 1.0 / (1j * w * C_f)
    Gamma_L = (Z_L - z0) / (Z_L + z0)
    S11, S21, S12, S22 = S2[:, 0, 0], S2[:, 1, 0], S2[:, 0, 1], S2[:, 1, 1]
    return S11 + (S12 * S21 * Gamma_L) / (1.0 - S22 * Gamma_L)


def run_hpeesofsim_cosim(s2p_path: Path, C_pf: float, R_s: float, L_p_nh: float, tag: str) -> tuple[np.ndarray, np.ndarray]:
    """Run hpeesofsim.exe S-parameter co-simulation referencing s2p_path."""
    sim_dir = DATA_DIR / "_hpeesofsim" / tag
    sim_dir.mkdir(parents=True, exist_ok=True)
    s2p_posix = str(s2p_path.resolve()).replace("\\", "/")
    ds_name = f"cosim_{tag}"

    netlist = f"""
; ADS 2027 EM-Circuit Co-Simulation Netlist: {tag}
Options ResourceUsage=yes UseNutmegFormat=no EnableOptim=no
#uselib "ckt", "S2P"
S2P:X_EM  p1  p2  0  File="{s2p_posix}" Type="touchstone" InterpMode="linear" InterpDom="ri" ExtrapMode="constant"
Port:Term1  p1  0  Num=1  Z=50Ohm  Noise=yes
R:R_s  p2  n1  R={R_s:.8g}
L:L_p  n1  n2  L={L_p_nh*1e-9:.8e}
C:C_var  n2  0  C={C_pf*1e-12:.8e}
SweepPlan:SP_plan  Start=1.5e9  Stop=4.5e9  Step=2e6
S_Param:SP1  SweepVar="freq"  SweepPlan="SP_plan"  DoNoise=no
"""
    cs = eds_ads.CircuitSimulator()
    cs.run_netlist(
        netlist=netlist,
        output_dir=str(sim_dir),
        working_dir=str(sim_dir),
        dataset_name=ds_name,
    )
    ds_path = sim_dir / f"{ds_name}.ds"
    if not ds_path.exists():
        raise FileNotFoundError(f"Expected dataset not found: {ds_path}")
    with ds_mod.open(ds_path) as dset:
        df = dset["SP1.SP"].to_dataframe().reset_index()
    freqs_hz = df["freq"].to_numpy(dtype=float)
    s11_c = df["S[1,1]"].to_numpy(dtype=complex)
    return freqs_hz, s11_c


def create_cosim_schematic(lib: de.Library, cell_name: str = "A2_cosim_tb") -> None:
    """Create a clean documentation schematic A2_cosim_tb inside the ADS workspace."""
    scv_str = f"{lib.name}:{cell_name}:schematic"
    if de.cellview_exists(lib.name, cell_name, "schematic"):
        sch = db_uu.open_design(scv_str, db_uu.DesignMode.WRITE)
        sch.clear_design()
    else:
        sch = db_uu.create_schematic(scv_str)
    # Place documentation text note + key schematic instances if library symbols exist
    try:
        inst_term = sch.add_instance(("ads_simulation", "TermG", "symbol"), (0.0, 0.0))
        inst_term.name = "Term1"
        inst_s2p = sch.add_instance(("ads_datacmps", "SnP", "symbol"), (2.0, 0.0))
        inst_s2p.name = "X_A2_slot_em"
        inst_sp = sch.add_instance(("ads_simulation", "S_Param", "symbol"), (0.0, -2.5))
        inst_sp.name = "SP1"
        inst_var = sch.add_instance(("ads_datacmps", "VAR", "symbol"), (2.5, -2.5))
        inst_var.name = "VAR1"
        inst_c = sch.add_instance(("ads_rflib", "C", "symbol"), (4.5, 0.0))
        inst_c.name = "C_var"
        inst_r = sch.add_instance(("ads_rflib", "R", "symbol"), (3.5, 0.0))
        inst_r.name = "R_s"
        inst_l = sch.add_instance(("ads_rflib", "L", "symbol"), (4.0, 0.0))
        inst_l.name = "L_p"
    except Exception as e:
        print(f"  NOTE: Schematic symbol placement partial ({e}); netlist co-sim is canonical.", flush=True)
    sch.save_design()


def detect_dual_bands(freqs_hz: np.ndarray, s11: np.ndarray) -> tuple[dict, dict]:
    """Detect lower (f1) and upper (f2) resonances for A2."""
    f_ghz = freqs_hz / 1e9
    s_db_arr = mp.s_db(s11)
    # Find all local minima below -3 dB separated by at least 150 MHz
    mins = []
    for i in range(1, len(s_db_arr) - 1):
        if s_db_arr[i] < s_db_arr[i - 1] and s_db_arr[i] <= s_db_arr[i + 1] and s_db_arr[i] < -2.0:
            mins.append((s_db_arr[i], f_ghz[i]))
    mins.sort()
    # Select deepest in [1.5, 3.05] for f1 and deepest in [2.6, 4.5] (distinct from f1) for f2
    f1_res = mp.find_resonance_in_window(freqs_hz, s11, 1.5, 3.10)
    f2_min_win = max(f1_res["f0_ghz"] + 0.30, 2.55)
    if f2_min_win >= 4.45:
        f2_res = {"f0_ghz": None, "s11_min_db": None, "bw_10db_mhz": 0.0, "bw_10db_pct": 0.0, "f_low_ghz": None, "f_high_ghz": None}
    else:
        f2_res = mp.find_resonance_in_window(freqs_hz, s11, f2_min_win, 4.50)
    return f1_res, f2_res


def _ff_cache_ok(path: Path) -> dict | None:
    if not path.exists():
        return None
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
        if not d.get("farfield_results") and not d.get("farfield_excitations"):
            return None
        return d
    except Exception:
        return None


def fmt_c(c_pf: float) -> str:
    if c_pf < 1e-3:
        return "open"
    if c_pf > 1e4:
        return "short"
    return f"{c_pf:.2f}".replace(".", "p") + "pF"


def plot_a2_cosim_s11(base_s1p: Path, t1_s1p: Path, t2_s1p: Path, out_png: Path, direct_s1p: Path | None = None) -> None:
    fb, sb, _ = mp.read_touchstone(base_s1p)
    f1, s1, _ = mp.read_touchstone(t1_s1p)
    f2, s2, _ = mp.read_touchstone(t2_s1p)
    fig, ax = plt.subplots(figsize=(9.0, 5.0), dpi=150)
    ax.plot(fb / 1e9, mp.s_db(sb[:, 0, 0]), label="A2_base (unslotted, x_p = -3 mm)", color="#7f8c8d", linewidth=1.6, linestyle=":")
    ax.plot(f1 / 1e9, mp.s_db(s1[:, 0, 0]), label="C = 0.50 pF Tier 1 (ideal: R=0, L=0)", color="#1f77b4", linewidth=2.0)
    ax.plot(f2 / 1e9, mp.s_db(s2[:, 0, 0]), label=f"C = 0.50 pF Tier 2 (R={T2_RS_OHM} Ω, L={T2_LP_NH} nH)", color="#d62728", linewidth=1.8, linestyle="--")
    if direct_s1p is not None and direct_s1p.exists():
        fd, sd, _ = mp.read_touchstone(direct_s1p)
        ax.plot(fd / 1e9, mp.s_db(sd[:, 0, 0]), label="Direct RFPro Lumped C = 0.50 pF", color="#2ca02c", linewidth=1.5, linestyle="-.")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    ax.axvline(PAPER_F1_0P5, color="#1f77b4", alpha=0.35, linestyle="--")
    ax.axvline(PAPER_F2_0P5, color="#1f77b4", alpha=0.35, linestyle="--")
    ax.text(PAPER_F1_0P5 + 0.03, -2.0, "Paper f₁\n2.275", fontsize=7.5, color="#1f77b4")
    ax.text(PAPER_F2_0P5 - 0.22, -2.0, "Paper f₂\n3.95", fontsize=7.5, color="#1f77b4")
    ax.set_title("A2 (Khidre et al., IEEE TAP 2015): |S11| at C = 0.50 pF (Co-Sim vs. Baseline)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_xlim(1.5, 4.5)
    ax.set_ylim(-35, 0.5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.3)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def plot_a2_tuning_curve(df: pd.DataFrame, f0_base: float, out_png: Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=150)

    t1 = df[(df["tier"] == "tier1_ideal") & (df["C_pF"] >= 0.1) & (df["C_pF"] <= 5.0)].copy()
    t2 = df[(df["tier"] == "tier2_parasitic")].copy()

    ax1.plot(t1["C_pF"], t1["f1_ghz"], "o-", color="#1f77b4", linewidth=1.8, label="f₁ (Tier 1 ideal)")
    ax1.plot(t1["C_pF"], t1["f2_ghz"], "s-", color="#d62728", linewidth=1.8, label="f₂ (Tier 1 ideal)")
    ax1.plot(t2["C_pF"], t2["f1_ghz"], "o--", color="#17becf", markersize=5, label=f"f₁ (Tier 2 R={T2_RS_OHM}Ω, L={T2_LP_NH}nH)")
    ax1.plot(t2["C_pF"], t2["f2_ghz"], "s--", color="#ff7f0e", markersize=5, label="f₂ (Tier 2)")
    ax1.axhline(f0_base, color="#7f8c8d", linestyle=":", linewidth=1.2, label=f"A2_base f₀ = {f0_base:.3f} GHz")
    ax1.axvspan(0.31, 0.74, color="#2ecc71", alpha=0.12, label="Region 1 (0.31–0.74 pF)")
    ax1.set_xscale("log")
    ax1.set_xlabel("Loading Capacitance C (pF)")
    ax1.set_ylabel("Resonant Frequency (GHz)")
    ax1.set_title("Dual-Band Tuning Curve (Khidre Fig. 5)", fontsize=10.5, fontweight="bold")
    ax1.grid(True, which="both", linestyle=":", alpha=0.6)
    ax1.legend(fontsize=7.6)

    t1_r = t1[t1["ratio_f2_f1"].notna()]
    t2_r = t2[t2["ratio_f2_f1"].notna()]
    ax2.plot(t1_r["C_pF"], t1_r["ratio_f2_f1"], "d-", color="#9467bd", linewidth=1.8, label="f₂/f₁ (Tier 1 ideal)")
    ax2.plot(t2_r["C_pF"], t2_r["ratio_f2_f1"], "^--", color="#e377c2", linewidth=1.5, label="f₂/f₁ (Tier 2 parasitic)")
    ax2.axvspan(0.31, 0.74, color="#2ecc71", alpha=0.12)
    ax2.axhline(PAPER_RATIO_MIN, color="#555", linestyle="--", linewidth=0.9, label="Paper range (1.45–1.93)")
    ax2.axhline(PAPER_RATIO_MAX, color="#555", linestyle="--", linewidth=0.9)
    ax2.set_xscale("log")
    ax2.set_xlabel("Loading Capacitance C (pF)")
    ax2.set_ylabel("Frequency Ratio f₂ / f₁")
    ax2.set_title("Tunable Frequency Ratio vs. C", fontsize=10.5, fontweight="bold")
    ax2.grid(True, which="both", linestyle=":", alpha=0.6)
    ax2.legend(fontsize=8.0)

    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def plot_a2_patterns(t1_f1: dict, t1_f2: dict, t2_f1: dict, t2_f2: dict, out_png: Path) -> None:
    fig, axes = plt.subplots(2, 2, subplot_kw={"projection": "polar"}, figsize=(11.5, 10.0), dpi=150)
    rows = [
        (0, f"f₁ = {t1_f1['freq_ghz']:.3f} GHz (Lower Band)", t1_f1, t2_f1),
        (1, f"f₂ = {t1_f2['freq_ghz']:.3f} GHz (Upper Band)", t1_f2, t2_f2),
    ]
    for r, band_lbl, d1, d2 in rows:
        for c, (plane_key, p_lbl) in enumerate([("E_csv", "E-plane (x–z, φ = 0°)"), ("H_csv", "H-plane (y–z, φ = 90°)")]):
            ax = axes[r, c]
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
            df1 = pd.read_csv(d1[plane_key])
            df2 = pd.read_csv(d2[plane_key])
            th1 = np.deg2rad(df1["theta_deg"].to_numpy())
            th2 = np.deg2rad(df2["theta_deg"].to_numpy())
            ax.plot(th1, np.maximum(df1["gain_copol_dBi"].to_numpy(), -35.0), color="#1f77b4", linewidth=1.8, label="Tier 1 Co-pol")
            ax.plot(th1, np.maximum(df1["gain_xpol_dBi"].to_numpy(), -35.0), color="#1f77b4", linewidth=1.2, linestyle=":", label="Tier 1 X-pol")
            ax.plot(th2, np.maximum(df2["gain_copol_dBi"].to_numpy(), -35.0), color="#d62728", linewidth=1.6, linestyle="--", label="Tier 2 Co-pol")
            ax.set_rlim(-35, 10)
            ax.set_yticks([-30, -20, -10, 0, 10])
            ax.set_title(f"{band_lbl} — {p_lbl}", fontsize=10, fontweight="bold", pad=14)
            if r == 0 and c == 1:
                ax.legend(loc="upper right", bbox_to_anchor=(1.35, 1.08), fontsize=8.0)
    fig.suptitle("A2 (Khidre 2015): Realized Gain Patterns @ C = 0.50 pF (dBi)", fontsize=12, fontweight="bold", y=0.99)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_A.mkdir(parents=True, exist_ok=True)
    FIG_CURR.mkdir(parents=True, exist_ok=True)

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)
    alu.create_finite_ground_substrate(
        lib=lib,
        subst_name=SUBST_NAME,
        dielec_name="RT5880_A2",
        er=2.2,
        tan_delta=0.0009,
        h_mm=3.175,
        metal_name="Copper_58M",
        sigma=5.8e7,
        metal_t_um=35.0,
        sheet=True,
    )

    p1_port = {"name": "P1", "plus": "P1_plus", "minus": ["P1_minus_W", "P1_minus_E", "P1_minus_S", "P1_minus_N"], "z0_ohm": 50, "feed_type": "Direct"}
    p2_port = {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50, "feed_type": "Direct"}

    # ------------------------------------------------------------------
    # STEP 2a: A2_base (x_p = -3.0 mm) + optimal feed check (x_p = -6.0 mm)
    # ------------------------------------------------------------------
    base_sp_path = DATA_DIR / "A2_base_sp_summary.json"
    if base_sp_path.exists() and (DATA_DIR / "A2_base_sparam.s1p").exists():
        base_sp = json.loads(base_sp_path.read_text(encoding="utf-8"))
    else:
        build_a2_cell(lib, "A2_base", probe_x=PROBE_X, with_slot=False, with_p2_pins=False, save_geom=True)
        base_sp = run_rfpro_job({
            "cell": "A2_base",
            "analysis_name": "Mom_A2_base_sp",
            "summary_filename": "A2_base_sp_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A2_base_sparam.s1p",
            "ports": [p1_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.5,
            "f_stop_ghz": 4.5,
            "max_samples": 50,
            "farfield_freqs_ghz": [],
        })
    fb, sb, z0 = mp.read_touchstone(base_sp["s_file"])
    s11_1p5 = sb[0, 0, 0]
    zin_1p5 = z0 * (1.0 + s11_1p5) / (1.0 - s11_1p5)
    print(f"  [Step 2a Anti-Pad Sanity] @ {fb[0]/1e9:.3f} GHz: Zin = {zin_1p5.real:.2f} {zin_1p5.imag:+.2f}j Ohm (|Zin|={abs(zin_1p5):.2f} Ohm)", flush=True)
    if abs(zin_1p5) < 5.0:
        raise RuntimeError(f"Coaxial probe short detected! |Zin|={abs(zin_1p5):.2f} Ohm at {fb[0]/1e9:.3f} GHz")
    b_f0 = mp.find_resonance_in_window(fb, sb[:, 0, 0], 2.15, 2.75)
    print(f"  [Step 2a A2_base] f0={b_f0['f0_ghz']:.4f} GHz, S11={b_f0['s11_min_db']:.2f} dB, BW={b_f0['bw_10db_mhz']:.1f} MHz ({b_f0['bw_10db_pct']:.2f}%)", flush=True)

    # Optimal 50-ohm probe offset check on unslotted patch (x_p = -6.0 mm)
    opt_sp_path = DATA_DIR / "A2_base_optfeed_sp_summary.json"
    if opt_sp_path.exists() and (DATA_DIR / "A2_base_optfeed_sparam.s1p").exists():
        opt_sp = json.loads(opt_sp_path.read_text(encoding="utf-8"))
    else:
        build_a2_cell(lib, "A2_base_optfeed", probe_x=-6.0, with_slot=False, with_p2_pins=False, save_geom=False)
        opt_sp = run_rfpro_job({
            "cell": "A2_base_optfeed",
            "analysis_name": "Mom_A2_base_optfeed_sp",
            "summary_filename": "A2_base_optfeed_sp_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A2_base_optfeed_sparam.s1p",
            "ports": [p1_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 2.2,
            "f_stop_ghz": 2.7,
            "max_samples": 30,
            "farfield_freqs_ghz": [],
        })
    fo, so, _ = mp.read_touchstone(opt_sp["s_file"])
    opt_f0 = mp.find_resonance_in_window(fo, so[:, 0, 0], 2.2, 2.7)
    print(f"  [Step 2a A2_base_optfeed x_p=-6.0] f0={opt_f0['f0_ghz']:.4f} GHz, S11={opt_f0['s11_min_db']:.2f} dB, BW={opt_f0['bw_10db_mhz']:.1f} MHz ({opt_f0['bw_10db_pct']:.2f}%)", flush=True)

    # A2_base far-field @ f0
    base_ff_path = DATA_DIR / "A2_base_ff_summary.json"
    base_ff = _ff_cache_ok(base_ff_path)
    if base_ff is None:
        base_ff = run_rfpro_job({
            "cell": "A2_base",
            "analysis_name": "Mom_A2_base_ff",
            "summary_filename": "A2_base_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A2_base_ffpts.s1p",
            "ports": [p1_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(b_f0["f0_ghz"], 4)],
            "ff_res_deg": 2,
            "pol_axis": "x",
        })

    # ------------------------------------------------------------------
    # STEP 2b: 2-Port A2_slot_em extraction (1.5-4.5 GHz)
    # ------------------------------------------------------------------
    slot_sp_path = DATA_DIR / "A2_slot_em_sp_summary.json"
    slot_s2p_path = DATA_DIR / "A2_slot_em_em2p.s2p"
    if slot_sp_path.exists() and slot_s2p_path.exists():
        slot_sp = json.loads(slot_sp_path.read_text(encoding="utf-8"))
    else:
        build_a2_cell(lib, "A2_slot_em", probe_x=PROBE_X, with_slot=True, with_p2_pins=True, save_geom=True)
        slot_sp = run_rfpro_job({
            "cell": "A2_slot_em",
            "analysis_name": "Mom_A2_slot_em_sp",
            "summary_filename": "A2_slot_em_sp_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A2_slot_em_em2p.s2p",
            "ports": [p1_port, p2_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.5,
            "f_stop_ghz": 4.5,
            "max_samples": 60,
            "farfield_freqs_ghz": [],
        })
    fs2, S2, _ = mp.read_touchstone(slot_s2p_path)
    # Passivity, reciprocity, and Port-2 confinement sanity checks
    svals = np.linalg.svd(S2, compute_uv=False)
    max_sv = float(np.max(svals))
    max_rec_err = float(np.max(np.abs(S2[:, 0, 1] - S2[:, 1, 0])))
    z22_1p5 = 50.0 * (1.0 + S2[0, 1, 1]) / (1.0 - S2[0, 1, 1])
    print(f"  [Step 2b A2_slot_em] passivity max_sv={max_sv:.5f}, reciprocity max|S12-S21|={max_rec_err:.3e}", flush=True)
    print(f"  [Step 2b P2 Confinement] Z22 @ {fs2[0]/1e9:.3f} GHz = {z22_1p5.real:.2f} {z22_1p5.imag:+.2f}j Ohm", flush=True)
    msh_p = Path(slot_sp["sim_work_dir"]) / "proj.msh"
    if msh_p.exists():
        mtxt = msh_p.read_text(encoding="utf-8", errors="ignore")
        idx_p = mtxt.find("PdefRA")
        if idx_p >= 0:
            print("  [Step 2b PdefRA]\n" + mtxt[idx_p:idx_p + 500], flush=True)

    # ------------------------------------------------------------------
    # STEP 2c: EM-Circuit Co-Simulation (A2_cosim_tb via hpeesofsim.exe)
    # ------------------------------------------------------------------
    create_cosim_schematic(lib, "A2_cosim_tb")
    sweep_rows = []
    max_schur_err_db = 0.0

    for tier, c_list, rs_val, lp_val in [
        ("tier1_ideal", C_SWEEP_T1_PF, 0.0, 0.0),
        ("tier2_parasitic", C_SWEEP_T2_PF, T2_RS_OHM, T2_LP_NH),
    ]:
        for c_pf in c_list:
            ctag = fmt_c(c_pf)
            run_tag = f"{tier}_{ctag}"
            f_sim, s11_sim = run_hpeesofsim_cosim(slot_s2p_path, c_pf, rs_val, lp_val, run_tag)
            # Cross-check against analytical Schur complement interpolated onto f_sim
            s11_int = np.interp(f_sim, fs2, S2[:, 0, 0].real) + 1j * np.interp(f_sim, fs2, S2[:, 0, 0].imag)
            s21_int = np.interp(f_sim, fs2, S2[:, 1, 0].real) + 1j * np.interp(f_sim, fs2, S2[:, 1, 0].imag)
            s12_int = np.interp(f_sim, fs2, S2[:, 0, 1].real) + 1j * np.interp(f_sim, fs2, S2[:, 0, 1].imag)
            s22_int = np.interp(f_sim, fs2, S2[:, 1, 1].real) + 1j * np.interp(f_sim, fs2, S2[:, 1, 1].imag)
            S_int = np.stack([np.stack([s11_int, s12_int], axis=-1), np.stack([s21_int, s22_int], axis=-1)], axis=-2)
            s11_ana = schur_loaded_s11(f_sim, S_int, c_pf, rs_val, lp_val)
            err_db = float(np.max(np.abs(mp.s_db(s11_sim) - mp.s_db(s11_ana))))
            max_schur_err_db = max(max_schur_err_db, err_db)

            # Save .s1p
            prefix = "A2_cosim" if tier == "tier1_ideal" else "A2_cosim_tier2"
            s1p_out = DATA_DIR / f"{prefix}_C{ctag}.s1p"
            mp.write_touchstone(s1p_out, f_sim, s11_sim.reshape(-1, 1, 1), z0=50.0)

            f1_r, f2_r = detect_dual_bands(f_sim, s11_sim)
            ratio = round(f2_r["f0_ghz"] / f1_r["f0_ghz"], 4) if (f1_r["f0_ghz"] and f2_r["f0_ghz"]) else None
            row = {
                "tier": tier,
                "C_pF": c_pf,
                "R_s_ohm": rs_val,
                "L_p_nH": lp_val,
                "f1_ghz": f1_r["f0_ghz"],
                "s11_f1_db": f1_r["s11_min_db"],
                "bw1_mhz": f1_r["bw_10db_mhz"],
                "f2_ghz": f2_r["f0_ghz"],
                "s11_f2_db": f2_r["s11_min_db"],
                "bw2_mhz": f2_r["bw_10db_mhz"],
                "ratio_f2_f1": ratio,
                "schur_err_db": round(err_db, 5),
                "s1p": str(s1p_out),
            }
            sweep_rows.append(row)
            print(f"  [Co-Sim {run_tag}] f1={row['f1_ghz']:.4f} ({row['s11_f1_db']:.1f} dB), f2={row['f2_ghz']} ({row['s11_f2_db']} dB), f2/f1={ratio}", flush=True)

    df_sweep = pd.DataFrame(sweep_rows)
    sweep_csv = DATA_DIR / "A2_cosim_sweep.csv"
    df_sweep.to_csv(sweep_csv, index=False)
    print(f"  [Co-Sim] Max hpeesofsim vs Schur error = {max_schur_err_db:.5f} dB", flush=True)

    row_t1 = df_sweep[(df_sweep["tier"] == "tier1_ideal") & (np.isclose(df_sweep["C_pF"], 0.50))].iloc[0]
    row_t2 = df_sweep[(df_sweep["tier"] == "tier2_parasitic") & (np.isclose(df_sweep["C_pF"], 0.50))].iloc[0]
    f1_t1, f2_t1 = float(row_t1["f1_ghz"]), float(row_t1["f2_ghz"])
    f1_t2, f2_t2 = float(row_t2["f1_ghz"]), float(row_t2["f2_ghz"])

    # ------------------------------------------------------------------
    # STEP 2d: Loaded Far-Fields (C=0.50 pF, T1 & T2) + Superposition Verify
    # ------------------------------------------------------------------
    ff_req_freqs = sorted({round(f1_t1, 4), round(f2_t1, 4), round(f1_t2, 4), round(f2_t2, 4)})
    slot_ff_path = DATA_DIR / "A2_slot_em_ff_summary.json"
    slot_ff = _ff_cache_ok(slot_ff_path)
    if slot_ff is None or not slot_ff.get("farfield_excitations"):
        slot_ff = run_rfpro_job({
            "cell": "A2_slot_em",
            "analysis_name": "Mom_A2_slot_em_ff",
            "summary_filename": "A2_slot_em_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A2_slot_em_ffpts.s2p",
            "ports": [p1_port, p2_port],
            "feed_type": "Direct",
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": ff_req_freqs,
            "ff_res_deg": 2,
            "pol_axis": "x",
            "verify_superposition": True,
            "ff_excitations": [
                {
                    "tag": "C0p50pF_T1",
                    "freqs_ghz": [round(f1_t1, 4), round(f2_t1, 4)],
                    "loads": {"P2": {"R": 0.0, "L": 0.0, "C": 0.5e-12}},
                },
                {
                    "tag": "C0p50pF_T2",
                    "freqs_ghz": [round(f1_t2, 4), round(f2_t2, 4)],
                    "loads": {"P2": {"R": T2_RS_OHM, "L": T2_LP_NH * 1e-9, "C": 0.5e-12}},
                },
            ],
        })

    # Extract pattern metrics for T1 & T2 at f1, f2
    def pick_ff(tag: str, target_ghz: float) -> dict:
        d = slot_ff["farfield_excitations"][tag]
        k = min(d.keys(), key=lambda x: abs(float(x.replace("MHz", "")) / 1e3 - target_ghz))
        info = dict(d[k])
        info.update(mp.extract_pattern_metrics(info["E_csv"], info["H_csv"]))
        return info

    ff_t1_f1 = pick_ff("C0p50pF_T1", f1_t1)
    ff_t1_f2 = pick_ff("C0p50pF_T1", f2_t1)
    ff_t2_f1 = pick_ff("C0p50pF_T2", f1_t2)
    ff_t2_f2 = pick_ff("C0p50pF_T2", f2_t2)

    base_ff_key = list(base_ff["farfield_results"].keys())[0]
    base_ff_f0 = dict(base_ff["farfield_results"][base_ff_key])
    base_ff_f0.update(mp.extract_pattern_metrics(base_ff_f0["E_csv"], base_ff_f0["H_csv"]))

    # ------------------------------------------------------------------
    # Direct RFPro Lumped-C Cross-Check (C = 0.50 pF ideal)
    # ------------------------------------------------------------------
    direct_result = None
    direct_s1p_path = DATA_DIR / "A2_C0p50_direct_sparam.s1p"
    direct_sp_path = DATA_DIR / "A2_C0p50_direct_sp_summary.json"
    try:
        if direct_sp_path.exists() and direct_s1p_path.exists():
            d_sp = json.loads(direct_sp_path.read_text(encoding="utf-8"))
        else:
            build_a2_cell(lib, "A2_C0p50_direct", probe_x=PROBE_X, with_slot=True, with_p2_pins=True, save_geom=False)
            d_sp = run_rfpro_job({
                "cell": "A2_C0p50_direct",
                "analysis_name": "Mom_A2_C0p50_direct_sp",
                "summary_filename": "A2_C0p50_direct_sp_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": "A2_C0p50_direct_sparam.s1p",
                "ports": [p1_port],
                "lumped_components": [{"name": "C_slot", "pins": ["P2_plus", "P2_minus"], "R": 0.0, "L": 0.0, "C": 0.5e-12, "arrangement": "Series"}],
                "feed_type": "Direct",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "adaptive",
                "f_start_ghz": 1.8,
                "f_stop_ghz": 4.4,
                "max_samples": 50,
                "farfield_freqs_ghz": [],
            })
        fd, sd, _ = mp.read_touchstone(d_sp["s_file"])
        df1, df2 = detect_dual_bands(fd, sd[:, 0, 0])
        d_ff_path = DATA_DIR / "A2_C0p50_direct_ff_summary.json"
        d_ff = _ff_cache_ok(d_ff_path)
        if d_ff is None:
            d_ff = run_rfpro_job({
                "cell": "A2_C0p50_direct",
                "analysis_name": "Mom_A2_C0p50_direct_ff",
                "summary_filename": "A2_C0p50_direct_ff_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": "A2_C0p50_direct_ffpts.s1p",
                "ports": [p1_port],
                "lumped_components": [{"name": "C_slot", "pins": ["P2_plus", "P2_minus"], "R": 0.0, "L": 0.0, "C": 0.5e-12, "arrangement": "Series"}],
                "feed_type": "Direct",
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "single_only",
                "farfield_freqs_ghz": [round(df1["f0_ghz"], 4), round(df2["f0_ghz"], 4)],
                "ff_res_deg": 2,
                "pol_axis": "x",
            })
        dk = sorted(d_ff["farfield_results"].keys(), key=lambda x: float(x.replace("MHz", "")))
        direct_result = {
            "f1_ghz": df1["f0_ghz"],
            "f2_ghz": df2["f0_ghz"],
            "f1_diff_pct": round(100.0 * (df1["f0_ghz"] - f1_t1) / f1_t1, 4),
            "f2_diff_pct": round(100.0 * (df2["f0_ghz"] - f2_t1) / f2_t1, 4),
            "gain_f1_dBi": d_ff["farfield_results"][dk[0]]["realized_gain_broadside_dBi"],
            "gain_f2_dBi": d_ff["farfield_results"][dk[1]]["realized_gain_broadside_dBi"],
            "gain_f1_diff_dB": round(d_ff["farfield_results"][dk[0]]["realized_gain_broadside_dBi"] - ff_t1_f1["realized_gain_broadside_dBi"], 4),
            "gain_f2_diff_dB": round(d_ff["farfield_results"][dk[1]]["realized_gain_broadside_dBi"] - ff_t1_f2["realized_gain_broadside_dBi"], 4),
            "sp_runtime_s": d_sp["sim_runtime_s"],
        }
        print(f"  [Direct Lumped-C Check] df1={direct_result['f1_diff_pct']:.3f}%, df2={direct_result['f2_diff_pct']:.3f}%, dg1={direct_result['gain_f1_diff_dB']:.3f} dB, dg2={direct_result['gain_f2_diff_dB']:.3f} dB", flush=True)
    except Exception as e:
        print(f"  WARNING: Direct lumped-C cross-check failed: {e}", flush=True)
        direct_result = {"error": str(e)}

    # ------------------------------------------------------------------
    # Headless Surface Current Maps @ C = 0.50 pF (f1 & f2)
    # ------------------------------------------------------------------
    work_dir = Path(slot_ff["sim_work_dir"])
    j_stats = {}
    for label, f_target in [("f1", f1_t1), ("f2", f2_t1)]:
        fi_s = int(np.argmin(np.abs(fs2 / 1e9 - f_target)))
        f_hz = float(fs2[fi_s])
        w = 2.0 * math.pi * f_hz
        Z_L = 1.0 / (1j * w * 0.5e-12)
        Gamma_L = (Z_L - 50.0) / (Z_L + 50.0)
        a2_a1 = (Gamma_L * S2[fi_s, 1, 0]) / (1.0 - Gamma_L * S2[fi_s, 1, 1])
        # Convert wave ratio a2/a1 to Vs=1V/50Ohm port excitation weight (identical in matched 50-ohm basis!)
        out_j = FIG_CURR / f"A2_C0p50pF_Jsurf_{label}.png"
        j_stats[label] = mcp.export_jsurf_from_work_dir(
            work_dir, f_target, out_j,
            title=f"A2 (C=0.50 pF) |J_surf| @ {f_target:.3f} GHz ({label})",
            port_weights={1: 1.0 + 0.0j, 2: complex(a2_a1)},
            xlim_mm=(-24, 24), ylim_mm=(-24, 24),
            overlay_outline_polys_mm=[alu.rect_pts(-SLOT_LS / 2.0, -SLOT_WS / 2.0, +SLOT_LS / 2.0, +SLOT_WS / 2.0)],
        )
        print(f"  [|J_surf| A2 {label}] max={j_stats[label]['j_max_A_per_m']:.2f}, p98={j_stats[label]['j_p98_A_per_m']:.2f} A/m", flush=True)

    # ------------------------------------------------------------------
    # Conditional 3D FEM Spot-Check (> 3% deviation from published HFSS f1/f2)
    # ------------------------------------------------------------------
    err_f1_pct = abs(100.0 * (f1_t1 - PAPER_F1_0P5) / PAPER_F1_0P5)
    err_f2_pct = abs(100.0 * (f2_t1 - PAPER_F2_0P5) / PAPER_F2_0P5)
    fem_check = None
    if max(err_f1_pct, err_f2_pct) > 3.0:
        print(f"\n  [Conditional 3D FEM] Momentum deviated >3% (err_f1={err_f1_pct:.2f}%, err_f2={err_f2_pct:.2f}%). Running 3D FEM spot-check...", flush=True)
        try:
            fem_sp = run_rfpro_job({
                "cell": "A2_slot_em",
                "preset": "FEM",
                "analysis_name": "FEM_A2_slot_em_check",
                "summary_filename": "A2_slot_em_fem_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": "A2_slot_em_fem.s2p",
                "ports": [p1_port, p2_port],
                "feed_type": "Direct",
                "sweep_mode": "adaptive",
                "f_start_ghz": 1.8,
                "f_stop_ghz": 4.4,
                "max_samples": 45,
                "farfield_freqs_ghz": [],
            })
            ffem, Sfem, _ = mp.read_touchstone(fem_sp["s_file"])
            s11_fem_0p5 = schur_loaded_s11(ffem, Sfem, 0.50, 0.0, 0.0)
            fem_f1, fem_f2 = detect_dual_bands(ffem, s11_fem_0p5)
            fem_check = {
                "f1_ghz": fem_f1["f0_ghz"],
                "f2_ghz": fem_f2["f0_ghz"],
                "mom_vs_fem_f1_pct": round(100.0 * (f1_t1 - fem_f1["f0_ghz"]) / fem_f1["f0_ghz"], 3),
                "mom_vs_fem_f2_pct": round(100.0 * (f2_t1 - fem_f2["f0_ghz"]) / fem_f2["f0_ghz"], 3),
                "runtime_s": fem_sp["sim_runtime_s"],
            }
        except Exception as e:
            fem_check = {"error": str(e)}

    # ------------------------------------------------------------------
    # Plots & Metrics JSON
    # ------------------------------------------------------------------
    plot_a2_cosim_s11(
        DATA_DIR / "A2_base_sparam.s1p",
        DATA_DIR / "A2_cosim_C0p50pF.s1p",
        DATA_DIR / "A2_cosim_tier2_C0p50pF.s1p",
        FIG_A / "A2_cosim_s11_C0p50pF.png",
        direct_s1p=direct_s1p_path if direct_s1p_path.exists() else None,
    )
    plot_a2_tuning_curve(df_sweep, b_f0["f0_ghz"], FIG_A / "A2_tuning_curve_f1_f2_vs_C.png")
    plot_a2_patterns(ff_t1_f1, ff_t1_f2, ff_t2_f1, ff_t2_f2, FIG_A / "A2_patterns_C0p50pF_f1_f2.png")

    r1 = df_sweep[(df_sweep["tier"] == "tier1_ideal") & (df_sweep["C_pF"].between(0.30, 0.75)) & (df_sweep["ratio_f2_f1"].notna())]
    ratio_min = float(r1["ratio_f2_f1"].min()) if not r1.empty else 0.0
    ratio_max = float(r1["ratio_f2_f1"].max()) if not r1.empty else 0.0

    metrics = {
        "substrate": {"er": 2.2, "h_mm": 3.175, "tan_delta": 0.0009, "ground_mm": [GND_L, GND_W]},
        "A2_base": {
            "f0": b_f0,
            "zin_1p5ghz_ohm": [round(float(zin_1p5.real), 3), round(float(zin_1p5.imag), 3)],
            "ff_f0": base_ff_f0,
            "sp_runtime_s": base_sp["sim_runtime_s"],
        },
        "A2_base_optfeed_xm6": opt_f0,
        "A2_slot_em_2port": {
            "s2p": str(slot_s2p_path),
            "max_sv": round(max_sv, 5),
            "max_reciprocity_err": max_rec_err,
            "sp_runtime_s": slot_sp["sim_runtime_s"],
            "ff_runtime_s": slot_ff["sim_runtime_s"],
        },
        "cosim_max_hpeesofsim_vs_schur_db": round(max_schur_err_db, 5),
        "region1_ratio_f2_f1": {"min": round(ratio_min, 4), "max": round(ratio_max, 4), "paper_range": [PAPER_RATIO_MIN, PAPER_RATIO_MAX]},
        "C0p50pF_tier1_ideal": {
            "f1_ghz": f1_t1, "s11_f1_db": float(row_t1["s11_f1_db"]), "bw1_mhz": float(row_t1["bw1_mhz"]),
            "f2_ghz": f2_t1, "s11_f2_db": float(row_t1["s11_f2_db"]), "bw2_mhz": float(row_t1["bw2_mhz"]),
            "ratio": float(row_t1["ratio_f2_f1"]),
            "ff_f1": ff_t1_f1, "ff_f2": ff_t1_f2,
        },
        "C0p50pF_tier2_parasitic": {
            "R_s_ohm": T2_RS_OHM, "L_p_nH": T2_LP_NH,
            "f1_ghz": f1_t2, "s11_f1_db": float(row_t2["s11_f1_db"]), "bw1_mhz": float(row_t2["bw1_mhz"]),
            "f2_ghz": f2_t2, "s11_f2_db": float(row_t2["s11_f2_db"]), "bw2_mhz": float(row_t2["bw2_mhz"]),
            "ratio": float(row_t2["ratio_f2_f1"]),
            "ff_f1": ff_t2_f1, "ff_f2": ff_t2_f2,
        },
        "superposition_check": slot_ff.get("superposition_check", {}),
        "direct_rfpro_lumped_C0p50": direct_result,
        "surface_currents": j_stats,
        "fem_3d_spot_check": fem_check,
        "gate_2": {
            "base_f0_in_2p40_2p50": 2.40 <= b_f0["f0_ghz"] <= 2.50,
            "C0p50_f1_in_2p20_2p34": 2.20 <= f1_t1 <= 2.34,
            "C0p50_f2_in_3p80_4p10": 3.80 <= f2_t1 <= 4.10,
            "C0p50_both_matched_lt_m10dB": (float(row_t1["s11_f1_db"]) < -10.0) and (float(row_t1["s11_f2_db"]) < -10.0),
            "gain_f1_in_6p5_7p8": 6.5 <= ff_t1_f1["realized_gain_broadside_dBi"] <= 7.8,
            "gain_f2_in_4p0_7p5": 4.0 <= ff_t1_f2["realized_gain_broadside_dBi"] <= 7.5,
            "region1_ratio_spans_1p45_to_1p85": (ratio_min <= 1.48) and (ratio_max >= 1.85),
        },
    }
    metrics_path = DATA_DIR / "A2_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("\n================ GATE 2 SUMMARY (A2 — KHIDRE 2015) ================", flush=True)
    print(json.dumps(metrics["gate_2"], indent=2), flush=True)
    print(f"Metrics saved to: {metrics_path}", flush=True)


if __name__ == "__main__":
    main()
