"""Phase 1 Orchestrator (Fast Optimized): Track A1 — Sung, Kim, & Kim (IEEE AWPL, 2003).

Runs under ADS 2027 embedded Python (3.14.6). Invokes rfpro_mom_runner.py via
adsEmproEnv.bat for each Momentum Microwave EM simulation.

Steps:
  1a. A1_line50_cal:       Plain 50-ohm finite-ground line port sanity check (cached if present)
  1b. A1_dgs_2port_cal:    Fig. 1 H-DGS 2-port stopband check (cached if present)
  1b-alt. _text:           Text H-DGS (W_d=2.0, W_f=1.565) 2-port stopband comparison
  1c-narrow:               Fast baseline cal (1.65-2.00 GHz) on 80x80 mm finite cond2
  1c-full. A1_base:        ONE broadband sweep (1.5-6.5 GHz, max_samples=55) + single_only FF [f0, f2]
  1d. A1_dgs:              ONE broadband sweep (1.5-6.5 GHz, max_samples=55) + single_only FF [f0_dgs, f2_base]
                           (+ automatic W_d=2.0 / d=-0.1 sensitivity check if Gate 1 suppression < 15 dB)

STOPS AT GATE 1.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("HPEESOF_DIR", r"G:\Program Files\Keysight\ADS2027")

import numpy as np

ROOT = Path(r"g:\uni\MicroWave and antena\project")
sys.path.insert(0, str(ROOT / "scripts" / "common"))

import ads_layout_utils as alu
import metrics_and_plots as mp
from keysight.ads import de
from keysight.ads.de.db import LayerId

WRK_PATH = ROOT / "ads_workspaces" / "TrackA_Validation_wrk"
LIB_NAME = "A1_Sung2003_lib"
SUBST_NAME = "rt5880_0p508mm"
SUBST_FILE = f"{SUBST_NAME}.subst"
DATA_DIR = ROOT / "data" / "track_a" / "A1_Sung2003"
FIG_GEOM = ROOT / "figures" / "geom_checks"
FIG_A = ROOT / "figures" / "track_a"
JOBS_DIR = DATA_DIR / "_jobs"
EMPRO_BAT = r"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat"
RFPRO_RUNNER = ROOT / "scripts" / "common" / "rfpro_mom_runner.py"

GND_SIZE = 80.0  # 80x80 mm finite cond2 ground (14 mm = 27.5 h margin around 52x52 mm patch)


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
    sum_path = Path(job["output_dir"]) / sum_name
    return json.loads(sum_path.read_text(encoding="utf-8"))


def build_2port_line(
    lib: de.Library,
    cell_name: str,
    W_f: float,
    gnd_w: float = 60.0,
    gnd_l: float = 60.0,
    dgs: dict | None = None,
) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    hl = gnd_l / 2.0
    hw = gnd_w / 2.0
    line_poly = alu.rect_pts(-W_f / 2.0, -hl, +W_f / 2.0, +hl)
    gnd_outer = alu.rect_pts(-hw, -hl, +hw, +hl)
    gnd_holes = []

    if dgs is not None:
        h_pts = alu.h_dgs_slot_pts(
            x_center=0.0,
            y_bottom=-dgs["L_d"] / 2.0,
            L_d=dgs["L_d"],
            W_d=dgs["W_d"],
            W_inner=dgs["W_inner"],
            g=dgs["g"],
        )
        gnd_holes.append(h_pts)

    alu.add_polygon_uu(design, cond, line_poly)
    if gnd_holes:
        alu.add_polygon_with_holes_uu(design, cond2, gnd_outer, gnd_holes)
    else:
        alu.add_polygon_uu(design, cond2, gnd_outer)

    alu.add_pin_dot(design, cond, "sig_p1", "P1_plus", 0.0, -hl, angle=270.0)
    alu.add_pin_dot(design, cond2, "gnd", "P1_minus", 0.0, -hl, angle=270.0)
    alu.add_pin_dot(design, cond, "sig_p2", "P2_plus", 0.0, +hl, angle=90.0)
    alu.add_pin_dot(design, cond2, "gnd", "P2_minus", 0.0, +hl, angle=90.0)

    design.save_design()
    alu.create_or_update_rfpro_view(LIB_NAME, cell_name, SUBST_FILE)

    pins = [
        {"name": "P1_plus", "layer": "cond", "x": 0.0, "y": -hl, "polarity": "+"},
        {"name": "P1_minus", "layer": "cond2", "x": 0.0, "y": -hl, "polarity": "-"},
        {"name": "P2_plus", "layer": "cond", "x": 0.0, "y": +hl, "polarity": "+"},
        {"name": "P2_minus", "layer": "cond2", "x": 0.0, "y": +hl, "polarity": "-"},
    ]
    zoom = (-8.0, 8.0, -14.0, 14.0) if dgs else (-6.0, 6.0, -31.0, -20.0)
    alu.plot_geometry_check(
        FIG_GEOM / f"geom_check_{cell_name}.png",
        [line_poly], gnd_outer, gnd_holes, pins,
        title=cell_name, zoom_box=zoom,
    )


def build_patch_cell(
    lib: de.Library,
    cell_name: str,
    W: float,
    L: float,
    W_f: float,
    W_I: float,
    L_I: float,
    gnd_w: float = GND_SIZE,
    gnd_l: float = GND_SIZE,
    dgs: dict | None = None,
) -> None:
    design = alu.recreate_layout(lib, cell_name)
    cond = LayerId.from_name(lib, "cond", "drawing")
    cond2 = LayerId.from_name(lib, "cond2", "drawing")

    y_port = -gnd_l / 2.0
    patch_pts = alu.inset_patch_pts(W=W, L=L, W_f=W_f, W_I=W_I, L_I=L_I, y_port=y_port)
    gnd_outer = alu.rect_pts(-gnd_w / 2.0, -gnd_l / 2.0, +gnd_w / 2.0, +gnd_l / 2.0)
    gnd_holes = []

    if dgs is not None:
        # d offset below bottom patch edge (-L/2): positive d shifts H bottom further toward -y
        y_dgs_bot = -L / 2.0 - dgs["d"]
        h_pts = alu.h_dgs_slot_pts(
            x_center=0.0,
            y_bottom=y_dgs_bot,
            L_d=dgs["L_d"],
            W_d=dgs["W_d"],
            W_inner=dgs["W_inner"],
            g=dgs["g"],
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

    pins = [
        {"name": "P1_plus", "layer": "cond", "x": 0.0, "y": y_port, "polarity": "+"},
        {"name": "P1_minus", "layer": "cond2", "x": 0.0, "y": y_port, "polarity": "-"},
    ]
    alu.plot_geometry_check(
        FIG_GEOM / f"geom_check_{cell_name}.png",
        [patch_pts], gnd_outer, gnd_holes, pins,
        title=cell_name, zoom_box=(-8.0, 8.0, -30.0, -3.0),
    )


def summarize_2port(s2p_path: Path, label: str) -> dict:
    f, S, _ = mp.read_touchstone(s2p_path)
    s21 = mp.s_db(S[:, 1, 0])
    s11 = mp.s_db(S[:, 0, 0])
    idx = int(np.argmin(s21))
    out = {
        "deepest_s21_db": round(float(s21[idx]), 3),
        "deepest_freq_ghz": round(float(f[idx] / 1e9), 4),
    }
    print(f"  [{label}] deepest |S21|={out['deepest_s21_db']:.2f} dB @ {out['deepest_freq_ghz']:.3f} GHz", flush=True)
    for ft in [1.82, 3.64, 5.46]:
        j = int(np.argmin(np.abs(f / 1e9 - ft)))
        out[f"s21_{ft:.2f}GHz_db"] = round(float(s21[j]), 3)
        out[f"s11_{ft:.2f}GHz_db"] = round(float(s11[j]), 3)
        print(f"    @{f[j]/1e9:.3f} GHz: |S21|={s21[j]:.2f} dB, |S11|={s11[j]:.2f} dB", flush=True)
    return out


def _ff_cache_valid(sum_path: Path) -> dict | None:
    if not sum_path.exists():
        return None
    try:
        data = json.loads(sum_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    ff_res = data.get("farfield_results", {})
    if not ff_res:
        return None
    for info in ff_res.values():
        if not Path(info.get("E_csv", "")).exists() or not Path(info.get("H_csv", "")).exists():
            return None
    return data


def eval_dgs_candidate(lib: de.Library, cell_name: str, geom: dict, dgs: dict, selected_feed: str, f2_base: float) -> dict:
    sp_sum_path = DATA_DIR / f"{cell_name}_sp_summary.json"
    sp_s1p_path = DATA_DIR / f"{cell_name}_sparam.s1p"
    if sp_sum_path.exists() and sp_s1p_path.exists():
        sp_sum = json.loads(sp_sum_path.read_text(encoding="utf-8"))
        print(f"  [CACHED | {cell_name} SP] reusing {sp_s1p_path.name}", flush=True)
    else:
        build_patch_cell(lib, cell_name, gnd_w=GND_SIZE, gnd_l=GND_SIZE, dgs=dgs, **geom)
        sp_sum = run_rfpro_job({
            "cell": cell_name,
            "analysis_name": f"Mom_{cell_name}_sp",
            "summary_filename": f"{cell_name}_sp_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cell_name}_sparam.s1p",
            "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
            "feed_type": selected_feed,
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.5,
            "f_stop_ghz": 6.5,
            "max_samples": 55,
            "farfield_freqs_ghz": [],
        })
    fd, sd, _ = mp.read_touchstone(sp_sum["s_file"])
    d_f0 = mp.find_resonance_in_window(fd, sd[:, 0, 0], 1.65, 2.00)
    d_2f0 = mp.find_resonance_in_window(fd, sd[:, 0, 0], 3.30, 4.00)
    i_d2 = int(np.argmin(np.abs(fd / 1e9 - f2_base)))
    s11_at_b2f0 = float(mp.s_db(sd[i_d2 : i_d2 + 1, 0, 0])[0])

    ff_sum_path = DATA_DIR / f"{cell_name}_ff_summary.json"
    ff_sum = _ff_cache_valid(ff_sum_path)
    if ff_sum is not None:
        print(f"  [CACHED | {cell_name} FF] reusing {ff_sum_path.name}", flush=True)
    else:
        ff_sum = run_rfpro_job({
            "cell": cell_name,
            "analysis_name": f"Mom_{cell_name}_ff",
            "summary_filename": f"{cell_name}_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": f"{cell_name}_ffpts.s1p",
            "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
            "feed_type": selected_feed,
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(d_f0["f0_ghz"], 4), round(f2_base, 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })
    return {
        "dgs": dgs,
        "sp_sum": sp_sum,
        "ff_sum": ff_sum,
        "f0": d_f0,
        "2f0_window": d_2f0,
        "s11_at_base_2f0_db": round(s11_at_b2f0, 3),
    }


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_GEOM.mkdir(parents=True, exist_ok=True)
    FIG_A.mkdir(parents=True, exist_ok=True)

    wrk = alu.open_or_create_workspace(WRK_PATH)
    lib = alu.open_or_create_library(wrk, LIB_NAME, unit="millimeter", dbu_per_uu=1000)
    alu.create_finite_ground_substrate(
        lib=lib,
        subst_name=SUBST_NAME,
        dielec_name="RT5880_A1",
        er=2.2,
        tan_delta=0.0009,
        h_mm=0.508,
        metal_name="Copper_58M",
        sigma=5.8e7,
        metal_t_um=35.0,
        sheet=True,
    )

    # ------------------------------------------------------------------
    # STEP 1a: Plain 50-ohm finite-ground line port calibration (cached)
    # ------------------------------------------------------------------
    W50 = 1.565
    selected_feed = None
    line_res = {}
    cached_1a = DATA_DIR / "A1_line50_cal_rfpro_summary.json"
    if cached_1a.exists() and (DATA_DIR / "A1_line50_cal_em2p.s2p").exists():
        sum_1a = json.loads(cached_1a.read_text(encoding="utf-8"))
        freqs, S, _ = mp.read_touchstone(DATA_DIR / "A1_line50_cal_em2p.s2p")
        max_s11 = float(np.max(mp.s_db(S[:, 0, 0])))
        min_s21 = float(np.min(mp.s_db(S[:, 1, 0])))
        ft = sum_1a.get("feed_type", "TML")
        line_res[ft] = {"max_s11_db": round(max_s11, 3), "min_s21_db": round(min_s21, 3), "s_file": str(DATA_DIR / "A1_line50_cal_em2p.s2p"), "runtime_s": sum_1a["sim_runtime_s"]}
        if max_s11 < -25.0:
            selected_feed = ft
            print(f"[Step 1a CACHED | {ft}] max|S11|={max_s11:.2f} dB, min|S21|={min_s21:.2f} dB", flush=True)

    if selected_feed is None:
        build_2port_line(lib, "A1_line50_cal", W_f=W50, gnd_w=60.0, gnd_l=60.0, dgs=None)
        for ft in ["TML", "Direct"]:
            s1a = run_rfpro_job({
                "cell": "A1_line50_cal",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"A1_line50_cal_{ft}.s2p",
                "ports": [
                    {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50},
                    {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50},
                ],
                "feed_type": ft,
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "f_start_ghz": 1.5,
                "f_stop_ghz": 6.5,
                "max_samples": 45,
                "farfield_freqs_ghz": [],
            })
            freqs, S, _ = mp.read_touchstone(s1a["s_file"])
            max_s11 = float(np.max(mp.s_db(S[:, 0, 0])))
            min_s21 = float(np.min(mp.s_db(S[:, 1, 0])))
            line_res[ft] = {"max_s11_db": round(max_s11, 3), "min_s21_db": round(min_s21, 3), "s_file": s1a["s_file"], "runtime_s": s1a["sim_runtime_s"]}
            if max_s11 < -25.0:
                selected_feed = ft
                shutil.copy2(s1a["s_file"], DATA_DIR / "A1_line50_cal_em2p.s2p")
                break
        if selected_feed is None:
            selected_feed = min(line_res, key=lambda k: line_res[k]["max_s11_db"])
            shutil.copy2(line_res[selected_feed]["s_file"], DATA_DIR / "A1_line50_cal_em2p.s2p")

    # ------------------------------------------------------------------
    # STEP 1b: 2-port H-DGS stopband checks (Fig. 1 cached + Text alt)
    # ------------------------------------------------------------------
    dgs_fig1 = {"L_d": 20.0, "W_d": 1.8, "W_inner": 1.8, "g": 0.2, "d": 0.1}
    dgs_text = {"L_d": 20.0, "W_d": 2.0, "W_inner": 1.565, "g": 0.2, "d": 0.1}

    cached_1b = DATA_DIR / "A1_dgs_2port_cal_em2p.s2p"
    if not cached_1b.exists():
        build_2port_line(lib, "A1_dgs_2port_cal", W_f=1.8, gnd_w=60.0, gnd_l=60.0, dgs=dgs_fig1)
        run_rfpro_job({
            "cell": "A1_dgs_2port_cal",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A1_dgs_2port_cal_em2p.s2p",
            "ports": [
                {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50},
                {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50},
            ],
            "feed_type": selected_feed,
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "f_start_ghz": 1.5,
            "f_stop_ghz": 6.5,
            "max_samples": 45,
            "farfield_freqs_ghz": [],
        })
    cal_fig1_stats = summarize_2port(cached_1b, "Step 1b Fig.1 H-DGS (Wd=1.8, Wf=1.8)")

    # Step 1b-alt: Text H-DGS (cached if present)
    cached_1b_txt = DATA_DIR / "A1_dgs_2port_cal_text_em2p.s2p"
    if not cached_1b_txt.exists():
        build_2port_line(lib, "A1_dgs_2port_cal_text", W_f=1.565, gnd_w=60.0, gnd_l=60.0, dgs=dgs_text)
        run_rfpro_job({
            "cell": "A1_dgs_2port_cal_text",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A1_dgs_2port_cal_text_em2p.s2p",
            "ports": [
                {"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50},
                {"name": "P2", "plus": "P2_plus", "minus": "P2_minus", "z0_ohm": 50},
            ],
            "feed_type": selected_feed,
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "f_start_ghz": 1.5,
            "f_stop_ghz": 6.5,
            "max_samples": 45,
            "farfield_freqs_ghz": [],
        })
    cal_text_stats = summarize_2port(cached_1b_txt, "Step 1b-alt Text H-DGS (Wd=2.0, Wf=1.565)")

    mp.plot_a1_cal(
        DATA_DIR / "A1_line50_cal_em2p.s2p",
        cached_1b,
        FIG_A / "A1_port_and_dgs_cal.png",
        dgs_cal_label="H-DGS 2-port (Fig. 1: Ld=20, Wd=1.8, g=0.2)",
    )

    # ------------------------------------------------------------------
    # STEP 1c-narrow: Fast Baseline Calibration (1.65-2.00 GHz, 80x80 mm)
    # ------------------------------------------------------------------
    base_variants = [
        ("A1_base_fig1", dict(W=52.0, L=52.0, W_f=1.8, W_I=1.8, L_I=18.0), dgs_fig1),
        ("A1_base_text", dict(W=52.0, L=52.0, W_f=1.565, W_I=2.0, L_I=18.0), dgs_text),
    ]
    base_kpis = {}
    for cname, geom, _ in base_variants:
        cached_nar = DATA_DIR / f"{cname}_nar_summary.json"
        cached_nar_s1p = DATA_DIR / f"{cname}_narrow.s1p"
        if cached_nar.exists() and cached_nar_s1p.exists():
            s_sum = json.loads(cached_nar.read_text(encoding="utf-8"))
        else:
            build_patch_cell(lib, cname, gnd_w=GND_SIZE, gnd_l=GND_SIZE, dgs=None, **geom)
            s_sum = run_rfpro_job({
                "cell": cname,
                "analysis_name": f"Mom_{cname}_nar",
                "summary_filename": f"{cname}_nar_summary.json",
                "library": LIB_NAME,
                "workspace_dir": str(WRK_PATH),
                "output_dir": str(DATA_DIR),
                "s_filename": f"{cname}_narrow.s1p",
                "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
                "feed_type": selected_feed,
                "edge_mesh": "Automatic",
                "cells_per_wavelength": 20,
                "sweep_mode": "adaptive",
                "f_start_ghz": 1.65,
                "f_stop_ghz": 2.00,
                "max_samples": 25,
                "farfield_freqs_ghz": [],
            })
        fb, sb, _ = mp.read_touchstone(s_sum["s_file"])
        res_f0 = mp.find_resonance_in_window(fb, sb[:, 0, 0], 1.65, 2.00)
        res_f0["runtime_s"] = s_sum["sim_runtime_s"]
        base_kpis[cname] = res_f0
        print(f"  [Step 1c-narrow | {cname}] f0={res_f0['f0_ghz']:.4f} GHz, S11={res_f0['s11_min_db']:.2f} dB, BW={res_f0['bw_10db_mhz']:.2f} MHz ({s_sum['sim_runtime_s']:.1f}s)", flush=True)

    # Pick variant closest to 1.82 GHz (tie-break: deeper S11)
    best_name = min(base_kpis, key=lambda k: (abs(base_kpis[k]["f0_ghz"] - 1.82), base_kpis[k]["s11_min_db"]))
    best_geom, best_dgs = [(g, d) for n, g, d in base_variants if n == best_name][0]
    print(f"\n  ==> Locked canonical A1_base = {best_name} (geom={best_geom})", flush=True)

    # ------------------------------------------------------------------
    # STEP 1c-full: Canonical A1_base broadband (1.5-6.5 GHz) + FF [f0, 2f0]
    # ------------------------------------------------------------------
    cached_base_sp = DATA_DIR / "A1_base_sp_summary.json"
    cached_base_s1p = DATA_DIR / "A1_base_sparam.s1p"
    if cached_base_sp.exists() and cached_base_s1p.exists():
        sum_base_sp = json.loads(cached_base_sp.read_text(encoding="utf-8"))
        print(f"  [Step 1c-full CACHED | A1_base] reusing {cached_base_s1p.name}", flush=True)
    else:
        build_patch_cell(lib, "A1_base", gnd_w=GND_SIZE, gnd_l=GND_SIZE, dgs=None, **best_geom)
        sum_base_sp = run_rfpro_job({
            "cell": "A1_base",
            "analysis_name": "Mom_A1_base_sp",
            "summary_filename": "A1_base_sp_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A1_base_sparam.s1p",
            "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
            "feed_type": selected_feed,
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "adaptive",
            "f_start_ghz": 1.5,
            "f_stop_ghz": 6.5,
            "max_samples": 55,
            "farfield_freqs_ghz": [],
        })
    fb, sb, _ = mp.read_touchstone(sum_base_sp["s_file"])
    b_f0 = mp.find_resonance_in_window(fb, sb[:, 0, 0], 1.65, 2.00)
    b_2f0 = mp.find_resonance_in_window(fb, sb[:, 0, 0], 3.30, 4.00)
    b_3f0 = mp.find_resonance_in_window(fb, sb[:, 0, 0], 5.00, 6.20)
    print(f"  [Step 1c-full | A1_base] f0={b_f0['f0_ghz']:.4f} ({b_f0['s11_min_db']:.2f} dB), "
          f"2nd={b_2f0['f0_ghz']:.4f} ({b_2f0['s11_min_db']:.2f} dB), "
          f"3rd={b_3f0['f0_ghz']:.4f} ({b_3f0['s11_min_db']:.2f} dB)", flush=True)

    base_ff_sum_path = DATA_DIR / "A1_base_ff_summary.json"
    sum_base_ff = _ff_cache_valid(base_ff_sum_path)
    if sum_base_ff is not None:
        print(f"  [Step 1c-FF CACHED | A1_base] reusing {base_ff_sum_path.name}", flush=True)
    else:
        sum_base_ff = run_rfpro_job({
            "cell": "A1_base",
            "analysis_name": "Mom_A1_base_ff",
            "summary_filename": "A1_base_ff_summary.json",
            "library": LIB_NAME,
            "workspace_dir": str(WRK_PATH),
            "output_dir": str(DATA_DIR),
            "s_filename": "A1_base_ffpts.s1p",
            "ports": [{"name": "P1", "plus": "P1_plus", "minus": "P1_minus", "z0_ohm": 50}],
            "feed_type": selected_feed,
            "edge_mesh": "Automatic",
            "cells_per_wavelength": 20,
            "sweep_mode": "single_only",
            "farfield_freqs_ghz": [round(b_f0["f0_ghz"], 4), round(b_2f0["f0_ghz"], 4)],
            "ff_res_deg": 2,
            "pol_axis": "y",
        })

    # ------------------------------------------------------------------
    # STEP 1d: A1_dgs Full Simulation + Sensitivity Fallback if Needed
    # ------------------------------------------------------------------
    b_ff_keys = sorted(sum_base_ff["farfield_results"].keys(), key=lambda k: float(k.replace("MHz", "")))
    b_ff_f0 = sum_base_ff["farfield_results"][b_ff_keys[0]]
    b_ff_2f0 = sum_base_ff["farfield_results"][b_ff_keys[1]]
    b_pat_f0 = mp.extract_pattern_metrics(b_ff_f0["E_csv"], b_ff_f0["H_csv"])
    b_pat_2f0 = mp.extract_pattern_metrics(b_ff_2f0["E_csv"], b_ff_2f0["H_csv"])

    dgs_primary = eval_dgs_candidate(lib, "A1_dgs", best_geom, best_dgs, selected_feed, b_2f0["f0_ghz"])
    d_ff_keys = sorted(dgs_primary["ff_sum"]["farfield_results"].keys(), key=lambda k: float(k.replace("MHz", "")))
    d_ff_f0 = dgs_primary["ff_sum"]["farfield_results"][d_ff_keys[0]]
    d_ff_2f0 = dgs_primary["ff_sum"]["farfield_results"][d_ff_keys[1]]
    d_pat_f0 = mp.extract_pattern_metrics(d_ff_f0["E_csv"], d_ff_f0["H_csv"])
    d_pat_2f0 = mp.extract_pattern_metrics(d_ff_2f0["E_csv"], d_ff_2f0["H_csv"])

    rad_supp_db = round(10.0 * np.log10(max(b_ff_2f0["radiated_power_W"], 1e-30) / max(d_ff_2f0["radiated_power_W"], 1e-30)), 3)
    gain_supp_bs = round(b_pat_2f0["gain_broadside_dBi"] - d_pat_2f0["gain_broadside_dBi"], 3)
    gain_supp_pk = round(b_pat_2f0["gain_peak_E_dBi"] - d_pat_2f0["gain_peak_E_dBi"], 3)
    f0_shift_pct = round(100.0 * (dgs_primary["f0"]["f0_ghz"] - b_f0["f0_ghz"]) / b_f0["f0_ghz"], 3)

    alt_result = None
    if max(rad_supp_db, gain_supp_bs, gain_supp_pk) < 15.0 or abs(f0_shift_pct) > 2.0:
        alt_dgs = dict(best_dgs)
        alt_dgs["W_d"] = 2.0 if abs(best_dgs["W_d"] - 1.8) < 0.05 else 1.8
        alt_dgs["d"] = -0.1 if best_dgs["d"] > 0 else 0.1
        print(f"\n  [Step 1d Fallback] Primary suppression={rad_supp_db:.2f} dB, shift={f0_shift_pct:.2f}%. Testing alt DGS={alt_dgs}...", flush=True)
        alt_c = eval_dgs_candidate(lib, "A1_dgs_alt", best_geom, alt_dgs, selected_feed, b_2f0["f0_ghz"])
        ak = sorted(alt_c["ff_sum"]["farfield_results"].keys(), key=lambda k: float(k.replace("MHz", "")))
        a_ff_f0 = alt_c["ff_sum"]["farfield_results"][ak[0]]
        a_ff_2f0 = alt_c["ff_sum"]["farfield_results"][ak[1]]
        a_pat_f0 = mp.extract_pattern_metrics(a_ff_f0["E_csv"], a_ff_f0["H_csv"])
        a_pat_2f0 = mp.extract_pattern_metrics(a_ff_2f0["E_csv"], a_ff_2f0["H_csv"])
        a_rad_supp = round(10.0 * np.log10(max(b_ff_2f0["radiated_power_W"], 1e-30) / max(a_ff_2f0["radiated_power_W"], 1e-30)), 3)
        alt_result = {
            "dgs_mm": alt_dgs,
            "f0": alt_c["f0"],
            "s11_at_base_2f0_db": alt_c["s11_at_base_2f0_db"],
            "ff_f0": {**a_ff_f0, **a_pat_f0},
            "ff_2f0": {**a_ff_2f0, **a_pat_2f0},
            "rad_power_supp_dB": a_rad_supp,
        }

    gain_drop_f0_db = round(b_pat_f0["gain_broadside_dBi"] - d_pat_f0["gain_broadside_dBi"], 3)

    metrics = {
        "selected_feed_type": selected_feed,
        "ground_size_mm": [GND_SIZE, GND_SIZE],
        "step_1a_line50": line_res,
        "step_1b_dgs_fig1_2port": cal_fig1_stats,
        "step_1b_alt_dgs_text_2port": cal_text_stats,
        "locked_variant": best_name,
        "locked_geom_mm": best_geom,
        "locked_dgs_mm": best_dgs,
        "base_variants_narrow_cal": base_kpis,
        "A1_base": {
            "f0": b_f0,
            "2f0": b_2f0,
            "3f0": b_3f0,
            "ff_f0": {**b_ff_f0, **b_pat_f0},
            "ff_2f0": {**b_ff_2f0, **b_pat_2f0},
            "sp_runtime_s": sum_base_sp["sim_runtime_s"],
            "ff_runtime_s": sum_base_ff["sim_runtime_s"],
        },
        "A1_dgs": {
            "f0": dgs_primary["f0"],
            "2f0_window": dgs_primary["2f0_window"],
            "s11_at_base_2f0_db": dgs_primary["s11_at_base_2f0_db"],
            "ff_f0": {**d_ff_f0, **d_pat_f0},
            "ff_2f0": {**d_ff_2f0, **d_pat_2f0},
            "sp_runtime_s": dgs_primary["sp_sum"]["sim_runtime_s"],
            "ff_runtime_s": dgs_primary["ff_sum"]["sim_runtime_s"],
        },
        "A1_dgs_alt_sensitivity": alt_result,
        "comparison": {
            "f0_shift_pct": f0_shift_pct,
            "gain_drop_f0_dB": gain_drop_f0_db,
            "second_harmonic_rad_power_suppression_dB": rad_supp_db,
            "second_harmonic_broadside_gain_suppression_dB": gain_supp_bs,
            "second_harmonic_Epeak_gain_suppression_dB": gain_supp_pk,
        },
        "gate_1": {
            "line50_s11_lt_m25dB": line_res[selected_feed]["max_s11_db"] < -25.0,
            "base_f0_in_1p78_1p86": 1.78 <= b_f0["f0_ghz"] <= 1.86,
            "base_s11_lt_m15dB": b_f0["s11_min_db"] < -15.0,
            "base_gain_4p5_6p0": 4.5 <= b_pat_f0["gain_broadside_dBi"] <= 6.0,
            "dgs_f0_shift_lt_2pct": abs(f0_shift_pct) < 2.0,
            "dgs_s11_lt_m10dB": dgs_primary["f0"]["s11_min_db"] < -10.0,
            "dgs_2f0_supp_ge_15dB": max(rad_supp_db, gain_supp_bs, gain_supp_pk) >= 15.0,
            "dgs_gain_drop_lt_0p5dB": gain_drop_f0_db < 0.5,
            "dgs_fb_ge_10dB": d_pat_f0["fb_ratio_dB"] >= 10.0,
        },
    }

    metrics_path = DATA_DIR / "A1_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    # Plots
    mp.plot_a1_s11_comparison(
        DATA_DIR / "A1_base_sparam.s1p",
        DATA_DIR / "A1_dgs_sparam.s1p",
        FIG_A / "A1_s11_comparison.png",
        f0_ghz=b_f0["f0_ghz"],
    )
    mp.plot_a1_patterns(
        b_ff_f0["E_csv"], b_ff_f0["H_csv"],
        d_ff_f0["E_csv"], d_ff_f0["H_csv"],
        b_ff_2f0["E_csv"], b_ff_2f0["H_csv"],
        d_ff_2f0["E_csv"], d_ff_2f0["H_csv"],
        f0_ghz=b_f0["f0_ghz"],
        f2_ghz=b_2f0["f0_ghz"],
        out_png=FIG_A / "A1_patterns_f0_2f0.png",
    )

    print("\n================ GATE 1 SUMMARY (A1 — SUNG 2003) ================", flush=True)
    print(json.dumps(metrics["comparison"], indent=2), flush=True)
    print(json.dumps(metrics["gate_1"], indent=2), flush=True)
    print(f"Full metrics saved to: {metrics_path}", flush=True)


if __name__ == "__main__":
    main()
