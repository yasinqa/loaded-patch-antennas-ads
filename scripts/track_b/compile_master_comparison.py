"""Part 4: Compile Master Track B Comparison CSV & Presentation Figures.

Reads locked JSON metrics, Touchstone .s1p files, and far-field CSVs from:
  - Inset-Fed Suite (IMMUTABLE): B0_base, B1_slot_bw, B2_via_gap_mini (with ff_f0_exact!),
    B3_h_dgs, B4_varactor (Tier 1 & Tier 2)
  - Coaxial-Probe-Fed Suite: B0_base_probe, B1_slot_bw_probe, B4_varactor_probe (Tier 1 & 2)

Generates:
  - data/track_b/master_comparison_summary.csv
  - figures/track_b/master_B0_to_B4_s11_comparison.png
  - figures/track_b/master_B0_to_B4_s11_overlay.png
  - figures/track_b/master_B0_to_B4_patterns_overlay.png
  - figures/track_b/master_B0_to_B4_kpi_summary.png
  - figures/track_b/B_inset_vs_probe_comparison.png
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(r"g:\uni\MicroWave and antena\project")
sys.path.insert(0, str(ROOT / "scripts" / "common"))
import metrics_and_plots as mp

DATA_B = ROOT / "data" / "track_b"
FIG_B = ROOT / "figures" / "track_b"


def main() -> None:
    FIG_B.mkdir(parents=True, exist_ok=True)

    b0 = json.loads((DATA_B / "B0_base" / "B0_metrics.json").read_text(encoding="utf-8"))
    b1 = json.loads((DATA_B / "B1_slot_bw" / "B1_metrics.json").read_text(encoding="utf-8"))
    b2 = json.loads((DATA_B / "B2_via_gap_mini" / "B2_metrics.json").read_text(encoding="utf-8"))
    b3 = json.loads((DATA_B / "B3_h_dgs" / "B3_metrics.json").read_text(encoding="utf-8"))
    b4 = json.loads((DATA_B / "B4_varactor" / "B4_metrics.json").read_text(encoding="utf-8"))

    b0p = json.loads((DATA_B / "B0_base" / "B0_probe_metrics.json").read_text(encoding="utf-8"))
    b1p = json.loads((DATA_B / "B1_slot_bw" / "B1_probe_metrics.json").read_text(encoding="utf-8"))
    b4p = json.loads((DATA_B / "B4_varactor" / "B4_probe_metrics.json").read_text(encoding="utf-8"))

    b0_ff = b0.get("ff_f0_exact", b0["ff_f0"])
    b0_f0 = float(b0["resonances"]["f0"]["f0_ghz"])
    b0_bw = float(b0["resonances"]["f0"]["bw_10db_mhz"])

    b1_bb = b1["dual_mode_summary"]["best_band"]
    b1_ff_c = b1["ff_results"].get("f_c", b1["ff_results"]["f_TM01"])
    b1_fc = float(b1_bb["f_c_ghz"] or b1_ff_c["freq_ghz"])

    b2_ff = b2.get("ff_f0_exact", b2["ff_f0"])
    b2_f0 = float(b2["f0"]["f0_ghz"])

    b3_ff = b3["ff_f0"]
    b3_f0 = float(b3["f0"]["f0_ghz"])

    b4_cmid = float(b4["representative_C_pF"])
    b4_t1 = b4["tier1_ideal_at_Cmid"]
    b4_t2 = b4["tier2_parasitic_at_Cmid"]
    b4_rat_range = f"{b4['region1_ratio_f2_f1']['min']:.2f}–{b4['region1_ratio_f2_f1']['max']:.2f}"

    b0p_ff = b0p["ff_f0"]
    b0p_f0 = float(b0p["f0"]["f0_ghz"])
    b0p_bw = float(b0p["f0"]["bw_10db_mhz"])

    b1p_bb = b1p["dual_mode_summary"]["best_band"]
    b1p_ff_c = b1p["ff_results"].get("f_c", b1p["ff_results"]["f_TM01"])
    b1p_fc = float(b1p_bb["f_c_ghz"] or b1p_ff_c["freq_ghz"])

    b4p_cmid = float(b4p["representative_C_pF"])
    b4p_t1 = b4p["tier1_ideal_at_Cmid"]
    b4p_t2 = b4p["tier2_parasitic_at_Cmid"]
    b4p_rat_range = f"{b4p['region1_ratio_f2_f1']['min']:.2f}–{b4p['region1_ratio_f2_f1']['max']:.2f}"

    rows = [
        {
            "Design": "B0_base",
            "Feed_Type": "Inset TML",
            "Technique": "Reference Inset-Fed Patch (RT5880 h=1.575 mm)",
            "Freq_GHz": round(b0_f0, 4),
            "S11_min_dB": b0["resonances"]["f0"]["s11_min_db"],
            "BW_10dB_MHz": b0_bw,
            "BW_10dB_pct": b0["resonances"]["f0"]["bw_10db_pct"],
            "BW_Factor_vs_Ref": 1.00,
            "Freq_Shift_pct": 0.00,
            "Equiv_Area_Mini_pct": 0.0,
            "2f0_Prad_Supp_dB": 0.0,
            "2f0_Epeak_Supp_dB": 0.0,
            "Tuning_Ratio_f2_f1": "",
            "G_real_dBi": round(float(b0_ff["realized_gain_broadside_dBi"]), 2),
            "eta_rad_pct": round(float(b0_ff["rad_efficiency_pct"]), 1),
            "eta_tot_pct": round(float(b0_ff["tot_efficiency_pct"]), 1),
            "FB_dB": round(float(b0_ff["fb_ratio_dB"]), 2),
            "Xpol_E_dB": round(float(b0_ff["xpol_E_rel_dB"]), 1),
            "Xpol_H_dB": round(float(b0_ff["xpol_H_rel_dB"]), 1),
            "Primary_Tradeoff": "Narrow 1.39% single-band BW; strong 2f0 (-18.5 dB) & 3f0 (-11.1 dB)",
        },
        {
            "Design": "B1_slot_bw",
            "Feed_Type": "Inset TML",
            "Technique": "Right-Angle Slots + Modified U-Slot (Sze 2000)",
            "Freq_GHz": round(b1_fc, 4),
            "S11_min_dB": b1_bb["s11_min_db"],
            "BW_10dB_MHz": b1_bb["bw_mhz"],
            "BW_10dB_pct": b1_bb["bw_pct"],
            "BW_Factor_vs_Ref": b1["bw_enhancement_factor"],
            "Freq_Shift_pct": round(100.0 * (b1_fc - b0_f0) / b0_f0, 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b1_fc / b0_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": "",
            "G_real_dBi": round(float(b1["peak_realized_gain_dBi"]), 2),
            "eta_rad_pct": round(float(b1_ff_c["rad_efficiency_pct"]), 1),
            "eta_tot_pct": round(float(b1_ff_c["tot_efficiency_pct"]), 1),
            "FB_dB": round(float(b1_ff_c["fb_ratio_dB"]), 2),
            "Xpol_E_dB": round(float(b1_ff_c["xpol_E_rel_dB"]), 1),
            "Xpol_H_dB": round(float(b1_ff_c["xpol_H_rel_dB"]), 1),
            "Primary_Tradeoff": "Inset gap adds +60..+88j Ohm on Mode 2, capping saddle at -2.1 dB (0.85x BW)",
        },
        {
            "Design": "B2_via_gap_mini",
            "Feed_Type": "Inset TML",
            "Technique": "5-Strip Coupled Gaps + 4 Vias (Nguyen-Huy 2026)",
            "Freq_GHz": round(b2_f0, 4),
            "S11_min_dB": b2["f0"]["s11_min_db"],
            "BW_10dB_MHz": b2["f0"]["bw_10db_mhz"],
            "BW_10dB_pct": b2["f0"]["bw_10db_pct"],
            "BW_Factor_vs_Ref": round(b2["f0"]["bw_10db_mhz"] / b0_bw, 2),
            "Freq_Shift_pct": round(-float(b2["freq_reduction_pct"]), 2),
            "Equiv_Area_Mini_pct": b2["equiv_area_miniaturization_pct"],
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": "",
            "G_real_dBi": round(float(b2_ff["realized_gain_broadside_dBi"]), 2),
            "eta_rad_pct": round(float(b2_ff["rad_efficiency_pct"]), 1),
            "eta_tot_pct": round(float(b2_ff["tot_efficiency_pct"]), 1),
            "FB_dB": round(float(b2_ff["fb_ratio_dB"]), 2),
            "Xpol_E_dB": round(float(b2_ff["xpol_E_rel_dB"]), 1),
            "Xpol_H_dB": round(float(b2_ff["xpol_H_rel_dB"]), 1),
            "Primary_Tradeoff": "Smaller aperture lowers gain (6.04 dBi), F/B (9.5 dB) & BW (13.6 MHz); 0.10 mm gap",
        },
        {
            "Design": "B3_h_dgs",
            "Feed_Type": "Inset TML",
            "Technique": "Under-Inset H-Shaped DGS (Sung 2003)",
            "Freq_GHz": round(b3_f0, 4),
            "S11_min_dB": b3["f0"]["s11_min_db"],
            "BW_10dB_MHz": b3["f0"]["bw_10db_mhz"],
            "BW_10dB_pct": b3["f0"]["bw_10db_pct"],
            "BW_Factor_vs_Ref": round(b3["f0"]["bw_10db_mhz"] / b0_bw, 2),
            "Freq_Shift_pct": round(float(b3["f0_shift_pct_vs_B0"]), 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b3_f0 / b0_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": b3["comparison_vs_B0"]["second_harmonic_prad_supp_dB"],
            "2f0_Epeak_Supp_dB": b3["comparison_vs_B0"]["second_harmonic_Epeak_supp_dB"],
            "Tuning_Ratio_f2_f1": "",
            "G_real_dBi": round(float(b3_ff["realized_gain_broadside_dBi"]), 2),
            "eta_rad_pct": round(float(b3_ff["rad_efficiency_pct"]), 1),
            "eta_tot_pct": round(float(b3_ff["tot_efficiency_pct"]), 1),
            "FB_dB": round(float(b3_ff["fb_ratio_dB"]), 2),
            "Xpol_E_dB": round(float(b3_ff["xpol_E_rel_dB"]), 1),
            "Xpol_H_dB": round(float(b3_ff["xpol_H_rel_dB"]), 1),
            "Primary_Tradeoff": "Residual slot backlobe @ 2f0 on thick h=1.575 mm caps P_rad supp at 10.6 dB",
        },
        {
            "Design": f"B4_varactor_T1_ideal (C={b4_cmid:.2f}pF)",
            "Feed_Type": "Inset TML",
            "Technique": "Capacitor-Loaded Slot Co-Sim Ideal (Khidre 2015)",
            "Freq_GHz": f"{b4_t1['f1_ghz']:.3f} / {b4_t1['f2_ghz']:.3f}",
            "S11_min_dB": f"{b4_t1['s11_f1_db']:.1f} / {b4_t1['s11_f2_db']:.1f}",
            "BW_10dB_MHz": f"{b4_t1['bw1_mhz']:.1f} / {b4_t1['bw2_mhz']:.1f}",
            "BW_10dB_pct": f"{100*b4_t1['bw1_mhz']/(b4_t1['f1_ghz']*1e3):.2f} / {100*b4_t1['bw2_mhz']/(b4_t1['f2_ghz']*1e3):.2f}",
            "BW_Factor_vs_Ref": round(b4_t1["bw2_mhz"] / b0_bw, 2),
            "Freq_Shift_pct": round(100.0 * (b4_t1["f1_ghz"] - b0_f0) / b0_f0, 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b4_t1["f1_ghz"] / b0_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": f"{b4_t1['ratio']:.2f} ({b4_rat_range})",
            "G_real_dBi": f"{b4_t1['ff_f1']['realized_gain_broadside_dBi']:.2f} / {b4_t1['ff_f2']['realized_gain_broadside_dBi']:.2f}",
            "eta_rad_pct": f"{b4_t1['ff_f1']['rad_efficiency_pct']:.1f} / {b4_t1['ff_f2']['rad_efficiency_pct']:.1f}",
            "eta_tot_pct": f"{b4_t1['ff_f1']['tot_efficiency_pct']:.1f} / {b4_t1['ff_f2']['tot_efficiency_pct']:.1f}",
            "FB_dB": f"{b4_t1['ff_f1']['fb_ratio_dB']:.1f} / {b4_t1['ff_f2']['fb_ratio_dB']:.1f}",
            "Xpol_E_dB": f"{b4_t1['ff_f1']['xpol_E_rel_dB']:.1f} / {b4_t1['ff_f2']['xpol_E_rel_dB']:.1f}",
            "Xpol_H_dB": f"{b4_t1['ff_f1']['xpol_H_rel_dB']:.1f} / {b4_t1['ff_f2']['xpol_H_rel_dB']:.1f}",
            "Primary_Tradeoff": "Deep inset adds +60j Ohm @ f1, capping |S11(f1)| at -6.2 dB",
        },
        {
            "Design": f"B4_varactor_T2_parasitic (C={b4_cmid:.2f}pF)",
            "Feed_Type": "Inset TML",
            "Technique": f"Cap Slot Co-Sim R={b4_t2['R_s_ohm']}Ω, L={b4_t2['L_p_nH']}nH",
            "Freq_GHz": f"{b4_t2['f1_ghz']:.3f} / {b4_t2['f2_ghz']:.3f}",
            "S11_min_dB": f"{b4_t2['s11_f1_db']:.1f} / {b4_t2['s11_f2_db']:.1f}",
            "BW_10dB_MHz": f"{b4_t2['bw1_mhz']:.1f} / {b4_t2['bw2_mhz']:.1f}",
            "BW_10dB_pct": f"{100*b4_t2['bw1_mhz']/(b4_t2['f1_ghz']*1e3):.2f} / {100*b4_t2['bw2_mhz']/(b4_t2['f2_ghz']*1e3):.2f}",
            "BW_Factor_vs_Ref": round(b4_t2["bw2_mhz"] / b0_bw, 2),
            "Freq_Shift_pct": round(100.0 * (b4_t2["f1_ghz"] - b0_f0) / b0_f0, 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b4_t2["f1_ghz"] / b0_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": f"{b4_t2['ratio']:.2f}",
            "G_real_dBi": f"{b4_t2['ff_f1']['realized_gain_broadside_dBi']:.2f} / {b4_t2['ff_f2']['realized_gain_broadside_dBi']:.2f}",
            "eta_rad_pct": f"{b4_t2['ff_f1']['rad_efficiency_pct']:.1f} / {b4_t2['ff_f2']['rad_efficiency_pct']:.1f}",
            "eta_tot_pct": f"{b4_t2['ff_f1']['tot_efficiency_pct']:.1f} / {b4_t2['ff_f2']['tot_efficiency_pct']:.1f}",
            "FB_dB": f"{b4_t2['ff_f1']['fb_ratio_dB']:.1f} / {b4_t2['ff_f2']['fb_ratio_dB']:.1f}",
            "Xpol_E_dB": f"{b4_t2['ff_f1']['xpol_E_rel_dB']:.1f} / {b4_t2['ff_f2']['xpol_E_rel_dB']:.1f}",
            "Xpol_H_dB": f"{b4_t2['ff_f1']['xpol_H_rel_dB']:.1f} / {b4_t2['ff_f2']['xpol_H_rel_dB']:.1f}",
            "Primary_Tradeoff": "Varactor I²R loss cuts f2 eta_rad 91%->50% (-2.1 dB gain)",
        },
        # --- Complementary Coaxial-Probe-Fed Suite ---
        {
            "Design": "B0_base_probe",
            "Feed_Type": "Coax Probe",
            "Technique": f"Reference Coax-Probe Patch (y_p={b0p['y_p_mm']:.2f} mm)",
            "Freq_GHz": round(b0p_f0, 4),
            "S11_min_dB": b0p["f0"]["s11_min_db"],
            "BW_10dB_MHz": b0p_bw,
            "BW_10dB_pct": b0p["f0"]["bw_10db_pct"],
            "BW_Factor_vs_Ref": 1.00,
            "Freq_Shift_pct": round(100.0 * (b0p_f0 - b0_f0) / b0_f0, 2),
            "Equiv_Area_Mini_pct": 0.0,
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": "",
            "G_real_dBi": round(float(b0p_ff["realized_gain_broadside_dBi"]), 2),
            "eta_rad_pct": round(float(b0p_ff["rad_efficiency_pct"]), 1),
            "eta_tot_pct": round(float(b0p_ff["tot_efficiency_pct"]), 1),
            "FB_dB": round(float(b0p_ff["fb_ratio_dB"]), 2),
            "Xpol_E_dB": round(float(b0p_ff["xpol_E_rel_dB"]), 1),
            "Xpol_H_dB": round(float(b0p_ff["xpol_H_rel_dB"]), 1),
            "Primary_Tradeoff": "Identical BW/gain control vs. B0_base (y_p=-6.70 mm hits -50.7 dB)",
        },
        {
            "Design": "B1_slot_bw_probe",
            "Feed_Type": "Coax Probe",
            "Technique": "RA + Modified U-Slot, Coax Probe (Sze 2000)",
            "Freq_GHz": round(b1p_fc, 4),
            "S11_min_dB": b1p_bb["s11_min_db"],
            "BW_10dB_MHz": b1p_bb["bw_mhz"],
            "BW_10dB_pct": b1p_bb["bw_pct"],
            "BW_Factor_vs_Ref": b1p["bw_enhancement_factor"],
            "Freq_Shift_pct": round(100.0 * (b1p_fc - b0p_f0) / b0p_f0, 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b1p_fc / b0p_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": "",
            "G_real_dBi": round(float(b1p["peak_realized_gain_dBi"]), 2),
            "eta_rad_pct": round(float(b1p_ff_c["rad_efficiency_pct"]), 1),
            "eta_tot_pct": round(float(b1p_ff_c["tot_efficiency_pct"]), 1),
            "FB_dB": round(float(b1p_ff_c["fb_ratio_dB"]), 2),
            "Xpol_E_dB": round(float(b1p_ff_c["xpol_E_rel_dB"]), 1),
            "Xpol_H_dB": round(float(b1p_ff_c["xpol_H_rel_dB"]), 1),
            "Primary_Tradeoff": f"Eliminates inset +88j Ohm; BW jumps 0.85x-> {b1p['bw_enhancement_factor']:.2f}x ({b1p_bb['bw_mhz']:.1f} MHz); thin RT5880 caps merge",
        },
        {
            "Design": f"B4_varactor_probe_T1_ideal (C={b4p_cmid:.2f}pF)",
            "Feed_Type": "Coax Probe",
            "Technique": f"Cap-Loaded Slot Coax Probe Ideal (w_s={b4p['locked_w_s_mm']:.0f} mm)",
            "Freq_GHz": f"{b4p_t1['f1_ghz']:.3f} / {b4p_t1['f2_ghz']:.3f}",
            "S11_min_dB": f"{b4p_t1['s11_f1_db']:.1f} / {b4p_t1['s11_f2_db']:.1f}",
            "BW_10dB_MHz": f"{b4p_t1['bw1_mhz']:.1f} / {b4p_t1['bw2_mhz']:.1f}",
            "BW_10dB_pct": f"{100*b4p_t1['bw1_mhz']/(b4p_t1['f1_ghz']*1e3):.2f} / {100*b4p_t1['bw2_mhz']/(b4p_t1['f2_ghz']*1e3):.2f}",
            "BW_Factor_vs_Ref": round(b4p_t1["bw2_mhz"] / b0p_bw, 2),
            "Freq_Shift_pct": round(100.0 * (b4p_t1["f1_ghz"] - b0p_f0) / b0p_f0, 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b4p_t1["f1_ghz"] / b0p_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": f"{b4p_t1['ratio']:.2f} ({b4p_rat_range})",
            "G_real_dBi": f"{b4p_t1['ff_f1']['realized_gain_broadside_dBi']:.2f} / {b4p_t1['ff_f2']['realized_gain_broadside_dBi']:.2f}",
            "eta_rad_pct": f"{b4p_t1['ff_f1']['rad_efficiency_pct']:.1f} / {b4p_t1['ff_f2']['rad_efficiency_pct']:.1f}",
            "eta_tot_pct": f"{b4p_t1['ff_f1']['tot_efficiency_pct']:.1f} / {b4p_t1['ff_f2']['tot_efficiency_pct']:.1f}",
            "FB_dB": f"{b4p_t1['ff_f1']['fb_ratio_dB']:.1f} / {b4p_t1['ff_f2']['fb_ratio_dB']:.1f}",
            "Xpol_E_dB": f"{b4p_t1['ff_f1']['xpol_E_rel_dB']:.1f} / {b4p_t1['ff_f2']['xpol_E_rel_dB']:.1f}",
            "Xpol_H_dB": f"{b4p_t1['ff_f1']['xpol_H_rel_dB']:.1f} / {b4p_t1['ff_f2']['xpol_H_rel_dB']:.1f}",
            "Primary_Tradeoff": "Wider tuning (1.47-1.89x); f2 @ 3.84 GHz nears TM20 (H X-pol -5.5 dB)",
        },
        {
            "Design": f"B4_varactor_probe_T2_parasitic (C={b4p_cmid:.2f}pF)",
            "Feed_Type": "Coax Probe",
            "Technique": f"Cap-Loaded Slot Probe R={b4p_t2['R_s_ohm']}Ω, L={b4p_t2['L_p_nH']}nH",
            "Freq_GHz": f"{b4p_t2['f1_ghz']:.3f} / {b4p_t2['f2_ghz']:.3f}",
            "S11_min_dB": f"{b4p_t2['s11_f1_db']:.1f} / {b4p_t2['s11_f2_db']:.1f}",
            "BW_10dB_MHz": f"{b4p_t2['bw1_mhz']:.1f} / {b4p_t2['bw2_mhz']:.1f}",
            "BW_10dB_pct": f"{100*b4p_t2['bw1_mhz']/(b4p_t2['f1_ghz']*1e3):.2f} / {100*b4p_t2['bw2_mhz']/(b4p_t2['f2_ghz']*1e3):.2f}",
            "BW_Factor_vs_Ref": round(b4p_t2["bw2_mhz"] / b0p_bw, 2),
            "Freq_Shift_pct": round(100.0 * (b4p_t2["f1_ghz"] - b0p_f0) / b0p_f0, 2),
            "Equiv_Area_Mini_pct": round(100.0 * (1.0 - (b4p_t2["f1_ghz"] / b0p_f0) ** 2), 1),
            "2f0_Prad_Supp_dB": "",
            "2f0_Epeak_Supp_dB": "",
            "Tuning_Ratio_f2_f1": f"{b4p_t2['ratio']:.2f}",
            "G_real_dBi": f"{b4p_t2['ff_f1']['realized_gain_broadside_dBi']:.2f} / {b4p_t2['ff_f2']['realized_gain_broadside_dBi']:.2f}",
            "eta_rad_pct": f"{b4p_t2['ff_f1']['rad_efficiency_pct']:.1f} / {b4p_t2['ff_f2']['rad_efficiency_pct']:.1f}",
            "eta_tot_pct": f"{b4p_t2['ff_f1']['tot_efficiency_pct']:.1f} / {b4p_t2['ff_f2']['tot_efficiency_pct']:.1f}",
            "FB_dB": f"{b4p_t2['ff_f1']['fb_ratio_dB']:.1f} / {b4p_t2['ff_f2']['fb_ratio_dB']:.1f}",
            "Xpol_E_dB": f"{b4p_t2['ff_f1']['xpol_E_rel_dB']:.1f} / {b4p_t2['ff_f2']['xpol_E_rel_dB']:.1f}",
            "Xpol_H_dB": f"{b4p_t2['ff_f1']['xpol_H_rel_dB']:.1f} / {b4p_t2['ff_f2']['xpol_H_rel_dB']:.1f}",
            "Primary_Tradeoff": "L_p shifts f2 away from TM20 (H X-pol -> -13.0 dB), but R_s cuts eta_rad to 56.9%",
        },
    ]

    df_out = pd.DataFrame(rows)
    csv_path = DATA_B / "master_comparison_summary.csv"
    df_out.to_csv(csv_path, index=False)
    print(f"Saved: {csv_path}")

    # Load S1P files for plotting
    fb0, sb0, _ = mp.read_touchstone(DATA_B / "B0_base" / "B0_base_sparam.s1p")
    fb1, sb1, _ = mp.read_touchstone(DATA_B / "B1_slot_bw" / "B1_slot_bw_sparam.s1p")
    fb2, sb2, _ = mp.read_touchstone(DATA_B / "B2_via_gap_mini" / "B2_via_gap_mini_sparam.s1p")
    fb3, sb3, _ = mp.read_touchstone(DATA_B / "B3_h_dgs" / "B3_h_dgs_sparam.s1p")
    c_tag = f"{b4_cmid:.2f}".replace(".", "p") + "pF"
    fb4_t1, sb4_t1, _ = mp.read_touchstone(DATA_B / "B4_varactor" / f"B4_cosim_tier1_ideal_{c_tag}.s1p")
    fb4_t2, sb4_t2, _ = mp.read_touchstone(DATA_B / "B4_varactor" / f"B4_cosim_tier2_parasitic_{c_tag}.s1p")

    fb0p, sb0p, _ = mp.read_touchstone(DATA_B / "B0_base" / "B0_base_probe_sparam.s1p")
    fb1p, sb1p, _ = mp.read_touchstone(DATA_B / "B1_slot_bw" / "B1_slot_bw_probe_sparam.s1p")
    cp_tag = f"{b4p_cmid:.2f}".replace(".", "p") + "pF"
    fb4p_t1, sb4p_t1, _ = mp.read_touchstone(DATA_B / "B4_varactor" / f"B4_probe_cosim_tier1_ideal_{cp_tag}.s1p")
    fb4p_t2, sb4p_t2, _ = mp.read_touchstone(DATA_B / "B4_varactor" / f"B4_probe_cosim_tier2_parasitic_{cp_tag}.s1p")

    # 1. 2x2 Progressive Comparison Grid: master_B0_to_B4_s11_comparison.png
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6), dpi=150)
    panels = [
        (axes[0, 0], fb1, sb1, "#1f77b4", f"B1 inset ({b1_bb['bw_mhz']:.1f} MHz, {b1['bw_enhancement_factor']:.2f}×)", (2.10, 2.80), "B0 vs. B1 — Bandwidth Enhancement (Sze 2000)"),
        (axes[0, 1], fb2, sb2, "#9467bd", f"B2_via_gap_mini (f₀={b2_f0:.3f} GHz, -{b2['freq_reduction_pct']:.1f}% freq)", (1.10, 2.65), "B0 vs. B2 — Slow-Wave Miniaturization (Nguyen-Huy 2026)"),
        (axes[1, 0], fb3, sb3, "#d62728", f"B3_h_dgs (2f₀ supp: {b3['comparison_vs_B0']['second_harmonic_Epeak_supp_dB']:.1f} dB E-peak)", (1.20, 6.00), "B0 vs. B3 — Harmonic Suppression (Sung 2003)"),
        (axes[1, 1], fb4_t1, sb4_t1, "#2ca02c", f"B4 T1 ideal (C={b4_cmid:.2f} pF: {b4_t1['f1_ghz']:.2f}/{b4_t1['f2_ghz']:.2f} GHz)", (1.20, 4.80), "B0 vs. B4 — Dual-Band Tunable (Khidre 2015)"),
    ]
    for ax, fx, sx, col, lbl, xlim, title in panels:
        ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#7f8c8d", linestyle="--", linewidth=1.6, label="B0_base (2.454 GHz)")
        ax.plot(fx / 1e9, mp.s_db(sx[:, 0, 0]), color=col, linewidth=2.0, label=lbl)
        if "B1" in title:
            ax.plot(fb1p / 1e9, mp.s_db(sb1p[:, 0, 0]), color="#0b5394", linestyle="-.", linewidth=1.6, label=f"B1 probe ({b1p_bb['bw_mhz']:.1f} MHz, {b1p['bw_enhancement_factor']:.2f}×)")
        if "B4" in title:
            ax.plot(fb4_t2 / 1e9, mp.s_db(sb4_t2[:, 0, 0]), color="#e67e22", linestyle="-.", linewidth=1.5, label="B4 T2 parasitic")
        ax.axhline(-10.0, color="#444", linestyle=":", linewidth=0.9)
        ax.set_xlim(*xlim)
        ax.set_ylim(-38, 0.5)
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel("|S11| (dB)")
        ax.set_title(title, fontsize=10.2, fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.6)
        ax.legend(fontsize=7.6, loc="lower right")
    fig.suptitle("Track B Progressive Comparison Against Unified B0_base (RT/duroid 5880, h = 1.575 mm)", fontsize=12.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG_B / "master_B0_to_B4_s11_comparison.png", bbox_inches="tight")
    plt.close(fig)

    # 2. Unified Overlay: master_B0_to_B4_s11_overlay.png
    fig, ax = plt.subplots(figsize=(11.0, 5.4), dpi=150)
    ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#333333", linestyle="--", linewidth=1.8, label="B0_base (Ref, 2.454 GHz)")
    ax.plot(fb1 / 1e9, mp.s_db(sb1[:, 0, 0]), color="#1f77b4", linewidth=2.0, label=f"B1_slot_bw inset ({b1_bb['bw_mhz']:.1f} MHz, {b1['bw_enhancement_factor']:.2f}×)")
    ax.plot(fb2 / 1e9, mp.s_db(sb2[:, 0, 0]), color="#9467bd", linewidth=2.0, label=f"B2_via_gap_mini ({b2_f0:.3f} GHz, -{b2['freq_reduction_pct']:.1f}%)")
    ax.plot(fb3 / 1e9, mp.s_db(sb3[:, 0, 0]), color="#d62728", linewidth=1.8, alpha=0.9, label="B3_h_dgs (2f₀ flattened)")
    ax.plot(fb4_t1 / 1e9, mp.s_db(sb4_t1[:, 0, 0]), color="#2ca02c", linewidth=1.8, alpha=0.9, label=f"B4_varactor T1 (C={b4_cmid:.2f} pF)")
    ax.axhline(-10.0, color="#444", linestyle=":", linewidth=1.0, label="-10 dB threshold")
    ax.set_xlim(1.20, 6.00)
    ax.set_ylim(-38, 0.5)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_title("Track B Unified |S11| Overlay: B0_base vs. All Four Loading Techniques (B1–B4)", fontsize=11.8, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8.2, loc="lower right", ncol=2)
    plt.tight_layout()
    fig.savefig(FIG_B / "master_B0_to_B4_s11_overlay.png", bbox_inches="tight")
    plt.close(fig)

    # 3. Normalized Pattern Overlay: master_B0_to_B4_patterns_overlay.png
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.6), subplot_kw={"projection": "polar"}, dpi=150)
    pat_specs = [
        ("B0_base (2.45 GHz)", b0_ff, "#333333", "--", 1.8),
        (f"B1_slot_bw ({b1_ff_c['freq_ghz']:.2f} GHz)", b1_ff_c, "#1f77b4", "-", 1.8),
        (f"B2_via_gap ({b2_ff['freq_ghz']:.2f} GHz)", b2_ff, "#9467bd", "-", 1.8),
        (f"B3_h_dgs ({b3_ff['freq_ghz']:.2f} GHz)", b3_ff, "#d62728", "-.", 1.6),
        (f"B4 f₁ ({b4_t1['ff_f1']['freq_ghz']:.2f} GHz)", b4_t1["ff_f1"], "#2ca02c", ":", 1.8),
        (f"B4 f₂ ({b4_t1['ff_f2']['freq_ghz']:.2f} GHz)", b4_t1["ff_f2"], "#e67e22", "-", 1.4),
    ]
    for c, (ck, pl) in enumerate([("E_csv", "E-plane (y–z, φ = 90°) — Normalized Co-pol"), ("H_csv", "H-plane (x–z, φ = 0°) — Normalized Co-pol")]):
        ax = axes[c]
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        for lbl, info, col, ls, lw in pat_specs:
            dfp = pd.read_csv(info[ck])
            co = dfp["gain_copol_dBi"].to_numpy()
            co_n = co - np.max(co)
            ax.plot(np.deg2rad(dfp["theta_deg"]), np.maximum(co_n, -35.0), color=col, linestyle=ls, linewidth=lw, label=lbl)
        ax.set_rlim(-35, 2)
        ax.set_yticks([-30, -20, -10, 0])
        ax.set_title(pl, fontsize=10.3, fontweight="bold", pad=12)
        if c == 1:
            ax.legend(loc="center left", bbox_to_anchor=(1.12, 0.5), fontsize=8.0)
    fig.suptitle("Track B Normalized Radiation Pattern Overlay: Broadside TM₀₁ Preservation (dB)", fontsize=12.0, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG_B / "master_B0_to_B4_patterns_overlay.png", bbox_inches="tight")
    plt.close(fig)

    # 4. Multi-panel KPI & Trade-off Summary: master_B0_to_B4_kpi_summary.png
    labels = ["B0\nBase", "B1\nInset", "B1\nProbe", "B2\nVia+Gap", "B3\nH-DGS", "B4 T1\nf₁ / f₂", "B4 T2\nf₁ / f₂"]
    colors = ["#555555", "#5dade2", "#1f77b4", "#9467bd", "#d62728", "#2ca02c", "#e67e22"]
    x = np.arange(len(labels))

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4), dpi=150)

    # Panel A: Realized Gain (broadside, dBi)
    gains = [
        float(b0_ff["realized_gain_broadside_dBi"]),
        float(b1["peak_realized_gain_dBi"]),
        float(b1p["peak_realized_gain_dBi"]),
        float(b2_ff["realized_gain_broadside_dBi"]),
        float(b3_ff["realized_gain_broadside_dBi"]),
        float(b4_t1["ff_f1"]["realized_gain_broadside_dBi"]),
        float(b4_t2["ff_f1"]["realized_gain_broadside_dBi"]),
    ]
    gains_f2 = [np.nan, np.nan, np.nan, np.nan, np.nan, float(b4_t1["ff_f2"]["realized_gain_broadside_dBi"]), float(b4_t2["ff_f2"]["realized_gain_broadside_dBi"])]
    ax = axes[0, 0]
    w = 0.36
    bars1 = ax.bar(x - np.where(np.isnan(gains_f2), 0.0, w / 2), gains, width=np.where(np.isnan(gains_f2), 0.56, w), color=colors, edgecolor="black", linewidth=0.5, label="f₀ / f₁")
    for idx in [5, 6]:
        ax.bar(x[idx] + w / 2, gains_f2[idx], width=w, color=colors[idx], alpha=0.55, hatch="//", edgecolor="black", linewidth=0.5, label="f₂" if idx == 5 else None)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.1)
    ax.set_ylabel("Realized Gain (dBi)")
    ax.set_title("Broadside Realized Gain (Fixed B2 Exact Match: 6.04 dBi)", fontsize=9.8, fontweight="bold")
    ax.set_ylim(0, 9.6)
    ax.grid(axis="y", linestyle=":", alpha=0.6)
    for b in bars1:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.14, f"{b.get_height():.2f}", ha="center", va="bottom", fontsize=7.2)
    for idx in [5, 6]:
        ax.text(x[idx] + w / 2, gains_f2[idx] + 0.14, f"{gains_f2[idx]:.2f}", ha="center", va="bottom", fontsize=7.2)
    ax.legend(fontsize=7.8, loc="upper right")

    # Panel B: Radiation Efficiency (%)
    etas = [
        float(b0_ff["rad_efficiency_pct"]),
        float(b1_ff_c["rad_efficiency_pct"]),
        float(b1p_ff_c["rad_efficiency_pct"]),
        float(b2_ff["rad_efficiency_pct"]),
        float(b3_ff["rad_efficiency_pct"]),
        float(b4_t1["ff_f1"]["rad_efficiency_pct"]),
        float(b4_t2["ff_f1"]["rad_efficiency_pct"]),
    ]
    etas_f2 = [np.nan, np.nan, np.nan, np.nan, np.nan, float(b4_t1["ff_f2"]["rad_efficiency_pct"]), float(b4_t2["ff_f2"]["rad_efficiency_pct"])]
    ax = axes[0, 1]
    b_e = ax.bar(x - np.where(np.isnan(etas_f2), 0.0, w / 2), etas, width=np.where(np.isnan(etas_f2), 0.56, w), color=colors, edgecolor="black", linewidth=0.5, label="f₀ / f₁")
    for idx in [5, 6]:
        ax.bar(x[idx] + w / 2, etas_f2[idx], width=w, color=colors[idx], alpha=0.55, hatch="//", edgecolor="black", linewidth=0.5, label="f₂" if idx == 5 else None)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.1)
    ax.set_ylabel("Radiation Efficiency η_rad (%)")
    ax.set_title("Radiation Efficiency (B2=83%, B4 T2 f₂ I²R Drop=50%)", fontsize=9.8, fontweight="bold")
    ax.set_ylim(0, 108)
    ax.grid(axis="y", linestyle=":", alpha=0.6)
    for b in b_e:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.5, f"{b.get_height():.0f}%", ha="center", va="bottom", fontsize=7.3)
    for idx in [5, 6]:
        ax.text(x[idx] + w / 2, etas_f2[idx] + 1.5, f"{etas_f2[idx]:.0f}%", ha="center", va="bottom", fontsize=7.3)
    ax.legend(fontsize=7.8, loc="lower left")

    # Panel C: -10 dB Bandwidth (MHz)
    bws = [
        b0_bw,
        float(b1_bb["bw_mhz"]),
        float(b1p_bb["bw_mhz"]),
        float(b2["f0"]["bw_10db_mhz"]),
        float(b3["f0"]["bw_10db_mhz"]),
        float(b4_t1["bw1_mhz"]),
        float(b4_t2["bw1_mhz"]),
    ]
    bws_f2 = [np.nan, np.nan, np.nan, np.nan, np.nan, float(b4_t1["bw2_mhz"]), float(b4_t2["bw2_mhz"])]
    ax = axes[1, 0]
    b_w = ax.bar(x - np.where(np.isnan(bws_f2), 0.0, w / 2), bws, width=np.where(np.isnan(bws_f2), 0.56, w), color=colors, edgecolor="black", linewidth=0.5, label="f₀ / f₁")
    for idx in [5, 6]:
        ax.bar(x[idx] + w / 2, bws_f2[idx], width=w, color=colors[idx], alpha=0.55, hatch="//", edgecolor="black", linewidth=0.5, label="f₂" if idx == 5 else None)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.1)
    ax.set_ylabel("-10 dB Bandwidth (MHz)")
    ax.set_title("Impedance Bandwidth (B1 Inset vs. Probe & B2 Narrowing)", fontsize=9.8, fontweight="bold")
    ax.grid(axis="y", linestyle=":", alpha=0.6)
    ymax_bw = max(max(bws), max([v for v in bws_f2 if not np.isnan(v)], default=0.0))
    ax.set_ylim(0, ymax_bw * 1.24)
    for b in b_w:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + ymax_bw * 0.02, f"{b.get_height():.1f}", ha="center", va="bottom", fontsize=7.3)
    for idx in [5, 6]:
        ax.text(x[idx] + w / 2, bws_f2[idx] + ymax_bw * 0.02, f"{bws_f2[idx]:.1f}", ha="center", va="bottom", fontsize=7.3)
    ax.legend(fontsize=7.8, loc="upper left")

    # Panel D: Headline Primary Advantage of Each Technique (showing both Inset & Probe for B1/B4!)
    ax = axes[1, 1]
    adv_labels = ["B1 BW\nInset / Probe\n(× Ref)", "B2 Area\nMini\n(%)", "B3 2f₀\nE-Peak\n(dB)", "B4 f₂/f₁\nInset / Probe\n(×)"]
    targets = [2.0, 44.0, 15.0, 1.45]
    xb = np.arange(4)
    wb = 0.34
    # Plot Inset / single bars
    v_b1_in, v_b1_pr = float(b1["bw_enhancement_factor"]), float(b1p["bw_enhancement_factor"])
    v_b2 = float(b2["equiv_area_miniaturization_pct"])
    v_b3 = float(b3["comparison_vs_B0"]["second_harmonic_Epeak_supp_dB"])
    v_b4_in, v_b4_pr = float(b4["region1_ratio_f2_f1"]["max"]), float(b4p["region1_ratio_f2_f1"]["max"])

    ax.bar(xb[0] - wb / 2, 100 * v_b1_in / targets[0], width=wb, color="#5dade2", edgecolor="black", lw=0.5, label="Inset TML")
    ax.bar(xb[0] + wb / 2, 100 * v_b1_pr / targets[0], width=wb, color="#1f77b4", edgecolor="black", lw=0.5, label="Coax Probe")
    ax.bar(xb[1], 100 * v_b2 / targets[1], width=0.54, color="#9467bd", edgecolor="black", lw=0.5)
    ax.bar(xb[2], 100 * v_b3 / targets[2], width=0.54, color="#d62728", edgecolor="black", lw=0.5)
    ax.bar(xb[3] - wb / 2, 100 * v_b4_in / targets[3], width=wb, color="#82e0aa", edgecolor="black", lw=0.5)
    ax.bar(xb[3] + wb / 2, 100 * v_b4_pr / targets[3], width=wb, color="#2ca02c", edgecolor="black", lw=0.5)

    ann = [
        (xb[0] - wb / 2, 100 * v_b1_in / targets[0], f"{v_b1_in:.2f}×"),
        (xb[0] + wb / 2, 100 * v_b1_pr / targets[0], f"{v_b1_pr:.2f}×"),
        (xb[1], 100 * v_b2 / targets[1], f"{v_b2:.1f}%"),
        (xb[2], 100 * v_b3 / targets[2], f"{v_b3:.1f} dB"),
        (xb[3] - wb / 2, 100 * v_b4_in / targets[3], f"{v_b4_in:.2f}×"),
        (xb[3] + wb / 2, 100 * v_b4_pr / targets[3], f"{v_b4_pr:.2f}×"),
    ]
    max_nv = max(a[1] for a in ann)
    for xx, yy, txt in ann:
        ax.text(xx, yy + 2.5, txt, ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax.axhline(100.0, color="#333", linestyle="--", linewidth=1.1, label="Project Target (100%)")
    ax.set_xticks(xb); ax.set_xticklabels(adv_labels, fontsize=8.2)
    ax.set_ylabel("% of Project Target Achieved")
    ax.set_title("Primary Benefit vs. Target (Inset & Probe Highlighted)", fontsize=9.8, fontweight="bold")
    ax.set_ylim(0, max_nv * 1.26)
    ax.grid(axis="y", linestyle=":", alpha=0.6)
    ax.legend(fontsize=7.6, loc="upper left")

    fig.suptitle("Track B Master KPI & Engineering Trade-Off Summary (Inset & Coax-Probe Comparison)", fontsize=12.6, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG_B / "master_B0_to_B4_kpi_summary.png", bbox_inches="tight")
    plt.close(fig)

    # 5. NEW Dedicated 2-Panel Side-by-Side Feed Comparison: B_inset_vs_probe_comparison.png
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=150)

    # Left: B1 Inset vs B1 Probe vs B0
    ax = axes[0]
    ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#888888", ls="--", lw=1.4, label=f"B0 Inset ({b0_bw:.1f} MHz)")
    ax.plot(fb0p / 1e9, mp.s_db(sb0p[:, 0, 0]), color="#333333", ls=":", lw=1.6, label=f"B0 Probe ({b0p_bw:.1f} MHz)")
    ax.plot(fb1 / 1e9, mp.s_db(sb1[:, 0, 0]), color="#e67e22", lw=2.0, label=f"B1 Inset ({b1_bb['bw_mhz']:.1f} MHz = {b1['bw_enhancement_factor']:.2f}×)")
    ax.plot(fb1p / 1e9, mp.s_db(sb1p[:, 0, 0]), color="#1f77b4", lw=2.2, label=f"B1 Probe ({b1p_bb['bw_mhz']:.1f} MHz = {b1p['bw_enhancement_factor']:.2f}×)")
    ax.axhline(-10.0, color="#444", ls=":", lw=0.9)
    if b1p_bb["f_low_ghz"] and b1p_bb["f_high_ghz"]:
        ax.axvspan(b1p_bb["f_low_ghz"], b1p_bb["f_high_ghz"], color="#1f77b4", alpha=0.10)
    ax.annotate("Inset gap adds\n+60..+88j Ω\non Mode 2\n(saddle −2.1 dB)", xy=(2.45, -2.1), xytext=(2.49, -18.5),
                fontsize=7.6, color="#b9770e", ha="left", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#e67e22", lw=1.2))
    ax.set_xlim(2.15, 2.70)
    ax.set_ylim(-36, 0.5)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_title("B1 (Sze 2000 Slot-Loaded): Inset TML vs. Coax Probe", fontsize=10.5, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.8, loc="lower left")

    # Right: B4 Inset vs B4 Probe vs B0 (at C = 0.60 pF)
    ax = axes[1]
    ax.plot(fb0 / 1e9, mp.s_db(sb0[:, 0, 0]), color="#888888", ls="--", lw=1.4, label="B0 Inset (2.454 GHz)")
    ax.plot(fb4_t1 / 1e9, mp.s_db(sb4_t1[:, 0, 0]), color="#e67e22", lw=2.0, label=f"B4 Inset T1 (C={b4_cmid:.2f} pF: f₂/f₁={b4_t1['ratio']:.2f}×)")
    ax.plot(fb4p_t1 / 1e9, mp.s_db(sb4p_t1[:, 0, 0]), color="#2ca02c", lw=2.1, label=f"B4 Probe T1 (C={b4p_cmid:.2f} pF: f₂/f₁={b4p_t1['ratio']:.2f}×)")
    ax.plot(fb4p_t2 / 1e9, mp.s_db(sb4p_t2[:, 0, 0]), color="#145a32", ls="-.", lw=1.4, label=f"B4 Probe T2 (R=1.2Ω, L=0.45nH)")
    ax.axhline(-10.0, color="#444", ls=":", lw=0.9)
    ax.annotate("Inset: +60j Ω\nProbe: −76j Ω\n(R_in > 50 Ω @ f₁)", xy=(2.10, -5.3), xytext=(1.32, -16.5),
                fontsize=7.6, color="#1e8449", ha="left", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.2))
    ax.set_xlim(1.20, 4.80)
    ax.set_ylim(-36, 0.5)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("|S11| (dB)")
    ax.set_title("B4 (Khidre 2015 Varactor Slot): Inset TML vs. Coax Probe", fontsize=10.5, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.7, loc="lower right")

    fig.suptitle("Controlled Feed-Architecture Study: Effect of Series Feed Reactance on Multi-Mode Loaded Patches", fontsize=12.0, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG_B / "B_inset_vs_probe_comparison.png", bbox_inches="tight")
    plt.close(fig)

    print("All 5 master figures generated cleanly in figures/track_b/.")


if __name__ == "__main__":
    main()
