"""Export Track A Master Validation Table (A1–A4) to CSV.

Reads A1_metrics.json, A2_metrics.json, A3_metrics.json, and A4_metrics.json
and writes data/track_a/track_a_validation_summary.csv.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(r"g:\uni\MicroWave and antena\project")
OUT_CSV = ROOT / "data" / "track_a" / "track_a_validation_summary.csv"

COLS = [
    "paper_id",
    "paper_ref",
    "loading_mechanism",
    "variant_note",
    "paper_f0_ghz",
    "base_f0_ghz",
    "base_s11_db",
    "base_bw_mhz",
    "base_gain_dBi",
    "loaded_f0_ghz",
    "loaded_s11_db",
    "loaded_bw_mhz",
    "loaded_gain_dBi",
    "loaded_eta_rad_pct",
    "loaded_xpol_E_dB",
    "loaded_xpol_H_dB",
    "key_kpi_achieved",
    "paper_target_kpi",
]


def load(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def main() -> None:
    a1 = load("data/track_a/A1_Sung2003/A1_metrics.json")
    a2 = load("data/track_a/A2_Khidre2015/A2_metrics.json")
    a3 = load("data/track_a/A3_Sze2000/A3_metrics.json")
    a4 = load("data/track_a/A4_NguyenHuy2026/A4_metrics.json")

    rows: list[dict] = []

    # A1 — exact paper (L_I = 18.0 mm)
    a1b = a1["A1_base"]
    a1d = a1["A1_dgs"]
    a1c = a1["comparison"]
    rows.append({
        "paper_id": "A1",
        "paper_ref": "Sung, Kim, & Kim (IEEE AWPL, 2003)",
        "loading_mechanism": "H-shaped DGS (harmonic suppression)",
        "variant_note": "Exact paper L_I=18.0 mm",
        "paper_f0_ghz": "1.820",
        "base_f0_ghz": round(a1b["f0"]["f0_ghz"], 4),
        "base_s11_db": round(a1b["f0"]["s11_min_db"], 2),
        "base_bw_mhz": round(a1b["f0"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(a1b["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": round(a1d["f0"]["f0_ghz"], 4),
        "loaded_s11_db": round(a1d["f0"]["s11_min_db"], 2),
        "loaded_bw_mhz": round(a1d["f0"]["bw_10db_mhz"], 2),
        "loaded_gain_dBi": round(a1d["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_eta_rad_pct": round(a1d["ff_f0"]["rad_efficiency_pct"], 1),
        "loaded_xpol_E_dB": round(a1d["ff_f0"]["xpol_E_rel_dB"], 1),
        "loaded_xpol_H_dB": round(a1d["ff_f0"]["xpol_H_rel_dB"], 1),
        "key_kpi_achieved": f"2f0 P_rad supp={a1c['second_harmonic_rad_power_suppression_dB']:.2f} dB; ΔG={a1c['gain_drop_f0_dB']:.3f} dB",
        "paper_target_kpi": ">20 dB 2f0 suppression; G~4.9 vs 4.8 dBi",
    })

    # A1 — matched inset (L_I = 15.0 mm)
    m1 = a1["matched_inset_variant"]
    m1b = m1["A1_base_matched"]
    m1d = m1["A1_dgs_matched"]
    m1c = m1["comparison"]
    rows.append({
        "paper_id": "A1_matched",
        "paper_ref": "Sung, Kim, & Kim (IEEE AWPL, 2003)",
        "loading_mechanism": "H-shaped DGS (harmonic suppression)",
        "variant_note": f"Matched inset L_I={m1['L_I_matched_mm']:.2f} mm (stitched f0)",
        "paper_f0_ghz": "1.820",
        "base_f0_ghz": round(m1b["f0_narrow_stitched"]["f0_ghz"], 4),
        "base_s11_db": round(m1b["f0_narrow_stitched"]["s11_min_db"], 2),
        "base_bw_mhz": round(m1b["f0_narrow_stitched"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(m1b["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": round(m1d["f0_narrow_stitched"]["f0_ghz"], 4),
        "loaded_s11_db": round(m1d["f0_narrow_stitched"]["s11_min_db"], 2),
        "loaded_bw_mhz": round(m1d["f0_narrow_stitched"]["bw_10db_mhz"], 2),
        "loaded_gain_dBi": round(m1d["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_eta_rad_pct": round(m1d["ff_f0"]["rad_efficiency_pct"], 1),
        "loaded_xpol_E_dB": round(m1d["ff_f0"]["xpol_E_rel_dB"], 1),
        "loaded_xpol_H_dB": round(m1d["ff_f0"]["xpol_H_rel_dB"], 1),
        "key_kpi_achieved": f"2f0 P_rad supp={m1c['second_harmonic_rad_power_suppression_dB']:.2f} dB, E-peak={m1c['second_harmonic_Epeak_gain_suppression_dB']:.2f} dB, Jsurf_p98={m1['surface_currents_2f0']['patch_body_p98_ratio_dB']:.2f} dB",
        "paper_target_kpi": ">20 dB 2f0 suppression; ΔG<0.5 dB",
    })

    # A2 — Tier 1 (ideal C=0.50 pF) & Tier 2 (parasitic R_s, L_p)
    a2b = a2["A2_base"]
    t1 = a2["C0p50pF_tier1_ideal"]
    t2 = a2["C0p50pF_tier2_parasitic"]
    r1 = a2["region1_ratio_f2_f1"]
    rows.append({
        "paper_id": "A2_T1",
        "paper_ref": "Khidre, Yang, & Elsherbeni (IEEE TAP, 2015)",
        "loading_mechanism": "Capacitor-loaded slot (dual-band tunable)",
        "variant_note": "Tier 1 ideal C=0.50 pF (x_p=-3.0 mm)",
        "paper_f0_ghz": "2.275 / 3.950",
        "base_f0_ghz": round(a2b["f0"]["f0_ghz"], 4),
        "base_s11_db": round(a2b["f0"]["s11_min_db"], 2),
        "base_bw_mhz": round(a2b["f0"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(a2b["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": f"{t1['f1_ghz']:.3f} / {t1['f2_ghz']:.3f}",
        "loaded_s11_db": f"{t1['s11_f1_db']:.2f} / {t1['s11_f2_db']:.2f}",
        "loaded_bw_mhz": f"{t1['bw1_mhz']:.1f} / {t1['bw2_mhz']:.1f}",
        "loaded_gain_dBi": f"{t1['ff_f1']['realized_gain_broadside_dBi']:.2f} / {t1['ff_f2']['realized_gain_broadside_dBi']:.2f}",
        "loaded_eta_rad_pct": f"{t1['ff_f1']['rad_efficiency_pct']:.1f} / {t1['ff_f2']['rad_efficiency_pct']:.1f}",
        "loaded_xpol_E_dB": f"{t1['ff_f1']['xpol_E_rel_dB']:.1f} / {t1['ff_f2']['xpol_E_rel_dB']:.1f}",
        "loaded_xpol_H_dB": f"{t1['ff_f1']['xpol_H_rel_dB']:.1f} / {t1['ff_f2']['xpol_H_rel_dB']:.1f}",
        "key_kpi_achieved": f"f2/f1={r1['min']:.3f}-{r1['max']:.3f}; f1/f2 err=+0.04%/-0.61%",
        "paper_target_kpi": "f2/f1=1.45-1.93; G~7/5 dBi",
    })
    rows.append({
        "paper_id": "A2_T2",
        "paper_ref": "Khidre, Yang, & Elsherbeni (IEEE TAP, 2015)",
        "loading_mechanism": "Capacitor-loaded slot (dual-band tunable)",
        "variant_note": f"Tier 2 parasitic C=0.50 pF (Rs={t2.get('Rs_ohm',1.2)} Ω, Lp={t2.get('Lp_nH',0.45)} nH)",
        "paper_f0_ghz": "2.275 / 3.950",
        "base_f0_ghz": round(a2b["f0"]["f0_ghz"], 4),
        "base_s11_db": round(a2b["f0"]["s11_min_db"], 2),
        "base_bw_mhz": round(a2b["f0"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(a2b["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": f"{t2['f1_ghz']:.3f} / {t2['f2_ghz']:.3f}",
        "loaded_s11_db": f"{t2['s11_f1_db']:.2f} / {t2['s11_f2_db']:.2f}",
        "loaded_bw_mhz": f"{t2['bw1_mhz']:.1f} / {t2['bw2_mhz']:.1f}",
        "loaded_gain_dBi": f"{t2['ff_f1']['realized_gain_broadside_dBi']:.2f} / {t2['ff_f2']['realized_gain_broadside_dBi']:.2f}",
        "loaded_eta_rad_pct": f"{t2['ff_f1']['rad_efficiency_pct']:.1f} / {t2['ff_f2']['rad_efficiency_pct']:.1f}",
        "loaded_xpol_E_dB": f"{t2['ff_f1']['xpol_E_rel_dB']:.1f} / {t2['ff_f2']['xpol_E_rel_dB']:.1f}",
        "loaded_xpol_H_dB": f"{t2['ff_f1']['xpol_H_rel_dB']:.1f} / {t2['ff_f2']['xpol_H_rel_dB']:.1f}",
        "key_kpi_achieved": f"Exact I^2*R gain drop: {t2['ff_f1']['realized_gain_broadside_dBi']:.2f} / {t2['ff_f2']['realized_gain_broadside_dBi']:.2f} dBi",
        "paper_target_kpi": "G~7 dBi (f1) / ~5 dBi (f2)",
    })

    # A3 — merged dual-mode
    a3b = a3["A3_base"]
    a3s = a3["A3_slotted"]
    a3dm = a3s["dual_mode_and_bw"]
    rows.append({
        "paper_id": "A3",
        "paper_ref": "Sze & Wong (IEEE TAP, Aug. 2000, RO3003 Fig. 5)",
        "loading_mechanism": "Right-angle slots + modified U-slot (BW enhancement)",
        "variant_note": "Locked merged dual-mode (xR=16.50, x_p=-2.30, r_ap=1.10)",
        "paper_f0_ghz": "2.224 (2.197–2.250)",
        "base_f0_ghz": round(a3b["f0"]["f0_ghz"], 4),
        "base_s11_db": round(a3b["f0"]["s11_min_db"], 2),
        "base_bw_mhz": round(a3b["f0"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(a3b["ff_f0"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": f"{a3dm['f_tm10_ghz']:.3f} / {a3dm['f_tmdelta0_ghz']:.3f}",
        "loaded_s11_db": f"min {a3dm['best_band']['s11_min_db']:.2f} (saddle {a3dm['saddle_s11_db']:.2f})",
        "loaded_bw_mhz": round(a3dm["best_band"]["bw_mhz"], 2),
        "loaded_gain_dBi": f"peak {a3s['peak_realized_gain_dBi']:.2f}",
        "loaded_eta_rad_pct": f"{a3s['ff_TM10']['rad_efficiency_pct']:.1f}–{a3s['ff_TMdelta0']['rad_efficiency_pct']:.1f}",
        "loaded_xpol_E_dB": f"{a3s['ff_fc']['xpol_E_rel_dB']:.1f}",
        "loaded_xpol_H_dB": f"{a3s['ff_fc']['xpol_H_rel_dB']:.1f}",
        "key_kpi_achieved": f"BW={a3dm['best_band']['bw_mhz']:.2f} MHz ({a3dm['best_band']['bw_pct']:.2f}%), {a3s['bw_enhancement_factor']:.2f}x base",
        "paper_target_kpi": "BW=53 MHz (2.4%, 2.2x); peak G~5.3 dBi",
    })

    # A4 — exact paper & matched probe
    a4_1 = a4["evolution"]["ant1"]
    a4_4 = a4["evolution"]["ant4"]
    rows.append({
        "paper_id": "A4_exact",
        "paper_ref": "Nguyen-Huy et al. (PLOS One, Feb. 2026)",
        "loading_mechanism": "5-strip coupled gaps + 4 corner shorting vias",
        "variant_note": "Exact paper d=2.0 (Ant#1) / d=1.8 (Ant#4), h=1.52 mm",
        "paper_f0_ghz": "4.500",
        "base_f0_ghz": round(a4_1["f0"]["f0_ghz"], 4),
        "base_s11_db": round(a4_1["f0"]["s11_min_db"], 2),
        "base_bw_mhz": round(a4_1["f0"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(a4_1["ff"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": round(a4_4["f0"]["f0_ghz"], 4),
        "loaded_s11_db": round(a4_4["f0"]["s11_min_db"], 2),
        "loaded_bw_mhz": round(a4_4["f0"]["bw_10db_mhz"], 2),
        "loaded_gain_dBi": round(a4_4["ff"]["realized_gain_broadside_dBi"], 2),
        "loaded_eta_rad_pct": round(a4_4["ff"]["rad_efficiency_pct"], 1),
        "loaded_xpol_E_dB": round(a4_4["ff"]["xpol_E_rel_dB"], 1),
        "loaded_xpol_H_dB": round(a4_4["ff"]["xpol_H_rel_dB"], 1),
        "key_kpi_achieved": f"Δf=-{a4_4['freq_reduction_pct_vs_ant1']:.2f}% (area -{a4_4['area_miniaturization_pct_vs_ant1']:.1f}%), X-pol<-40.7 dB",
        "paper_target_kpi": "Δf=-40%; G~5.1 dBi; X-pol<-40 dB",
    })

    mv = a4["matched_variants"]
    m4b = mv["A4_ant1_base_matched"]
    m4l = mv["A4_ant4_final_matched"]
    rows.append({
        "paper_id": "A4_matched",
        "paper_ref": "Nguyen-Huy et al. (PLOS One, Feb. 2026)",
        "loading_mechanism": "5-strip coupled gaps + 4 corner shorting vias",
        "variant_note": f"Matched probe d={m4b['d_mm']:.2f} (Ant#1) / d={m4l['d_mm']:.2f} (Ant#4)",
        "paper_f0_ghz": "4.500",
        "base_f0_ghz": round(m4b["f0"]["f0_ghz"], 4),
        "base_s11_db": round(m4b["f0"]["s11_min_db"], 2),
        "base_bw_mhz": round(m4b["f0"]["bw_10db_mhz"], 2),
        "base_gain_dBi": round(m4b["ff"]["realized_gain_broadside_dBi"], 2),
        "loaded_f0_ghz": round(m4l["f0"]["f0_ghz"], 4),
        "loaded_s11_db": round(m4l["f0"]["s11_min_db"], 2),
        "loaded_bw_mhz": round(m4l["f0"]["bw_10db_mhz"], 2),
        "loaded_gain_dBi": round(m4l["ff"]["realized_gain_broadside_dBi"], 2),
        "loaded_eta_rad_pct": round(m4l["ff"]["rad_efficiency_pct"], 1),
        "loaded_xpol_E_dB": round(m4l["ff"]["xpol_E_rel_dB"], 1),
        "loaded_xpol_H_dB": round(m4l["ff"]["xpol_H_rel_dB"], 1),
        "key_kpi_achieved": f"Δf=-{m4l['freq_reduction_pct_vs_ant1_matched']:.2f}% (area -{m4l['area_miniaturization_pct_vs_ant1_matched']:.1f}%), BW={m4l['f0']['bw_10db_mhz']:.1f} MHz, G={m4l['ff']['realized_gain_broadside_dBi']:.2f} dBi",
        "paper_target_kpi": "Δf=-40%; BW=40-80 MHz; G~5.1 dBi; X-pol<-40 dB",
    })

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows -> {OUT_CSV}")


if __name__ == "__main__":
    main()
