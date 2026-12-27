<div dir="rtl" align="right">

# آنتن‌های پچ میکروستریپ بارگذاری‌شده — تحلیل تمام‌موج و مقایسه جامع در Keysight ADS 2027

**دانشگاه صنعتی امیرکبیر (پلی‌تکنیک تهران) — دانشکده مهندسی برق | درس ریزموج و آنتن**  
**دانشجو:** یاسین قاسمی (`40223423`) | **استاد درس:** جناب آقای دکتر ایاز قربانی | **تاریخ:** دی ۱۴۰۵

این مخزن شامل شبیه‌سازی تمام‌موج دو‌مسیره (**Track A**: اعتبارسنجی دقیق ۴ مقاله مرجع، **Track B**: مقایسه کاملاً هم‌سنج روی بیسلاین واحد `2.45 GHz` به همراه مطالعه کنترل‌شده تغذیه `Inset` در برابر `Coaxial Probe`)، کدهای خودکارسازی پایتون در `Keysight ADS 2027 (RFPro Momentum & hpeesofsim)`، داده‌های عددی، انیمیشن‌های جریان سطحی و مدارهای معادل برداری است.

**دسترسی سریع به مستندات فارسی:**
- 📄 [گزارش جامع فارسی (PDF، ۳۵ صفحه — XeLaTeX / xepersian)](report/Loaded_Patch_Antennas_Report_FA.pdf)
- 📊 [اسلایدهای ارائه فارسی (PowerPoint، ۱۸ اسلاید همراه با ۵ انیمیشن GIF و یادداشت ارائه‌دهنده)](presentation/Loaded_Patch_Antennas_Presentation_FA.pptx)

</div>

---

# Loaded Microstrip Patch Antennas: Full-Wave EM Validation & Unified Comparison in Keysight ADS 2027

![Keysight ADS 2027](https://img.shields.io/badge/Keysight_ADS-2027_RFPro_Momentum-0F2744?style=flat-square)
![EM-Circuit Co-Sim](https://img.shields.io/badge/Co--Simulation-hpeesofsim_%26_Schur-0D9488?style=flat-square)
![Python Automation](https://img.shields.io/badge/Automation-Python_3_%7C_python--pptx-2563EB?style=flat-square)
![Course Project](https://img.shields.io/badge/AUT-Microwave_%26_Antennas-D97706?style=flat-square)
![Status](https://img.shields.io/badge/Archive-Locked_%26_Validated-16A34A?style=flat-square)

**Author:** Yasin Qasemi (`40223423`)  
**Instructor / Supervisor:** Dr. Ayaz Ghorbani  
**Institution:** Department of Electrical Engineering, Amirkabir University of Technology (Tehran Polytechnic)  
**Course:** Microwave & Antennas — Winter 2026–2027 (Dey 1405)

---

## Table of Contents

1. [Project Overview & Two-Track Architecture](#1-project-overview--two-track-architecture)
2. [Theoretical Foundations & Equivalent Circuits](#2-theoretical-foundations--equivalent-circuits)
3. [Live Animated Physics Gallery](#3-live-animated-physics-gallery)
4. [Keysight ADS 2027 Headless Automation Methodology](#4-keysight-ads-2027-headless-automation-methodology)
5. [Track A — Published Paper Validation (`A1–A4`)](#5-track-a--published-paper-validation-a1a4)
6. [Track B — Unified `2.45 GHz` Comparison (`B0–B4`) & Feed Study](#6-track-b--unified-245-ghz-comparison-b0b4--feed-study)
7. [Engineering Trade-Offs & Application Selection Matrix](#7-engineering-trade-offs--application-selection-matrix)
8. [Repository Structure & Reproduction Guide](#8-repository-structure--reproduction-guide)
9. [References](#9-references)

---

## 1. Project Overview & Two-Track Architecture

Conventional rectangular microstrip patch antennas offer low profile, low cost, and easy planar integration, but suffer from four intrinsic limitations: narrow impedance bandwidth (`1%–2%`), half-wavelength resonant footprint (`λ_g / 2`), single-band fixed operation, and spurious higher-order harmonic radiation (`TM02`, `TM03`).

This project investigates **four canonical planar loading mechanisms** using a rigorous **two-track electromagnetic methodology** in **Keysight ADS 2027 (RFPro Momentum Microwave 2.5D EM & `hpeesofsim` EM-Circuit Co-Simulation)**:

| Track | Scope | Objective |
|---|---|---|
| **Track A (`A1–A4`)** | Exact reproduction of 4 IEEE / PLOS One papers using each paper's original substrate, ground size, and geometry (plus matched-feed companions where published feeds are over-inset) | Validate our headless ADS 2027 Momentum & EM-Circuit workflow against published HFSS / measured results |
| **Track B (`B0–B4`)** | Unified adaptation of all 4 loading concepts onto **one immutable `2.4538 GHz` baseline patch** (`B0_base`: `48.40 × 40.97 mm` on `RT/duroid 5880`, `h = 1.575 mm`, `90 × 90 mm` finite ground) | Deliver a fair, apple-to-apple comparison of performance gains **and** physical trade-offs |
| **Controlled Feed Study** | Complementary coaxial-probe-fed cells (`B0_base_probe`, `B1_slot_bw_probe`, `B4_varactor_probe`) on the exact locked `B0` outer footprint | Isolate the impact of inset microstrip series inductive reactance (`+60` to `+88j Ω`) on multi-mode loaded patches |

---

## 2. Theoretical Foundations & Equivalent Circuits

![Equivalent Circuits of All 4 Loading Mechanisms](figures/circuits/equivalent_circuits_4methods.png)

*Vector source: [`figures/circuits/equivalent_circuits_4methods.svg`](figures/circuits/equivalent_circuits_4methods.svg).*

### 2.1 Unloaded Rectangular Patch (Transmission-Line & Cavity Model)

$$W = \frac{c}{2 f_0}\sqrt{\frac{2}{\varepsilon_r + 1}}, \qquad \varepsilon_{\text{eff}} = \frac{\varepsilon_r + 1}{2} + \frac{\varepsilon_r - 1}{2}\left(1 + 12\frac{h}{W}\right)^{-1/2}$$

$$\Delta L = 0.412\,h\,\frac{(\varepsilon_{\text{eff}} + 0.3)(W/h + 0.264)}{(\varepsilon_{\text{eff}} - 0.258)(W/h + 0.8)}, \qquad L_{\text{eff}} = \frac{c}{2 f_0 \sqrt{\varepsilon_{\text{eff}}}}, \qquad L = L_{\text{eff}} - 2\Delta L$$

$$R_{\text{in}}(y_0) = R_{\text{in}}(0)\cos^2\!\left(\frac{\pi y_0}{L}\right)$$

### 2.2 Fundamental Miniaturization Bound (Chu–Harrington Limit)

$$Q_{\min} \approx \frac{1}{(ka)^3} + \frac{1}{ka}, \qquad k = \frac{2\pi}{\lambda_0}$$

Any electrically smaller radiator (such as `A4`/`B2` slow-wave loading) must pay a physical price in fractional bandwidth, radiation efficiency, or directivity/front-to-back ratio.

### 2.3 Method-Specific Models

- **H-Shaped DGS (`A1 / B3` — Sung et al., 2003):** Parallel bandstop tank etched in the finite ground plane beneath the `50 Ω` microstrip feed:
  $$f_{\text{stop}} = \frac{1}{2\pi\sqrt{L_{\text{dgs}} C_{\text{dgs}}}}$$
- **Varactor/Capacitor-Loaded Slot (`A2 / B4` — Khidre et al., 2015):** Wheeler incremental inductance model for the central slot (`L_s`) and coupling bridge (`L_c`):
  $$L_s = \frac{h\pi\mu_0}{4}\left(\frac{w' - \delta'}{w'}\right)^2, \qquad w' = \frac{h}{Z_W}\sqrt{\frac{\mu_0}{\varepsilon_0}}, \qquad \delta' = \frac{h}{Z_{W - W_s}}\sqrt{\frac{\mu_0}{\varepsilon_0}}, \qquad L_c = \frac{h\pi\mu_0}{4}$$
- **Slow-Wave Coupled Gaps + Shorting Vias (`A4 / B2` — Nguyen-Huy et al., 2026):** Inter-strip capacitance (`C_2, C_3`) locked in-phase by shunt corner vias (`L_via`) lowers phase velocity `v_p` and resonant frequency without increasing footprint `L`:
  $$v_p = \frac{1}{\sqrt{L'\,C'}}, \qquad \text{Equiv.\ Area Miniaturization} = 1 - \left(\frac{f_{\text{loaded}}}{f_{\text{base}}}\right)^2$$

### 2.4 EM–Circuit Co-Simulation (Schur Complement) & Far-Field Superposition

Given the 2-port Momentum scattering matrix `S(f)` across the feed (`Port 1`) and internal slot (`Port 2`) terminated with varactor impedance `Z_L(f)`:

$$Z_L(f) = R_s + j\omega L_p + \frac{1}{j\omega C}, \qquad \Gamma_L(f) = \frac{Z_L(f) - Z_0}{Z_L(f) + Z_0}$$

$$a_1 = 1, \qquad a_2(C, f) = \frac{\Gamma_L(f)\,S_{21}(f)}{1 - \Gamma_L(f)\,S_{22}(f)}, \qquad \vec{E}_{\text{loaded}}(\theta, \phi) = a_1 \vec{E}_1(\theta, \phi) + a_2 \vec{E}_2(\theta, \phi)$$

Normalized to incident Port-1 power (`0.5 |a_1|^2`), this analytical superposition matches both `hpeesofsim` circuit co-simulation and direct RFPro `SeriesRLC` simulations to **`0.00000 dB`**.

---

## 3. Live Animated Physics Gallery

All five seamless looping GIF animations are synthesized directly from cached **Momentum complex surface current fields (`proj.msh` / `proj.msf`)** over a full RF cycle $\vec{J}_{\text{inst}}(x,y,t) = \operatorname{Re}\{\vec{J}_{\text{complex}}(x,y)e^{j\omega t}\}$ (36 frames) or analytical Schur-complement tuning (60 frames).

| Animation | Mechanism & Visual Takeaway |
|---|---|
| ![H-DGS Harmonic Blocking Animation](figures/animations/anim_01_hdgs_2f0_blocking.gif) | **1. H-DGS Harmonic Blocking (`A1_matched` @ `3.797 GHz`):** Shared color scale. Left: `TM02` standing wave illuminates the entire unloaded patch. Right: `2f0` energy stops dead at the dashed H-DGS ground slot (`24.06 dB` `\|J_surf\|` drop, `19.70 dB` E-peak suppression). |
| ![Varactor Live Tuning Sweep Animation](figures/animations/anim_02_varactor_live_sweep.gif) | **2. Live Electronic Frequency Reconfigurability (`A2` — Khidre 2015):** Zero-re-run Schur sweep (`C = 0.31 → 0.74 → 0.31 pF`). `f1` stays anchored near `2.27 GHz` while `f2` glides smoothly across `3.4–4.5 GHz` (Tier 1 ideal vs. Tier 2 parasitic `R_s = 1.2 Ω, L_p = 0.45 nH`). |
| ![Varactor Dual-Mode Currents Animation](figures/animations/anim_03_varactor_f1_vs_f2_currents.gif) | **3. Dual-Mode Current Mechanism (`A2` @ `C = 0.50 pF`):** At `f1 = 2.276 GHz`, currents detour around the slot tips (inductive path, `f1 < f0`). At `f2 = 3.926 GHz`, intense currents surge directly across the center capacitor bridge — visually explaining both `f2 > f0` and the `I²R_s` gain drop in Tier 2 (`6.96 → 5.16 dBi`). |
| ![Via-Activated Slow-Wave Animation](figures/animations/anim_04_slowwave_vias_activation.gif) | **4. Via-Activated Slow-Wave Miniaturization (`A4` — Nguyen-Huy 2026):** Left (`Ant #2`, no vias @ `8.25 GHz`): outer strips remain dark and uncoupled. Right (`Ant #4`, 4 corner vias @ `4.70 GHz`): all 4 coupled gaps illuminate symmetrically in-phase (`−38.4%` frequency, `62.0%` area reduction, `X-pol < −40.9 dB`). |
| ![Slot BW Dual Modes Animation](figures/animations/anim_05_slot_bw_dual_modes.gif) | **5. Merged Dual-Mode Bandwidth Enhancement (`A3_slotted` — Sze 2000):** `TM10` (`2.278 GHz`) resonates along the outer right-angle strips while `TMδ0` (`2.306 GHz`) couples strongly to the modified U-slot step — preserving identical broadside linear polarization across the continuous `46.73 MHz` (`2.13×`) band. |

---

## 4. Keysight ADS 2027 Headless Automation Methodology

All layouts, substrates, ports, Momentum simulations, `hpeesofsim` co-simulations, far-field extractions, surface-current plots, and animations are automated in Python:

1. **Finite Open-Top / Open-Bottom Ground (`cond2`):** Modeled as a finite `Strip` conductor (never an infinite `Cover`) with explicit negative reference pins (`P1−`) so DGS slots and finite-ground backlobes are captured physically.
2. **12-Gon Anti-Pad Coaxial Probe Feed (`A2`, `A3`, `A4`, `*_probe`):** Carves an explicit circular clearance hole in `cond2` around the probe via (`hole`), feeding between the isolated center pad (`P1+`) and 4 perimeter ground pins (`P1−`) to eliminate port short-circuits.
3. **12-Vertex Non-Collinear Stepped SMD Pad (`A2`, `B4`):** Prevents `MomEngine` from merging the `0.50 mm` differential gap edges during mesh generation, isolating `Port 2` cleanly for `hpeesofsim` co-simulation.
4. **Standalone `single_only` Far-Field Extraction:** Prevents multi-frequency mesh drift off sharp notches; every far-field dataset is verified via solid-angle integration `ω_check = 12.5584 sr` (vs. `4π = 12.5664 sr`, `< 0.07%` error).
5. **Direct `proj.msh` / `proj.msf` Current Parsing:** Extracts complex vector current density directly from Momentum solver outputs for headless PNG plots and 36-frame RF phase animations.

---

## 5. Track A — Published Paper Validation (`A1–A4`)

Data source: [`data/track_a/track_a_validation_summary.csv`](data/track_a/track_a_validation_summary.csv).

| ID | Reference | Loading Mechanism | Paper Target `f0` (GHz) | Base `f0` / BW / `G_real` | Loaded `f0` / `\|S11\|` / BW | Loaded `G_real` (dBi) / `η_rad` (%) | X-pol E / H (dB) | Key Validation KPI |
|---|---|---|---|---|---|---|---|---|
| **A1** | Sung et al. (*IEEE AWPL*, 2003) | H-DGS (exact `L_I = 18.0 mm`) | 1.820 | 1.940 / 0 MHz / 5.02 dBi | 1.940 / −4.62 dB / 0 MHz | 3.86 / 99.3 | −64.9 / −37.0 | `2f0 P_rad` supp = **16.92 dB** |
| **A1_matched** | Sung et al. (2003) | H-DGS (matched `L_I = 15.0 mm`) | 1.820 | 1.963 / 10.6 MHz / 5.92 dBi | 1.962 / −11.37 dB / 4.38 MHz | **5.92** / 98.3 | −64.1 / −37.4 | `2f0 P_rad` **17.85 dB**, E-peak **19.70 dB**, `\|J_surf\|` **24.06 dB**, `ΔG = 0.003 dB` |
| **A2_T1** | Khidre et al. (*IEEE TAP*, 2015) | Varactor slot, ideal `C = 0.50 pF` | 2.275 / 3.950 | 2.470 / 0 MHz / 5.79 dBi | **2.276 / 3.926** (−9.45 / −17.07 dB) | **7.07 / 6.10** (89.6 / 83.7) | −60.1 / −28.7 (`f1`) | `f2/f1 = 1.535–1.950` (**+0.04% / −0.61%** err vs. HFSS) |
| **A2_T2** | Khidre et al. (2015) | Varactor slot (`R_s=1.2 Ω, L_p=0.45 nH`) | 2.275 / 3.950 | 2.470 / 0 MHz / 5.79 dBi | **2.274 / 3.758** (−9.41 / −31.21 dB) | **6.96 / 5.16** (87.6 / 63.5) | −59.7 / −28.4 (`f1`) | Reproduces exact `I²R` `f2` gain drop (~7 / ~5 dBi) |
| **A3** | Sze & Wong (*IEEE TAP*, 2000, RO3003) | RA slots + modified U-slot | 2.224 (53 MHz) | 2.318 / 21.9 MHz / 5.94 dBi | **2.278 / 2.306** (saddle −12.16 dB) | peak **5.61** (63.4–80.8) | −51.0 / −40.3 | **46.73 MHz (2.04%) = 2.13× base** (paper: 2.4%, 2.2×) |
| **A4_exact** | Nguyen-Huy et al. (*PLoS One*, 2026) | 5-strip + gaps + 4 vias (`d = 1.8 mm`) | 4.500 | 7.752 / 0 MHz / 6.34 dBi | **4.680** / −4.91 dB / 0 MHz | 4.00 / 74.2 | **−41.0 / −40.7** | **`Δf = −39.63%`** (equiv. area −63.5%) |
| **A4_matched** | Nguyen-Huy et al. (2026) | 5-strip + 4 vias (matched `d = 1.00 mm`) | 4.500 | 7.622 / 171 MHz / 7.46 dBi | **4.698** / −22.58 dB / **37.2 MHz** | **5.69** / 74.9 | **−40.9 / −41.5** | **`Δf = −38.36%`** (equiv. area −62.0%), `F/B = 13.3 dB` |

### Key Track A Validation Figures

| `A1_matched` — H-DGS Harmonic Suppression | `A2` — Dual-Band Varactor Tuning Curve |
|---|---|
| ![A1 Matched S11 Comparison](figures/track_a/A1_matched_s11_comparison.png) | ![A2 Tuning Curve](figures/track_a/A2_tuning_curve_f1_f2_vs_C.png) |
| **`A3` — Merged Dual-Mode Bandwidth (`2.13×`)** | **`A4_matched` — 4-Stage Slow-Wave Evolution** |
| ![A3 S11 Comparison](figures/track_a/A3_s11_comparison.png) | ![A4 Matched Evolution S11](figures/track_a/A4_matched_evolution_s11.png) |

---

## 6. Track B — Unified `2.45 GHz` Comparison (`B0–B4`) & Feed Study

All Track B designs share the exact locked baseline footprint **`W = 48.40 mm × L = 40.97 mm`**, substrate **Rogers RT/duroid 5880 (`ε_r = 2.2`, `h = 1.575 mm`, `tan δ = 0.0009`)**, and **`90 × 90 mm` finite `cond2` ground**.

Data source: [`data/track_b/master_comparison_summary.csv`](data/track_b/master_comparison_summary.csv).

| Design | Feed Type | `f0` / `f1, f2` (GHz) | `\|S11_min\|` (dB) | `−10 dB` BW (MHz / %) | BW vs. Ref | `Δf` / Equiv. Area (%) | `2f0` Supp `P_rad` / E-pk (dB) | `f2/f1` Ratio | `G_real` (dBi) | `η_rad` (%) | `F/B` (dB) | X-pol E / H (dB) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **B0_base** | Inset TML | **2.4538** | −32.24 | 33.98 / 1.39% | 1.00× | 0.0 / 0.0 | 0.0 / 0.0 | — | **7.67** | 93.0 | 22.63 | −48.0 / −36.8 |
| **B1_slot_bw** | Inset TML | 2.3885 | −21.63 | 28.74 / 1.20% | 0.85× | −2.66 / 5.2 | — | — | **7.54** | 92.7 | **24.41** | −52.1 / −45.2 |
| **B2_via_gap_mini** | Inset TML | **1.7299** | **−32.04** | 13.61 / 0.79% | 0.40× | **−29.50 / 50.3** | — | — | **6.04**\* | **83.4** | 9.50 | **−48.0 / −34.0** |
| **B3_h_dgs** | Inset TML | **2.4604** | −28.41 | 31.98 / 1.30% | 0.94× | **+0.27** / −0.5 | **10.57 / 13.76** | — | **7.63** | 91.5 | 21.20 | −47.7 / −31.2 |
| **B4_varactor (T1, `0.60 pF`)** | Inset TML | 2.240 / 3.816 | −6.2 / −7.9 | 0.0 / 0.0 | — | −8.71 / 16.7 | — | 1.70 (`1.34–1.79`) | 5.58 / 7.71 | 90.5 / 91.2 | 23.0 / 17.9 | −48.0,−42.7 / −43.1,−16.5 |
| **B4_varactor (T2, `0.60 pF`)** | Inset TML | 2.236 / 3.644 | −6.4 / −18.6 | 0.0 / **65.0** | 1.91× (`f2`) | −8.87 / 17.0 | — | 1.63 (`1.40–1.72`) | 5.39 / 5.62 | 85.5 / **50.1** | 22.9 / 18.4 | −48.2,−42.5 / −42.3,−20.3 |
| **B0_base_probe** | Coax Probe | 2.3973 | **−50.65** | 34.55 / 1.44% | 1.00× | −2.30 / 0.0 | — | — | **7.62** | 90.4 | 22.76 | −52.5 / −33.6 |
| **B1_slot_bw_probe** | Coax Probe | **2.371 / 2.402** | −12.6 / −10.8 | **52.09 / 2.19%** | **1.51×** | −0.73 / 1.4 | — | — | **7.31** | 79.4–88.3 | 24.02 | −48.6 / −28.4 |
| **B4_probe (T1, `0.60 pF`)** | Coax Probe | 2.088 / 3.840 | −5.3 / −10.0 | 0.0 / 0.0 | — | −12.90 / 24.1 | — | **1.84 (`1.47–1.89`)** | 5.01 / 5.98 | 86.8 / 84.6 | 21.1 / 19.6 | −31.1,−47.8 / −29.6,−5.5 |
| **B4_probe (T2, `0.60 pF`)** | Coax Probe | 2.086 / 3.654 | −5.4 / −11.6 | 0.0 / **58.8** | 1.70× (`f2`) | −12.99 / 24.3 | — | **1.75** | 4.82 / 5.74 | 80.2 / **56.9** | 21.1 / 20.3 | −30.5,−46.2 / −29.1,−13.0 |

*\*`B2_via_gap_mini` reflects exact-resonance standalone far-field extraction (`ff_f0_exact` @ `1.7530 GHz`, `|S11| = −33.26 dB`, `ω_check = 12.5584 sr`).*

### Master Track B Figures

| Progressive `2×2` `\|S11\|` Comparison | Unified `1.2–6.0 GHz` `\|S11\|` Overlay |
|---|---|
| ![Master Track B 2x2 S11 Comparison](figures/track_b/master_B0_to_B4_s11_comparison.png) | ![Master Track B S11 Overlay](figures/track_b/master_B0_to_B4_s11_overlay.png) |
| **Normalized E/H-Plane Pattern Overlay** | **Multi-Panel KPI & Trade-Off Summary** |
| ![Master Track B Patterns Overlay](figures/track_b/master_B0_to_B4_patterns_overlay.png) | ![Master Track B KPI Summary](figures/track_b/master_B0_to_B4_kpi_summary.png) |

### Controlled Feed-Architecture Study: Inset TML vs. Coaxial Probe

![Inset TML vs Coaxial Probe Comparison](figures/track_b/B_inset_vs_probe_comparison.png)

- **Baseline Control (`B0`):** `B0_base_probe` (`y_p = −6.70 mm`) matches `B0_base` identically in BW (`34.55` vs. `33.98 MHz`) and gain (`7.62` vs. `7.67 dBi`).
- **`B1` Bandwidth Breakthrough (`+81%`):** Removing the inset cut eliminates `+60` to `+88j Ω` of series inductive reactance on Mode 2, dropping the inter-mode saddle from `−2.06 dB` to **`−10.65 dB`** and boosting strict continuous `−10 dB` BW from `28.74 MHz` (`0.85×`) to **`52.09 MHz` (`2.19%`, `1.51×`)**.
- **`B4` Dual-Band Tuning Expansion:** Replacing the inset with a coaxial probe (`w_s = 22.0 mm, y_p = −2.50 mm`) widens the monotonic tuning ratio from `1.34–1.79×` to **`1.47–1.89×`**, while realistic package inductance (`L_p = 0.45 nH`, Tier 2) detunes `f2` away from the static `4.1 GHz` `TM20` mode (improving H-plane `X-pol` from `−5.5 dB` to **`−13.0 dB`**).

---

## 7. Engineering Trade-Offs & Application Selection Matrix

| Target Application | Recommended Method | Primary Advantage | Honest Trade-Off / Design Requirement |
|---|---|---|---|
| **Low-profile wideband 5G / Wi-Fi** | **Slot-Loaded (`A3 / B1_probe`)** | `1.51×–2.13×` BW without thicker substrate | Sensitive to slot width; coaxial probe feed required |
| **Compact IoT & wearables** | **Slow-Wave (`A4 / B2`)** | `50%–64%` equiv. area reduction, `X-pol < −40 dB` | Reduced BW, gain & `F/B` (Chu limit); `0.10–0.14 mm` gap etching |
| **Active integrated antennas / PA** | **H-DGS (`A1 / B3`)** | `13.8–19.7 dB` `2f0` E-peak supp, `< 0.04 dB` gain loss | Residual slot backlobe on thicker substrates (`h = 1.575 mm`) |
| **Cognitive radio / agile dual-band** | **Varactor Slot (`A2 / B4`)** | Continuous `f2/f1 ≈ 1.47–1.95×` in `TM01` mode | Varactor `I²R_s` loss drops `f2` `η_rad`; requires DC bias network |

---

## 8. Repository Structure & Reproduction Guide

```text
.
├── .gitignore                              # Excludes heavy ADS workspaces, scratch binaries, copyrighted PDFs & LaTeX aux
├── README.md                               # This portfolio documentation
├── IMPLEMENTATION_PLAN.md                  # Approved architecture, geometry tables & validation gates
├── presentation/
│   └── Loaded_Patch_Antennas_Presentation_FA.pptx   # 18-slide Persian RTL deck (5 embedded GIFs + speaker notes)
├── report/
│   ├── Loaded_Patch_Antennas_Report_FA.pdf          # 35-page Persian XeLaTeX report
│   ├── main.tex / preamble.tex / chapters/          # Modular LaTeX source
├── reports/
│   └── validation_and_comparison_report.md          # Concise English quantitative synthesis
├── data/
│   ├── track_a/                            # CSV, JSON, Touchstone (.s1p/.s2p) & summary table for A1–A4
│   └── track_b/                            # CSV, JSON, Touchstone (.s1p/.s2p) & master summary table for B0–B4
├── figures/
│   ├── animations/                         # 5 seamless looping GIFs (anim_01..anim_05) + summary JSON
│   ├── circuits/                           # Vector RLC/TL equivalent circuits (.svg & .png)
│   ├── currents/                           # Headless |J_surf| maps from Momentum proj.msh/proj.msf
│   ├── geom_checks/                        # Automated geometry & port sanity-check renders
│   ├── track_a/                            # Paper validation plots (A1–A4)
│   └── track_b/                            # Unified comparison, overlay, KPI & feed-study plots
└── scripts/
    ├── env_ads.ps1                         # ADS 2027 environment bootstrap
    ├── common/                             # Layout, RFPro runner, metrics, currents, circuits, GIFs & PPTX builders
    ├── track_a/                            # run_a1..run_a4 & summary exporter
    └── track_b/                            # run_b0..run_b4, probe variants & master comparison compiler
```

> **Note on excluded large/copyrighted files:**  
> - `ads_workspaces/` (`~336 MB` total including `~61 MB` non-simulation RFPro XML & OA databases) and intermediate `data/**/*.{ds,raw,ckt,out}` solver caches are excluded via `.gitignore`. All final Touchstone files (`.s1p`, `.s2p`), `.csv` patterns, and `.json` KPI summaries are committed.  
> - `papers/*.pdf` are excluded for copyright compliance; fetch them legally via the DOIs below.

### Reproducing the Simulations (Keysight ADS 2027 on Windows)

```powershell
# 1. Load ADS 2027 environment (RFPro + Momentum + hpeesofsim)
. .\scripts\env_ads.ps1

# 2. Run Track A validations (recreates ads_workspaces/TrackA_Validation_wrk)
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_a\run_a1_sung2003.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_a\run_a2_khidre2015.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_a\run_a3_sze2000.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_a\run_a4_nguyenhuy2026.py

# 3. Run Track B unified suite & compile master tables/figures
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_b\run_b0_baseline.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_b\run_b3_hdgs.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_b\run_b4_varactor.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_b\run_b1_slot_bw.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_b\run_b2_via_gap.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\track_b\compile_master_comparison.py

# 4. Regenerate vector circuits, animations & Persian presentation
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\common\plot_equivalent_circuits.py
& "$env:HPEESOF_DIR\tools\python\python.exe" scripts\common\generate_animations.py
python scripts\common\build_presentation_pptx.py
```

---

## 9. References

1. Y. J. Sung, M. Kim, and Y.-S. Kim, "Harmonics reduction with defected ground structure for a microstrip patch antenna," *IEEE Antennas and Wireless Propagation Letters*, vol. 2, pp. 111–113, 2003. DOI: [`10.1109/LAWP.2003.815281`](https://doi.org/10.1109/LAWP.2003.815281)
2. A. Khidre, F. Yang, and A. Z. Elsherbeni, "A patch antenna with a varactor-loaded slot for reconfigurable dual-band operation," *IEEE Transactions on Antennas and Propagation*, vol. 63, no. 2, pp. 755–760, Feb. 2015. DOI: [`10.1109/TAP.2014.2376524`](https://doi.org/10.1109/TAP.2014.2376524)
3. J.-Y. Sze and K.-L. Wong, "Slotted rectangular microstrip antenna for bandwidth enhancement," *IEEE Transactions on Antennas and Propagation*, vol. 48, no. 8, pp. 1149–1152, Aug. 2000. DOI: [`10.1109/8.884481`](https://doi.org/10.1109/8.884481)
4. H. Nguyen-Huy, H. Tran, H. Pham-Duy, T. Dao-Duc, and N. Hussain, "Compact and low cross-polarization microstrip patch antenna for 5G Internet of Things applications," *PLoS One*, vol. 21, no. 2, p. e0341549, Feb. 2026. DOI: [`10.1371/journal.pone.0341549`](https://doi.org/10.1371/journal.pone.0341549)
5. C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed. Hoboken, NJ, USA: Wiley, 2016.
6. D. M. Pozar, *Microwave Engineering*, 4th ed. Hoboken, NJ, USA: Wiley, 2011.
7. L. J. Chu, "Physical limitations of omni-directional antennas," *Journal of Applied Physics*, vol. 19, no. 12, pp. 1163–1175, Dec. 1948.
