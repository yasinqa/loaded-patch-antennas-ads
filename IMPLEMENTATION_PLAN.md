# Loaded Microstrip Patch Antennas — Keysight ADS Momentum & EM-Circuit Co-Simulation Implementation Plan

**Project:** Microwave & Antennas Course Project — Two-Track Loaded Microstrip Patch Antenna Study  
**Target EDA Platform:** Keysight Advanced Design System (ADS) 2027 (v6.50 / 2027.0.0) — Momentum 2.5D EM & `hpeesofsim` EM-Circuit Co-Simulation  
**Status:** Approved for Execution — Phase 1 Active (Fixes 1–3 & Section 7.2 Decisions Locked)

---

## 1. Local Environment & ADS Automation Capabilities

### 1.1 Verified Machine & Software Inventory (Read-Only Audit)

| Component | Verified Finding |
|---|---|
| **OS & Shell** | Windows 11 (`Microsoft Windows NT 10.0.26300.0`, 64-bit), Windows PowerShell `5.1.26100.10248` |
| **Workspace Root** | `g:\uni\MicroWave and antena\project` (contains `papers/` with all 4 reference PDFs) |
| **Active Keysight ADS Install** | **Keysight ADS 2027** (`semver.txt`: `2027.0.0`, internal v6.50 / `650.shp`) at `G:\Program Files\Keysight\ADS2027` *(note: registry has stale ADS 2024 Update 2 entry pointing to `G:\Program Files\ADS`, which does not exist on disk; `HPEESOF_DIR` is not globally set in env and MUST be exported per-session to `G:\Program Files\Keysight\ADS2027`)* |
| **License Server & Features** | **Active** — `EEsof FlexNet License Server` (`agileesofd v11.19.8` on `27009@localhost`, service Running). Confirmed available features (999 seats each, 0 in use): `p_sim_momentum`, `e_sim_momentum_pk8`, `e_rfpro_fem_mom`, `e_pwad_rfpro_ui`, `e_sim_fem_fdtd_pk8`, `e_sim_linear_pk8`, `e_sim_trans`, `e_pwad_stack_builder`, `e_wp_5g_adv_ads`. |
| **ADS Embedded Python** | `G:\Program Files\Keysight\ADS2027\tools\python\python.exe` — **Python 3.14.6** |
| **Verified ADS Python APIs** | `keysight.ads.de` (v650), `keysight.ads.de.db_uu`, `keysight.ads.de.experimental`, `keysight.ads.subst`, `keysight.ads.emtools`, `keysight.ads.ael`, `keysight.ads.dataset` (v650), `keysight.ads.dds`, `keysight.edatoolbox` (v1.2.6: `.ads`, `.momentum`, `.xxpro`), `keysight.datatools` / `keysight.pwdatatools` (v1.1.2). *(Important import rule verified: in automation mode, `keysight.ads.dds` MUST be imported before `keysight.ads.dataset` if DDS is used.)* |
| **Verified RFPro / EMPro Python** | Invoked via `"G:\Program Files\Keysight\ADS2027\bin\adsEmproEnv.bat" python <script.py>` — verified `empro` (`G:\Program Files\Keysight\ADS2027\fem\2027.00\win32_64\bin\empro\__init__.py`) and `empro.toolkit.analysis` (`EMFU`, `EMUD`, `runAnalysis`, `createPortFromPins`, `generateSubCircuit`, `generateTestBench`, `CircuitResultEvaluator`, `viewFarField`, `viewCurrent`, `viewSParameters`). |
| **Direct CLI Solvers & Utilities** | • `G:\Program Files\Keysight\ADS2027\Momentum\2027.00\win32_64\bin\MomEngine.exe` (v2027.00.303, wrapped by `bin\adsMomWrapper.bat`)<br>• `G:\Program Files\Keysight\ADS2027\bin\hpeesofsim.exe` (v650.shp, 64-bit)<br>• `G:\Program Files\Keysight\ADS2027\bin\hpeesofde.exe` (GUI + batch AEL)<br>• `G:\Program Files\Keysight\ADS2027\Momentum\2027.00\win32_64\bin\FemEngine.exe` (optional 3D FEM cross-check)<br>• `ffiodump.exe`, `siodump.exe`, `pyffio.cp314-win_amd64.pyd`, `pysmatrixio.cp314-win_amd64.pyd`<br>• Built-in antenna template: `G:\Program Files\Keysight\ADS2027\em\setupTemplates\Antenna.emSetupT` |
| **Post-Processing Python** | • **ADS Python 3.14.6:** `numpy 2.3.5`, `scipy 1.17.1`, `pandas 2.3.3`, `matplotlib 3.10.9`, `seaborn 0.13.2`, `h5py 3.16.0`, `PyYAML 6.0.3`, `sympy 1.14.0`, `pillow 12.3.0`.<br>• **System Python 3.10.6** (`C:\Users\K3605vu\AppData\Local\Programs\Python\Python310\python.exe`): `numpy 1.26.4`, `scipy 1.15.3`, `pandas 2.3.3`, `matplotlib 3.10.7`.<br>• **`scikit-rf` (`skrf`):** **NOT installed** in either Python environment. Not required as a hard blocker because `keysight.ads.dataset` + `keysight.datatools` + `numpy` natively parse/write ADS `.ds` datasets and Touchstone `.s1p`/`.s2p` files (optional `pip install scikit-rf` into system Python 3.10 or a `.venv` if desired). |

### 1.2 Chosen Automation Strategy (Fully Scripted Headless Dual-Python Pipeline)

Because ADS 2027 provides complete headless Python APIs for Design Environment (`keysight.ads.de`, `keysight.ads.subst`, `keysight.ads.emtools`), RFPro/Momentum (`empro`, `empro.toolkit.analysis`), and circuit simulation (`keysight.edatoolbox.ads.CircuitSimulator`), we will use a **100% scripted headless automation architecture** organized in four clean stages:

1. **Geometry, Substrate & Workspace Authoring (`ADS Python 3.14.6`):**
   - `keysight.ads.de` + `keysight.ads.de.db_uu` creates ADS workspaces, libraries, exact parametric layout polygons (`Polygon`, `Rect`, `GenPolygonWithHoles` for slots and H-DGS ground subtraction), vias, and layout pins on `cond` and `cond2`.
   - `keysight.ads.subst` programmatically builds each `.subst` stack with exact substrate permittivity, loss tangent, thickness, finite `cond` + `cond2` copper layers, `hole` via layer, and **no infinite bottom `Cover`**.
   - `keysight.ads.emtools.create_empro_view(...)` links each `(lib, cell, "layout")` and `.subst` into an RFPro view `(lib, cell, "rfpro")`.
   - Every layout generator also emits a 2D `matplotlib` geometry sanity overlay (`figures/geom_check_<cell>.png`) directly from the exact coordinates before EM simulation starts.
2. **Headless Momentum 2.5D EM Execution (`adsEmproEnv.bat python`):**
   - Uses `empro` + `empro.toolkit.analysis` to load the RFPro view, configure **Momentum Microwave** (full-wave 2.5D MoM with retardation), assign ports + negative ground reference pins on `cond2`, set mesh controls (`Edge Mesh`, `Cells/Wavelength`, local refinement), run adaptive frequency sweeps via `MomEngine.exe`, and export:
     - Touchstone `.s1p` / `.s2p` files
     - E-plane and H-plane Co-pol / X-pol far-field `.csv` tables (plus realized gain, directivity, radiation efficiency, front-to-back ratio, X-pol discrimination)
     - Surface current / field data at target resonant & harmonic frequencies
     - ADS `emModel` + symbol (`generateSubCircuit`) for A2 and B4
3. **EM-Circuit Co-Simulation (`ADS Python 3.14.6` + `hpeesofsim.exe`):**
   - Uses `keysight.ads.de.db_uu` to create schematic testbenches instantiating the 2-port `emModel` (or equivalent `S2P` Touchstone `SnP` fallback if symbol generation requires interactive PDE context) connected to swept lumped capacitor $C$ (and optional parasitic $R_s, L_p$), runs `hpeesofsim.exe` via `keysight.edatoolbox.ads.CircuitSimulator`, and reads `.ds` results via `keysight.ads.dataset`.
   - Computes port excitation weights $(a_1, a_2)$ at each capacitance $C$ to synthesize exact loaded far-field patterns via RFPro `CircuitExcitation` / basis-field superposition.
4. **Post-Processing & Reporting (`ADS Python 3.14.6`):**
   - Automated extraction of all KPIs ($f_0$, $-10\text{ dB}$ BW, $|S_{11}|_{\min}$, harmonic suppression, realized gain, efficiency, F/B ratio, X-pol, frequency ratio $f_2/f_1$, miniaturization ratio) into CSV summary tables and publication-grade `matplotlib` plots.

### 1.3 Steps Flagged for Optional / Fallback Manual GUI Confirmation

| Step | Automation Status | Manual GUI Fallback / Checkpoint |
|---|---|---|
| Workspace, `.subst`, Layout, RFPro view creation | **100% Automated** | Optional 1-minute visual inspection in `hpeesofde.exe` after Phase 1 layout generation to verify layer stack & port pin attachment. |
| Momentum 2.5D EM sweep & S-parameter / Far-Field CSV export | **100% Automated** | If any RFPro port auto-assignment flags a warning on finite `cond2` ground pins, inspect the port editor once in RFPro GUI and lock the verified port recipe into the script template. |
| `emModel` symbol generation (A2 & B4) | **Automated** (`empro.toolkit.analysis.generateSubCircuit`) | If `generateSubCircuit` requires a PDE GUI session in ADS 2027, fallback to `SnP` (`.s2p`) component in Schematic for $S_{11}$ sweeps (mathematically identical) + RFPro `CircuitExcitation` for far-field patterns, or 1-click *Generate Subcircuit* in RFPro GUI. |
| High-aesthetic 3D/2D shaded surface current renders | **Automated** (offscreen RFPro/matplotlib export) | Optional manual screenshot capture in ADS Momentum Visualization / RFPro 3D viewer if higher visual polish is desired for the final course report. |

---

## 2. Directory & ADS Workspace Architecture

### 2.1 Project Folder Layout

```text
g:\uni\MicroWave and antena\project\
├── IMPLEMENTATION_PLAN.md              # This plan (technical review gate)
├── papers/                             # Source IEEE & PLOS One reference PDFs (read-only)
├── ads_workspaces/
│   ├── TrackA_Validation_wrk/          # Single ADS workspace for all 4 Track A papers
│   │   ├── A1_Sung2003_lib/            # Substrate: rt5880_0p508mm.subst; Cells: A1_base, A1_dgs_2port_cal, A1_dgs
│   │   ├── A2_Khidre2015_lib/          # Substrate: rt5880_3p175mm.subst; Cells: A2_base, A2_slot_em, A2_cosim_tb
│   │   ├── A3_Sze2000_lib/             # Substrate: ro3003_1p524mm.subst; Cells: A3_base, A3_slotted
│   │   └── A4_NguyenHuy2026_lib/       # Substrate: rf35_1p520mm.subst;  Cells: A4_ant1_base, A4_ant2_gaps, A4_ant3_vias, A4_ant4_final
│   └── TrackB_Unified245_wrk/          # Single ADS workspace for unified 2.45 GHz comparison
│       └── TrackB_lib/                 # Single common substrate: rt5880_1p575mm.subst
│                                       # Cells: B0_base, B1_slot_bw, B2_via_gap_mini, B3_h_dgs_cal, B3_h_dgs, B4_varactor_em, B4_varactor_tb
├── scripts/
│   ├── env_ads.ps1                     # Sets HPEESOF_DIR, PATH, helper launchers for ADS Python & adsEmproEnv
│   ├── common/
│   │   ├── ads_layout_utils.py         # Workspace, library, substrate, polygon-with-holes, via, pin helpers
│   │   ├── rfpro_mom_runner.py         # Headless RFPro Momentum runner + S-param/FF/current exporter
│   │   ├── cosim_runner.py             # hpeesofsim S-parameter sweep + weighted far-field synthesizer
│   │   └── metrics_and_plots.py        # KPI extraction (BW, gain, X-pol, F/B, suppression) & plotting
│   ├── track_a/
│   │   ├── run_a1_sung2003.py
│   │   ├── run_a2_khidre2015.py
│   │   ├── run_a3_sze2000.py
│   │   └── run_a4_nguyenhuy2026.py
│   └── track_b/
│       ├── run_b0_calibrate.py
│       ├── run_b1_slot_bw.py
│       ├── run_b2_via_gap_mini.py
│       ├── run_b3_h_dgs.py
│       ├── run_b4_varactor.py
│       └── compile_master_comparison.py
├── data/
│   ├── track_a/
│   │   ├── A1_Sung2003/
│   │   ├── A2_Khidre2015/
│   │   ├── A3_Sze2000/
│   │   └── A4_NguyenHuy2026/
│   └── track_b/
│       ├── B0_base/
│       ├── B1_slot_bw/
│       ├── B2_via_gap_mini/
│       ├── B3_h_dgs/
│       ├── B4_varactor/
│       └── master_comparison_summary.csv
├── figures/
│   ├── geom_checks/                    # 2D coordinate verification plots for every layout
│   ├── track_a/                        # Validation plots vs. published paper curves
│   ├── track_b/                        # Unified comparison plots (S11 overlays, patterns, KPI radar/bars)
│   └── currents/                       # Surface current / E-field distribution images
└── reports/
    └── validation_and_comparison_report.md
```

### 2.2 Standardized File Naming Conventions

| Artifact Type | Naming Pattern | Example |
|---|---|---|
| **1-Port Touchstone** | `<cell_id>_sparam.s1p` | `A1_dgs_sparam.s1p`, `B0_base_sparam.s1p` |
| **2-Port Touchstone (EM / DGS cal)** | `<cell_id>_em2p.s2p` | `A2_slot_em_em2p.s2p`, `B3_h_dgs_cal_em2p.s2p` |
| **Co-Sim Swept S11 (CSV & Touchstone)** | `<cell_id>_C<val>pF.s1p` & `<cell_id>_cosim_sweep.csv` | `A2_cosim_C0p50pF.s1p`, `B4_varactor_cosim_sweep.csv` |
| **Far-Field Pattern Cuts (CSV)** | `<cell_id>_ff_<freqMHz>MHz_<plane>.csv` | `A1_dgs_ff_1820MHz_Eplane.csv`, `A2_cosim_C0p50pF_ff_3950MHz_Hplane.csv` |
| **Far-Field CSV Columns** | `theta_deg, phi_deg, gain_total_dBi, gain_copol_dBi, gain_xpol_dBi, directivity_dBi` | Standardized $-180^\circ \le \theta \le +180^\circ$ at $1^\circ$ step |
| **KPI Summary Metrics** | `<cell_id>_metrics.json` & track-level `summary.csv` | `A4_ant4_final_metrics.json` |
| **Surface Current / Field Images** | `<cell_id>_Jsurf_<freqMHz>MHz.png` | `A1_dgs_Jsurf_3640MHz.png`, `A2_C0p50pF_Jsurf_2275MHz.png` |

---

## 3. Exact Coordinate & Geometry Tables

### 3.1 Global Coordinate Convention
- **Origin $(0, 0)$:** Geometric center of the radiating microstrip patch in every cell.
- **Units:** Millimeters (`mm`), database resolution `1000 DBU/mm` (`0.001 mm = 1 µm`), ensuring exact representation of `0.14 mm` gaps and `0.1 mm` offsets with zero snapping error.
- **Layers:**
  - `cond` (Layer 1): Top radiating copper (patch, feedline, slots via Boolean subtraction).
  - `cond2` (Layer 2): Bottom finite ground plane copper (with H-DGS Boolean subtraction in A1/B3).
  - `hole` (Layer 3, ProcessRole `CONDUCTOR_VIA`): Vertical cylindrical/octagonal vias spanning `cond2` $\leftrightarrow$ `cond` (coaxial probe feeds and shorting pins).

---

### 3.2 Track A — Paper Validation Geometries (Cross-Checked Against `papers/` PDFs)

#### A1 — Sung, Kim, & Kim (IEEE AWPL, 2003) | H-Shaped DGS
- **PDF Cross-Check:** Patch is $W = 52\text{ mm}$ (along $x$) $\times$ $L = 52\text{ mm}$ (along $y$). Feedline enters from bottom ($-y$) edge along $x = 0$. Resonant current flows along **$y$** $\implies$ **E-plane = $y$-$z$ ($\phi = 90^\circ$), H-plane = $x$-$z$ ($\phi = 0^\circ$)**.
- **Paper Ambiguity Handling:** Prose states $W_I = W_d = 2.0\text{ mm}$; Fig. 1 labels $W_I = W_d = 1.8\text{ mm}$ and feed width $W_f = 1.8\text{ mm}$ (note: analytical $50\,\Omega$ microstrip width on $\varepsilon_r = 2.2, h = 0.508\text{ mm}$ is $W_f = 1.565\text{ mm}$). Baseline calibration in Phase 1 will simulate Fig. 1 nominal ($W_I = W_d = 1.8\text{ mm}, W_f = 1.8\text{ mm}$) first and cross-check against prose ($W_I = W_d = 2.0\text{ mm}, W_f = 1.57\text{ mm}$) to lock the best match to $f_0 = 1.82\text{ GHz}$.
- **Ground Plane Size:** Unstated in paper; standardized to $80 \times 80\text{ mm}$ ($14\text{ mm} \approx 27.5\,h$ margin per side, matching Fig. 1 visual margin while reducing finite-ground MoM matrix size for faster convergence).

| Cell | Layer | Feature | Exact Coordinates `[x_min, x_max] × [y_min, y_max]` (mm) | Notes |
|---|---|---|---|---|
| `A1_base` & `A1_dgs` | `cond` | Main square patch (before inset cut) | `[-26.0, +26.0] × [-26.0, +26.0]` | $W = L = 52.0\text{ mm}$ |
| `A1_base` & `A1_dgs` | `cond` | Left & right inset cutouts (subtracted) | `[-2.7, -0.9] × [-26.0, -8.0]` and `[+0.9, +2.7] × [-26.0, -8.0]` | Fig. 1 nominal: $W_f = 1.8, W_I = 1.8, L_I = 18.0\text{ mm}$ *(Cal variant: `[-2.785, -0.785]` & `[+0.785, +2.785]` for $W_f=1.565, W_I=2.0$)* |
| `A1_base` & `A1_dgs` | `cond` | Microstrip feedline | `[-0.9, +0.9] × [-40.0, -8.0]` | Runs from bottom ground edge ($y = -40.0$) into inset ($y = -8.0$) |
| `A1_base` | `cond2` | Solid finite ground plane | `[-40.0, +40.0] × [-40.0, +40.0]` | $80 \times 80\text{ mm}$ |
| `A1_dgs` | `cond2` | Finite ground with H-DGS subtracted | Ground `[-40.0, +40.0] × [-40.0, +40.0]` minus H-slot union:<br>• Left vertical bar: `[-2.7, -0.9] × [-26.1, -6.1]`<br>• Right vertical bar: `[+0.9, +2.7] × [-26.1, -6.1]`<br>• Center horizontal gap: `[-0.9, +0.9] × [-16.2, -16.0]` | $L_d = 20.0\text{ mm}$, $W_d = 1.8\text{ mm}$, $g = 0.2\text{ mm}$ centered vertically at $y = -16.1\text{ mm}$, bottom offset $d = 0.1\text{ mm}$ below patch edge $y = -26.0$ (verify $d = \pm 0.1\text{ mm}$ in Phase 1). |
| `A1_base` & `A1_dgs` | Port P1 | Edge `TML` port + `cond2` neg. ref pin | `P1+` on `cond` edge `[-0.9, +0.9]` at `y = -40.0`; `P1-` on `cond2` edge `[-0.9, +0.9]` at `y = -40.0` | Explicit ground reference pin on `cond2` |
| `A1_dgs_2port_cal` | `cond`/`cond2` | Standalone 50-ohm line + H-DGS check | $50\,\Omega$ line `[-0.9, +0.9] × [-30.0, +30.0]`, ground `[-30.0, +30.0] × [-30.0, +30.0]` minus H-DGS centered at `(0,0)` | Pre-check that $|S_{21}| < -20\text{ dB}$ near $3.64\text{ GHz}$ & $5.46\text{ GHz}$ |

---

#### A2 — Khidre, Yang, & Elsherbeni (IEEE TAP, 2015) | Varactor/Capacitor-Loaded Slot
- **PDF Cross-Check:** Fig. 1 defines `x` horizontal (along patch length $l = 38\text{ mm}$), `y` vertical (along patch width $w = 38\text{ mm}$). Transverse slot runs along `y` at patch center ($s_p = 19\text{ mm}$ from left edge $\implies x = 0$). Coaxial probe is at $y_f = 16\text{ mm}$ from left edge $\implies x = -19.0 + 16.0 = -3.0\text{ mm}$, $y = 0$. Resonant current flows along **$x$** $\implies$ **E-plane = $x$-$z$ ($\phi = 0^\circ$), H-plane = $y$-$z$ ($\phi = 90^\circ$)** (verified in Fig. 7 caption).

| Cell | Layer | Feature | Exact Coordinates (mm) | Notes |
|---|---|---|---|---|
| `A2_base` | `cond` | Unslotted square patch | `[-19.0, +19.0] × [-19.0, +19.0]` | $l = w = 38.0\text{ mm}$ |
| `A2_slot_em` | `cond` | Slotted square patch | `[-19.0, +19.0] × [-19.0, +19.0]` minus slot `[-0.25, +0.25] × [-10.0, +10.0]` | $l_s = 0.5\text{ mm}$ (along $x$), $w_s = 20.0\text{ mm}$ (along $y$), centered at `(0, 0)` |
| `A2_base` & `A2_slot_em` | `cond2` | Finite ground plane | `[-50.0, +50.0] × [-50.0, +50.0]` | $l_g = w_g = 100.0\text{ mm}$ |
| `A2_base` & `A2_slot_em` | `hole` / Port P1 | Coaxial probe via port (with `cond2` anti-pad) | Center `(-3.0, 0.0)`, via diameter `1.27 mm` ($r = 0.635\text{ mm}$), circular anti-pad carved in `cond2` (`r_antipad = 1.65 mm`, no short to `cond2`); `P1+` on probe via bottom (`hole`/isolated pad), `P1-` on `cond2` anti-pad perimeter *(or verified RFPro coaxial/vertical-pin feed)* | $y_f = 16.0\text{ mm}$ from left edge (`x = -19 + 16 = -3.0`). For `A2_base`, also check optimal $50\,\Omega$ offset $x \approx -5.8\text{ mm}$ alongside $x = -3.0\text{ mm}$. |
| `A2_slot_em` | Port P2 | Internal differential slot-gap port | `P2+` edge pin on left slot edge `x = -0.25, y ∈ [-0.25, +0.25]`; `P2-` edge pin on right slot edge `x = +0.25, y ∈ [-0.25, +0.25]` | Uncalibrated/Direct differential gap port (width $0.5\text{ mm}$ matching SMD 0402/0603 pad); bridges $0.5\text{ mm}$ slot for capacitor $C$. |

---

#### A3 — Sze & Wong (IEEE TAP, 2000) | Right-Angle Slots + Modified U-Slot (RO3003 Version, Fig. 5)
- **PDF Cross-Check:** Fig. 1 defines origin `(0, 0)` at patch center, `x` horizontal (along $L = 37.3\text{ mm}$), `y` vertical (along $W = 24.87\text{ mm}$). Resonant current flows along **$x$** $\implies$ **E-plane = $x$-$z$ ($\phi = 0^\circ$), H-plane = $y$-$z$ ($\phi = 90^\circ$)** (verified in Fig. 3 caption).
- **Geometry Details Verified from Fig. 1 & p. 1151:**
  - Right-angle slots sit $1.0\text{ mm}$ from the left radiating edge ($x = -18.65 + 1.0 = -17.65\text{ mm}$) and $1.0\text{ mm}$ from the top/bottom nonradiating edges ($y = \pm(12.435 - 1.0) = \pm 11.435\text{ mm}$).
  - For RO3003 (Fig. 5), the modified U-slot is **OPEN-ENDED** on the left side facing the patch center / feed point (the `l3 = 11.0 mm` arms with `3.0 mm` outer-to-outer vertical span, `y ∈ [-1.5, +1.5] mm`, terminate freely near `x = -0.35 mm` with **NO** left connecting bar), stepping **outward** to the right section (`l4 = 7.0 mm`, outer-to-outer vertical span `l5 = 8.0 mm`, `y ∈ [-4.0, +4.0] mm`), and **CLOSED** by the vertical connecting bar (`w_s = 0.5 mm`) at the **RIGHT outer radiating edge** (`x ∈ [+17.15, +17.65] mm`, `1.0 mm` from the right patch edge). Verify sensitivity vs `x_left = 0.0 mm` in Phase 3.
  - **Slot-width ambiguity check:** Fig. 5 caption specifies $w_s = 0.5\text{ mm}$ (single symbol $w_s$ in Fig. 1), while prose says right-angle slots match Antenna 2 ($w_s = 1.0\text{ mm}$). Both `w_s_RA = 0.5 mm` (nominal) and `1.0 mm` will be tested in Phase 3.

| Cell | Layer | Feature | Exact Coordinates (mm) (`w_s = 0.5 mm` nominal) | Notes |
|---|---|---|---|---|
| `A3_base` & `A3_slotted` | `cond` | Main rectangular patch | `[-18.65, +18.65] × [-12.435, +12.435]` | $L = 37.30\text{ mm}$, $W = 24.87\text{ mm}$ |
| `A3_slotted` | `cond` | Top right-angle slot (subtracted) | Union of:<br>• Horizontal arm ($l_2=33.9$): `[-17.65, +16.25] × [+10.935, +11.435]`<br>• Vertical arm ($l_1=10.4$): `[-17.65, -17.15] × [+1.035, +11.435]` | $1.0\text{ mm}$ inset from top ($+12.435$) & left ($-18.65$) edges; $w_s = 0.5\text{ mm}$ *(check $1.0\text{ mm}$ in Phase 3)* |
| `A3_slotted` | `cond` | Bottom right-angle slot (subtracted) | Mirror about $x$-axis:<br>• Horizontal arm: `[-17.65, +16.25] × [-11.435, -10.935]`<br>• Vertical arm: `[-17.65, -17.15] × [-11.435, -1.035]` | Leaves $2.07\text{ mm}$ center copper bridge along $y \in [-1.035, +1.035]$ |
| `A3_slotted` | `cond` | Modified U-slot (subtracted, symmetric about $y=0$, open toward center/feed) | Union of 7 rectangles ($w_s = 0.5\text{ mm}$, $x_{\text{left}} = -0.35$ **OPEN**, $x_{\text{step}} = +10.65$, $x_{\text{right}} = +17.65$ **CLOSED**):<br>• Inner horizontal arms ($l_3=11.0$, open-ended at `x=-0.35`): `[-0.35, +10.65] × [+1.00, +1.50]` & `[-1.50, -1.00]`<br>• Outward vertical steps ($3.0 \to 8.0$): `[+10.15, +10.65] × [+1.00, +4.00]` & `[-4.00, -1.00]`<br>• Outer horizontal arms ($l_4=7.0$): `[+10.15, +17.65] × [+3.50, +4.00]` & `[-4.00, -3.50]`<br>• Right closing vertical bar ($l_5=8.0$): `[+17.15, +17.65] × [-4.00, +4.00]` | **FIX 1 applied:** NO left vertical bar; closed at right outer radiating edge (`1.0 mm` from `x=+18.65`). Verify outer vs center-line $l_3, l_4$ interpretation ($\pm 0.25\text{ mm}$) & $x_{\text{left}} = 0.0\text{ mm}$ in Phase 3 calibration. |
| `A3_base` & `A3_slotted` | `cond2` | Finite ground plane | `[-30.0, +30.0] × [-25.0, +25.0]` (minus circular probe anti-pad `r_antipad = 1.65 mm`) | $60.0 \times 50.0\text{ mm}$ |
| `A3_slotted` | `hole` / Port P1 | Coaxial probe via port (with `cond2` anti-pad) | Center `(-9.40, 0.0)`, via diameter `1.27 mm`, anti-pad `r_antipad = 1.65 mm` in `cond2`; `P1+` on isolated probe bottom, `P1-` on `cond2` anti-pad perimeter *(or verified RFPro coaxial/vertical-pin feed)* | $x_p = -9.4\text{ mm}$ (Fig. 5). For `A3_base`, calibrate $x_p \approx -6.0\text{ mm}$ for $50\,\Omega$ match at $2260\text{ MHz}$. |

---

#### A4 — Nguyen-Huy et al. (PLOS One, 2026) | Shorting Vias + Coupled Gaps (4 Evolutionary Stages)
- **PDF Cross-Check (Critical Findings from Fig. 1, Fig. 3, Fig. 8, Table 1):**
  - Patch resonant length $L = 9.8\text{ mm}$ is **vertical** (placed along **$y$**: $y \in [-4.9, +4.9]\text{ mm}$). Resonant current flows along **$y$** (verified in Fig. 4b) $\implies$ **E-plane = $y$-$z$ ($\phi = 90^\circ$), H-plane = $x$-$z$ ($\phi = 0^\circ$)**.
  - **Outermost strips ($w_3$) in Ant #4 are CONTINUOUS** (full length $L = 9.8\text{ mm}$, no horizontal split, no vias); ONLY the inner-side strips ($w_2$) have the central horizontal gap $g = 0.14\text{ mm}$ and the **4 corner shorting vias** (2 top, 2 bottom — paper prose says "two shorting pins" referring to two symmetric pairs; Figs. 1, 3, 8, and 12 all unambiguously show **4 shorting vias**).
  - **Total width of Ant #4:** $w_1 + 2w_2 + 2w_3 + 4g = 1.8 + 2(1.86) + 2(1.86) + 4(0.14) = \mathbf{9.80\text{ mm}}$ — an exact $9.8 \times 9.8\text{ mm}$ ($0.15\lambda_0 \times 0.15\lambda_0$ at $4.5\text{ GHz}$) radiator!
  - **Horizontal split arithmetic:** Table 1 lists $L = 9.8\text{ mm}, s = 4.8\text{ mm}, g = 0.14\text{ mm}$; note $2s + g = 9.74\text{ mm}$ vs $L = 9.80\text{ mm}$ ($0.06\text{ mm}$ difference). We enforce flush outer patch edges ($y = \pm 4.90\text{ mm}$) with exact center gap $y \in [-0.07, +0.07]\text{ mm}$ ($s_{\text{eff}} = 4.83\text{ mm}$) as primary, and cross-check $s = 4.80\text{ mm}$ ($L_{\text{side}} = 9.74\text{ mm}$) in Phase 4 because Fig. 10 shows $s$ sensitivity.
  - **Substrate thickness $h$:** Stated as $0.02\lambda_0$ at $4.5\text{ GHz}$ ($\approx 1.33\text{ mm}$); standard Taconic RF-35 thickness is **$h = 1.52\text{ mm}$ (60 mil)** (with $h = 1.27\text{ mm}$ / 50 mil as sensitivity backup calibrated on Ant #1 @ $7.5\text{ GHz}$).
  - **Ground plane:** $30.0 \times 30.0\text{ mm}$ (`[-15.0, +15.0] × [-15.0, +15.0]`) on `cond2` across all 4 stages.

| Cell | Layer | Feature | Exact Coordinates (mm) | Notes |
|---|---|---|---|---|
| `A4_ant1_base` | `cond` | Solid baseline patch | `[-3.40, +3.40] × [-4.90, +4.90]` | $W = 6.8\text{ mm}, L = 9.8\text{ mm}$ |
| `A4_ant1_base` | `hole` / P1 | Coaxial probe feed (with `cond2` anti-pad) | Center `(0.0, -2.00)`, $r_{\text{probe}} = 0.30\text{ mm}$ (or $0.635\text{ mm}$), circular anti-pad in `cond2` (`r_antipad = 1.50 mm` for $r_{\text{probe}}=0.635\text{ mm}$ or `0.70–1.00 mm` for $r_{\text{probe}}=0.30\text{ mm}$) | $d = 2.0\text{ mm}$ from center; target $f_0 \approx 7.5\text{ GHz}$ |
| `A4_ant2_gaps` | `cond` | 3-column gapped patch ($w_1=1.8, w_2=2.0, g=0.14$) | • Center strip: `[-0.90, +0.90] × [-4.90, +4.90]`<br>• Left top/bot: `[-3.04, -1.04] × [+0.07, +4.90]` & `[-4.90, -0.07]`<br>• Right top/bot: `[+1.04, +3.04] × [+0.07, +4.90]` & `[-4.90, -0.07]` | Total width $6.08\text{ mm}$; no shorting vias |
| `A4_ant2_gaps` | `hole` / P1 | Coaxial probe feed (with `cond2` anti-pad) | Center `(0.0, -0.80)`, isolated inside `cond2` anti-pad | $d = 0.8\text{ mm}$; target $f_0 \approx 7.5\text{–}7.85\text{ GHz}$ |
| `A4_ant3_vias` | `cond` | Same copper as `A4_ant2_gaps` | Identical to `A4_ant2_gaps` | $w_1 = 1.8, w_2 = 2.0, g = 0.14$ |
| `A4_ant3_vias` | `hole` | 4 corner shorting vias ($r_v = 0.20\text{ mm}$) | Centers at `(-2.04, +4.40)`, `(-2.04, -4.40)`, `(+2.04, +4.40)`, `(+2.04, -4.40)` | Centered in $w_2$ strips; $d_v = 0.50\text{ mm}$ from $y = \pm 4.90$ |
| `A4_ant3_vias` | `hole` / P1 | Coaxial probe feed (with `cond2` anti-pad) | Center `(0.0, -1.00)`, isolated inside `cond2` anti-pad | $d = 1.0\text{ mm}$; target $f_0 \approx 5.0\text{ GHz}$ |
| `A4_ant4_final` | `cond` | 5-column coupled-gap patch ($w_1=1.8, w_2=1.86, w_3=1.86, g=0.14$) | • Col 0 (center): `[-0.90, +0.90] × [-4.90, +4.90]`<br>• Col $-1$ (top/bot): `[-2.90, -1.04] × [+0.07, +4.90]` & `[-4.90, -0.07]`<br>• Col $+1$ (top/bot): `[+1.04, +2.90] × [+0.07, +4.90]` & `[-4.90, -0.07]`<br>• Col $-2$ (outer continuous): `[-4.90, -3.04] × [-4.90, +4.90]`<br>• Col $+2$ (outer continuous): `[+3.04, +4.90] × [-4.90, +4.90]` | Exact $9.80 \times 9.80\text{ mm}$ square footprint; outermost $w_3$ strips are continuous with no vias |
| `A4_ant4_final` | `hole` | 4 shorting vias on Col $\pm 1$ ($r_v = 0.20\text{ mm}$) | Centers at `(-1.97, +4.40)`, `(-1.97, -4.40)`, `(+1.97, +4.40)`, `(+1.97, -4.40)` | Centered in $w_2$ (`(1.04+2.90)/2 = 1.97`); $d_v = 0.50\text{ mm}$ |
| `A4_ant4_final` | `hole` / P1 | Coaxial probe feed (with `cond2` anti-pad) | Center `(0.0, -1.80)`, isolated inside `cond2` anti-pad | $d = 1.8\text{ mm}$; target $f_0 = 4.50\text{ GHz}$, X-pol $< -40\text{ dB}$ |

---

### 3.3 Track B — Unified 2.45 GHz Baseline & Fair Cross-Method Comparison

- **Common Substrate (ALL Track B cells):** Rogers RT/duroid 5880, $\varepsilon_r = 2.2$, $h = 1.575\text{ mm}$, $\tan\delta = 0.0009$, Cu $t = 35\,\mu\text{m}$ ($\sigma = 5.8 \times 10^7\text{ S/m}$).
- **Common Finite Ground Plane (ALL Track B cells):** $90.0 \times 90.0\text{ mm}$ (`[-45.0, +45.0] × [-45.0, +45.0]`) on `cond2`.
- **Common Orientation & Feed (ALL Track B cells):** Patch centered at `(0, 0)`, resonant length $L = 40.5\text{ mm}$ along **$y$**, width $W = 48.4\text{ mm}$ along **$x$**. $50\,\Omega$ inset microstrip feedline ($W_f = 4.85\text{ mm}$, inset gap $g_i = 1.0\text{ mm}$) enters from bottom ground edge $y = -45.0\text{ mm}$. **E-plane = $y$-$z$ ($\phi = 90^\circ$), H-plane = $x$-$z$ ($\phi = 0^\circ$)**.
- **Port P1 (ALL Track B cells):** `TML` edge port `P1+` on `cond` edge `[-2.425, +2.425]` at `y = -45.0`, paired with explicit negative reference pin `P1-` on `cond2` edge `[-2.425, +2.425]` at `y = -45.0`.

| Cell | Concept | Initial Nominal Coordinates (mm) *(Prior to Phase 5/6 Fine-Tuning)* | Tunable Parameters |
|---|---|---|---|
| `B0_base` | Unified 2.45 GHz Baseline | • Patch (`cond`): `[-24.20, +24.20] × [-20.25, +20.25]` ($W=48.4, L=40.5$)<br>• Inset cutouts (subtracted): `[-3.425, -2.425] × [-20.25, -7.25]` & `[+2.425, +3.425] × [-20.25, -7.25]` ($L_I = 13.0, g_i = 1.0$)<br>• Feedline (`cond`): `[-2.425, +2.425] × [-45.00, -7.25]` ($W_f = 4.85$)<br>• Ground (`cond2`): `[-45.0, +45.0] × [-45.0, +45.0]` | Calibrate $L \in [39.5, 41.2]$ and $L_I \in [11.5, 14.5]$ in Phase 5 to hit exact $f_0 = 2.450 \pm 0.005\text{ GHz}$, $|S_{11}| < -20\text{ dB}$. Lock $L_{\text{cal}}, L_{I,\text{cal}}$ for B1–B4. |
| `B1_slot_bw` | Sze (2000) Right-Angle + Modified U-Slot | Built on `B0_base` footprint ($W=48.4, L=L_{\text{cal}}$), slot width $w_s = 0.8\text{ mm}$:<br>• Left/Right-angle slots ($1.5\text{ mm}$ from edges, clearing inset at $|x|=3.425$):<br>&nbsp;&nbsp;– Long vertical arms ($l_2=36.5$): `[-22.70, -21.90] × [-18.75, +17.75]` & `[+21.90, +22.70] × [-18.75, +17.75]`<br>&nbsp;&nbsp;– Short horizontal arms ($l_1=18.0$, along bottom edge): `[-22.70, -4.70] × [-18.75, -17.95]` & `[+4.70, +22.70] × [-18.75, -17.95]`<br>• Modified U-slot in upper ($+y$) half opposite inset (**FIX 1:** **OPEN-ENDED** at lower tips `y = +1.0`, **CLOSED** at top outer end `y = +19.0`):<br>&nbsp;&nbsp;– Lower arms ($l_3=11.0$, span $4.0$, open-ended at `y=+1.0`): `[-2.0, -1.2]` & `[+1.2, +2.0] × [+1.0, +12.0]`<br>&nbsp;&nbsp;– Outward steps ($4.0 \to 10.0$): `[-5.0, -1.2]` & `[+1.2, +5.0] × [+11.2, +12.0]`<br>&nbsp;&nbsp;– Upper arms ($l_4=7.0$, span $10.0$): `[-5.0, -4.2]` & `[+4.2, +5.0] × [+11.2, +19.0]`<br>&nbsp;&nbsp;– Top closing horizontal bar: `[-5.0, +5.0] × [+18.2, +19.0]` | Tune $l_2, l_3, l_4, l_5$ and inset depth $L_I$ to merge $TM_{01}$ & $TM_{0\delta}$ centered at $2.45\text{ GHz}$ for $> 2\times$ BW vs `B0_base`. |
| `B2_via_gap_mini` | Nguyen-Huy (2026) 5-Strip + 4 Vias | Exact same outer footprint as `B0_base` ($W = 48.40, L = L_{\text{cal}}$), gap $g = 0.40\text{ mm}$:<br>• Col 0 (center, $w_1=9.20$): `[-4.60, +4.60] × [-20.25, +20.25]` with inset cut `[-3.425, -2.425]` & `[+2.425, +3.425]` ($1.175\text{ mm}$ side rails)<br>• Col $\pm 1$ ($w_2=9.40$, split at $y=0$): `[-14.40, -5.00]` & `[+5.00, +14.40] × ([+0.20, +20.25] ∪ [-20.25, -0.20])`<br>• Col $\pm 2$ ($w_3=9.40$, continuous): `[-24.20, -14.80]` & `[+14.80, +24.20] × [-20.25, +20.25]`<br>• 4 shorting vias (`hole`, $r_v=0.50\text{ mm}$): `(±9.70, ±18.75)` ($d_v = 1.50\text{ mm}$ from top/bottom edges) | **Option (a) locked:** Keep outer footprint fixed at $48.4 \times L_{\text{cal}}$; tune $g \in [0.25, 0.40]\text{ mm}$, $d_v$, and $L_I$ to maximize downward frequency shift while maintaining $|S_{11}| < -15\text{ dB}$ and X-pol $< -30\text{ dB}$. Report equivalent area miniaturization $1 - (f_{B2}/f_{B0})^2$. |
| `B3_h_dgs` | Sung (2003) H-Shaped DGS | • Top `cond`: **Identical** to calibrated `B0_base`<br>• Bottom `cond2`: `[-45.0, +45.0] × [-45.0, +45.0]` minus H-DGS centered under inset feed (initial scaled dimensions, refined via `B3_h_dgs_cal` 2-port line first):<br>&nbsp;&nbsp;– Left/Right vertical bars ($L_d=15.0, W_d=3.0$): `[-5.425, -2.425]` & `[+2.425, +5.425] × [-20.75, -5.75]` ($d = 0.5\text{ mm}$)<br>&nbsp;&nbsp;– Center transverse gap ($g=0.5$): `[-2.425, +2.425] × [-13.50, -13.00]` | First tune $(L_d, W_d, g)$ on 2-port `B3_h_dgs_cal` for $|S_{21}| < -20\text{ dB}$ at $2f_0 = 4.90\text{ GHz}$; then optimize offset $d$ on `B3_h_dgs`. |
| `B4_varactor_em` | Khidre (2015) Capacitor-Loaded Slot | • Top `cond`: Calibrated `B0_base` minus central transverse slot `[-12.50, +12.50] × [-0.25, +0.25]` ($w_s = 25.0\text{ mm} \approx 0.52 W$, $l_s = 0.50\text{ mm}$; clears inset end at $y = -7.25\text{ mm}$ by $7.0\text{ mm}$)<br>• Bottom `cond2`: Solid `[-45.0, +45.0] × [-45.0, +45.0]`<br>• Port P2: Internal differential gap port across `y = -0.25` (`P2-`) and `y = +0.25` (`P2+`), `x ∈ [-0.40, +0.40]` | Sweep $C \in \{0\text{ (open)}, 0.2, 0.31, 0.4, 0.5, 0.74, 1.0, 2.0, 4.0\text{ pF}\}$ via EM-Circuit co-sim; tune $w_s$ and $L_I$ if needed for dual-band $|S_{11}| < -10\text{ dB}$ across Region 1. |

---

## 4. Substrate, Port, Mesh & Solver Standardization

### 4.1 `.subst` Layer Stack Standardization (No Infinite Bottom Cover)

Every substrate file in both Track A and Track B uses an **Open-Top / Open-Bottom** finite-ground stackup:

```text
  [ FreeSpace / Air (Infinite Upper Half-Space) ]
  ------------------------------------------------ Interface 2
  cond   (Strip, Copper: sigma = 5.8e7 S/m, t = 35 um, expand = True upward)
  [ Dielectric: er, tan_delta, thickness = h ]     <-- hole (Conducting Via: Copper, sheet/cylindrical wall)
  ------------------------------------------------ Interface 1
  cond2  (Strip, Copper: sigma = 5.8e7 S/m, t = 35 um, expand = True downward)
  [ FreeSpace / Air (Infinite Lower Half-Space) ]  <-- NO Cover! Allows true finite-ground diffraction & back-lobe / DGS radiation
```

| Substrate File | Material | $\varepsilon_r$ | $\tan\delta$ | $h$ (mm) | Copper $t$ (µm) | Used By |
|---|---|---|---|---|---|---|
| `rt5880_0p508mm.subst` | Rogers RT/duroid 5880 | `2.2` | `0.0009` | `0.508` | `35` | A1 |
| `rt5880_3p175mm.subst` | Rogers RT/duroid 5880 | `2.2` | `0.0009` | `3.175` | `35` | A2 |
| `ro3003_1p524mm.subst` | Rogers RO3003 | `3.0` | `0.0013` | `1.524` | `35` | A3 |
| `rf35_1p520mm.subst` | Taconic RF-35 | `3.5` | `0.0018` | `1.520` *(cal vs 1.27)* | `35` | A4 |
| `rt5880_1p575mm.subst` | Rogers RT/duroid 5880 | `2.2` | `0.0009` | `1.575` | `35` | B0, B1, B2, B3, B4 |

### 4.2 Port Configuration Rules

| Feed / Loading Type | Designs | Momentum / RFPro Port Calibration & Pin Pairing |
|---|---|---|
| **Inset Microstrip Edge Feed** | A1, B0–B4 | **TML (`TML (Zero Length)` or `Direct`) Port (`50 Ω`):** Positive edge pin on `cond` at the outer edge of the microstrip line; explicit Negative reference pin directly underneath on `cond2` finite ground plane. **FIX 3 calibration rule:** Before running `A1_base`, verify on a plain 50-ohm through-line (no H-DGS) on finite `cond2` that the chosen port mode achieves `|S11| < -25 dB` and clean linear 50-ohm phase across `1.5–6.5 GHz`. |
| **Coaxial Probe Feed** | A2, A3, A4 | **FIX 2 (Anti-Pad Rule — No Shorted Vias):** Do **NOT** connect a solid conducting `hole` via directly between `cond` and solid `cond2` while placing a port across `cond`–`cond2`, as the via will short-circuit the port. Carve a circular anti-pad clearance hole in `cond2` around the probe center (`r_antipad ≈ 1.5–1.8 mm` for SMA) and feed between the bottom of the probe via (`P1+`, isolated inside the anti-pad) and the `cond2` anti-pad perimeter (`P1-`) — **OR** use RFPro's native coaxial/vertical-pin feed formulation with a verified open-circuit / 50-ohm sanity check. |
| **Internal Lumped-Element Slot Port** | A2 (`P2`), B4 (`P2`) | **Differential Internal Edge Port (`Direct` / `None` calibration, `50 Ω` reference):** Positive edge pin on one side of the $0.5\text{ mm}$ slot (`cond`), Negative edge pin directly opposite across the $0.5\text{ mm}$ slot (`cond`). Zero connection to `cond2` so series slot current flows purely across the gap. |

### 4.3 Momentum 2.5D Solver & Mesh Settings

- **Solver Mode:** **Momentum Microwave** (Full-wave 2.5D MoM with full Green's function retardation — NEVER Momentum RF quasi-static, which omits radiation).
- **Metal Model:** Thick conductor model (`35 µm` Cu) or Sheet conductor with finite conductivity (`5.8e7 S/m`) — use **Sheet with surface impedance** for thin `0.14 mm` gaps in A4 to avoid excessive vertical wall unknowns, and verify thick vs sheet consistency on B0.
- **Mesh Controls:**
  - `Edge Mesh`: **ENABLED** on all designs (auto edge width or explicit $\approx \text{min\_gap}/2$).
  - `Cells / Wavelength`: **20 cells/$\lambda$** at $f_{\max}$ for A1, A2, A3, B0, B1, B3, B4; **30–40 cells/$\lambda$** (with explicit local mesh refinement along the $0.14\text{ mm}$ coupled gaps and via perimeters) for **A4** and **B2** ($0.40\text{ mm}$ gaps).
  - `Arc Resolution`: `30°` (12-sided polygon) for shorting vias ($r_v = 0.2\text{ mm}$) and probe vias.
- **Adaptive Frequency Sweeps:**

| Design(s) | Sweep Range (GHz) | Sweep Type | Max Adaptive Samples | Discrete Far-Field / Current Frequencies |
|---|---|---|---|---|
| **A1** (Sung 2003) | `1.50 – 6.50` | Adaptive (AFS) | `100` | `f0 (~1.82)`, `2*f0 (~3.64)`, `3*f0 (~5.46)` GHz |
| **A2** (Khidre 2015) | `1.50 – 4.50` | Adaptive (AFS) | `100` | `2.45` (base); `f1 (~2.275)`, `f2 (~3.95)` + swept `(f1, f2)` |
| **A3** (Sze 2000) | `2.00 – 2.45` | Adaptive (AFS) | `80` | `2.26` (base); `f_low (~2.21)`, `f_c (~2.224)`, `f_high (~2.24)` GHz |
| **A4** (Nguyen-Huy 2026) | `3.50 – 8.50` *(Ant 1–3)*; `4.00 – 5.00` *(Ant 4 fine)* | Adaptive (AFS) | `100` | `7.50` (Ant 1/2), `5.00` (Ant 3), `4.50` (Ant 4) GHz |
| **B0, B1, B2, B4** | `1.20 – 5.00` *(narrowed around resonance for fine check)* | Adaptive (AFS) | `100` | `2.45` GHz (B0/B1), miniaturized `f0` (B2), `(f1, f2)` per $C$ (B4) |
| **B3** (H-DGS) | `1.50 – 8.00` | Adaptive (AFS) | `120` | `2.45`, `4.90` ($2f_0$), `7.35` ($3f_0$) GHz |

### 4.4 Far-Field Cut Definitions (Ludwig-3 Co-Pol / X-Pol Standard)

- **Coordinate Alignment:**
  - When resonant current is along **$x$** (**A2, A3**):
    - **E-plane:** $\phi = 0^\circ$ ($x$-$z$ plane), $-180^\circ \le \theta \le +180^\circ$ ($1^\circ$ step); Co-pol = $E_\theta$, X-pol = $E_\phi$.
    - **H-plane:** $\phi = 90^\circ$ ($y$-$z$ plane), $-180^\circ \le \theta \le +180^\circ$ ($1^\circ$ step); Co-pol = $E_\phi$, X-pol = $E_\theta$.
  - When resonant current is along **$y$** (**A1, A4, B0–B4**):
    - **E-plane:** $\phi = 90^\circ$ ($y$-$z$ plane), $-180^\circ \le \theta \le +180^\circ$ ($1^\circ$ step); Co-pol = $E_\theta$, X-pol = $E_\phi$.
    - **H-plane:** $\phi = 0^\circ$ ($x$-$z$ plane), $-180^\circ \le \theta \le +180^\circ$ ($1^\circ$ step); Co-pol = $E_\phi$, X-pol = $E_\theta$.
- **Reported Quantities per Design:** Peak/broadside ($\theta = 0^\circ$) Realized Gain (dBi), IEEE Gain (dBi), Directivity (dBi), Radiation Efficiency (%), Front-to-Back Ratio $\text{F/B} = G(\theta=0^\circ) - G(\theta=180^\circ)$ (dB), and Cross-Polarization Discrimination $\text{XPD} = G_{\text{co}}(\theta=0^\circ) - \max_{|\theta|\le \theta_{3\text{dB}}} G_{\text{xpol}}(\theta)$ (dB).

---

## 5. EM-Circuit Co-Simulation Plan (A2 & B4)

This exact 6-step workflow applies to both **A2** (Khidre 2015) and **B4** (Track B varactor/capacitor-loaded slot):

1. **Single-Run 2-Port Momentum EM Extraction (`A2_slot_em` / `B4_varactor_em`):**
   - Run ONE broadband Momentum Microwave EM simulation with:
     - **Port 1:** Feed port (`50 Ω` coaxial probe via in A2; `50 Ω` inset `TML` port in B4).
     - **Port 2:** Internal differential gap port across the $0.5\text{ mm}$ slot center (`+` and `-` pins on opposite sides of the slot).
   - Enable field/current storage across the adaptive frequency sweep (or at dense discrete frequencies covering $f_1$ and $f_2$) so Port-1 and Port-2 elementary far-field basis patterns $\vec{E}_1(\theta,\phi,f)$ and $\vec{E}_2(\theta,\phi,f)$ are saved.
   - Export the 2-port Touchstone matrix `*_em2p.s2p` and generate the ADS `emModel` + schematic symbol via `empro.toolkit.analysis.generateSubCircuit(...)`.
2. **Schematic Co-Simulation Testbench (`A2_cosim_tb` / `B4_varactor_tb`):**
   - Programmatically create an ADS Schematic (`keysight.ads.de.db_uu.create_schematic`) containing:
     - `TermG` (`Num=1`, `Z=50 Ohm`) connected to Port 1 of the 2-port `emModel` (or `S2P` fallback referencing `*_em2p.s2p` — verified identical to `< 1e-6 dB`).
     - Port 2 of the `emModel` connected to a series `C` + `R_s` + `L_p` branch to Schematic Ground (for differential Port 2, connecting Port 2 to ground through $Z_L(C)$ places $Z_L(C)$ directly across the differential slot terminals!).
     - `S_Param` controller (`Start=1.5 GHz`, `Stop=4.5 GHz` for A2 / `5.0 GHz` for B4, `Step=2 MHz`) + `ParamSweep` over variable `C_val`.
3. **Two-Tier Capacitance Sweep:**
   - **Tier 1 (Ideal Lossless Capacitor, $R_s = 0\,\Omega, L_p = 0\text{ nH}$):** Matches Khidre Fig. 5 (HFSS ideal capacitor sweep):
     - A2 sweep: `C_val = [1e-6 (open), 0.31, 0.40, 0.50, 0.60, 0.74, 1.0, 2.0, 4.0, 1e6 (short)] pF`.
     - B4 sweep: `C_val = [1e-6 (open), 0.20, 0.31, 0.40, 0.50, 0.74, 1.0, 2.0, 4.0, 1e6 (short)] pF`.
   - **Tier 2 (Realistic SMD / Varactor Parasitics):** Re-run Region 1 (`0.31–0.74 pF`) with Skyworks SMV1430 / 0402 chip-capacitor parasitics ($R_s = 0.8\text{–}1.5\,\Omega$, $L_p = 0.45\text{ nH}$) to quantify the realistic $I^2 R$ gain reduction at $f_2$ (~7 dBi at $f_1$ vs ~5 dBi at $f_2$ reported in Khidre Section II-C).
4. **S-Parameter Execution & Resonance Tracking:**
   - Execute `hpeesofsim.exe` via `keysight.edatoolbox.ads.CircuitSimulator.run_netlist(...)`.
   - Parse `.ds` via `keysight.ads.dataset`, automatically detect $(f_1(C), f_2(C))$, compute frequency ratio $f_2/f_1$, $-10\text{ dB}$ bandwidths, and export per-$C$ `.s1p` files + sweep summary CSV.
5. **Loaded Far-Field Radiation Pattern Extraction at Each $C$ Value:**
   - At each resonant frequency $f_r \in \{f_1(C), f_2(C)\}$ for selected capacitances (e.g., $C = 0.31, 0.50, 0.74\text{ pF}$):
     - Compute the exact reflection coefficient of the loading impedance $\Gamma_L(f_r) = \frac{Z_L(f_r) - Z_0}{Z_L(f_r) + Z_0}$, where $Z_L = R_s + j\omega L_p + \frac{1}{j\omega C}$.
     - With unit incident wave $a_1 = 1$ at Port 1, solve the 2-port scattering boundary condition $a_2 = \Gamma_L b_2 = \Gamma_L (S_{21} a_1 + S_{22} a_2)$ to obtain the exact complex port excitation vector:
       $$a_1 = 1, \qquad a_2(C, f_r) = \frac{\Gamma_L(f_r)\, S_{21}(f_r)}{1 - \Gamma_L(f_r)\, S_{22}(f_r)}$$
     - Feed $(a_1, a_2)$ into RFPro `CircuitExcitation` / multiport far-field superposition $\vec{E}_{\text{loaded}}(\theta,\phi) = a_1 \vec{E}_1 + a_2 \vec{E}_2$. **FIX 3 power normalization rule:** Realized gain superposition MUST normalize radiated intensity by the incident Port-1 power $P_{\text{inc}} = \frac{1}{2}|a_1|^2$ so that both impedance mismatch at Port 1 ($1 - |S_{11,\text{loaded}}|^2$) and ohmic $I^2 R_s$ dissipation in Port 2 are accurately reflected. Cross-check against direct RFPro lumped-$C$ simulation at $C = 0.50\text{ pF}$.
6. **Cross-Check:** For the key validation point ($C = 0.50\text{ pF}$ in A2 and B4), cross-check the superposed far-field pattern against a direct RFPro simulation with an explicit lumped capacitor component placed across the slot (must agree within `< 0.2 dB` in gain and `< 0.5%` in $f_1, f_2$).

---

## 6. Phased Execution Roadmap & Quantitative Validation Gates

Each phase MUST pass its quantitative Gate before moving to the next phase.

### Phase 1: Track A1 — Sung, Kim, & Kim (2003) [H-Shaped DGS]
- **Tasks:**
  - **Step 1a (`A1_line50_cal`):** Build `TrackA_Validation_wrk`, `rt5880_0p508mm.subst`, and run a plain 50-ohm through-line (no H-DGS) on finite `cond2` (`1.5–6.5 GHz`) to verify port calibration (`|S11| < -25 dB`, linear phase).
  - **Step 1b (`A1_dgs_2port_cal`):** Run 2-port H-DGS stopband pre-check (`|S21| < -20 dB` near 2nd/3rd harmonics).
  - **Step 1c (`A1_base`):** Calibrate `A1_base` (Fig. 1 `W_I=W_d=W_f=1.8 mm` vs text `W_I=W_d=2.0 mm, W_f=1.565 mm` to lock best match to `1.82 GHz`).
  - **Step 1d (`A1_dgs`):** Simulate `A1_dgs` over `1.5–6.5 GHz`, export `.s1p`, E/H-plane far-field CSVs at `f0` and `2*f0`, geometry check PNGs, validation overlay plot, and KPI metrics JSON.
- **Pass/Fail Gate 1:**
  - `A1_line50_cal`: `max(|S11|) < -25 dB` and smooth linear `phase(S21)` across `1.5–6.5 GHz`.
  - `A1_base`: $f_0 \in [1.78, 1.86]\text{ GHz}$ (target $1.82\text{ GHz}$), $|S_{11}(f_0)| < -15\text{ dB}$, clear 2nd-harmonic resonance near $3.55\text{–}3.75\text{ GHz}$ ($|S_{11}| < -8\text{ dB}$), broadside gain $4.5\text{–}6.0\text{ dBi}$.
  - `A1_dgs`: $f_0$ shift $< 2\%$ from `A1_base`, $|S_{11}(f_0)| < -10\text{ dB}$, 2nd-harmonic suppression **$\ge 15\text{ dB}$** in radiated power / $|S_{11}(2f_0)| > -2\text{ dB}$ (target $> 20\text{ dB}$), broadside gain drop at $f_0$ **$< 0.5\text{ dB}$** (target $\approx 4.8\text{ dBi}$), F/B $\ge 10\text{ dB}$.

### Phase 2: Track A2 — Khidre, Yang, & Elsherbeni (2015) [Varactor/Capacitor-Loaded Slot]
- **Tasks:** Build `rt5880_3p175mm.subst`, simulate `A2_base` and 2-port `A2_slot_em` (`1.5–4.5 GHz`), build `A2_cosim_tb`, run Tier-1 (ideal) & Tier-2 (parasitic) $C$ sweeps, extract loaded E/H-plane patterns at $C = 0.5\text{ pF}$ ($f_1, f_2$) and cross-check direct lumped capacitor in RFPro.
- **Pass/Fail Gate 2:**
  - `A2_base`: $f_0 \in [2.40, 2.50]\text{ GHz}$ (target $2.45\text{ GHz}$).
  - `A2_cosim` at $C = 0.5\text{ pF}$: $f_1 \in [2.20, 2.34]\text{ GHz}$ (target $2.275\text{ GHz}$), $f_2 \in [3.80, 4.10]\text{ GHz}$ (target $3.95\text{ GHz}$), both bands matched ($|S_{11}| < -10\text{ dB}$) and exhibiting fundamental broadside $TM_{01}$ patterns with broadside gain $\approx 6.5\text{–}7.5\text{ dBi}$ ($f_1$) and $\approx 4.5\text{–}6.5\text{ dBi}$ ($f_2$, depending on $R_s$).
  - Region 1 sweep ($C = 0.31\text{–}0.74\text{ pF}$): tunable ratio $f_2/f_1$ spans at least `1.45` to `1.85+` (target `1.45–1.93`), matching the Region 1/2/3 trends of Khidre Fig. 5.

### Phase 3: Track A3 — Sze & Wong (2000) [Right-Angle + Modified U-Slot, RO3003]
- **Tasks:** Build `ro3003_1p524mm.subst`, simulate `A3_base` and `A3_slotted` (`2.0–2.45 GHz`), execute $w_s$ (`0.5` vs `1.0 mm` right-angle slot) & U-slot $x$-anchor sensitivity check, export `.s1p` and E/H-plane patterns at $f_{\text{low}}, f_c, f_{\text{high}}$.
- **Pass/Fail Gate 3:**
  - `A3_base`: $f_0 \in [2.22, 2.30]\text{ GHz}$ (target $2.260\text{ GHz}$), $-10\text{ dB}$ BW $\approx 1.0\text{–}1.3\%$ (target $1.1\%$).
  - `A3_slotted`: Dual closely-spaced modes ($TM_{10}, TM_{\delta 0}$) merged into a continuous $-10\text{ dB}$ band around $2.18\text{–}2.28\text{ GHz}$, BW **$\ge 2.0\times$ `A3_base`** (target $\approx 53\text{ MHz} / 2.4\%$, $\approx 2.2\times$), peak broadside gain $\ge 4.8\text{ dBi}$ (target $5.3\text{ dBi}$), consistent broadside polarization across both modes.

### Phase 4: Track A4 — Nguyen-Huy et al. (2026) [Shorting Vias + Coupled Gaps]
- **Tasks:** Build `rf35_1p520mm.subst`, calibrate $h$ ($1.52\text{ mm}$ vs $1.27\text{ mm}$ if needed) on `A4_ant1_base`, simulate all 4 evolutionary stages (`A4_ant1_base` $\to$ `A4_ant2_gaps` $\to$ `A4_ant3_vias` $\to$ `A4_ant4_final`) with fine $0.14\text{ mm}$ edge meshing (`30–40 cells/λ`), export `.s1p`, E/H-plane patterns (Co-pol & X-pol), and surface currents.
- **Pass/Fail Gate 4:**
  - Monotonic evolutionary resonance progression verified: Ant #1 $\approx 7.3\text{–}7.7\text{ GHz}$ $\to$ Ant #2 $\approx 7.4\text{–}8.0\text{ GHz}$ $\to$ Ant #3 $\approx 4.8\text{–}5.3\text{ GHz}$ $\to$ Ant #4 $\in [4.35, 4.65]\text{ GHz}$ (target $4.50\text{ GHz}$, $\approx 40\%$ frequency reduction).
  - `A4_ant4_final`: $|S_{11}(f_0)| < -12\text{ dB}$, $-10\text{ dB}$ BW $\approx 40\text{–}80\text{ MHz}$, broadside gain $4.5\text{–}5.5\text{ dBi}$ (target $5.1\text{ dBi}$), broadside X-pol **$< -35\text{ dB}$** (target $< -40\text{ dB}$).

### Phase 5: Track B0 — Unified 2.45 GHz Baseline Calibration
- **Tasks:** Build `TrackB_Unified245_wrk`, `rt5880_1p575mm.subst` ($90 \times 90\text{ mm}$ finite `cond2` ground), run parametric calibration of `(L, L_I)` on `B0_base`, export full reference dataset (`1.2–8.0 GHz` S11, E/H-plane patterns at $2.45\text{ GHz}$ and $4.90\text{ GHz}$, radiation efficiency, gain, F/B, X-pol).
- **Pass/Fail Gate 5:**
  - $f_0 = 2.450 \pm 0.005\text{ GHz}$, $|S_{11}(f_0)| < -20\text{ dB}$, clean fundamental broadside $TM_{01}$ pattern ($\text{gain} \approx 6.5\text{–}7.5\text{ dBi}$, $\text{efficiency} > 85\%$, $\text{X-pol} < -25\text{ dB}$). Lock `(W, L_cal, L_I_cal)` as immutable baseline.

### Phase 6: Track B1–B4 Tuning, Co-Simulation & Master Comparison Export
- **Tasks:** Build and tune `B1_slot_bw`, `B2_via_gap_mini`, `B3_h_dgs` (preceded by `B3_h_dgs_cal`), and `B4_varactor_em` + `B4_varactor_tb` on the exact locked `B0_base` platform; compile `data/track_b/master_comparison_summary.csv`, comparative plots in `figures/track_b/`, and final summary report in `reports/`.
- **Pass/Fail Gate 6:**
  - `B1_slot_bw`: Centered near $2.45\text{ GHz}$, $-10\text{ dB}$ BW **$\ge 2.0\times$ `B0_base`**, broadside gain within $1.5\text{ dB}$ of `B0_base`.
  - `B2_via_gap_mini`: Exact `B0_base` outer footprint ($48.4 \times L_{\text{cal}}$), resonant frequency reduced by **$\ge 25\%$** (target $30\text{–}40\%$), $|S_{11}| < -15\text{ dB}$, X-pol **$< -30\text{ dB}$**.
  - `B3_h_dgs`: Fundamental $f_0$ within $\pm 1.5\%$ of $2.45\text{ GHz}$, 2nd-harmonic ($\approx 4.9\text{ GHz}$) suppression **$\ge 15\text{ dB}$** (target $> 20\text{ dB}$), fundamental broadside gain drop **$< 0.5\text{ dB}$**.
  - `B4_varactor`: Clear dual-band tunable $(f_1, f_2)$ response across Region 1 capacitance sweep with $|S_{11}| < -10\text{ dB}$ at both bands, tunable ratio $f_2/f_1 \ge 1.4\times$, and verified fundamental broadside patterns at both $f_1$ and $f_2$.

---

## 7. Risk Register & Open Questions for Approval

### 7.1 Technical Risk Register

| ID | Risk / Ambiguity | Impact | Mitigation Plan |
|---|---|---|---|
| **R1** | **A1 (Sung 2003) Dimension & Ground Discrepancies:** Text says $W_I = W_d = 2.0\text{ mm}$; Fig. 1 says $W_I = W_d = 1.8\text{ mm}$ and $W_f = 1.8\text{ mm}$ (vs analytical $50\,\Omega$ $W_f = 1.57\text{ mm}$); ground size unstated; $d = 0.1\text{ mm}$ sign. | $\pm 20\text{–}40\text{ MHz}$ shift in $f_0$ or stopband center. | Run 2-port H-DGS stopband pre-check + 2-point baseline check (Fig. 1 vs text dimensions) in Phase 1 before finalizing `A1_dgs`. |
| **R2** | **A3 (Sze 2000) RO3003 Slot Width & U-Slot $x$-Anchor:** Fig. 5 caption states $w_s = 0.5\text{ mm}$ (single symbol in Fig. 1), while prose says right-angle slots match Antenna 2 ($1.0\text{ mm}$); U-slot $x$-anchor differs by $0.35\text{ mm}$ ($x_{\text{left}}=-0.35$ vs $0.0\text{ mm}$). | Could detune the sensitive $1.03$ mode ratio ($f_{\delta 0}/f_{10}$) and split the dual band. | Run a quick 2×2 calibration matrix in Phase 3 (`w_s_RA ∈ {0.5, 1.0} mm`, `x_left ∈ {-0.35, 0.0} mm`) and lock the variant matching Fig. 5(a) (`2197–2250 MHz`). |
| **R3** | **A4 (Nguyen-Huy 2026) Unstated Thickness $h$ & $0.14\text{ mm}$ Mesh Convergence:** Thickness given only as $0.02\lambda_0$ at $4.5\text{ GHz}$ ($\approx 1.33\text{ mm}$); $2s + g = 9.74\text{ mm} \neq 9.80\text{ mm}$; $0.14\text{ mm}$ gaps are highly sensitive ($\pm 0.02\text{ mm} \to \pm 75\text{ MHz}$ per Fig. 9). | Frequency offset or coarse-mesh under-prediction of slow-wave capacitance $C_2, C_3$. | Calibrate $h = 1.52\text{ mm}$ (standard 60 mil RF-35) vs $1.27\text{ mm}$ on `A4_ant1_base` ($7.5\text{ GHz}$); enforce `30–40 cells/λ` + local gap edge meshing; optionally cross-check `A4_ant4_final` with ADS 3D `FemEngine.exe` (licensed on this machine!) since the paper used 3D FEM. |
| **R4** | **2.5D MoM vs. 3D FEM Differences on Thick/Finite-Ground Substrates (A2, A4):** Momentum 2.5D assumes infinite dielectric slab laterally while modeling finite `cond2` ground metallization; papers A2 & A4 simulated finite dielectric + ground in HFSS (3D FEM). | Minor shift ($\sim 1\text{–}3\%$) in $f_0$ and back-lobe level (especially for thick $h = 3.175\text{ mm}$ in A2 and compact $30\times 30\text{ mm}$ ground in A4). | Document any systematic 2.5D-vs-3D offset transparently; optionally run a single 3D FEM spot-check via RFPro `FemEngine` on A2/A4 if Momentum deviates $> 3\%$ from published HFSS curves. |
| **R5** | **Finite Ground Plane Mesh Size & Runtime:** Modeling `100 × 100 mm` finite `cond2` ground up to `6.5–8.0 GHz` with edge meshing increases MoM matrix unknowns. | Longer solve times (`2–10 min` per broadband sweep). | Use `e_sim_momentum_pk8` multithreaded acceleration (confirmed licensed), disable unnecessary thick-metal sidewalls on `cond2`, and keep AFS max samples bounded (`80–120`). |
| **R6** | **ADS Python Environment Quirks:** `HPEESOF_DIR` is not set globally; `skrf` is not installed; `keysight.ads.dds` must be imported before `keysight.ads.dataset` in automation mode. | Import errors if scripts are launched from bare shell. | Centralize all environment setup in `scripts/env_ads.ps1` and use `keysight.datatools` + `numpy` for Touchstone/dataset I/O. |

### 7.2 Approved Decisions (Locked)

1. **Automation Engine — APPROVED:** Use **ADS 2027 RFPro Momentum Microwave** headlessly (`MomEngine.exe`), saving standard ADS workspaces/layouts/substrates/schematics in `ads_workspaces/`. Optional 3D `FemEngine` spot-check ONLY if A2 or A4 deviates `> 3%` from published HFSS curves.
2. **A2 & B4 Capacitor Model Scope — APPROVED BOTH:** Run **Tier 1** (ideal lossless `C`, matching Khidre Fig. 5) **AND Tier 2** (realistic SMD/varactor parasitics `R_s, L_p`) to capture both ideal tuning and the realistic $f_2$ gain drop trade-off.
3. **B2 Miniaturization Convention — Option (a) LOCKED:** Keep the exact locked `B0_base` outer footprint (`48.4 × L_cal`) to demonstrate the downward frequency shift directly (matching Nguyen-Huy's methodology), and report the equivalent area miniaturization percentage $1 - (f_{B2}/f_{B0})^2$.
4. **Python Post-Processing Environment — LOCKED:** Use ADS 2027's built-in Python stack (`keysight.ads.dataset`, `keysight.datatools`, `numpy`, `scipy`, `pandas`, `matplotlib`). No `scikit-rf` installation required.
