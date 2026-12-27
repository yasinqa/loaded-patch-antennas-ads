"""Part 3: Publication-Grade 2x2 Vector Equivalent Circuit Diagram.

Generates textbook-quality IEEE-style RLC / Transmission-Line equivalent circuits
for all 4 microstrip patch loading mechanisms:
  (a) Slot-Loaded (A3 / B1 — Sze & Wong, IEEE TAP 2000)
  (b) Via + Coupled-Gap Slow-Wave (A4 / B2 — Nguyen-Huy et al., PLOS One 2026)
  (c) H-Shaped DGS (A1 / B3 — Sung, Kim, & Kim, IEEE AWPL 2003)
  (d) Varactor-Loaded Slot (A2 / B4 — Khidre, Yang, & Elsherbeni, IEEE TAP 2015)

Outputs:
  - figures/circuits/equivalent_circuits_4methods.svg
  - figures/circuits/equivalent_circuits_4methods.png (300 DPI)
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
import numpy as np

ROOT = Path(r"g:\uni\MicroWave and antena\project")
OUT_DIR = ROOT / "figures" / "circuits"


def draw_resistor(ax, x0, y0, x1, y1, lw=1.6, color="#1a1a1a", n_peaks=6, amp=0.14):
    dx, dy = x1 - x0, y1 - y0
    L = float(np.hypot(dx, dy))
    ux, uy = dx / L, dy / L
    nx, ny = -uy, ux
    lead = 0.22 * L
    body = L - 2 * lead
    xs, ys = [x0, x0 + ux * lead], [y0, y0 + uy * lead]
    step = body / (n_peaks * 2)
    for i in range(n_peaks * 2):
        s = lead + (i + 0.5) * step
        side = amp if (i % 2 == 0) else -amp
        xs.append(x0 + ux * s + nx * side)
        ys.append(y0 + uy * s + ny * side)
    xs.extend([x1 - ux * lead, x1])
    ys.extend([y1 - uy * lead, y1])
    ax.plot(xs, ys, color=color, linewidth=lw, solid_capstyle="round", solid_joinstyle="round", zorder=3)


def draw_inductor(ax, x0, y0, x1, y1, lw=1.6, color="#1a1a1a", n_loops=4, r=0.13):
    dx, dy = x1 - x0, y1 - y0
    L = float(np.hypot(dx, dy))
    ux, uy = dx / L, dy / L
    nx, ny = -uy, ux
    body = 2 * r * n_loops
    if body > 0.72 * L:
        r = 0.72 * L / (2 * n_loops)
        body = 2 * r * n_loops
    lead = 0.5 * (L - body)
    xs, ys = [x0, x0 + ux * lead], [y0, y0 + uy * lead]
    t = np.linspace(0, np.pi, 24)
    for k in range(n_loops):
        sc = lead + (2 * k + 1) * r
        for tv in t:
            s = sc - r * np.cos(tv)
            h = r * 1.15 * np.sin(tv)
            xs.append(x0 + ux * s + nx * h)
            ys.append(y0 + uy * s + ny * h)
    xs.append(x1)
    ys.append(y1)
    ax.plot(xs, ys, color=color, linewidth=lw, solid_capstyle="round", zorder=3)


def draw_capacitor(ax, x0, y0, x1, y1, lw=1.6, color="#1a1a1a", gap=0.12, plate=0.34, varactor=False):
    dx, dy = x1 - x0, y1 - y0
    L = float(np.hypot(dx, dy))
    ux, uy = dx / L, dy / L
    nx, ny = -uy, ux
    mid = 0.5 * L
    p1 = mid - 0.5 * gap
    p2 = mid + 0.5 * gap
    ax.plot([x0, x0 + ux * p1], [y0, y0 + uy * p1], color=color, lw=lw, zorder=3)
    ax.plot([x0 + ux * p2, x1], [y0 + uy * p2, y1], color=color, lw=lw, zorder=3)
    for pp in (p1, p2):
        ax.plot(
            [x0 + ux * pp - nx * plate / 2, x0 + ux * pp + nx * plate / 2],
            [y0 + uy * pp - ny * plate / 2, y0 + uy * pp + ny * plate / 2],
            color=color, lw=lw + 0.5, solid_capstyle="butt", zorder=3,
        )
    if varactor:
        ax.annotate(
            "",
            xy=(x0 + ux * mid + nx * (plate * 0.85) + ux * 0.22, y0 + uy * mid + ny * (plate * 0.85) + uy * 0.22),
            xytext=(x0 + ux * mid - nx * (plate * 0.85) - ux * 0.22, y0 + uy * mid - ny * (plate * 0.85) - uy * 0.22),
            arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=1.4, mutation_scale=11),
            zorder=4,
        )


def draw_gnd(ax, x, y, lw=1.5, color="#1a1a1a"):
    ax.plot([x, x], [y, y - 0.22], color=color, lw=lw, zorder=3)
    for i, w in enumerate([0.36, 0.23, 0.11]):
        yy = y - 0.22 - i * 0.09
        ax.plot([x - w / 2, x + w / 2], [yy, yy], color=color, lw=lw, zorder=3)


def draw_dot(ax, x, y, r=0.06, fc="#1a1a1a", ec="#1a1a1a", filled=True):
    c = Circle((x, y), r, facecolor=fc if filled else "white", edgecolor=ec, lw=1.4, zorder=5)
    ax.add_patch(c)


def setup_panel(ax, title: str, subtitle: str, accent: str):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5.8)
    ax.set_aspect("equal")
    ax.axis("off")
    # Crisp subtle frame
    box = FancyBboxPatch(
        (0.15, 0.15), 9.7, 5.5,
        boxstyle="round,pad=0.08,rounding_size=0.18",
        facecolor="#fbfcfd", edgecolor=accent, linewidth=1.6, zorder=0,
    )
    ax.add_patch(box)
    ax.text(0.45, 5.26, title, fontsize=10.6, fontweight="bold", color=accent, va="center")
    ax.text(0.45, 4.86, subtitle, fontsize=8.0, color="#4a5568", va="center")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.2), dpi=300)
    fig.patch.set_facecolor("white")

    # ------------------------------------------------------------------
    # (a) Slot-Loaded BW Enhancement (A3 / B1 — Sze & Wong, IEEE TAP 2000)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    setup_panel(ax, "(a) Slot-Loaded Bandwidth Enhancement (A3 / B1)", "Dual coupled TM₀₁ & TM₀δ resonators — Sze & Wong (2000)", "#1f77b4")
    y_top, y_bot = 3.65, 1.35
    # Input port
    draw_dot(ax, 0.75, y_top, filled=False)
    ax.text(0.75, y_top + 0.30, "Feed\n(50 Ω)", fontsize=7.6, ha="center", va="bottom", fontweight="bold")
    ax.plot([0.81, 3.3], [y_top, y_top], color="#1a1a1a", lw=1.6)
    ax.plot([0.75, 8.8], [y_bot, y_bot], color="#1a1a1a", lw=1.6)
    draw_gnd(ax, 4.9, y_bot)

    # Shaded dual-mode boxes
    ax.add_patch(FancyBboxPatch((1.45, 1.60), 2.35, 1.85, boxstyle="round,pad=0.05", fc="#ebf5fb", ec="#1f77b4", ls="--", lw=1.0, zorder=1))
    ax.text(2.62, 1.00, "TM₀₁ Patch Mode", fontsize=7.8, ha="center", color="#1f77b4", fontweight="bold")

    # TM01 parallel RLC
    for x, kind, lbl in [(1.85, "R", "R₁"), (2.65, "L", "L₁"), (3.40, "C", "C₁")]:
        draw_dot(ax, x, y_top); draw_dot(ax, x, y_bot)
        if kind == "R":
            draw_resistor(ax, x, y_top, x, y_bot, amp=0.11)
        elif kind == "L":
            draw_inductor(ax, x, y_top, x, y_bot, r=0.11)
        else:
            draw_capacitor(ax, x, y_top, x, y_bot, plate=0.30)
        ax.text(x, 2.50 if kind != "C" else 2.50, f"  {lbl}", fontsize=7.4, ha="left", va="center", color="#1a1a1a",
                bbox=dict(fc="#ebf5fb", ec="none", pad=0.6), zorder=4)

    # Mutual slot coupling (L_m + C_m)
    ax.add_patch(FancyBboxPatch((3.95, 2.95), 2.05, 1.38, boxstyle="round,pad=0.04", fc="#fef5e7", ec="#d35400", ls=":", lw=1.0, zorder=1))
    ax.plot([3.3, 4.15], [y_top, y_top], color="#1a1a1a", lw=1.6)
    draw_inductor(ax, 4.15, y_top, 5.00, y_top, n_loops=3, r=0.10, color="#c0392b")
    draw_capacitor(ax, 5.00, y_top, 5.85, y_top, plate=0.28, color="#c0392b")
    ax.plot([5.85, 8.8], [y_top, y_top], color="#1a1a1a", lw=1.6)
    ax.text(4.58, 4.02, "Lₘ", fontsize=8.0, ha="center", color="#c0392b", fontweight="bold")
    ax.text(5.43, 4.02, "Cₘ", fontsize=8.0, ha="center", color="#c0392b", fontweight="bold")
    ax.text(4.97, 3.10, "U-Slot Coupling", fontsize=6.9, ha="center", color="#a04000")

    # TM0delta parallel RLC
    ax.add_patch(FancyBboxPatch((6.15, 1.60), 2.95, 1.85, boxstyle="round,pad=0.05", fc="#eafaf1", ec="#1e8449", ls="--", lw=1.0, zorder=1))
    ax.text(7.62, 1.00, "TM₀δ Slot-Perturbed Mode", fontsize=7.8, ha="center", color="#1e8449", fontweight="bold")
    for x, kind, lbl in [(6.65, "R", "R₂"), (7.60, "L", "L₂"), (8.55, "C", "C₂")]:
        draw_dot(ax, x, y_top); draw_dot(ax, x, y_bot)
        if kind == "R":
            draw_resistor(ax, x, y_top, x, y_bot, amp=0.11, color="#145a32")
        elif kind == "L":
            draw_inductor(ax, x, y_top, x, y_bot, r=0.11, color="#145a32")
        else:
            draw_capacitor(ax, x, y_top, x, y_bot, plate=0.30, color="#145a32")
        ax.text(x, 2.50, f"  {lbl}", fontsize=7.4, ha="left", va="center", color="#145a32",
                bbox=dict(fc="#eafaf1", ec="none", pad=0.6), zorder=4)

    ax.text(5.0, 0.45, "Merged dual resonance:  BW(-10 dB) = 2.13× (A3 probe)  |  0.85× (B1 inset) vs. 1.51× (B1 probe)", fontsize=7.1, ha="center", color="#2c3e50")

    # ------------------------------------------------------------------
    # (b) Via + Coupled-Gap Slow-Wave (A4 / B2 — Nguyen-Huy 2026)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    setup_panel(ax, "(b) Via + Coupled-Gap Slow-Wave (A4 / B2)", "In-phase strip coupling + corner shorting vias — Nguyen-Huy (2026)", "#8e44ad")
    y_top, y_bot = 3.60, 1.35
    draw_dot(ax, 0.70, y_top, filled=False)
    ax.text(0.70, y_top + 0.30, "Feed\n(50 Ω)", fontsize=7.6, ha="center", va="bottom", fontweight="bold")
    ax.plot([0.76, 3.25], [y_top, y_top], color="#1a1a1a", lw=1.6)
    ax.plot([0.70, 9.05], [y_bot, y_bot], color="#1a1a1a", lw=1.6)
    draw_gnd(ax, 4.30, y_bot)

    # Center strip patch (Rp || Lp || C1)
    ax.add_patch(FancyBboxPatch((1.35, 1.60), 2.35, 1.85, boxstyle="round,pad=0.05", fc="#f4ecf7", ec="#8e44ad", ls="--", lw=1.0, zorder=1))
    ax.text(2.52, 1.00, "Center Strip (w₁)", fontsize=7.7, ha="center", color="#6c3483", fontweight="bold")
    for x, kind, lbl in [(1.70, "R", "Rₚ"), (2.50, "L", "Lₚ"), (3.25, "C", "C₁")]:
        draw_dot(ax, x, y_top); draw_dot(ax, x, y_bot)
        if kind == "R":
            draw_resistor(ax, x, y_top, x, y_bot, amp=0.11)
        elif kind == "L":
            draw_inductor(ax, x, y_top, x, y_bot, r=0.11)
        else:
            draw_capacitor(ax, x, y_top, x, y_bot, plate=0.30)
        ax.text(x, 2.50, f"  {lbl}", fontsize=7.4, ha="left", va="center",
                bbox=dict(fc="#f4ecf7", ec="none", pad=0.6), zorder=4)

    # Coupled gap C2 (w1-w2)
    draw_capacitor(ax, 3.25, y_top, 4.85, y_top, plate=0.30, color="#c0392b")
    ax.text(4.05, 3.98, "C₂ (gap g)", fontsize=7.6, ha="center", color="#c0392b", fontweight="bold")

    # Shunt L_via on w2 strip
    ax.add_patch(FancyBboxPatch((4.75, 1.60), 1.90, 1.85, boxstyle="round,pad=0.05", fc="#fdebd0", ec="#ca6f1e", ls=":", lw=1.0, zorder=1))
    ax.plot([4.85, 6.20], [y_top, y_top], color="#1a1a1a", lw=1.6)
    draw_dot(ax, 5.20, y_top); draw_dot(ax, 5.20, y_bot)
    draw_inductor(ax, 5.20, y_top, 5.20, y_bot, r=0.12, color="#b9770e")
    ax.text(5.40, 2.50, "L_via", fontsize=7.5, ha="left", va="center", color="#9c640c", fontweight="bold")
    draw_dot(ax, 6.20, y_top); draw_dot(ax, 6.20, y_bot)
    draw_capacitor(ax, 6.20, y_top, 6.20, y_bot, plate=0.28, color="#b9770e")
    ax.text(6.38, 2.50, "C_s", fontsize=7.2, ha="left", va="center", color="#9c640c")
    ax.text(5.70, 1.00, "Split w₂ + 4 Vias", fontsize=7.5, ha="center", color="#9c640c", fontweight="bold")

    # Coupled gap C3 (w2-w3)
    draw_capacitor(ax, 6.20, y_top, 8.20, y_top, plate=0.30, color="#c0392b")
    ax.text(7.20, 3.98, "C₃ (gap g)", fontsize=7.6, ha="center", color="#c0392b", fontweight="bold")

    # Outer strip w3 (Cp3)
    ax.plot([8.20, 9.05], [y_top, y_top], color="#1a1a1a", lw=1.6)
    draw_dot(ax, 8.65, y_top); draw_dot(ax, 8.65, y_bot)
    draw_capacitor(ax, 8.65, y_top, 8.65, y_bot, plate=0.30, color="#5b2c6f")
    ax.text(8.85, 2.50, "C_w3", fontsize=7.2, ha="left", va="center", color="#5b2c6f")
    ax.text(8.65, 1.00, "Outer w₃", fontsize=7.5, ha="center", color="#5b2c6f", fontweight="bold")

    ax.text(5.0, 0.45, "Slow-wave effect:  f₀ ≈ 1 / (2π √[L_eff · (C₁ + C₂_eq + C₃_eq)])   →   Δf = -39.6% (A4) / -29.5% (B2)", fontsize=7.0, ha="center", color="#2c3e50")

    # ------------------------------------------------------------------
    # (c) H-Shaped DGS Harmonic Suppression (A1 / B3 — Sung 2003)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    setup_panel(ax, "(c) H-Shaped DGS Harmonic Suppression (A1 / B3)", "Series bandstop tank in finite cond2 ground — Sung et al. (2003)", "#d62728")
    y_mid, y_bot = 3.20, 1.35
    draw_dot(ax, 0.70, y_mid, filled=False)
    ax.text(0.70, y_mid + 0.30, "Feed\n(50 Ω)", fontsize=7.6, ha="center", va="bottom", fontweight="bold")
    ax.plot([0.76, 1.50], [y_mid, y_mid], color="#1a1a1a", lw=1.6)
    ax.plot([0.70, 8.95], [y_bot, y_bot], color="#1a1a1a", lw=1.6)
    draw_gnd(ax, 4.9, y_bot)

    # 50-ohm TL segment
    ax.add_patch(Rectangle((1.50, y_mid - 0.28), 1.45, 0.56, fc="#eef2f5", ec="#2c3e50", lw=1.4, zorder=3))
    ax.text(2.22, y_mid, "Z₀ = 50 Ω\nMicrostrip", fontsize=7.1, ha="center", va="center", color="#2c3e50")
    ax.plot([2.95, 3.60], [y_mid, y_mid], color="#1a1a1a", lw=1.6)

    # H-DGS parallel LC tank in SERIES with feedline
    ax.add_patch(FancyBboxPatch((3.35, 2.28), 2.55, 2.02, boxstyle="round,pad=0.05", fc="#fdedec", ec="#c0392b", ls="--", lw=1.1, zorder=1))
    draw_dot(ax, 3.60, y_mid); draw_dot(ax, 5.65, y_mid)
    ax.plot([3.60, 3.60], [2.72, 3.72], color="#c0392b", lw=1.6)
    ax.plot([5.65, 5.65], [2.72, 3.72], color="#c0392b", lw=1.6)
    draw_inductor(ax, 3.60, 3.72, 5.65, 3.72, n_loops=4, r=0.13, color="#c0392b")
    draw_capacitor(ax, 3.60, 2.72, 5.65, 2.72, plate=0.32, color="#c0392b")
    ax.text(4.62, 4.08, "L_dgs (arm length L_d)", fontsize=7.4, ha="center", color="#922b21", fontweight="bold")
    ax.text(4.62, 2.38, "C_dgs (gap g)", fontsize=7.4, ha="center", color="#922b21", fontweight="bold")
    ax.text(4.62, 1.98, "Bandstop Notch @ 2f₀", fontsize=7.2, ha="center", color="#922b21")

    ax.plot([5.65, 6.95], [y_mid, y_mid], color="#1a1a1a", lw=1.6)

    # Patch resonator Rp || Lp || Cp
    ax.add_patch(FancyBboxPatch((6.55, 1.55), 2.75, 1.90, boxstyle="round,pad=0.05", fc="#ebf5fb", ec="#1f77b4", ls="--", lw=1.0, zorder=1))
    ax.text(7.92, 1.00, "Unmodified Patch (TM₀₁)", fontsize=7.7, ha="center", color="#1f77b4", fontweight="bold")
    for x, kind, lbl in [(6.95, "R", "Rₚ"), (7.85, "L", "Lₚ"), (8.75, "C", "Cₚ")]:
        draw_dot(ax, x, y_mid); draw_dot(ax, x, y_bot)
        if kind == "R":
            draw_resistor(ax, x, y_mid, x, y_bot, amp=0.11)
        elif kind == "L":
            draw_inductor(ax, x, y_mid, x, y_bot, r=0.11)
        else:
            draw_capacitor(ax, x, y_mid, x, y_bot, plate=0.30)
        ax.text(x, 2.28, f"  {lbl}", fontsize=7.4, ha="left", va="center",
                bbox=dict(fc="#ebf5fb", ec="none", pad=0.6), zorder=4)

    ax.text(5.0, 0.45, "Stopband pole:  f_stop = 1 / (2π √[L_dgs · C_dgs]) = 2f₀   →   17.9 dB (A1) / 13.8 dB E-peak (B3)", fontsize=7.0, ha="center", color="#2c3e50")

    # ------------------------------------------------------------------
    # (d) Varactor-Loaded Slot Dual-Band (A2 / B4 — Khidre 2015)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    setup_panel(ax, "(d) Varactor-Loaded Slot Dual-Band (A2 / B4)", "TL patch + center slot impedance Z_s(C_var) — Khidre et al. (2015)", "#27ae60")
    y_top, y_bot = 3.25, 1.35
    ax.plot([0.95, 9.00], [y_bot, y_bot], color="#1a1a1a", lw=1.6)
    draw_gnd(ax, 5.0, y_bot)

    # Left radiating edge (Re || Ce)
    for x, kind, lbl in [(0.95, "R", "Rₑ"), (1.60, "C", "Cₑ")]:
        draw_dot(ax, x, y_top); draw_dot(ax, x, y_bot)
        if kind == "R":
            draw_resistor(ax, x, y_top, x, y_bot, amp=0.10, color="#1f618d")
        else:
            draw_capacitor(ax, x, y_top, x, y_bot, plate=0.26, color="#1f618d")
        ax.text(x - 0.12 if kind == "R" else x + 0.12, 2.30, lbl, fontsize=7.2, ha="right" if kind == "R" else "left", va="center", color="#1f618d")
    ax.plot([0.95, 2.05], [y_top, y_top], color="#1a1a1a", lw=1.6)

    # Left TL half-patch
    ax.add_patch(Rectangle((2.05, y_top - 0.28), 1.40, 0.56, fc="#eafaf1", ec="#1e8449", lw=1.4, zorder=3))
    ax.text(2.75, y_top, "TL (Z_c, L/2)", fontsize=6.9, ha="center", va="center", color="#145a32")
    ax.plot([3.45, 3.85], [y_top, y_top], color="#1a1a1a", lw=1.6)

    # Center series slot + varactor Z_s
    ax.add_patch(FancyBboxPatch((3.65, 2.25), 2.70, 2.12, boxstyle="round,pad=0.05", fc="#fef9e7", ec="#b7950b", ls="--", lw=1.1, zorder=1))
    draw_dot(ax, 3.85, y_top); draw_dot(ax, 6.15, y_top)
    ax.plot([3.85, 3.85], [2.72, 3.76], color="#b7950b", lw=1.5)
    ax.plot([6.15, 6.15], [2.72, 3.76], color="#b7950b", lw=1.5)
    # Upper branch: L_s (slot inductance)
    draw_inductor(ax, 3.85, 3.76, 6.15, 3.76, n_loops=4, r=0.12, color="#7d6608")
    ax.text(5.00, 4.10, "L_slot (magnetic slot path)", fontsize=7.1, ha="center", color="#7d6608", fontweight="bold")
    # Lower branch: R_s + L_p + C_var
    draw_resistor(ax, 3.85, 2.72, 4.62, 2.72, n_peaks=4, amp=0.09, color="#c0392b")
    draw_inductor(ax, 4.62, 2.72, 5.38, 2.72, n_loops=3, r=0.09, color="#c0392b")
    draw_capacitor(ax, 5.38, 2.72, 6.15, 2.72, plate=0.28, color="#c0392b", varactor=True)
    ax.text(4.23, 2.34, "R_s", fontsize=6.9, ha="center", color="#c0392b")
    ax.text(5.00, 2.34, "L_p", fontsize=6.9, ha="center", color="#c0392b")
    ax.text(5.78, 2.34, "C_var", fontsize=7.0, ha="center", color="#c0392b", fontweight="bold")

    # Right TL half-patch
    ax.plot([6.15, 6.55], [y_top, y_top], color="#1a1a1a", lw=1.6)
    ax.add_patch(Rectangle((6.55, y_top - 0.28), 1.40, 0.56, fc="#eafaf1", ec="#1e8449", lw=1.4, zorder=3))
    ax.text(7.25, y_top, "TL (Z_c, L/2)", fontsize=6.9, ha="center", va="center", color="#145a32")
    ax.plot([7.95, 9.00], [y_top, y_top], color="#1a1a1a", lw=1.6)

    # Right radiating edge (Ce || Re)
    for x, kind, lbl in [(8.40, "C", "Cₑ"), (9.00, "R", "Rₑ")]:
        draw_dot(ax, x, y_top); draw_dot(ax, x, y_bot)
        if kind == "R":
            draw_resistor(ax, x, y_top, x, y_bot, amp=0.10, color="#1f618d")
        else:
            draw_capacitor(ax, x, y_top, x, y_bot, plate=0.26, color="#1f618d")
        ax.text(x - 0.12 if kind == "C" else x + 0.12, 2.30, lbl, fontsize=7.2, ha="right" if kind == "C" else "left", va="center", color="#1f618d")

    # Feed probe arrow on left TL
    ax.annotate("Feed", xy=(3.05, y_top - 0.28), xytext=(3.05, 1.85),
                ha="center", va="top", fontsize=7.2, fontweight="bold", color="#1a1a1a",
                arrowprops=dict(arrowstyle="-|>", color="#1a1a1a", lw=1.4))

    ax.text(5.0, 0.45, "Z_s is inductive @ f₁ < f₀ (detour) & capacitive @ f₂ > f₀ (cap bridge)   →   f₂/f₁ = 1.45–1.95×  (Tier-2 R_s loss @ f₂)", fontsize=6.8, ha="center", color="#2c3e50")

    fig.suptitle("Equivalent RLC & Transmission-Line Models — Four Microstrip Patch Loading Mechanisms", fontsize=13.5, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT_DIR / "equivalent_circuits_4methods.svg", bbox_inches="tight")
    fig.savefig(OUT_DIR / "equivalent_circuits_4methods.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {OUT_DIR / 'equivalent_circuits_4methods.svg'} & .png")


if __name__ == "__main__":
    main()
