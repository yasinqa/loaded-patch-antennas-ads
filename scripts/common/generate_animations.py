"""Generate 5 high-impact, seamless looping presentation animations from cached
Keysight ADS 2027 Momentum complex currents (proj.msh / proj.msf) and Touchstone .s2p data.

Zero ADS EM sweeps are re-run. Runs under ADS 2027 embedded Python (3.14.6).

Outputs (figures/animations/):
  1. anim_01_hdgs_2f0_blocking.gif         (A1_matched @ 2f0 = 3.7973 GHz, 36 frames)
  2. anim_02_varactor_live_sweep.gif       (A2 live Schur sweep C=0.31->0.74->0.31 pF, 60 frames)
  3. anim_03_varactor_f1_vs_f2_currents.gif (A2 @ C=0.50 pF, f1 vs f2 superposition, 36 frames)
  4. anim_04_slowwave_vias_activation.gif  (A4 ant2 no vias vs ant4_matched 4 vias, 36 frames)
  5. anim_05_slot_bw_dual_modes.gif        (A3_slotted TM10 vs TM_delta0, 36 frames)

If ffmpeg is available on PATH, matching .mp4 (libx264, yuv420p, 24 fps) files are also exported.
Two sanity-check stills per animation are saved in figures/animations/_checks/.
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path
from typing import Callable, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.animation as animation
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Circle, Polygon as MplPolygon, Rectangle
import numpy as np

ROOT = Path(r"g:\uni\MicroWave and antena\project")
sys.path.insert(0, str(ROOT / "scripts" / "common"))

import metrics_and_plots as mp
import mom_current_plotter as mcp

DATA_A = ROOT / "data" / "track_a"
OUT_DIR = ROOT / "figures" / "animations"
CHK_DIR = OUT_DIR / "_checks"

HAS_FFMPEG = bool(shutil.which("ffmpeg")) and animation.FFMpegWriter.isAvailable()


# ---------------------------------------------------------------------------
# Pure-Python overlay polygon helpers (exact match to ads_layout_utils.py)
# ---------------------------------------------------------------------------
def h_dgs_slot_pts(xc: float, yb: float, L_d: float, W_d: float, W_in: float, g: float) -> list[tuple[float, float]]:
    xL1 = xc - W_in / 2.0
    xL0 = xL1 - W_d
    xR0 = xc + W_in / 2.0
    xR1 = xR0 + W_d
    y0, y1 = yb, yb + L_d
    ym = 0.5 * (y0 + y1)
    yg0, yg1 = ym - g / 2.0, ym + g / 2.0
    return [
        (xL0, y0), (xL1, y0), (xL1, yg0), (xR0, yg0), (xR0, y0), (xR1, y0),
        (xR1, y1), (xR0, y1), (xR0, yg1), (xL1, yg1), (xL1, y1), (xL0, y1),
    ]


def ra_slot_pair_pts(x_left: float, y_outer: float, l1: float, l2: float, w_s: float):
    xR = x_left + l2
    yB = y_outer - l1
    top_pts = [
        (x_left, yB), (x_left + w_s, yB), (x_left + w_s, y_outer - w_s),
        (xR, y_outer - w_s), (xR, y_outer), (x_left, y_outer),
    ]
    bot_pts = [
        (x_left, -y_outer), (xR, -y_outer), (xR, -y_outer + w_s),
        (x_left + w_s, -y_outer + w_s), (x_left + w_s, -yB), (x_left, -yB),
    ]
    return top_pts, bot_pts


def mod_u_slot_pts(x_right: float, l3: float, l4: float, w_in: float = 3.0, l5_out: float = 8.0, w_s: float = 0.5):
    x4 = x_right
    x3 = x4 - w_s
    x2 = x4 - l4
    x1 = x2 - w_s
    x0 = x2 - l3
    y1o, y1i = w_in / 2.0, w_in / 2.0 - w_s
    y2o, y2i = l5_out / 2.0, l5_out / 2.0 - w_s
    return [
        (x0, -y1o), (x1, -y1o), (x1, -y2o), (x4, -y2o), (x4, +y2o), (x1, +y2o),
        (x1, +y1o), (x0, +y1o), (x0, +y1i), (x2, +y1i), (x2, +y2i), (x3, +y2i),
        (x3, -y2i), (x2, -y2i), (x2, -y1i), (x0, -y1i),
    ]


# ---------------------------------------------------------------------------
# Analytical Schur complement & superposition helper (matches hpeesofsim)
# ---------------------------------------------------------------------------
def schur_loaded_s11(freqs_hz: np.ndarray, S: np.ndarray, c_pf: float, r_s: float = 0.0, l_p_nh: float = 0.0, z0: float = 50.0) -> tuple[np.ndarray, np.ndarray]:
    """Return (s11_loaded, a2_over_a1) for a 2-port terminated at Port 2 in R_s + jwL_p + 1/(jwC)."""
    w = 2.0 * np.pi * freqs_hz
    z_l = r_s + 1j * w * (l_p_nh * 1e-9) + 1.0 / (1j * w * (c_pf * 1e-12))
    gamma_l = (z_l - z0) / (z_l + z0)
    s11, s21, s12, s22 = S[:, 0, 0], S[:, 1, 0], S[:, 0, 1], S[:, 1, 1]
    denom = 1.0 - gamma_l * s22
    s11_l = s11 + (s12 * gamma_l * s21) / denom
    a2_a1 = (gamma_l * s21) / denom
    return s11_l, a2_a1


def load_work_dir(summary_json: Path) -> Path:
    d = json.loads(summary_json.read_text(encoding="utf-8"))
    wd = Path(d["sim_work_dir"])
    if not (wd / "proj.msh").exists() or not (wd / "proj.msf").exists():
        raise FileNotFoundError(f"Cached proj.msh/proj.msf missing in {wd}")
    return wd


def save_animation(fig: plt.Figure, ani: animation.FuncAnimation, stem: str, fps_gif: int = 15, dpi: int = 150) -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    gif_path = OUT_DIR / f"{stem}.gif"
    print(f"  Saving GIF: {gif_path.name} (fps={fps_gif}, dpi={dpi}) ...", flush=True)
    ani.save(str(gif_path), writer=animation.PillowWriter(fps=fps_gif), dpi=dpi)
    info = {
        "stem": stem,
        "gif_path": str(gif_path),
        "gif_mb": round(gif_path.stat().st_size / (1024 * 1024), 2),
        "mp4_path": None,
        "mp4_mb": None,
    }
    if HAS_FFMPEG:
        mp4_path = OUT_DIR / f"{stem}.mp4"
        print(f"  Saving MP4: {mp4_path.name} (libx264, 24 fps) ...", flush=True)
        w = animation.FFMpegWriter(fps=24, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "20"])
        ani.save(str(mp4_path), writer=w, dpi=dpi)
        info["mp4_path"] = str(mp4_path)
        info["mp4_mb"] = round(mp4_path.stat().st_size / (1024 * 1024), 2)
    return info


# ---------------------------------------------------------------------------
# Generic 2-panel side-by-side time-domain J_surf(x,y,t) phase animator
# ---------------------------------------------------------------------------
def build_dual_jsurf_animation(
    stem: str,
    suptitle: str,
    left_data: dict,
    right_data: dict,
    left_title: str,
    right_title: str,
    shared_vmax: float,
    xlim_mm: tuple[float, float],
    ylim_mm: tuple[float, float],
    nx: int,
    ny: int,
    quiver_len_frac: float = 0.78,
    left_excl: Sequence[tuple[float, float, float]] | None = None,
    right_excl: Sequence[tuple[float, float, float]] | None = None,
    left_overlay_fn: Callable[[plt.Axes], None] | None = None,
    right_overlay_fn: Callable[[plt.Axes], None] | None = None,
    cbar_label: str = "|J_inst(x, y, t)|  (A/m)",
    quiver_ref: float | None = None,
    quiver_min_frac: float = 0.04,
    gamma: float | None = None,
    n_frames: int = 36,
    fps_gif: int = 15,
    dpi: int = 150,
    figsize: tuple[float, float] = (12.0, 6.0),
) -> dict:
    """Animate Re{J_complex * exp(j*wt)} over wt = 0, 10, ..., 350 deg on a shared colorbar."""
    from matplotlib.colors import PowerNorm

    CHK_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=figsize, dpi=dpi)
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=0.065, right=0.885, top=0.79, bottom=0.11, wspace=0.16)

    fig.text(0.475, 0.945, suptitle, ha="center", va="center", fontsize=12.6, fontweight="bold", color="#1a202c")
    phase_txt = fig.text(
        0.475, 0.882, "Phase  ωt = 000°",
        ha="center", va="center", fontsize=10.2, fontweight="bold", family="monospace", color="white",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#1e293b", edgecolor="#38bdf8", linewidth=1.3),
    )

    q_ref = float(quiver_ref) if quiver_ref is not None else 0.45 * shared_vmax
    q_min = float(quiver_min_frac) * q_ref

    # Quiver arrow length in mm (based on uniform grid spacing)
    dx_mm = (xlim_mm[1] - xlim_mm[0]) / float(nx)
    dy_mm = (ylim_mm[1] - ylim_mm[0]) / float(ny)
    arrow_max_mm = quiver_len_frac * min(dx_mm, dy_mm)
    q_scale = 1.0 / arrow_max_mm  # data-units per unit vector when scale_units='xy', angles='xy'

    panels = []
    for ax, dat, title, excl, ov_fn in [
        (axes[0], left_data, left_title, left_excl, left_overlay_fn),
        (axes[1], right_data, right_title, right_excl, right_overlay_fn),
    ]:
        ax.set_facecolor("#eef2f6")
        j0 = np.real(dat["j_xy_complex"])
        m0 = np.hypot(j0[:, 0], j0[:, 1])
        norm = PowerNorm(gamma=gamma, vmin=0.0, vmax=shared_vmax) if gamma is not None else None
        coll = PolyCollection(
            dat["polys_mm"],
            array=m0,
            cmap="turbo",
            norm=norm,
            edgecolors="none",
            linewidths=0.0,
            antialiased=False,
            zorder=1,
        )
        if norm is None:
            coll.set_clim(0.0, shared_vmax)
        ax.add_collection(coll)

        if ov_fn is not None:
            ov_fn(ax)

        qx, qy, jq = mcp.sample_quiver_grid(
            dat["polys_mm"], dat["j_xy_complex"], xlim_mm, ylim_mm, nx=nx, ny=ny, exclude_circles_mm=excl
        )
        jq0 = np.real(jq)
        mq0 = np.hypot(jq0[:, 0], jq0[:, 1])
        sc0 = np.where(mq0 >= q_min, np.clip(mq0 / q_ref, 0.25, 1.05), 0.0)
        u0 = (jq0[:, 0] / np.maximum(mq0, 1e-12)) * sc0
        v0 = (jq0[:, 1] / np.maximum(mq0, 1e-12)) * sc0

        quiv = ax.quiver(
            qx, qy, u0, v0,
            color="white",
            edgecolor="black",
            linewidth=0.50,
            pivot="mid",
            angles="xy",
            scale_units="xy",
            scale=q_scale,
            width=0.0095,
            headwidth=3.8,
            headlength=4.2,
            headaxislength=3.6,
            zorder=4,
        )
        ax.set_xlim(*xlim_mm)
        ax.set_ylim(*ylim_mm)
        ax.set_aspect("equal", "box")
        ax.set_xlabel("x (mm)", fontsize=9.6)
        ax.set_ylabel("y (mm)", fontsize=9.6)
        ax.set_title(title, fontsize=10.0, fontweight="bold", pad=8)
        ax.tick_params(labelsize=8.6)
        panels.append((dat, coll, jq, quiv))
        print(f"    [{stem}] panel '{title.splitlines()[0]}': {dat['n_cells']} cells, {len(qx)} quiver arrows", flush=True)

    cax = fig.add_axes([0.902, 0.14, 0.018, 0.62])
    cbar = fig.colorbar(panels[0][1], cax=cax)
    cbar.set_label(cbar_label, fontsize=9.5)
    cbar.ax.tick_params(labelsize=8.4)

    def update(frame_idx: int):
        deg = (360.0 * frame_idx) / float(n_frames)
        wt = np.deg2rad(deg)
        phase_factor = np.exp(1j * wt)
        phase_txt.set_text(f"Phase  ωt = {int(round(deg)) % 360:03d}°")
        artists = [phase_txt]
        for dat, coll, jq, quiv in panels:
            j_inst = np.real(dat["j_xy_complex"] * phase_factor)
            mag_inst = np.hypot(j_inst[:, 0], j_inst[:, 1])
            coll.set_array(mag_inst)
            jq_inst = np.real(jq * phase_factor)
            mq = np.hypot(jq_inst[:, 0], jq_inst[:, 1])
            sc = np.where(mq >= q_min, np.clip(mq / q_ref, 0.25, 1.05), 0.0)
            u = (jq_inst[:, 0] / np.maximum(mq, 1e-12)) * sc
            v = (jq_inst[:, 1] / np.maximum(mq, 1e-12)) * sc
            quiv.set_UVC(u, v)
            artists.extend([coll, quiv])
        return artists

    # Sanity-check stills at 0° and 90°
    update(0)
    c0 = CHK_DIR / f"check_{stem}_deg000.png"
    fig.savefig(c0, dpi=dpi)
    update(n_frames // 4)
    c90 = CHK_DIR / f"check_{stem}_deg090.png"
    fig.savefig(c90, dpi=dpi)

    # Reset and render full seamless loop
    update(0)
    ani = animation.FuncAnimation(fig, update, frames=n_frames, interval=1000.0 / fps_gif, blit=False)
    info = save_animation(fig, ani, stem, fps_gif=fps_gif, dpi=dpi)
    info.update({
        "frames": n_frames,
        "fps": fps_gif,
        "figsize_px": [int(round(figsize[0] * dpi)), int(round(figsize[1] * dpi))],
        "shared_vmax": round(float(shared_vmax), 1),
        "checks": [str(c0), str(c90)],
    })
    plt.close(fig)
    return info


# ---------------------------------------------------------------------------
# Animation 1: A1 H-DGS Harmonic Blocking @ 2f0 = 3.7973 GHz
# ---------------------------------------------------------------------------
def make_anim_01() -> dict:
    print("\n=== [1/5] anim_01_hdgs_2f0_blocking ===", flush=True)
    f2 = 3.7973
    wd_b = load_work_dir(DATA_A / "A1_Sung2003" / "A1_base_matched_ff_summary.json")
    wd_d = load_work_dir(DATA_A / "A1_Sung2003" / "A1_dgs_matched_ff_summary.json")
    dat_b = mcp.extract_layer_complex_currents(wd_b, f2, {1: 1.0})
    dat_d = mcp.extract_layer_complex_currents(wd_d, f2, {1: 1.0})

    # Compute shared vmax strictly from smooth patch INTERIOR of A1_base_matched (excludes feedline & inset rim)
    c_b = dat_b["centroids_mm"]
    jmag_b = np.hypot(np.abs(dat_b["j_xy_complex"][:, 0]), np.abs(dat_b["j_xy_complex"][:, 1]))
    body_mask_b = (np.abs(c_b[:, 0]) < 24.0) & (np.abs(c_b[:, 1]) < 24.0) & ~((np.abs(c_b[:, 0]) < 3.5) & (c_b[:, 1] < -9.0))
    shared_vmax = float(np.percentile(jmag_b[body_mask_b], 98.5))
    print(f"  A1 smooth patch-interior vmax = {shared_vmax:.1f} A/m (p98.5 of {int(body_mask_b.sum())} cells)", flush=True)

    dgs_poly = h_dgs_slot_pts(0.0, -26.0 - 0.1, 20.0, 2.0, 1.565, 0.2)

    def ov_dgs(ax: plt.Axes) -> None:
        ax.add_patch(
            MplPolygon(dgs_poly, closed=True, fill=False, edgecolor="#fde047", linewidth=1.6, linestyle="--", zorder=5)
        )
        ax.annotate(
            "H-DGS Slot\n(cond2)",
            xy=(2.8, -16.1), xytext=(9.5, -34.0),
            fontsize=8.0, fontweight="bold", color="#1e293b",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fef9c3", ec="#ca8a04", lw=0.9),
            arrowprops=dict(arrowstyle="-|>", color="#ca8a04", lw=1.2),
            zorder=6,
        )

    return build_dual_jsurf_animation(
        stem="anim_01_hdgs_2f0_blocking",
        suptitle="A1 (Sung et al., 2003): H-DGS 2nd-Harmonic Blocking @ 2f₀ = 3.797 GHz",
        left_data=dat_b,
        right_data=dat_d,
        left_title="Baseline Patch (No DGS)\nFull TM₀₂ Harmonic Standing Wave",
        right_title="H-DGS Loaded Patch (Shared Scale)\nPatch Body Dark (−24 dB |J_surf| Drop)",
        shared_vmax=shared_vmax,
        xlim_mm=(-31.0, 31.0),
        ylim_mm=(-41.0, 30.0),
        nx=18,
        ny=20,
        quiver_len_frac=0.92,
        quiver_ref=900.0,
        quiver_min_frac=0.10,
        right_overlay_fn=ov_dgs,
        n_frames=36,
        fps_gif=15,
        dpi=150,
    )


# ---------------------------------------------------------------------------
# Animation 2: A2 Live Varactor Schur-Complement Sweep (60 frames ping-pong)
# ---------------------------------------------------------------------------
def make_anim_02() -> dict:
    print("\n=== [2/5] anim_02_varactor_live_sweep ===", flush=True)
    CHK_DIR.mkdir(parents=True, exist_ok=True)
    fs2, S2, _ = mp.read_touchstone(DATA_A / "A2_Khidre2015" / "A2_slot_em_em2p.s2p")
    fb, Sb, _ = mp.read_touchstone(DATA_A / "A2_Khidre2015" / "A2_base_sparam.s1p")
    fg = fs2 / 1e9
    sb_db = mp.s_db(Sb[:, 0, 0])

    # Analytical dual-band tracker (Region 1: C in [0.31, 0.74] pF)
    def track_f1_f2(s11_arr: np.ndarray) -> tuple[float, float, float, float]:
        sdb = mp.s_db(s11_arr)
        m1 = (fg >= 1.80) & (fg <= 2.60)
        i1 = np.flatnonzero(m1)[int(np.argmin(sdb[m1]))]
        m2 = (fg >= 2.90) & (fg <= 4.50)
        i2 = np.flatnonzero(m2)[int(np.argmin(sdb[m2]))]
        return float(fg[i1]), float(sdb[i1]), float(fg[i2]), float(sdb[i2])

    # Precompute smooth tuning curve (80 log-spaced points)
    c_curve = np.geomspace(0.31, 0.74, 80)
    f1_t1_c, f2_t1_c, f1_t2_c, f2_t2_c = [], [], [], []
    for cv in c_curve:
        s1_t1, _ = schur_loaded_s11(fs2, S2, float(cv), 0.0, 0.0)
        s1_t2, _ = schur_loaded_s11(fs2, S2, float(cv), 1.2, 0.45)
        f1a, _, f2a, _ = track_f1_f2(s1_t1)
        f1b, _, f2b, _ = track_f1_f2(s1_t2)
        f1_t1_c.append(f1a); f2_t1_c.append(f2a)
        f1_t2_c.append(f1b); f2_t2_c.append(f2b)
    f1_t1_c = np.asarray(f1_t1_c); f2_t1_c = np.asarray(f2_t1_c)
    f1_t2_c = np.asarray(f1_t2_c); f2_t2_c = np.asarray(f2_t2_c)

    # Seamless 60-frame ping-pong sweep (0.31 -> 0.74 -> 0.31)
    c_up = np.geomspace(0.31, 0.74, 31)[:-1]
    c_dn = np.geomspace(0.74, 0.31, 31)[:-1]
    c_frames = np.concatenate([c_up, c_dn])
    n_frames = len(c_frames)

    dpi = 150
    figsize = (12.4, 5.4)
    fig, (axL, axR) = plt.subplots(1, 2, figsize=figsize, dpi=dpi)
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=0.065, right=0.97, top=0.76, bottom=0.13, wspace=0.23)
    fig.text(0.515, 0.94, "A2 (Khidre et al., 2015): Live Varactor Frequency Reconfigurability (Schur Co-Sim)", ha="center", va="center", fontsize=12.4, fontweight="bold", color="#1a202c")
    badge = fig.text(
        0.515, 0.865, "",
        ha="center", va="center", fontsize=9.8, fontweight="bold", family="monospace", color="white",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#1e293b", edgecolor="#38bdf8", linewidth=1.3),
    )

    # Left panel: live |S11(f)|
    axL.plot(fb / 1e9, sb_db, color="#94a3b8", ls=":", lw=1.5, label="A2_base (2.47 GHz)")
    line_t1, = axL.plot([], [], color="#1f77b4", lw=2.2, label="Tier 1 (ideal C)")
    line_t2, = axL.plot([], [], color="#d62728", ls="--", lw=1.9, label="Tier 2 (R=1.2Ω, L=0.45nH)")
    pt_f1, = axL.plot([], [], "o", color="#1f77b4", ms=7.5, mec="white", mew=1.0, zorder=5)
    pt_f2, = axL.plot([], [], "s", color="#d62728", ms=7.2, mec="white", mew=1.0, zorder=5)
    axL.axhline(-10.0, color="#475569", ls=":", lw=1.0, label="−10 dB")
    axL.set_xlim(1.5, 4.5)
    axL.set_ylim(-35.0, 0.5)
    axL.set_xlabel("Frequency (GHz)", fontsize=9.6)
    axL.set_ylabel("|S11| (dB)", fontsize=9.6)
    axL.set_title("Live Input Reflection |S11(f)|", fontsize=10.3, fontweight="bold", pad=8)
    axL.grid(True, ls=":", alpha=0.6)
    axL.legend(loc="lower left", fontsize=7.6)

    # Right panel: tuning curve with animated cursor
    axR.plot(c_curve, f1_t1_c, color="#1f77b4", lw=2.1, label="f₁ (Tier 1 ideal)")
    axR.plot(c_curve, f2_t1_c, color="#d62728", lw=2.1, label="f₂ (Tier 1 ideal)")
    axR.plot(c_curve, f1_t2_c, color="#0ea5e9", ls="--", lw=1.5, label="f₁ (Tier 2)")
    axR.plot(c_curve, f2_t2_c, color="#f97316", ls="--", lw=1.5, label="f₂ (Tier 2)")
    axR.axhline(2.470, color="#94a3b8", ls=":", lw=1.3, label="A2_base f₀ = 2.47 GHz")
    cursor_line = axR.axvline(c_frames[0], color="#0f172a", ls="-.", lw=1.4, alpha=0.85, zorder=4)
    dot_r1, = axR.plot([], [], "o", color="#1f77b4", ms=9.0, mec="black", mew=1.0, zorder=6)
    dot_r2, = axR.plot([], [], "s", color="#d62728", ms=8.5, mec="black", mew=1.0, zorder=6)
    dot_r2t2, = axR.plot([], [], "s", color="#f97316", ms=6.5, mec="black", mew=0.8, zorder=5)
    axR.set_xscale("log")
    axR.set_xlim(0.29, 0.78)
    axR.set_xticks([0.31, 0.40, 0.50, 0.60, 0.74])
    axR.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axR.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axR.set_xticklabels(["0.31", "0.40", "0.50", "0.60", "0.74"])
    axR.set_ylim(1.90, 4.60)
    axR.set_xlabel("Loading Capacitance C (pF)", fontsize=9.6)
    axR.set_ylabel("Resonant Frequency (GHz)", fontsize=9.6)
    axR.set_title("Region 1 Dual-Band Tuning Curve (Khidre Fig. 5)", fontsize=10.3, fontweight="bold", pad=8)
    axR.grid(True, which="both", ls=":", alpha=0.6)
    axR.legend(loc="center left", fontsize=7.6, bbox_to_anchor=(0.02, 0.36))

    def update(idx: int):
        cv = float(c_frames[idx])
        s1_t1, _ = schur_loaded_s11(fs2, S2, cv, 0.0, 0.0)
        s1_t2, _ = schur_loaded_s11(fs2, S2, cv, 1.2, 0.45)
        f1a, s1a, f2a, s2a = track_f1_f2(s1_t1)
        f1b, _, f2b, _ = track_f1_f2(s1_t2)
        line_t1.set_data(fg, mp.s_db(s1_t1))
        line_t2.set_data(fg, mp.s_db(s1_t2))
        pt_f1.set_data([f1a], [s1a])
        pt_f2.set_data([f2a], [s2a])
        cursor_line.set_xdata([cv, cv])
        dot_r1.set_data([cv], [f1a])
        dot_r2.set_data([cv], [f2a])
        dot_r2t2.set_data([cv], [f2b])
        badge.set_text(f"C = {cv:.2f} pF  |  f₁ = {f1a:.2f} GHz  |  f₂ = {f2a:.2f} GHz  |  Ratio f₂/f₁ = {f2a/f1a:.2f}×")
        return [line_t1, line_t2, pt_f1, pt_f2, cursor_line, dot_r1, dot_r2, dot_r2t2, badge]

    # Sanity-check stills at min C (0.31 pF) and max C (0.74 pF)
    update(0)
    c_min = CHK_DIR / "check_anim_02_C0p31.png"
    fig.savefig(c_min, dpi=dpi)
    update(30)
    c_max = CHK_DIR / "check_anim_02_C0p74.png"
    fig.savefig(c_max, dpi=dpi)

    update(0)
    ani = animation.FuncAnimation(fig, update, frames=n_frames, interval=1000.0 / 15.0, blit=False)
    info = save_animation(fig, ani, "anim_02_varactor_live_sweep", fps_gif=15, dpi=dpi)
    info.update({
        "frames": n_frames,
        "fps": 15,
        "figsize_px": [int(round(figsize[0] * dpi)), int(round(figsize[1] * dpi))],
        "checks": [str(c_min), str(c_max)],
    })
    plt.close(fig)
    return info


# ---------------------------------------------------------------------------
# Animation 3: A2 Dual-Mode Current Mechanism @ C = 0.50 pF (f1 vs f2)
# ---------------------------------------------------------------------------
def make_anim_03() -> dict:
    print("\n=== [3/5] anim_03_varactor_f1_vs_f2_currents ===", flush=True)
    wd = load_work_dir(DATA_A / "A2_Khidre2015" / "A2_slot_em_ff_summary.json")
    ff_f, ff_S, _ = mp.read_touchstone(DATA_A / "A2_Khidre2015" / "A2_slot_em_ffpts.s2p")

    f1, f2 = 2.276, 3.926
    i1 = int(np.argmin(np.abs(ff_f / 1e9 - f1)))
    i2 = int(np.argmin(np.abs(ff_f / 1e9 - f2)))
    _, a2_a1_all = schur_loaded_s11(ff_f, ff_S, 0.50, 0.0, 0.0)
    w1, w2 = complex(a2_a1_all[i1]), complex(a2_a1_all[i2])
    print(f"  Verified a2/a1 @ f1={ff_f[i1]/1e9:.4f}: {w1.real:+.4f}{w1.imag:+.4f}j | @ f2={ff_f[i2]/1e9:.4f}: {w2.real:+.4f}{w2.imag:+.4f}j", flush=True)

    dat_f1 = mcp.extract_layer_complex_currents(wd, f1, {1: 1.0 + 0j, 2: w1})
    dat_f2 = mcp.extract_layer_complex_currents(wd, f2, {1: 1.0 + 0j, 2: w2})

    # Shared vmax from smooth patch interior (excludes probe & SMD gap corners so f1 detour & f2 surge both pop)
    body_vals = []
    for dat in (dat_f1, dat_f2):
        c = dat["centroids_mm"]
        jm = np.hypot(np.abs(dat["j_xy_complex"][:, 0]), np.abs(dat["j_xy_complex"][:, 1]))
        mask = (np.abs(c[:, 0]) < 17.5) & (np.abs(c[:, 1]) < 17.5) & (np.hypot(c[:, 0] + 3.0, c[:, 1]) > 2.5) & (np.abs(c[:, 0]) > 1.2)
        body_vals.append(jm[mask])
    shared_vmax = float(np.percentile(np.concatenate(body_vals), 98.5))
    print(f"  A2 combined interior p98.5 vmax = {shared_vmax:.1f} A/m", flush=True)

    def ov_slot(ax: plt.Axes, is_f2: bool) -> None:
        ax.add_patch(Rectangle((-0.25, -10.0), 0.50, 20.0, fill=False, edgecolor="white", ls="--", lw=1.2, zorder=5))
        ax.add_patch(Circle((-3.0, 0.0), 0.65, facecolor="#38bdf8", edgecolor="black", lw=0.8, zorder=6))
        if is_f2:
            ax.add_patch(Rectangle((-0.95, -0.75), 1.90, 1.50, facecolor="#ef4444", edgecolor="white", lw=0.9, zorder=6))
            ax.text(0.0, -2.55, "C = 0.50 pF\n(I²R_s loss)", color="#fef2f2", fontsize=7.2, fontweight="bold", ha="center", va="top",
                    bbox=dict(boxstyle="round,pad=0.18", fc="#b91c1c", ec="white", lw=0.6), zorder=7)
        else:
            ax.add_patch(Rectangle((-0.85, -0.65), 1.70, 1.30, facecolor="#ef4444", edgecolor="white", lw=0.8, zorder=6))
            ax.text(0.0, 11.4, "Slot-tip\ndetour", color="#1e293b", fontsize=7.2, fontweight="bold", ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.16", fc="#fef9c3", ec="#ca8a04", lw=0.7), zorder=7)

    return build_dual_jsurf_animation(
        stem="anim_03_varactor_f1_vs_f2_currents",
        suptitle="A2 (Khidre et al., 2015) @ C = 0.50 pF: Dual-Mode Current Mechanism (Exact Superposition)",
        left_data=dat_f1,
        right_data=dat_f2,
        left_title="f₁ = 2.276 GHz — Inductive Slot Mode\nCurrents Detour Around Slot Tips (f₁ < f₀)",
        right_title="f₂ = 3.926 GHz — Capacitive Bridge Mode\nCurrent Surge Across Central Capacitor (f₂ > f₀)",
        shared_vmax=shared_vmax,
        xlim_mm=(-21.5, 21.5),
        ylim_mm=(-21.5, 21.5),
        nx=19,
        ny=19,
        quiver_len_frac=0.95,
        quiver_ref=650.0,
        quiver_min_frac=0.06,
        left_excl=[(-3.0, 0.0, 1.5)],
        right_excl=[(-3.0, 0.0, 1.5)],
        left_overlay_fn=lambda ax: ov_slot(ax, False),
        right_overlay_fn=lambda ax: ov_slot(ax, True),
        n_frames=36,
        fps_gif=15,
        dpi=150,
    )


# ---------------------------------------------------------------------------
# Animation 4: A4 Via-Activated Slow-Wave Miniaturization
# ---------------------------------------------------------------------------
def make_anim_04() -> dict:
    print("\n=== [4/5] anim_04_slowwave_vias_activation ===", flush=True)
    wd2 = load_work_dir(DATA_A / "A4_NguyenHuy2026" / "A4_ant2_gaps_ff_summary.json")
    wd4 = load_work_dir(DATA_A / "A4_NguyenHuy2026" / "A4_ant4_final_matched_ff_summary.json")
    dat2 = mcp.extract_layer_complex_currents(wd2, 8.2472, {1: 1.0})
    dat4 = mcp.extract_layer_complex_currents(wd4, 4.6983, {1: 1.0})

    vals = []
    for dat, py in [(dat2, -0.8), (dat4, -1.0)]:
        c = dat["centroids_mm"]
        jm = np.hypot(np.abs(dat["j_xy_complex"][:, 0]), np.abs(dat["j_xy_complex"][:, 1]))
        vals.append(jm[np.hypot(c[:, 0], c[:, 1] - py) > 0.9])
    shared_vmax = float(np.percentile(np.concatenate(vals), 93.0))
    print(f"  A4 combined body p93 vmax = {shared_vmax:.1f} A/m", flush=True)

    def ov_ant2(ax: plt.Axes) -> None:
        ax.add_patch(Circle((0.0, -0.8), 0.30, facecolor="#38bdf8", edgecolor="black", lw=0.8, zorder=6))
        ax.text(0.0, -5.45, "No shorting vias — outer strips uncoupled", color="#334155", fontsize=7.5, fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.18", fc="#f1f5f9", ec="#94a3b8", lw=0.7), zorder=7)

    def ov_ant4(ax: plt.Axes) -> None:
        ax.add_patch(Circle((0.0, -1.0), 0.30, facecolor="#38bdf8", edgecolor="black", lw=0.8, zorder=6))
        for vx, vy in [(-1.97, 4.40), (-1.97, -4.40), (1.97, 4.40), (1.97, -4.40)]:
            ax.add_patch(Circle((vx, vy), 0.24, facecolor="white", edgecolor="black", lw=1.2, zorder=6))
        ax.text(0.0, -5.45, "White circles = 4 Shorting Vias (cond↔cond2)", color="#1e293b", fontsize=7.3, fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.18", fc="#fef9c3", ec="#ca8a04", lw=0.7), zorder=7)

    return build_dual_jsurf_animation(
        stem="anim_04_slowwave_vias_activation",
        suptitle="A4 (Nguyen-Huy et al., 2026): Via-Activated Slow-Wave Miniaturization",
        left_data=dat2,
        right_data=dat4,
        left_title="Ant #2 (Gaps Only, NO Vias) @ 8.247 GHz\nOuter Strips Dark / Uncoupled",
        right_title="Ant #4 (5 Strips + 4 Vias) @ 4.698 GHz\n−38.4% Freq / 62% Area | X-pol < −40 dB",
        shared_vmax=shared_vmax,
        xlim_mm=(-6.2, 6.2),
        ylim_mm=(-6.2, 6.2),
        nx=21,
        ny=18,
        quiver_len_frac=0.95,
        quiver_ref=55000.0,
        quiver_min_frac=0.05,
        gamma=0.60,
        left_excl=[(0.0, -0.8, 0.7)],
        right_excl=[(0.0, -1.0, 0.7)],
        left_overlay_fn=ov_ant2,
        right_overlay_fn=ov_ant4,
        n_frames=36,
        fps_gif=15,
        dpi=150,
    )


# ---------------------------------------------------------------------------
# Animation 5: A3 Merged Dual-Mode Bandwidth Enhancement (TM10 vs TM_delta0)
# ---------------------------------------------------------------------------
def make_anim_05() -> dict:
    print("\n=== [5/5] anim_05_slot_bw_dual_modes ===", flush=True)
    wd = load_work_dir(DATA_A / "A3_Sze2000" / "A3_slotted_ff_summary.json")
    dat1 = mcp.extract_layer_complex_currents(wd, 2.2784, {1: 1.0})
    dat2 = mcp.extract_layer_complex_currents(wd, 2.3059, {1: 1.0})

    vals = []
    for dat in (dat1, dat2):
        c = dat["centroids_mm"]
        jm = np.hypot(np.abs(dat["j_xy_complex"][:, 0]), np.abs(dat["j_xy_complex"][:, 1]))
        vals.append(jm[(np.abs(c[:, 0]) < 15.5) & (np.abs(c[:, 1]) < 9.5) & (np.hypot(c[:, 0] + 2.3, c[:, 1]) > 2.0)])
    shared_vmax = float(np.percentile(np.concatenate(vals), 90.0))
    print(f"  A3 combined interior p90 vmax = {shared_vmax:.1f} A/m", flush=True)

    top_ra, bot_ra = ra_slot_pair_pts(-17.65, 11.435, 10.4, 33.9, 1.0)
    u_poly = mod_u_slot_pts(16.50, 9.0, 9.0, 3.0, 8.0, 0.5)

    def ov_a3(ax: plt.Axes) -> None:
        for poly in (top_ra, bot_ra, u_poly):
            ax.add_patch(MplPolygon(poly, closed=True, fill=False, edgecolor="white", ls="--", lw=1.05, alpha=0.92, zorder=5))
        ax.add_patch(Circle((-2.3, 0.0), 0.60, facecolor="#38bdf8", edgecolor="black", lw=0.8, zorder=6))

    return build_dual_jsurf_animation(
        stem="anim_05_slot_bw_dual_modes",
        suptitle="A3 (Sze & Wong, 2000, RO3003): Merged Dual-Mode Bandwidth (46.7 MHz = 2.13× Base)",
        left_data=dat1,
        right_data=dat2,
        left_title="TM₁₀ Fundamental @ 2.278 GHz\nCurrents Along Outer Right-Angle Strips",
        right_title="TM_δ₀ Perturbed Mode @ 2.306 GHz\nU-Slot Interaction, Same x-Directed Pol.",
        shared_vmax=shared_vmax,
        xlim_mm=(-21.5, 21.5),
        ylim_mm=(-15.0, 15.0),
        nx=20,
        ny=16,
        quiver_len_frac=0.95,
        quiver_ref=3500.0,
        quiver_min_frac=0.06,
        gamma=0.55,
        left_excl=[(-2.3, 0.0, 1.3)],
        right_excl=[(-2.3, 0.0, 1.3)],
        left_overlay_fn=ov_a3,
        right_overlay_fn=ov_a3,
        n_frames=36,
        fps_gif=15,
        dpi=150,
    )


def main() -> None:
    only = set(sys.argv[1:])
    print(f"ffmpeg available: {HAS_FFMPEG}", flush=True)
    builders = {
        "1": make_anim_01,
        "2": make_anim_02,
        "3": make_anim_03,
        "4": make_anim_04,
        "5": make_anim_05,
    }
    results = []
    for k, fn in builders.items():
        if only and k not in only:
            continue
        results.append(fn())

    summary_path = OUT_DIR / "animations_summary.json"
    if only and summary_path.exists():
        prev = {r["stem"]: r for r in json.loads(summary_path.read_text(encoding="utf-8"))}
        for r in results:
            prev[r["stem"]] = r
        results_all = [prev[k] for k in sorted(prev)]
    else:
        results_all = results
    summary_path.write_text(json.dumps(results_all, indent=2), encoding="utf-8")

    print("\n================ ANIMATION SUMMARY ================", flush=True)
    for r in results_all:
        print(f"  {r['stem']}.gif | {r['frames']} frames @ {r['fps']} fps | {r['figsize_px'][0]}x{r['figsize_px'][1]} px | {r['gif_mb']:.2f} MB | mp4={r['mp4_mb']}", flush=True)


if __name__ == "__main__":
    main()
