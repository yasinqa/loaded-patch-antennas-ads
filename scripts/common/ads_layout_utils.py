"""Shared Keysight ADS 2027 DE / Substrate / Layout / RFPro view helpers.

Runs under ADS 2027 embedded Python (Python 3.14.6):
    G:\\Program Files\\Keysight\\ADS2027\\tools\\python\\python.exe
"""

from __future__ import annotations

import math
import os
from pathlib import Path
from typing import Iterable, Sequence

os.environ.setdefault("HPEESOF_DIR", r"G:\Program Files\Keysight\ADS2027")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch

from keysight.ads import de
from keysight.ads import emtools
from keysight.ads import subst as subst_mod
from keysight.ads.de import db_uu
from keysight.ads.de.db import LayerId

Pt = tuple[float, float]


def open_or_create_workspace(wrk_path: str | Path) -> de.Workspace:
    """Open an existing ADS workspace or create a new one at wrk_path."""
    wrk_path = Path(wrk_path).resolve()
    if de.workspace_is_open():
        active = de.active_workspace()
        if Path(active.path).resolve() == wrk_path:
            return active
        de.close_workspace()

    if wrk_path.exists() and de.directory_is_workspace(wrk_path):
        return de.open_workspace(wrk_path)

    wrk_path.parent.mkdir(parents=True, exist_ok=True)
    wrk = de.create_workspace(wrk_path)
    wrk.open()
    return wrk


def open_or_create_library(
    wrk: de.Workspace,
    lib_name: str,
    unit: str = "millimeter",
    dbu_per_uu: int = 1000,
) -> de.Library:
    """Open an existing library in workspace or create a new one with ADS standard tech."""
    lib_dir = Path(wrk.path) / lib_name
    if de.library_is_open(lib_name):
        return de.get_open_library(lib_name)

    if lib_dir.exists() and de.library_exists_at_path(lib_dir):
        if lib_name not in wrk.writable_library_names and lib_name not in wrk.read_only_library_names:
            wrk.add_library(lib_name, lib_dir, de.LibraryMode.NON_SHARED)
        return de.get_open_library(lib_name)

    lib = de.create_new_library(lib_name, lib_dir)
    wrk.add_library(lib_name, lib_dir, de.LibraryMode.NON_SHARED)
    lib = de.get_open_library(lib_name)
    lib.setup_schematic_tech()
    lib.create_layout_tech_std_ads(unit, dbu_per_uu, True)
    return lib


def ensure_material_definitions(
    lib: de.Library,
    dielec_name: str,
    er: float,
    tan_delta: float,
    metal_name: str = "Copper_58M",
    sigma: float = 5.8e7,
) -> None:
    """Define or update dielectric and conductor materials in the library."""
    matdb_path = Path(lib.path) / "materials.matdb"
    if matdb_path.exists():
        mats = subst_mod.load_materials(str(matdb_path))
    else:
        mats = subst_mod.copy_predefined_materials()

    # Dielectric material (NOTE: mats.dielectrics.add(d) copies d, so set ALL attrs BEFORE add!)
    d = mats.dielectrics.find(dielec_name)
    is_new_d = d is None
    if is_new_d:
        d = subst_mod.SubstrateDielectric(dielec_name)
    d.er_real = f"{er:.6g}"
    d.loss_type = subst_mod.DielectricLossType.FREQUENCY_INDEPENDENT
    d.er_loss_tangent = f"{tan_delta:.6g}"
    d.mur_real = "1"
    d.mur_imag = "0"
    if is_new_d:
        mats.dielectrics.add(d)

    # Conductor material (set ALL attrs BEFORE add!)
    c = mats.conductors.find(metal_name)
    is_new_c = c is None
    if is_new_c:
        c = subst_mod.SubstrateConductor(metal_name)
    c.parameter_type = subst_mod.ConductorParamType.CONDUCTANCE
    c.real = f"{sigma:.6g}"
    c.imag = "0"
    c.mur_real = "1"
    c.mur_imag = "0"
    if is_new_c:
        mats.conductors.add(c)

    subst_mod.save_materials(str(matdb_path), mats)
    # Sanity-verify saved matdb actually contains non-default er_real
    chk = subst_mod.load_materials(str(matdb_path))
    dc = chk.dielectrics.find(dielec_name)
    assert dc is not None and abs(float(dc.er_real) - er) < 1e-4, (
        f"Material {dielec_name!r} failed to persist er={er} (got {None if dc is None else dc.er_real!r})"
    )
    # Force ADS technology manager to pick up newly added materials immediately
    try:
        tech = lib.tech
        if hasattr(tech, "reload"):
            tech.reload()
    except Exception:
        pass


def create_finite_ground_substrate(
    lib: de.Library,
    subst_name: str,
    dielec_name: str,
    er: float,
    tan_delta: float,
    h_mm: float,
    metal_name: str = "Copper_58M",
    sigma: float = 5.8e7,
    metal_t_um: float = 35.0,
    sheet: bool = True,
) -> subst_mod.Substrate:
    """Create an Open-Top / Open-Bottom substrate (NO infinite bottom cover).

    Layer stack:
      [ AIR (infinite upper half-space) ]
      ---- interface 2 ---- cond (top patch, strip)
      [ dielec_name: er, tan_delta, thickness=h_mm ]  <-- hole (conductor via)
      ---- interface 1 ---- cond2 (finite ground, strip)
      [ AIR (infinite lower half-space) ]
    """
    ensure_material_definitions(
        lib, dielec_name=dielec_name, er=er, tan_delta=tan_delta,
        metal_name=metal_name, sigma=sigma,
    )

    if subst_mod.substrate_exists(lib, subst_name):
        try:
            subst_mod.delete_substrate(lib, subst_name)
        except Exception:
            pass

    s = subst_mod.create_substrate(lib, subst_name)
    s.unit = subst_mod.Unit.MILLIMETER
    s.purposes_to_exclude = ["Dummy"]

    # Fresh substrate has 2 infinite materials [0 (bottom), 1 (top)] and 3 interfaces [0, 1, 2].
    # Insert one finite dielectric slab between bottom air and top air.
    s.insert_material_and_interface_above(0)
    assert len(s.materials) == 3, f"Expected 3 materials, got {len(s.materials)}"
    assert len(s.interfaces) == 4, f"Expected 4 interfaces, got {len(s.interfaces)}"

    # Bottom and top materials remain AIR (infinite half-spaces, NO covers!)
    s.materials[0].material_name = "AIR"
    s.materials[1].material_name = dielec_name
    s.materials[1].thickness_expr = f"{h_mm:.6g}"
    s.materials[1].thickness_unit = subst_mod.Unit.MILLIMETER
    s.materials[2].material_name = "AIR"

    assert not s.has_bottom_cover, "Substrate MUST NOT have an infinite bottom cover!"
    assert not s.has_top_cover, "Substrate MUST NOT have a top cover!"

    # Bottom finite ground layer: cond2 on interface 1 (lower face of dielectric)
    cond2_num = LayerId.from_name(lib, "cond2", "drawing").layer
    l_cond2 = s.insert_layer(1, de.ProcessRole.CONDUCTOR)
    l_cond2.layer_number = cond2_num
    l_cond2.material_name = metal_name
    l_cond2.sheet = bool(sheet)
    if not sheet:
        l_cond2.expand = True
        l_cond2.is_above = False
        l_cond2.thickness_expr = f"-{metal_t_um:.6g}"
        l_cond2.thickness_unit = subst_mod.Unit.MICRON

    # Top patch layer: cond on interface 2 (upper face of dielectric)
    cond_num = LayerId.from_name(lib, "cond", "drawing").layer
    l_cond = s.insert_layer(2, de.ProcessRole.CONDUCTOR)
    l_cond.layer_number = cond_num
    l_cond.material_name = metal_name
    l_cond.sheet = bool(sheet)
    if not sheet:
        l_cond.expand = True
        l_cond.is_above = True
        l_cond.thickness_expr = f"{metal_t_um:.6g}"
        l_cond.thickness_unit = subst_mod.Unit.MICRON

    # Vertical conductor via layer: hole between interface 1 and interface 2
    hole_num = LayerId.from_name(lib, "hole", "drawing").layer
    via = s.insert_conductor_via(1, 2)
    via.layer_number = hole_num
    via.material_name = metal_name

    s.save_substrate()
    return s


def recreate_layout(lib: de.Library, cell_name: str) -> db_uu.Design:
    """Create or clear a layout view in lib."""
    lcv_str = f"{lib.name}:{cell_name}:layout"
    if de.cellview_exists(lib.name, cell_name, "layout"):
        design = db_uu.open_design(lcv_str, db_uu.DesignMode.WRITE)
        design.clear_design()
    else:
        design = db_uu.create_layout(lcv_str)
    return design


def rect_pts(x0: float, y0: float, x1: float, y1: float) -> list[Pt]:
    """CCW rectangle vertices."""
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def circle_pts(cx: float, cy: float, r: float, n_pts: int = 12, phase_rad: float = 0.0) -> list[Pt]:
    """CCW regular polygon approximating a circle of radius r centered at (cx, cy)."""
    return [
        (
            cx + r * math.cos(phase_rad + 2.0 * math.pi * k / n_pts),
            cy + r * math.sin(phase_rad + 2.0 * math.pi * k / n_pts),
        )
        for k in range(n_pts)
    ]


def slot_stepped_cap_pts(
    x_half_slot: float = 0.28,
    y_half_slot: float = 10.0,
    x_half_gap: float = 0.25,
    y_half_pad: float = 0.25,
) -> list[Pt]:
    """CCW 12-vertex stepped slot polygon for SMD capacitor / differential gap port.

    Outer slot walls sit at x = +-x_half_slot over y in [-y_half_slot, +y_half_slot],
    with inward copper pad steps to x = +-x_half_gap over y in [-y_half_pad, +y_half_pad].
    Because the center pad edges are non-collinear with the outer slot walls, MomEngine
    cannot merge them and confines Port 2 strictly to the exact 2*y_half_pad gap edge.
    """
    assert 0.0 < x_half_gap < x_half_slot
    assert 0.0 < y_half_pad < y_half_slot
    return [
        (-x_half_slot, -y_half_slot),
        (+x_half_slot, -y_half_slot),
        (+x_half_slot, -y_half_pad),
        (+x_half_gap, -y_half_pad),
        (+x_half_gap, +y_half_pad),
        (+x_half_slot, +y_half_pad),
        (+x_half_slot, +y_half_slot),
        (-x_half_slot, +y_half_slot),
        (-x_half_slot, +y_half_pad),
        (-x_half_gap, +y_half_pad),
        (-x_half_gap, -y_half_pad),
        (-x_half_slot, -y_half_pad),
    ]


def right_angle_slot_pair_pts(
    x_left: float,
    y_outer: float,
    l1: float,
    l2: float,
    w_s: float,
) -> tuple[list[Pt], list[Pt]]:
    """Return (top_L_pts, bot_L_pts) CCW 6-vertex polygons for Sze & Wong right-angle slots.

    Symmetric about y = 0. Outer left edge at x = x_left, outer top/bottom edges at
    y = +-y_outer, vertical arms of length l1 inward toward y = 0, horizontal arms
    of length l2 extending in +x, uniform slot width w_s.
    """
    xR = x_left + l2
    yB = y_outer - l1
    assert yB > 0.0 and w_s > 0.0 and l1 > w_s and l2 > w_s
    top_pts = [
        (x_left, yB),
        (x_left + w_s, yB),
        (x_left + w_s, y_outer - w_s),
        (xR, y_outer - w_s),
        (xR, y_outer),
        (x_left, y_outer),
    ]
    bot_pts = [
        (x_left, -y_outer),
        (xR, -y_outer),
        (xR, -y_outer + w_s),
        (x_left + w_s, -y_outer + w_s),
        (x_left + w_s, -yB),
        (x_left, -yB),
    ]
    return top_pts, bot_pts


def modified_u_slot_pts(
    x_right: float,
    l3: float,
    l4: float,
    w_inner_span: float = 3.0,
    l5_outer_span: float = 8.0,
    w_s: float = 0.5,
) -> list[Pt]:
    """CCW 16-vertex modified U-slot polygon (Sze & Wong 2000, Fig. 1 / Fig. 5).

    FIX 1 orientation strictly enforced:
      - OPEN-ENDED on the LEFT side (facing patch center / feed point)
      - CLOSED by vertical bar of width w_s on the RIGHT outer radiating edge (x = x_right)
      - Inner section (length l3) has outer-to-outer vertical span w_inner_span (3.0 mm)
      - Outer section (length l4) steps outward to outer-to-outer vertical span l5_outer_span (8.0 mm)
    """
    x4 = x_right
    x3 = x4 - w_s
    x2 = x4 - l4
    x1 = x2 - w_s
    x0 = x2 - l3
    y1o = w_inner_span / 2.0
    y1i = y1o - w_s
    y2o = l5_outer_span / 2.0
    y2i = y2o - w_s
    assert 0.0 < y1i < y1o < y2i < y2o
    return [
        (x0, -y1o),
        (x1, -y1o),
        (x1, -y2o),
        (x4, -y2o),
        (x4, +y2o),
        (x1, +y2o),
        (x1, +y1o),
        (x0, +y1o),
        (x0, +y1i),
        (x2, +y1i),
        (x2, +y2i),
        (x3, +y2i),
        (x3, -y2i),
        (x2, -y2i),
        (x2, -y1i),
        (x0, -y1i),
    ]


def inset_patch_pts(
    W: float,
    L: float,
    W_f: float,
    W_I: float,
    L_I: float,
    y_port: float,
) -> list[Pt]:
    """Single clean 12-vertex non-self-intersecting polygon for inset-fed patch.

    Patch centered at (0, 0), width W along x, resonant length L along y,
    microstrip feedline entering from bottom (-y) edge at y = y_port.
    """
    hw = W / 2.0
    hl = L / 2.0
    x_in = W_f / 2.0
    x_out = x_in + W_I
    y_ins = -hl + L_I
    return [
        (-hw, -hl),
        (-x_out, -hl),
        (-x_out, y_ins),
        (-x_in, y_ins),
        (-x_in, y_port),
        (+x_in, y_port),
        (+x_in, y_ins),
        (+x_out, y_ins),
        (+x_out, -hl),
        (+hw, -hl),
        (+hw, +hl),
        (-hw, +hl),
    ]


def h_dgs_slot_pts(
    x_center: float,
    y_bottom: float,
    L_d: float,
    W_d: float,
    W_inner: float,
    g: float,
) -> list[Pt]:
    """Single clean 12-vertex polygon for an H-shaped DGS slot.

    Vertical bars of width W_d and height L_d separated horizontally by W_inner,
    bridged at vertical midpoint by a horizontal gap of height g.
    """
    xL1 = x_center - W_inner / 2.0
    xL0 = xL1 - W_d
    xR0 = x_center + W_inner / 2.0
    xR1 = xR0 + W_d
    y0 = y_bottom
    y1 = y_bottom + L_d
    ymid = (y0 + y1) / 2.0
    yg0 = ymid - g / 2.0
    yg1 = ymid + g / 2.0
    return [
        (xL0, y0),
        (xL1, y0),
        (xL1, yg0),
        (xR0, yg0),
        (xR0, y0),
        (xR1, y0),
        (xR1, y1),
        (xR0, y1),
        (xR0, yg1),
        (xL1, yg1),
        (xL1, y1),
        (xL0, y1),
    ]


def add_polygon_uu(design: db_uu.Design, layer_id: LayerId, pts: Sequence[Pt]):
    poly = de.GenPolygon(list(pts))
    return design.add_polygon(layer_id, poly)


def add_polygon_with_holes_uu(
    design: db_uu.Design,
    layer_id: LayerId,
    outer_pts: Sequence[Pt],
    holes_pts: Sequence[Sequence[Pt]],
):
    outer = de.GenPolygon(list(outer_pts))
    is_outer_empty = outer.empty() if callable(outer.empty) else outer.empty
    assert not is_outer_empty, "Outer polygon is empty"
    inners = []
    for h_pts in holes_pts:
        hp = de.GenPolygon(list(h_pts))
        is_hp_empty = hp.empty() if callable(hp.empty) else hp.empty
        assert not is_hp_empty, "Hole polygon is empty"
        inners.append(hp)
    pwh = de.GenPolygonWithHoles(None, outer, inners)
    si = pwh.self_intersects(30.0) if callable(pwh.self_intersects) else pwh.self_intersects
    assert not si, "Polygon with holes self-intersects!"
    return design.add_polygon(layer_id, pwh)


def add_pin_dot(
    design: db_uu.Design,
    layer_id: LayerId,
    net_name: str,
    term_name: str,
    x: float,
    y: float,
    angle: float = 0.0,
):
    """Add a dot pin on a specific net & terminal name."""
    net = design.find_or_add_net(net_name)
    term = design.add_term(net, term_name)
    fig = design.add_dot(layer_id, (float(x), float(y)))
    return design.add_pin(term, fig, angle=float(angle))


def create_or_update_rfpro_view(
    lib_name: str,
    cell_name: str,
    subst_filename: str,
    view_name: str = "rfpro",
) -> None:
    """Create (if missing) or update an RFPro view linked to layout + substrate."""
    if not subst_filename.endswith(".subst"):
        subst_filename = f"{subst_filename}.subst"
    rfpro_lcv = (lib_name, cell_name, view_name)
    layout_lcv = (lib_name, cell_name, "layout")
    subst_ls = (lib_name, subst_filename)

    if de.cellview_exists(lib_name, cell_name, view_name):
        emtools.update_empro_view(rfpro_lcv)
    else:
        emtools.create_empro_view(rfpro_lcv, "rfpro", layout_lcv, subst_ls)


def _poly_with_holes_patch(outer: Sequence[Pt], holes: Sequence[Sequence[Pt]], **kwargs) -> PathPatch:
    verts = []
    codes = []
    for ring in [outer, *holes]:
        arr = list(ring)
        if not arr:
            continue
        verts.append(arr[0])
        codes.append(MplPath.MOVETO)
        for p in arr[1:]:
            verts.append(p)
            codes.append(MplPath.LINETO)
        verts.append(arr[0])
        codes.append(MplPath.CLOSEPOLY)
    return PathPatch(MplPath(verts, codes), **kwargs)


def plot_geometry_check(
    out_png: str | Path,
    cond_polys: Sequence[Sequence[Pt]],
    cond2_outer: Sequence[Pt],
    cond2_holes: Sequence[Sequence[Pt]],
    pins: Sequence[dict],
    title: str,
    zoom_box: tuple[float, float, float, float] | None = None,
    cond_holes: Sequence[Sequence[Pt]] | None = None,
    vias: Sequence[dict] | None = None,
) -> None:
    """Render a 2D geometry sanity overlay (full view + optional detail zoom)."""
    out_png = Path(out_png)
    out_png.parent.mkdir(parents=True, exist_ok=True)

    ncols = 2 if zoom_box is not None else 1
    fig, axes = plt.subplots(1, ncols, figsize=(6.2 * ncols, 5.8), dpi=150)
    if ncols == 1:
        axes = [axes]

    for idx, ax in enumerate(axes):
        # cond2 ground plane (with holes)
        gnd_patch = _poly_with_holes_patch(
            cond2_outer, cond2_holes,
            facecolor="#c8d8e6", edgecolor="#3a5a78", linewidth=1.1, alpha=0.85,
            label="cond2 (finite ground)",
        )
        ax.add_patch(gnd_patch)

        # Highlight DGS/anti-pad holes explicitly
        for hi, h in enumerate(cond2_holes):
            hp = MplPolygon(
                list(h), closed=True,
                facecolor="white", edgecolor="#c0392b", linewidth=1.1, linestyle="--",
                label="cond2 slot/hole" if hi == 0 else None,
            )
            ax.add_patch(hp)

        # Top cond polygons (optionally with subtracted holes)
        if cond_holes:
            for ci, cp in enumerate(cond_polys):
                if ci == 0:
                    mp = _poly_with_holes_patch(
                        cp, cond_holes,
                        facecolor="#e67e22", edgecolor="#7e3f07", linewidth=1.1, alpha=0.78,
                        label="cond (top Cu)",
                    )
                    ax.add_patch(mp)
                else:
                    ax.add_patch(MplPolygon(list(cp), closed=True, facecolor="#e67e22", edgecolor="#7e3f07", linewidth=1.1, alpha=0.78))
            for chi, ch in enumerate(cond_holes):
                ax.add_patch(MplPolygon(
                    list(ch), closed=True, fill=False,
                    edgecolor="#7e3f07", linewidth=1.0, linestyle=":",
                    label="cond slot" if chi == 0 else None,
                ))
        else:
            for ci, cp in enumerate(cond_polys):
                mp = MplPolygon(
                    list(cp), closed=True,
                    facecolor="#e67e22", edgecolor="#7e3f07", linewidth=1.1, alpha=0.78,
                    label="cond (top Cu)" if ci == 0 else None,
                )
                ax.add_patch(mp)

        # Vias
        if vias:
            for vi, v in enumerate(vias):
                vp = MplPolygon(
                    circle_pts(v["x"], v["y"], v["r"], n_pts=16),
                    closed=True,
                    facecolor="#8e44ad", edgecolor="#4a235a", linewidth=0.9, alpha=0.7,
                    label=v.get("label", "via (hole)") if vi == 0 else None,
                )
                ax.add_patch(vp)

        # Pins
        for pi, p in enumerate(pins):
            color = "#27ae60" if "plus" in p["name"].lower() or p.get("polarity") == "+" else "#2980b9"
            marker = "^" if p.get("layer") == "cond" else "v"
            ax.plot(
                p["x"], p["y"], marker=marker, markersize=7, color=color,
                markeredgecolor="black", markeredgewidth=0.6,
                linestyle="None",
                label=f"{p['name']} ({p.get('layer','')})",
            )

        ax.set_aspect("equal", "box")
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
        if idx == 0:
            xs = [pt[0] for pt in cond2_outer]
            ys = [pt[1] for pt in cond2_outer]
            pad = 4.0
            ax.set_xlim(min(xs) - pad, max(xs) + pad)
            ax.set_ylim(min(ys) - pad, max(ys) + pad)
            ax.set_title(f"{title} — Full View", fontsize=9.0, fontweight="bold")
            ax.legend(
                loc="upper center", bbox_to_anchor=(0.5, -0.14),
                ncol=3, fontsize=6.5, framealpha=0.92,
            )
        else:
            x0, x1, y0, y1 = zoom_box
            ax.set_xlim(x0, x1)
            ax.set_ylim(y0, y1)
            ax.set_title(f"{title} — Feed / Slot Detail Zoom", fontsize=9.0, fontweight="bold")

    fig.subplots_adjust(wspace=0.26)
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)
