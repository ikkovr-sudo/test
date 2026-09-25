#!/usr/bin/env python3
"""Generate axisymmetric nozzle wall contours for the sonic/vacuum CFD study.

Coordinate system:
  x = 0 at the geometric throat (minimum radius), increasing downstream.
  r = wall radius. Units: millimetres, unless --d-star is given in another unit.

Four families are emitted:

  1. iso9300_toroidal   — ISO 9300:2022 toroidal-throat critical-flow Venturi
  2. iso9300_cylindrical — ISO 9300:2022 cylindrical-throat CFVN
  3. sonic_convergent    — sonic nozzle with circular-arc inlet and sharp lip
                           (Mach 1 at the exit; no diffuser). Typical vacuum-jet
                           source used in Ashkenas–Sherman / LEMPUS-2 class
                           experiments.
  4. conical_cd          — conical convergent–divergent (Laval) nozzle, as used
                           in rarefied-jet and micro-thruster studies.

Also writes a thin-walled orifice outline (Ashkenas & Sherman t/D ≈ 0.0266).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


def linspace(a: float, b: float, n: int) -> list[float]:
    if n < 2:
        return [a]
    step = (b - a) / (n - 1)
    return [a + i * step for i in range(n)]


def iso9300_toroidal(d_star: float, half_angle_deg: float, diffuser_length: float, n: int = 400):
    """ISO 9300 toroidal-throat nozzle.

    rc = 2 d*, torus from the vertical inlet tangent (x = -rc) through the
    throat, then a cone of half-angle beta, starting at the tangency point
    x = rc * sin(beta). Diffuser length is measured along x from the throat.
    """
    rc = 2.0 * d_star
    r_throat = 0.5 * d_star
    r_center = r_throat + rc
    beta = math.radians(half_angle_deg)
    x_tan = rc * math.sin(beta)
    x_in = -rc
    x_out = max(diffuser_length, 4.0 * d_star)

    xs, rs, tags = [], [], []
    # Uniform in angle so the vertical inlet tangent is not undersampled.
    for psi in linspace(-0.5 * math.pi, beta, n // 2):
        xs.append(rc * math.sin(psi))
        rs.append(r_center - rc * math.cos(psi))
        tags.append("torus")
    r_tan = r_center - rc * math.cos(beta)
    for x in linspace(x_tan, x_out, n // 2 + 1)[1:]:
        rs.append(r_tan + (x - x_tan) * math.tan(beta))
        xs.append(x)
        tags.append("cone")
    meta = {
        "family": "iso9300_toroidal",
        "d_star": d_star,
        "rc_over_d": 2.0,
        "half_angle_deg": half_angle_deg,
        "inlet_diameter": 2.0 * rs[0],
        "exit_diameter": 2.0 * rs[-1],
        "area_ratio": (rs[-1] / r_throat) ** 2,
        "diffuser_length": x_out,
        "notes": "ISO 9300:2022 toroidal-throat CFVN; rc/d* = 2; D_inlet = 5 d*.",
    }
    return xs, rs, tags, meta


def iso9300_cylindrical(d_star: float, half_angle_deg: float, diffuser_length: float, n: int = 400):
    """ISO 9300 cylindrical-throat nozzle.

    Quarter-torus rc = d*, then a cylindrical throat of length d*, then a cone.
    """
    rc = d_star
    r_throat = 0.5 * d_star
    r_center = r_throat + rc
    beta = math.radians(half_angle_deg)
    x_cyl_start = -d_star
    x_in = x_cyl_start - rc  # -2 d*
    x_throat = 0.0
    x_out = max(diffuser_length, 4.0 * d_star)

    xs, rs, tags = [], [], []
    for psi in linspace(-0.5 * math.pi, 0.0, n // 3):
        xs.append(x_cyl_start + rc * math.sin(psi))
        rs.append(r_center - rc * math.cos(psi))
        tags.append("quarter_torus")
    for x in linspace(x_cyl_start, x_throat, n // 3 + 1)[1:]:
        rs.append(r_throat)
        xs.append(x)
        tags.append("cylinder")
    for x in linspace(x_throat, x_out, n // 3 + 1)[1:]:
        rs.append(r_throat + x * math.tan(beta))
        xs.append(x)
        tags.append("cone")
    meta = {
        "family": "iso9300_cylindrical",
        "d_star": d_star,
        "rc_over_d": 1.0,
        "half_angle_deg": half_angle_deg,
        "throat_length": d_star,
        "inlet_diameter": 2.0 * rs[0],
        "exit_diameter": 2.0 * rs[-1],
        "area_ratio": (rs[-1] / r_throat) ** 2,
        "diffuser_length": x_out,
        "notes": "ISO 9300:2022 cylindrical-throat CFVN; rc = d*; L_cyl = d*.",
    }
    return xs, rs, tags, meta


def sonic_convergent(d_star: float, rc_over_d: float = 1.0, inlet_over_d: float = 4.0, n: int = 300):
    """Sonic (convergent-only) nozzle: circular-arc inlet, sharp lip at the throat.

    Mach 1 is intended at the exit plane. This is the geometry class used as a
    free-jet source into vacuum (Ashkenas–Sherman, LEMPUS-2 sonic nozzles).
    """
    r_throat = 0.5 * d_star
    rc = rc_over_d * d_star
    r_in = 0.5 * inlet_over_d * d_star
    # Arc from (almost) horizontal at the inlet radius down to the throat.
    # Centre of the arc sits at x = 0, r = r_throat + rc.
    r_center = r_throat + rc
    # Inlet of the arc is where r = r_in, upstream.
    dr = r_center - r_in
    if abs(dr) >= rc:
        # Fall back to a 90-degree quarter-arc (inlet diameter = d* + 2 rc).
        x_in = -rc
    else:
        x_in = -math.sqrt(max(rc * rc - dr * dr, 0.0))

    psi_in = math.asin(x_in / rc) if rc else 0.0
    xs, rs, tags = [], [], []
    for psi in linspace(psi_in, 0.0, n):
        xs.append(rc * math.sin(psi))
        rs.append(r_center - rc * math.cos(psi))
        tags.append("arc")
    # Sharp lip: a short outer face so the exit plane is well defined for meshing.
    lip = 0.05 * d_star
    xs.append(0.0)
    rs.append(r_throat + lip)
    tags.append("lip")
    meta = {
        "family": "sonic_convergent",
        "d_star": d_star,
        "rc_over_d": rc_over_d,
        "inlet_diameter": 2.0 * rs[0],
        "exit_diameter": d_star,
        "area_ratio": 1.0,
        "notes": (
            "Convergent sonic nozzle, sharp lip, no diffuser. "
            "Sonic line sits near the exit. Use with a large vacuum chamber."
        ),
    }
    return xs, rs, tags, meta


def thin_orifice(d_star: float, t_over_d: float = 0.0266, plate_over_d: float = 8.0, n: int = 40):
    """Thin-walled sonic orifice (Ashkenas & Sherman, 1966)."""
    r = 0.5 * d_star
    t = t_over_d * d_star
    r_plate = 0.5 * plate_over_d * d_star
    xs = [-t, -t, 0.0, 0.0]
    rs = [r_plate, r, r, r_plate]
    tags = ["plate", "inlet_lip", "exit_lip", "plate"]
    meta = {
        "family": "thin_orifice",
        "d_star": d_star,
        "t_over_d": t_over_d,
        "plate_diameter": 2.0 * r_plate,
        "notes": "Ashkenas & Sherman thin-plate orifice, t/D = 0.0266.",
    }
    return xs, rs, tags, meta


def conical_cd(
    d_star: float,
    conv_half_deg: float = 30.0,
    div_half_deg: float = 12.3,
    area_ratio: float = 41.7,
    rc_over_r: float = 1.0,
    inlet_over_d: float = 4.0,
    n: int = 400,
):
    """Conical convergent–divergent nozzle with a circular-arc throat.

    Default numbers match the LEMPUS-2 conical nozzle reported by Zarvin et al.:
      d* = 0.24 mm, alpha = 12.3 deg, L_div = 3.0 mm, da = 1.55 mm
      (area ratio ~ (1.55/0.24)^2 ≈ 41.7).
    """
    r_star = 0.5 * d_star
    rc = rc_over_r * r_star
    beta_c = math.radians(conv_half_deg)
    beta_d = math.radians(div_half_deg)
    r_exit = r_star * math.sqrt(area_ratio)
    r_in = 0.5 * inlet_over_d * d_star

    # Throat arc from -beta_c to +beta_d, centre at (0, r_star+rc).
    r_center = r_star + rc
    x_arc_in = -rc * math.sin(beta_c)
    x_arc_out = rc * math.sin(beta_d)
    r_arc_in = r_center - rc * math.cos(beta_c)
    r_arc_out = r_center - rc * math.cos(beta_d)

    x_in = x_arc_in - (r_in - r_arc_in) / math.tan(beta_c)
    x_out = x_arc_out + (r_exit - r_arc_out) / math.tan(beta_d)

    xs, rs, tags = [], [], []
    for x in linspace(x_in, x_arc_in, n // 4):
        rs.append(r_arc_in + (x_arc_in - x) * math.tan(beta_c))
        xs.append(x)
        tags.append("convergent_cone")
    for psi in linspace(-beta_c, beta_d, n // 2 + 1)[1:]:
        xs.append(rc * math.sin(psi))
        rs.append(r_center - rc * math.cos(psi))
        tags.append("throat_arc")
    for x in linspace(x_arc_out, x_out, n // 4 + 1)[1:]:
        rs.append(r_arc_out + (x - x_arc_out) * math.tan(beta_d))
        xs.append(x)
        tags.append("divergent_cone")
    meta = {
        "family": "conical_cd",
        "d_star": d_star,
        "conv_half_deg": conv_half_deg,
        "div_half_deg": div_half_deg,
        "rc_over_r_star": rc_over_r,
        "inlet_diameter": 2.0 * rs[0],
        "exit_diameter": 2.0 * rs[-1],
        "area_ratio": (rs[-1] / r_star) ** 2,
        "divergent_length": x_out - x_arc_out,
        "notes": "Conical CD nozzle with circular-arc throat. Defaults follow LEMPUS-2.",
    }
    return xs, rs, tags, meta


def write_csv(path: Path, xs, rs, tags, meta):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        f.write("# " + json.dumps(meta, ensure_ascii=False) + "\n")
        w = csv.writer(f)
        w.writerow(["x_mm", "r_mm", "segment"])
        for x, r, t in zip(xs, rs, tags):
            w.writerow([f"{x:.8f}", f"{r:.8f}", t])


def write_svg(path: Path, series, width=900, height=420, pad=48, normalized=False):
    """Meridional wall plot. If normalized, coordinates are x/d* and r/d*."""
    pts_list = []
    for xs, rs, _, meta in series:
        d = meta["d_star"]
        if normalized:
            pts_list.append(( [x / d for x in xs], [r / d for r in rs], meta ))
        else:
            pts_list.append((xs, rs, meta))
    all_x = [x for xs, _, _ in pts_list for x in xs]
    all_r = [r for _, rs, _ in pts_list for r in rs]
    xmin, xmax = min(all_x), max(all_x)
    rmax = max(all_r) * 1.15 if max(all_r) > 0 else 1.0
    span = xmax - xmin or 1.0
    xmin -= 0.05 * span
    xmax += 0.05 * span

    def sx(x):
        return pad + (x - xmin) / (xmax - xmin) * (width - 2 * pad)

    def sy(r):
        return height - pad - r / rmax * (height - 2 * pad)

    colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2"]
    title = (
        "Meridional walls, normalised by d* (upper half)"
        if normalized
        else "Meridional walls, millimetres (upper half)"
    )
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<line x1="{pad}" y1="{sy(0)}" x2="{width-pad}" y2="{sy(0)}" '
        'stroke="#888" stroke-dasharray="4 4"/>',
        f'<text x="{pad}" y="24" font-size="16" font-family="sans-serif">{title}</text>',
    ]
    for i, (xs, rs, meta) in enumerate(pts_list):
        pts = " ".join(f"{sx(x):.2f},{sy(r):.2f}" for x, r in zip(xs, rs))
        color = colors[i % len(colors)]
        parts.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{pts}"/>'
        )
        parts.append(
            f'<text x="{width-pad-320}" y="{40 + 18*i}" font-size="13" '
            f'font-family="sans-serif" fill="{color}">{meta["id"]}</text>'
        )
    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


def write_fluent_profile(path: Path, xs, rs):
    """Two-column wall profile usable as a Fluent / gmsh spline."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"{len(xs)}"]
    for x, r in zip(xs, rs):
        lines.append(f"{x:.8e} {r:.8e}")
    path.write_text("\n".join(lines) + "\n")


CATALOGUE = {
    "iso9300_toroidal_d10mm": dict(
        builder="iso9300_toroidal",
        kwargs=dict(d_star=10.0, half_angle_deg=6.0, diffuser_length=40.0),
        why="Kreuzová 2024 OpenFOAM CFVN case (d*=10 mm, β=6°, Re≈1.5e5).",
    ),
    "iso9300_cylindrical_d1mm": dict(
        builder="iso9300_cylindrical",
        kwargs=dict(d_star=1.0, half_angle_deg=5.0, diffuser_length=8.0),
        why="Lambert / IMEKO cylindrical CFVN CFD setup (d*=1 mm, 5° wedge).",
    ),
    "sonic_lempus_d0p51mm": dict(
        builder="sonic_convergent",
        kwargs=dict(d_star=0.51, rc_over_d=1.0, inlet_over_d=3.0),
        why="LEMPUS-2 sonic nozzle, d*=0.51 mm, nitrogen into rarefied chamber.",
    ),
    "sonic_lempus_d1p12mm": dict(
        builder="sonic_convergent",
        kwargs=dict(d_star=1.12, rc_over_d=1.0, inlet_over_d=3.0),
        why="LEMPUS-2 sonic nozzle, d*=1.12 mm (Dubrovin et al., Aerospace 2024).",
    ),
    "orifice_ashkenas_d1mm": dict(
        builder="thin_orifice",
        kwargs=dict(d_star=1.0),
        why="Ashkenas–Sherman thin-plate sonic orifice, t/D=0.0266.",
    ),
    "conical_lempus_d0p24mm": dict(
        builder="conical_cd",
        kwargs=dict(
            d_star=0.24,
            conv_half_deg=30.0,
            div_half_deg=12.3,
            area_ratio=(1.55 / 0.24) ** 2,
            rc_over_r=1.0,
        ),
        why="LEMPUS-2 conical CD: d*=0.24 mm, α=12.3°, L=3 mm, da=1.55 mm.",
    ),
}

BUILDERS = {
    "iso9300_toroidal": iso9300_toroidal,
    "iso9300_cylindrical": iso9300_cylindrical,
    "sonic_convergent": sonic_convergent,
    "thin_orifice": thin_orifice,
    "conical_cd": conical_cd,
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-o", "--outdir", type=Path, default=Path(__file__).parent / "contours")
    args = p.parse_args()
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)

    series = []
    index = []
    for name, spec in CATALOGUE.items():
        xs, rs, tags, meta = BUILDERS[spec["builder"]](**spec["kwargs"])
        meta["id"] = name
        meta["why"] = spec["why"]
        write_csv(out / f"{name}.csv", xs, rs, tags, meta)
        write_fluent_profile(out / f"{name}.xy", xs, rs)
        series.append((xs, rs, tags, meta))
        index.append(meta)
        print(f"wrote {name}: {len(xs)} points, Ae/A*={meta.get('area_ratio', float('nan')):.3f}")

    write_svg(out / "all_nozzles.svg", series, normalized=False)
    write_svg(out / "all_nozzles_normalized.svg", series, normalized=True)
    (out / "index.json").write_text(json.dumps(index, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"catalogue: {out / 'index.json'}")


if __name__ == "__main__":
    main()
