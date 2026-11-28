#!/usr/bin/env python3
"""Generate publication-clean multi-panel SVG figures from extracted starkeeper CSV tracks.

Pure Python 3 stdlib (no third-party plotting packages required).
"""

import argparse
import csv
import html
import math
import pathlib
from typing import Dict, List, Tuple


PALETTE = [
    "#1f2937",  # charcoal (control)
    "#2563eb",  # royal blue
    "#0891b2",  # cyan
    "#059669",  # emerald
    "#d97706",  # amber
    "#ea580c",  # orange
    "#dc2626",  # crimson
    "#9333ea",  # violet
    "#db2777",  # magenta
]


def load_csv(path: pathlib.Path) -> List[Dict[str, float]]:
    if not path.exists():
        return []
    out: List[Dict[str, float]] = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            out.append({k: float(v) for k, v in row.items()})
    return out


class SvgCanvas:
    def __init__(self, width: int, height: int, title: str):
        self.w = width
        self.h = height
        self.elems: List[str] = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
            f'width="{width}" height="{height}" font-family="ui-sans-serif, -apple-system, Helvetica, Arial, sans-serif">',
            f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
            f'<text x="{width/2:.1f}" y="26" text-anchor="middle" font-size="15" font-weight="700" fill="#111827">'
            f'{html.escape(title)}</text>',
        ]

    def add_panel(
        self,
        x0: float,
        y0: float,
        pw: float,
        ph: float,
        xlim: Tuple[float, float],
        ylim: Tuple[float, float],
        xlabel: str,
        ylabel: str,
        panel_title: str,
        series: List[Tuple[str, List[Tuple[float, float]], str, str]],
        xticks: int = 5,
        yticks: int = 5,
        show_legend: bool = False,
    ) -> None:
        xmin, xmax = xlim
        ymin, ymax = ylim
        if xmax <= xmin:
            xmax = xmin + 1.0
        if ymax <= ymin:
            ymax = ymin + 1.0

        def sx(val: float) -> float:
            return x0 + ((val - xmin) / (xmax - xmin)) * pw

        def sy(val: float) -> float:
            return y0 + ph - ((val - ymin) / (ymax - ymin)) * ph

        clip_id = f"clip_{int(x0)}_{int(y0)}"
        self.elems.append(
            f'<defs><clipPath id="{clip_id}"><rect x="{x0:.1f}" y="{y0:.1f}" width="{pw:.1f}" height="{ph:.1f}"/></clipPath></defs>'
        )
        self.elems.append(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{pw:.1f}" height="{ph:.1f}" fill="#fafafa" stroke="#374151" stroke-width="1.1"/>')
        self.elems.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7:.1f}" text-anchor="middle" font-size="12" font-weight="600" fill="#1f2937">{html.escape(panel_title)}</text>')

        for i in range(xticks + 1):
            xv = xmin + (xmax - xmin) * (i / xticks)
            px = sx(xv)
            if 0 < i < xticks:
                self.elems.append(f'<line x1="{px:.1f}" y1="{y0:.1f}" x2="{px:.1f}" y2="{y0+ph:.1f}" stroke="#e5e7eb" stroke-width="0.8"/>')
            self.elems.append(f'<line x1="{px:.1f}" y1="{y0+ph:.1f}" x2="{px:.1f}" y2="{y0+ph+4:.1f}" stroke="#374151" stroke-width="1"/>')
            self.elems.append(f'<text x="{px:.1f}" y="{y0+ph+16:.1f}" text-anchor="middle" font-size="10" fill="#374151">{xv:.3g}</text>')

        for j in range(yticks + 1):
            yv = ymin + (ymax - ymin) * (j / yticks)
            py = sy(yv)
            if 0 < j < yticks:
                self.elems.append(f'<line x1="{x0:.1f}" y1="{py:.1f}" x2="{x0+pw:.1f}" y2="{py:.1f}" stroke="#e5e7eb" stroke-width="0.8"/>')
            self.elems.append(f'<line x1="{x0-4:.1f}" y1="{py:.1f}" x2="{x0:.1f}" y2="{py:.1f}" stroke="#374151" stroke-width="1"/>')
            self.elems.append(f'<text x="{x0-7:.1f}" y="{py+3.5:.1f}" text-anchor="end" font-size="10" fill="#374151">{yv:.4g}</text>')

        self.elems.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 + ph + 32:.1f}" text-anchor="middle" font-size="11" fill="#111827">{html.escape(xlabel)}</text>')
        self.elems.append(
            f'<text x="{x0 - 44:.1f}" y="{y0 + ph/2:.1f}" text-anchor="middle" font-size="11" fill="#111827" '
            f'transform="rotate(-90 {x0 - 44:.1f} {y0 + ph/2:.1f})">{html.escape(ylabel)}</text>'
        )

        self.elems.append(f'<g clip-path="url(#{clip_id})">')
        for _, pts, color, dash in series:
            if len(pts) < 2:
                continue
            d_str = " ".join(
                f"{'M' if idx == 0 else 'L'}{sx(p[0]):.2f},{sy(p[1]):.2f}"
                for idx, p in enumerate(pts)
                if math.isfinite(p[0]) and math.isfinite(p[1])
            )
            dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
            self.elems.append(f'<path d="{d_str}" fill="none" stroke="{color}" stroke-width="1.9"{dash_attr}/>')
        self.elems.append("</g>")

        if show_legend and series:
            lx = x0 + 10
            ly = y0 + 14
            box_h = 15 * len(series) + 8
            self.elems.append(f'<rect x="{lx-4:.1f}" y="{ly-10:.1f}" width="150" height="{box_h}" fill="#ffffff" fill-opacity="0.88" stroke="#d1d5db" stroke-width="0.8"/>')
            for idx, (label, _, color, dash) in enumerate(series):
                yy = ly + idx * 15
                dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
                self.elems.append(f'<line x1="{lx:.1f}" y1="{yy:.1f}" x2="{lx+18:.1f}" y2="{yy:.1f}" stroke="{color}" stroke-width="2.1"{dash_attr}/>')
                self.elems.append(f'<text x="{lx+23:.1f}" y="{yy+3.5:.1f}" font-size="9.5" fill="#111827">{html.escape(label)}</text>')

    def save(self, path: pathlib.Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(self.elems + ["</svg>", ""]))


def auto_bounds(series: List[Tuple[str, List[Tuple[float, float]], str, str]], pad: float = 0.06) -> Tuple[Tuple[float, float], Tuple[float, float]]:
    xs = [p[0] for _, pts, _, _ in series for p in pts if math.isfinite(p[0])]
    ys = [p[1] for _, pts, _, _ in series for p in pts if math.isfinite(p[1])]
    if not xs or not ys:
        return (0.0, 1.0), (0.0, 1.0)
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    dx = (x1 - x0) * pad or 0.1
    dy = (y1 - y0) * pad or 0.1
    return (x0 - dx * 0.2, x1 + dx), (y0 - dy, y1 + dy)


def build_all_figures(tracks_dir: pathlib.Path, fig_dir: pathlib.Path) -> None:
    # 1. Steady External Heat Flux on 1 Msun
    flux_runs = [
        ("Unperturbed (0)", "s1_ctrl_unperturbed", PALETTE[0], ""),
        ("0.10 F_sun", "s1_flux_0p10", PALETTE[1], ""),
        ("0.50 F_sun", "s1_flux_0p50", PALETTE[2], ""),
        ("1.00 F_sun", "s1_flux_1p00", PALETTE[3], ""),
        ("2.00 F_sun", "s1_flux_2p00", PALETTE[4], ""),
        ("5.00 F_sun", "s1_flux_5p00", PALETTE[5], ""),
        ("10.0 F_sun", "s1_flux_10p0", PALETTE[6], ""),
    ]
    loaded_flux = [(lbl, load_csv(tracks_dir / f"{fn}.csv"), col, dsh) for lbl, fn, col, dsh in flux_runs]
    loaded_flux = [x for x in loaded_flux if x[1]]

    if loaded_flux:
        svg = SvgCanvas(980, 680, "1.0 M_sun Star Under Steady External Heat Flux (Onset at 4.57 Gyr)")
        s_R = [(l, [(r["star_age_Gyr"], r["R_Rsun"]) for r in rows if r["center_h1"] > 1e-3], c, d) for l, rows, c, d in loaded_flux]
        s_Ln = [(l, [(r["star_age_Gyr"], r["L_Lnuc_Lsun"]) for r in rows if r["center_h1"] > 1e-3], c, d) for l, rows, c, d in loaded_flux]
        s_Mcz = [(l, [(r["star_age_Gyr"], r["m_conv_env_Msun"] * 100.0) for r in rows if r["center_h1"] > 1e-3], c, d) for l, rows, c, d in loaded_flux]
        s_Teff = [(l, [(r["star_age_Gyr"], r["Teff_bol_obs"]) for r in rows if r["center_h1"] > 1e-3], c, d) for l, rows, c, d in loaded_flux]

        svg.add_panel(70, 58, 390, 245, *auto_bounds(s_R), "Age [Gyr]", "Radius [R_sun]", "Photospheric Radius Expansion", s_R, show_legend=True)
        svg.add_panel(550, 58, 390, 245, *auto_bounds(s_Ln), "Age [Gyr]", "L_nuc [L_sun]", "Core Nuclear Fusion Luminosity", s_Ln)
        svg.add_panel(70, 380, 390, 245, *auto_bounds(s_Mcz), "Age [Gyr]", "M_cz [% of M_sun]", "Convective Envelope Retreat & Extinction", s_Mcz)
        svg.add_panel(550, 380, 390, 245, *auto_bounds(s_Teff), "Age [Gyr]", "T_eff,obs [K]", "Bolometric Effective Temperature", s_Teff)
        svg.save(fig_dir / "01_solar_steady_heat_flux.svg")

    # 2. Boundary Condition vs Depth + Mirror & M-Dwarf Refutation
    comp_runs = [
        ("Control (0)", "s1_ctrl_unperturbed", PALETTE[0], ""),
        ("Beer-Lambert Sigma=10", "s1_flux_1p00", PALETTE[1], ""),
        ("Guillot BC gamma=1.0", "s1_bc_guillot_g1", PALETTE[2], "5,3"),
        ("Guillot BC gamma=0.1", "s1_bc_guillot_g0p1", PALETTE[3], "5,3"),
        ("Deep CZ Sigma=1e5", "s1_depth_1e5", PALETTE[4], ""),
        ("Radiative Zone Sigma=1e9", "s1_depth_1e9_radiative", PALETTE[6], ""),
        ("Cold Mirror f=0.50", "s2_solar_mirror_f0p50", PALETTE[7], "3,2"),
        ("Cold Mirror f=0.85", "s2_solar_mirror_f0p85", PALETTE[8], "3,2"),
    ]
    loaded_comp = [(l, load_csv(tracks_dir / f"{fn}.csv"), c, d) for l, fn, c, d in comp_runs]
    loaded_comp = [x for x in loaded_comp if x[1]]

    md_runs = [
        ("0.25 M_sun Control", "s2_mdwarf_ctrl", PALETTE[0], ""),
        ("Polar Sails s=0.85", "s2_mdwarf_polar_s0p85", PALETTE[6], ""),
        ("Cold Mirror f=0.85", "s2_mdwarf_mirror_f0p85", PALETTE[1], "5,3"),
        ("Active +1 L_sun Beam", "s2_mdwarf_active_1Lsun", PALETTE[3], "2,2"),
    ]
    loaded_md = [(l, load_csv(tracks_dir / f"{fn}.csv"), c, d) for l, fn, c, d in md_runs]
    loaded_md = [x for x in loaded_md if x[1]]

    if loaded_comp or loaded_md:
        svg2 = SvgCanvas(980, 680, "Deposition Depth, Boundary Formulation, and M-Dwarf Starbooster Refutation")
        if loaded_comp:
            c_R = [(l, [(r["star_age_Gyr"], r["R_Rsun"]) for r in rows if r["center_h1"] > 1e-3], c, d) for l, rows, c, d in loaded_comp]
            c_Ln = [(l, [(r["star_age_Gyr"], r["L_Lnuc_Lsun"]) for r in rows if r["center_h1"] > 1e-3], c, d) for l, rows, c, d in loaded_comp]
            svg2.add_panel(70, 58, 390, 245, *auto_bounds(c_R), "Age [Gyr]", "Radius [R_sun]", "1 M_sun: BC vs Depth & Mirror Radius", c_R, show_legend=True)
            svg2.add_panel(550, 58, 390, 245, *auto_bounds(c_Ln), "Age [Gyr]", "L_nuc [L_sun]", "1 M_sun: Core Fusion Response", c_Ln)
        if loaded_md:
            m_Teff = [(l, [(r["star_age_Gyr"], 10.0 ** math.log10(max(1.0, r["Teff_bol_obs"]))) for r in rows if r["star_age_Gyr"] >= 4.4], c, d) for l, rows, c, d in loaded_md]
            m_Ln = [(l, [(r["star_age_Gyr"], r["L_Lnuc_Lsun"] * 1000.0) for r in rows if r["star_age_Gyr"] >= 4.4], c, d) for l, rows, c, d in loaded_md]
            svg2.add_panel(70, 380, 390, 245, *auto_bounds(m_Teff), "Age [Gyr]", "Equatorial / Surface T [K]", "0.25 M_sun M-Dwarf: T_eff Locked (~3300 K)", m_Teff, show_legend=True)
            svg2.add_panel(550, 380, 390, 245, *auto_bounds(m_Ln), "Age [Gyr]", "L_nuc [10^-3 L_sun]", "0.25 M_sun M-Dwarf: Core Fusion Quenched", m_Ln)
        svg2.save(fig_dir / "02_depth_mirror_and_mdwarf.svg")

    # 3. Closed-Loop Gyr Husbandry (Lazarus Sun in-the-loop)
    husb_runs = [
        ("Unperturbed 1 M_sun", "s1_ctrl_unperturbed", PALETTE[0], ""),
        ("Isoluminosity (from 4.57 Gyr)", "s3_husbandry_isolum_4p57", PALETTE[1], ""),
        ("Isoirradiance (from 4.57 Gyr)", "s3_husbandry_isoirr_4p57", PALETTE[3], ""),
        ("Isoluminosity (from 2.00 Gyr)", "s3_husbandry_isolum_2p0", PALETTE[6], "5,3"),
    ]
    loaded_husb = [(l, load_csv(tracks_dir / f"{fn}.csv"), c, d) for l, fn, c, d in husb_runs]
    loaded_husb = [x for x in loaded_husb if x[1]]

    if loaded_husb:
        svg3 = SvgCanvas(980, 680, "Closed-Loop Gyr Stellar Husbandry (Real-Time MESA Feedback Controller)")
        h_M = [(l, [(r["star_age_Gyr"], r["star_mass"]) for r in rows], c, d) for l, rows, c, d in loaded_husb]
        h_L = [(l, [(r["star_age_Gyr"], r["L_bol_obs_Lsun"]) for r in rows], c, d) for l, rows, c, d in loaded_husb]
        # Convert Msun/yr to M_Ceres/yr (M_sun = 1.9884e30 kg, M_Ceres = 9.38e20 kg => 1 Msun/yr = 2.1198e9 M_Ceres/yr)
        h_mdot = [(l, [(r["star_age_Gyr"], r["mdot_lift_Msun_yr"] * 2.1198e9) for r in rows if r["star_age_Gyr"] >= 1.9], c, d) for l, rows, c, d in loaded_husb if "Unperturbed" not in l]
        h_li = [(l, [(r["star_age_Gyr"], math.log10(max(1e-20, r["surf_li7"]))) for r in rows if r["star_age_Gyr"] >= 1.9], c, d) for l, rows, c, d in loaded_husb]

        svg3.add_panel(70, 58, 390, 245, *auto_bounds(h_M), "Age [Gyr]", "Stellar Mass [M_sun]", "Managed Stellar Mass Trajectory", h_M, show_legend=True)
        svg3.add_panel(550, 58, 390, 245, *auto_bounds(h_L), "Age [Gyr]", "L_bol [L_sun]", "Regulated Luminosity vs Natural Brightening", h_L)
        if h_mdot:
            svg3.add_panel(70, 380, 390, 245, *auto_bounds(h_mdot), "Age [Gyr]", "Lifting Rate [M_Ceres / yr]", "Closed-Loop Mass Extraction Rate", h_mdot, show_legend=True)
        svg3.add_panel(550, 380, 390, 245, *auto_bounds(h_li), "Age [Gyr]", "log10(X_surf(^7Li))", "Surface ^7Li Depletion Technosignature", h_li)
        svg3.save(fig_dir / "03_closed_loop_husbandry.svg")

    # 4. Sirius A Spin-Up + Equatorial Lifting & Fast Starlifting Regimes
    sir_runs = [
        ("Sirius A Control", "s3_sirius_ctrl", PALETTE[0], ""),
        ("Spin-Up (0.85 w_crit)", "s3_sirius_spinup", PALETTE[1], ""),
        ("Spin-Up + Eq. Lift", "s3_sirius_spin_and_lift", PALETTE[6], "5,3"),
    ]
    loaded_sir = [(l, load_csv(tracks_dir / f"{fn}.csv"), c, d) for l, fn, c, d in sir_runs]
    loaded_sir = [x for x in loaded_sir if x[1]]

    fast_runs = [
        ("Self-Funded Clean (0.8 L)", "s3_fast_lift_clean", PALETTE[1], ""),
        ("With 25% Back-Heat", "s3_fast_lift_backheat", PALETTE[5], "5,3"),
        ("External 10 L_sun Adiabatic", "s3_ext_adiabatic_lift", PALETTE[7], ""),
    ]
    loaded_fast = [(l, load_csv(tracks_dir / f"{fn}.csv"), c, d) for l, fn, c, d in fast_runs]
    loaded_fast = [x for x in loaded_fast if x[1]]

    if loaded_sir or loaded_fast:
        svg4 = SvgCanvas(980, 680, "Magnetic-Stator Spin-Up (2.063 M_sun Sirius A) & Fast Starlifting Regimes")
        if loaded_sir:
            sr_obl = [(l, [(r["star_age_Gyr"] * 1000.0, r["R_eq_div_R_pol"]) for r in rows if r["star_age_Gyr"] >= 0.15], c, d) for l, rows, c, d in loaded_sir]
            sr_hc = [(l, [(r["star_age_Gyr"] * 1000.0, r["center_h1"]) for r in rows if r["star_age_Gyr"] >= 0.15], c, d) for l, rows, c, d in loaded_sir]
            svg4.add_panel(70, 58, 390, 245, *auto_bounds(sr_obl), "Age [Myr]", "R_eq / R_pol", "Sirius A Oblateness (Lenticular Limit <= 1.5)", sr_obl, show_legend=True)
            svg4.add_panel(550, 58, 390, 245, *auto_bounds(sr_hc), "Age [Myr]", "Central X(^1H)", "Core Fuel & Rotational Mixing Lifetime", sr_hc)
        if loaded_fast:
            fl_R = [(l, [((r["star_age_Gyr"] - 4.57) * 1000.0, r["R_Rsun"]) for r in rows if r["star_age_Gyr"] >= 4.569], c, d) for l, rows, c, d in loaded_fast]
            fl_Ln = [(l, [((r["star_age_Gyr"] - 4.57) * 1000.0, r["L_Lnuc_Lsun"]) for r in rows if r["star_age_Gyr"] >= 4.569], c, d) for l, rows, c, d in loaded_fast]
            svg4.add_panel(70, 380, 390, 245, *auto_bounds(fl_R), "Time Since Onset [Myr]", "Radius [R_sun]", "Fast Starlifting: Clean vs Back-Heated Radius", fl_R, show_legend=True)
            svg4.add_panel(550, 380, 390, 245, *auto_bounds(fl_Ln), "Time Since Onset [Myr]", "L_nuc [L_sun]", "Core Decompression Quenching of Fusion", fl_Ln)
        svg4.save(fig_dir / "04_sirius_spinup_and_fast_lift.svg")

    # 5. Distant-Observer Technosignature Diagnostics (HRD, Mid-IR Excess, Asteroseismology, He/Li)
    obs_runs = [
        ("Unperturbed 1 M_sun", "s1_ctrl_unperturbed", PALETTE[0], ""),
        ("External Flux 1 F_sun", "s1_flux_1p00", PALETTE[1], ""),
        ("External Flux 5 F_sun", "s1_flux_5p00", PALETTE[5], ""),
        ("Cold Mirror f=0.85", "s2_solar_mirror_f0p85", PALETTE[7], "4,2"),
        ("Isolum Husbandry", "s3_husbandry_isolum_4p57", PALETTE[3], ""),
        ("Isoirr Husbandry", "s3_husbandry_isoirr_4p57", PALETTE[2], "5,3"),
        ("Fast Lift (0.8 L_sun)", "s3_fast_lift_clean", PALETTE[6], ""),
    ]
    loaded_obs = [(l, load_csv(tracks_dir / f"{fn}.csv"), c, d) for l, fn, c, d in obs_runs]
    loaded_obs = [x for x in loaded_obs if x[1]]

    if loaded_obs:
        svg5 = SvgCanvas(980, 680, "Distant-Observer Technosignatures of Kept Stars (Optical, WISE 22 um, Seismic, Surface He)")
        o_hr = [(l, [(r["Teff_bol_obs"], math.log10(max(1e-5, r["L_bol_obs_Lsun"]))) for r in rows], c, d) for l, rows, c, d in loaded_obs]
        o_ir = [(l, [(r["M_BP_minus_RP"], r["M_G_minus_W4"]) for r in rows if r["M_G_opt"] < 90 and r["M_G_minus_W4"] > -20], c, d) for l, rows, c, d in loaded_obs]
        o_seis = [(l, [(r["Teff_bol_obs"], r["astero_dnu_scaling_ratio"]) for r in rows if r["delta_nu"] > 0], c, d) for l, rows, c, d in loaded_obs]
        o_he = [(l, [(r["star_mass"], r["surf_he4"]) for r in rows], c, d) for l, rows, c, d in loaded_obs]

        svg5.add_panel(70, 58, 390, 245, *auto_bounds(o_hr), "T_eff,obs [K]", "log10(L_bol,obs / L_sun)", "Bolometric HR Diagram Trajectory", o_hr, show_legend=True)
        if o_ir:
            svg5.add_panel(550, 58, 390, 245, *auto_bounds(o_ir), "BP - RP [AB mag]", "G - W4 (22 um) [AB mag]", "Optical Colour vs Mid-IR Waste Excess (1 AU)", o_ir)
        if o_seis:
            svg5.add_panel(70, 380, 390, 245, *auto_bounds(o_seis), "T_eff,obs [K]", "Delta_nu / Delta_nu_scaling", "Asteroseismic Scaling Breakdown", o_seis)
        svg5.add_panel(550, 380, 390, 245, *auto_bounds(o_he), "Stellar Mass [M_sun]", "Surface Y(^4He)", "Core Helium Dredge/Stripping vs Mass", o_he)
        svg5.save(fig_dir / "05_distant_observer_technosignatures.svg")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tracks-dir", default="results/tracks")
    ap.add_argument("--fig-dir", default="results/figures")
    args = ap.parse_args()
    build_all_figures(pathlib.Path(args.tracks_dir), pathlib.Path(args.fig_dir))


if __name__ == "__main__":
    main()
