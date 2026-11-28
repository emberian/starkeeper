"""Convert the dimensionless shell FE branches to material-dependent 1 g designs."""

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.constants import G, epsilon_0, g
from scipy.linalg import eigvals, eigvalsh
from scipy.special import eval_legendre

if __package__:
    from . import shellworld_fem as fem
else:
    import shellworld_fem as fem


@dataclass(frozen=True)
class Material:
    name: str
    E: float                   # Pa, effective continuum or parent face
    rho: float                 # kg/m3
    nu: float                  # FE material family
    strength: float            # Pa, compressive limit
    tensile: float | None = None
    ductile: bool = False
    section: str = "solid"


DIAMOND = dict(E=1.00e12, rho=3510., nu=.10, strength=4.00e9, tensile=.25e9)
SIC = Material("Sintered SiC", 410.e9, 3150., .17, 3.90e9, .250e9)
MATERIALS = [
    Material("S355 structural steel", 210.e9, 7850., .30, 355.e6, ductile=True),
    Material("Ti-6Al-4V", 113.8e9, 4430., .34, 830.e6, ductile=True),
    Material("B4C/SiC reaction bonded", 350.e9, 2850., .17, 2.90e9, .10e9),
    SIC,
    Material("CNT/epoxy laminate surrogate", 13.1e9, 1359., .30, 201.6e6),
    Material("GO/glass/epoxy laminate surrogate", 25.e9, 1900., .30, 245.e6),
    Material("Bulk polycrystalline diamond", **DIAMOND),
    Material("Diamond foam sandwich", **DIAMOND, section="sandwich"),
    Material("Ribbed diamond foam sandwich", **DIAMOND, section="ribbed"),
]
GEOMETRY = ["section", "nu", "R_over_t", "ntheta", "nrad_per_layer", "load", "kind", "delta_t"]


def records(filename):
    with filename.open(newline="") as handle:
        return list(csv.DictReader(handle))


def first_crossing(path, field, cap):
    """Piecewise linear stress crossing on the ascending branch only."""
    last_load, last_stress = 0., 0.
    for state in path:
        load, stress = float(state["g_rho_R_over_E"]), float(state[field])
        if stress >= cap:
            fraction = (cap-last_stress)/(stress-last_stress)
            return last_load + fraction*(load-last_load)
        last_load, last_stress = load, stress
    return np.inf


def branch(material, limit, path, strength_scale):
    E = material.E
    load = float(limit["gcrit_rho_R_over_E"])
    fold = next(i for i, row in enumerate(path) if float(row["tangent_min_over_unloaded"]) < 0.)
    before, after = path[fold-1:fold+1]
    ka, kb = (float(row["tangent_min_over_unloaded"]) for row in (before, after))
    fraction = ka/(ka-kb)
    last = dict(before)
    for key in (k for k in before if k.endswith("_over_E")):
        last[key] = float(before[key])*(1-fraction)+float(after[key])*fraction
    ascending = [*path[:fold], last]
    cap = material.strength * strength_scale/E
    if material.ductile:
        caps = {"von Mises yield": first_crossing(ascending, "face_max_vm_over_E", cap)}
    else:
        caps = {"face compression": first_crossing(ascending, "face_max_compression_over_E", cap)}
    if material.section != "solid":
        # Bending-dominated open cell foam crushes by strut flexure. The
        # following failure stress is a design assumption, scaled to face E.
        foam_crush = .3 * .05**1.5 * .5e9
        caps["core crush"] = first_crossing(ascending, "core_max_compression_over_E",
                                           foam_crush*strength_scale/E)
    cap_fc = min(load, *caps.values())
    caps["global buckling"] = load
    if material.tensile is not None:
        caps["face tension"] = first_crossing(ascending, "face_max_tension_over_E",
                                              material.tensile*strength_scale/E)
    mode = min(caps, key=caps.get)
    return dict(critical=caps[mode], mode=mode, compression_or_buckling=cap_fc,
                buckling=load, geometry=limit)


def survey(material, limits, paths, aspect, delta, strength_scale=1.):
    shapes = []
    for kind in ["dimple", "eigen"]:
        limits_for_case = [r for r in limits if r["section"] == material.section
                           and r["load"] == "gravity" and r["kind"] == kind
                           and np.isclose(float(r["R_over_t"]), aspect)
                           and np.isclose(float(r["nu"]), material.nu)
                           and np.isclose(float(r["delta_t"]), delta)]
        if not limits_for_case:
            raise ValueError(f"Missing FE branch {material.name} {aspect=} {kind=} {delta=}")
        limit = max(limits_for_case, key=lambda r: (int(r["ntheta"]), int(r["nrad_per_layer"])))
        path = [r for r in paths if all(r[k] == limit[k] for k in GEOMETRY)]
        path.sort(key=lambda r: int(r["step"]))
        if not path:
            raise ValueError(f"No matching FE path for {limit}")
        shapes.append(branch(material, limit, path, strength_scale))
    governing = min(shapes, key=lambda b: b["critical"])
    scale = material.E / (material.rho*g)
    radius = governing["critical"]*scale
    surface_mass = float(governing["geometry"]["structural_mass"])*material.rho*radius
    return dict(material=material.name, section=material.section, R_over_t=aspect, delta_t=delta,
                E_over_rho_MJ_kg=material.E/material.rho/1e6,
                sigma_c_over_rho_kJ_kg=material.strength/material.rho/1e3,
                nu_model=material.nu, governing=governing["mode"],
                imperfection=governing["geometry"]["kind"], radius_m=radius,
                D_limit_km=2.*radius/1000,
                D_compression_or_buckling_km=2.*min(b["compression_or_buckling"] for b in shapes)*scale/1000,
                D_buckling_km=2.*min(b["buckling"] for b in shapes)*scale/1000,
                D_perfect_buckling_km=2.*float(governing["geometry"]["perfect_gcrit"])*scale/1000,
                shell_mass_kg_m2=surface_mass, payload_kg_m2=.1*surface_mass,
                shell_plus_payload_over_BH=4*np.pi*G*1.1*surface_mass/g)


def curvature_matrix(shell):
    """Outer-surface Legendre sensors and work-conjugate curvature couples."""
    skin = shell.skin
    th = skin["th"]
    weight = skin["w"]*np.sin(th)
    rows = []
    for ell in range(2, 50, 2):
        y = eval_legendre(ell, np.cos(th))
        local = np.sum((weight*y)[..., None]*skin["V"][:, :, 0, :], axis=1)
        coeff = shell._scatter(local, skin["dofs"])[shell.free]
        rows.append(coeff*np.sqrt(2*ell+1)*(ell*(ell+1)-2))
    rows = np.asarray(rows)
    return (rows.T @ rows) * shell.h**3/(12*(1-SIC.nu**2))


def fe_control(rigidity_fraction):
    """Check local stiffness on both the round and a descending FE branch."""
    shell = fem.Shell(100., SIC.nu, "solid", 64)
    critical, mode, _ = fem.perfect_mode(shell)
    U, K = fem.spherical_equilibrium(shell, 1.1*critical)
    _, _, _, stress = shell.assemble(U, 1.1*critical)
    imperfect = fem.Shell(100., SIC.nu, "solid", 64, "eigen", .1, mode)
    path, states = fem.follow(imperfect, step=.035)
    critical_imperfect = fem.peak_load(path)
    post = len(states)-1
    U_post, q_post = states[post]
    _, K_post, _, post_stress = imperfect.assemble(U_post, q_post)
    systems = []
    for model, tangent in [(shell, K), (imperfect, K_post)]:
        M = fem.mass_matrix(model).toarray()
        baseline = tangent.toarray()
        raw = eigvalsh(baseline, M, subset_by_index=[0, 0])[0]
        systems.append((baseline, M, curvature_matrix(model), raw))
    for _ in range(8):
        roots = [eigvalsh(K0+rigidity_fraction*C, M, subset_by_index=[0, 0])[0]
                 for K0, M, C, _ in systems]
        D_norm = rigidity_fraction * shell.h**3/(12*(1-SIC.nu**2))
        harmonics = fem.harmonic_spectrum(shell, critical, curvature_rigidity=D_norm, ratios=(1.1,))
        shell_min = min(row["omega2_rho_R2_over_E"] for row in harmonics if row["degree"]>=2)
        if min(*roots, shell_min)>1.e-3:
            break
        rigidity_fraction *= 1.4
    else:
        raise ValueError("Unstable FE direction beyond designed moment authority")
    return rigidity_fraction, dict(
        open_round_omega2_rhoR2_over_E=systems[0][-1], closed_round_omega2_rhoR2_over_E=roots[0],
        open_descending_omega2_rhoR2_over_E=systems[1][-1], closed_descending_omega2_rhoR2_over_E=roots[1],
        closed_round_degrees_2_to_50_min_omega2_rhoR2_over_E=shell_min,
        postfold_load_over_imperfect_limit=path[post][2]/critical_imperfect,
        postfold_load_over_perfect=path[post][2]/(critical*shell.scale),
        postfold_pole_displacement_over_t=path[post][1],
        round_compression_Pa=stress[0]*SIC.E, round_tensile_Pa=stress[-1]*SIC.E,
        descending_compression_Pa=post_stress[0]*SIC.E,
        descending_tensile_Pa=post_stress[-1]*SIC.E)


def centering_control(R, surface_mass, growth):
    """Dipolar redistribution of carried ballast with BH recoil and shell CM shift.

    x is the geometric shell center relative to the hole. b*cos(theta) is
    the ballast surface density perturbation and alpha*b is its CM offset.
    """
    area = 4*np.pi*R**2
    shell_mass = area*surface_mass
    hole_mass = g*R**2/G
    beta = 4*np.pi*G/3*(1+hole_mass/shell_mass)
    alpha = R/(3*surface_mass)
    sigma_b = .01*surface_mass/1.1
    omega_c, omega_b, zeta = 2*growth, 10*growth, .7
    kp = (growth**2+omega_c**2)/beta
    kv = 2*zeta*omega_c/beta
    # States [x, xdot, b, bdot], b tracks kp*x+kv*xdot with finite response.
    ballast_row = np.array([omega_b**2*kp, omega_b**2*kv, -omega_b**2, -2*zeta*omega_b])
    accel_row = np.array([growth**2, 0., -beta, 0.])-alpha*ballast_row
    A = np.array([[0,1,0,0], accel_row, [0,0,0,1], ballast_row])
    poles = eigvals(A)
    if max(poles.real)>=0:
        raise ValueError("Dipolar centering loop unstable")
    # One coherent residual pointing oscillation of amplitude 1 cm, at growth.
    xc = .01
    w = growth
    b = abs((kp+1j*w*kv)*omega_b**2/(omega_b**2-w**2+2j*zeta*w*omega_b))*xc
    speed = R*w*b/(2*sigma_b)
    flux = np.pi*R**2*w*b
    drag = sigma_b*area*speed**2/(3*3600)
    # Positive absolute mechanical throughput bound incl. tangential gravity.
    power_slew = sigma_b*area*(w*speed+g*xc/R+w**2*xc)*speed
    if b >= sigma_b:
        raise ValueError("Insufficient ballast for commanded dipole")
    return dict(ballast_fraction_of_structure=.01, uncontrolled_growth_s_inv=growth,
                servo_Hz=omega_b/(2*np.pi), slowest_pole_s_inv=max(poles.real),
                residual_displacement_m=xc, forcing_Hz=w/(2*np.pi), ballast_dipole_kg_m2=b,
                equatorial_mass_flux_peak_kg_s=flux, equatorial_ballast_speed_peak_m_s=speed,
                bearing_drag_W=drag, drive_power_upper_W=(drag+power_slew)/.9)


def curvature_control(perfect_load, spectrum):
    """Distributed bending moment PD on a round SiC sphere 10% above bifurcation.

    Each actuator reacts between the inner and outer faces. K and M below
    are normalized by unit surface area, with w measured radially in metres.
    """
    mat = SIC
    R = 1.1*perfect_load * mat.E/(mat.rho*g)
    h = R/100.
    r = R-h/2
    skin_mass = .1*mat.rho*h*(1.-h/R+(h/R)**2/3)
    surface_mass = (mat.rho*h*(1.-h/R+(h/R)**2/3) + skin_mass)*(R/r)**2
    p = g*(mat.rho*h + skin_mass)*(R/r)**2
    N = p*r/2
    D = mat.E*h**3/(12*(1-mat.nu**2))
    ell = np.arange(2, 121)
    L = ell*(ell+1.)
    curvature = (L-2)/r**2
    membrane = mat.E*h/r**2 * (L-2)/(L-1+mat.nu)
    bending = D*(L-2)*(L-1-mat.nu)/r**4
    unloaded_K = membrane+bending
    # Short-wave prestress and radial derivative of the central force.
    K = unloaded_K - N*curvature - 2*p/r
    mass = surface_mass*(1 + L*((1+mat.nu)/(L-1+mat.nu))**2)
    fe = np.array([float(row["omega2_rho_R2_over_E"]) for row in spectrum
                   if np.isclose(float(row["load_over_perfect"]),1.1) and int(row["degree"])>=2])
    if not np.min(fe) < 0 < np.max(fe):
        raise ValueError("FE spectrum must bracket the complete unstable band")
    dipole = next(float(row["omega2_rho_R2_over_E"]) for row in spectrum
                  if np.isclose(float(row["load_over_perfect"]),1.1) and int(row["degree"])==1)
    center = centering_control(R, surface_mass*(r/R)**2, np.sqrt(-dipole*mat.E/mat.rho)/R)
    fe_degrees = [int(row["degree"]) for row in spectrum if int(row["degree"])>=2
                  and np.isclose(float(row["load_over_perfect"]),1.1)
                  and float(row["omega2_rho_R2_over_E"])<0]
    fe_growth = np.sqrt(-min(fe)*mat.E/mat.rho)/R
    approx_growth = np.sqrt(np.max(-K/mass))
    growth = max(fe_growth, approx_growth)

    # Add damping and stiffness where curvature error is sensed. Choose enough
    # extra stiffness to dominate negative tangents with a factor of two.
    added_D = 2*max(-K/curvature**2)
    rigidity_fraction, fe_check = fe_control(added_D/D)
    added_D = rigidity_fraction*D
    tau = .05/growth
    damp_time = 1./growth
    worst_real = -np.inf
    for stiffness, inertia, wave in zip(K, mass, curvature):
        # State [w, w_dot, applied moment]. The first-order pole is in the
        # actuator channel, not fitted a posteriori to the response.
        A = [[0, 1, 0], [-stiffness/inertia, 0, wave/inertia],
             [-added_D*wave/tau, -added_D*damp_time*wave/tau, -1/tau]]
        worst_real = max(worst_real, max(eigvals(A).real))
    if worst_real >= 0:
        raise ValueError("Actuator failed to stabilize the designed modal band")

    # Measured curvature supplies the feedback; a mapped static rest-shape
    # error supplies the trim. All harmonic amplitudes refer to polar w-peak.
    i = np.argmax(-K/mass)
    degree, wave = int(ell[i]), curvature[i]
    hp = .01*h
    piezo_modulus = 66.e9
    moment_per_field = piezo_modulus*175e-12*hp*(h-hp)/(1-.31)
    imperfection = .001*h
    trim = unloaded_K[i]*imperfection / wave
    forcing_pa, freq = 100., growth/(2*np.pi)
    s = 2j*np.pi*freq
    complex_D = added_D*(1+damp_time*s)/(1+tau*s)
    ripple = forcing_pa / (mass[i]*s*s + K[i]+complex_D*wave**2)
    dynamic_moment = -complex_D*wave*ripple
    # Mechanically locked Ti couples carry 99% of fixed trim.
    locked = .99
    tendon_h = .01*h
    trim_tendon_stress = locked*abs(trim)/(tendon_h*(h-tendon_h))
    dc_field = (1-locked)*trim/moment_per_field
    ac_field = abs(dynamic_moment)/moment_per_field
    area = 4*np.pi*r**2
    vol = area*2*hp
    # P_l(cos theta) has mean square 1/(2l+1). A sinusoid adds 1/2.
    mean_sq_static = dc_field**2/(2*degree+1)
    mean_sq_dynamic = ac_field**2/(2*(2*degree+1))
    ohmic = vol*(mean_sq_static+mean_sq_dynamic)*1.e-10
    reactive = vol*2*np.pi*freq*1800*epsilon_0*mean_sq_dynamic
    dielectric = reactive*.015
    driver = reactive*.05
    electronics = .1*area
    # Negative mechanical work is absorbed from the applied disturbance.
    absorbed = -area*.5*(dynamic_moment*wave*np.conjugate(s*ripple)).real/(2*degree+1)
    spacing = 2*np.pi*r/(12*np.sqrt(max(max(fe_degrees)*(max(fe_degrees)+1), L[K<0].max())))
    fraction_piezo = 2*hp*7800/(surface_mass/1.1)
    fraction_tendon = 2*tendon_h*4430/(surface_mass/1.1)
    if fraction_piezo+fraction_tendon+.01 > .1 or abs(dc_field)+ac_field > 5.e5:
        raise ValueError("Actuator exceeds its mass or field allocation")
    # Rectangular face-sheet bending stress and the squeezing force from
    # equal prestress in the two tendon layers, both referred to the solid.
    stress_add = 6*(abs(trim)+abs(dynamic_moment))/h**2 + 2*trim_tendon_stress*tendon_h/h
    if (2*trim_tendon_stress > 830e6 or fe_check["round_compression_Pa"]+stress_add > mat.strength
            or fe_check["round_tensile_Pa"]+stress_add > mat.tensile):
        raise ValueError("Tendon or face exceeds the material ceiling")
    return dict(D_km=2*R/1000, thickness_m=h, FE_load_over_perfect=1.1,
                open_loop_fe_growth_s_inv=fe_growth,
                FE_unstable_shape_degrees=fe_degrees,
                shell_model_growth_s_inv=approx_growth, unstable_degree_min=int(min(ell[K<0])),
                unstable_degree_max=int(max(ell[K<0])), critical_degree=degree,
                reinforcement_over_passive_bending=added_D/D,
                actuator_3dB_Hz=1/(2*np.pi*tau), rate_feedback_time_s=damp_time,
                slowest_closed_pole_per_s=worst_real, max_sensor_spacing_m=spacing,
                actuator_mass_as_fraction_of_shell=fraction_piezo,
                tendon_mass_as_fraction_of_shell=fraction_tendon,
                available_other_payload_as_fraction_of_shell=.1-fraction_tendon-fraction_piezo-.01,
                dipolar_centering=center,
                locked_trim_fraction=locked, tendon_peak_including_pretension_Pa=2*trim_tendon_stress,
                piezo_only_trim_V_m=abs(trim)/moment_per_field, finite_element_check=fe_check,
                compressive_membrane_stress_Pa=N/h, compression_cap_Pa=mat.strength,
                stress_increment_bound_from_trim_Pa=stress_add,
                static_defect_amplitude_m=imperfection, forcing_peak_Pa=forcing_pa, forcing_Hz=freq,
                radial_response_peak_m=abs(ripple), dc_polar_field_V_m=abs(dc_field),
                ac_polar_field_peak_V_m=ac_field, peak_field_budget_V_m=5.e5,
                leakage_W=ohmic, dielectric_W=dielectric, power_electronics_loss_W=driver,
                controller_electronics_W=electronics, absorbed_mechanical_heat_W=absorbed,
                reactive_VA=reactive, electric_supply_W=ohmic+dielectric+driver+electronics+center["drive_power_upper_W"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent,
                        help="folder containing shell_fem_{limits,paths,active}.csv")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    limits, paths, spectrum = [records(args.data/f"shell_fem_{s}.csv")
                               for s in ["limits", "paths", "active"]]
    cases = [survey(m, limits, paths, 100, .1) for m in MATERIALS]
    for material, case in zip(MATERIALS, cases):
        for factor, name in [(.5, "half"), (2., "double")]:
            case[f"D_{name}_strength_km"] = survey(material, limits, paths, 100, .1, factor)["D_limit_km"]
    canonical = survey(MATERIALS[-2], limits, paths, 25, .1)
    canon_load = g*(5200/5000)**2 * 5000 * DIAMOND["rho"]/DIAMOND["E"]
    core_stresses = []
    for kind in ["eigen", "dimple"]:
        branch_rows = [r for r in paths if float(r["R_over_t"])==25 and r["section"]=="sandwich"
                       and float(r["delta_t"])==.1 and r["kind"]==kind and r["load"]=="gravity"]
        stable = sorted((r for r in branch_rows if float(r["tangent_min_over_unloaded"])>=0),
                        key=lambda r: int(r["step"]))
        loads = [float(r["g_rho_R_over_E"]) for r in stable]
        stresses = [float(r["core_max_compression_over_E"])*DIAMOND["E"] for r in stable]
        if not loads[0] <= canon_load <= loads[-1]:
            raise ValueError("Published example outside available stable branch")
        core_stresses.append(np.interp(canon_load, loads, stresses))
    canonical["core_compression_at_OA_g_Pa"] = max(core_stresses)
    perfect = next(float(r["perfect_gcrit"]) for r in limits if r["section"]=="solid"
                   and r["load"]=="gravity" and float(r["nu"])==SIC.nu
                   and float(r["R_over_t"])==100)
    report = dict(passive=cases, OA_section=canonical,
                  canonical_hilltop_BH_kg=g*5200**2/G,
                  canonical_effective_g_outer_over_standard=(5200/5000)**2,
                  active=curvature_control(perfect, spectrum))
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out/"shell_design.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    with (args.out/"shell_design_sweep.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["material","D_km","BH_mass_kg","t_m","shell_mass_kg","payload_kg",
                    "load_over_first_limit","status","first_limit"])
        for case in cases:
            for diameter in np.geomspace(1., 1.e5, 21):
                R = 500*diameter
                scale = R/case["radius_m"]
                shell_mass = 4*np.pi*R**2*case["shell_mass_kg_m2"]*scale
                w.writerow([case["material"],f"{diameter:.7g}",f"{g*R**2/G:.9g}",
                            f"{R/100:.9g}",f"{shell_mass:.9g}",f"{.1*shell_mass:.9g}",
                            f"{scale:.8g}", "within centered load limit" if scale<=1 else "beyond first limit",
                            case["governing"]])


if __name__ == "__main__":
    main()
