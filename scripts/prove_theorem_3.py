#!/usr/bin/env python3
"""Theorem 3: Exact finite-volume two-exciton blockade integral in a uniform
sphere, exciton-size non-confinement wall, and (n, V_mode, gamma) feasibility
atlas for single-photon Rydberg-polariton blockade in Cu2O microcavities.

Primary sources:
- Makhonin et al., arXiv:2401.02868v2 (empirical beta_7 ~ 0.4 ueV um^3, n^(4.4 +/- 1.8))
- Walther, Krueger, Scheel, Pohl, Phys. Rev. B 98, 165201 (2018), arXiv:1807.05896 Table I
- Khazali, Heshami, Simon, J. Phys. B 50, 215301 (2017), arXiv:1702.01213
- Ohadi et al., Science Bulletin 71, 5115-5119 (2026)
"""
from __future__ import annotations

import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from flint import arb, ctx

ctx.dps = 80
mp.mp.dps = 80


def arb_mid(x: arb, digits: int = 18) -> float:
    return float(x.mid().str(digits, radius=False))


def sphere_pair_pdf_proof() -> dict:
    s = sp.symbols("s", positive=True)
    p_s = 3 * s**2 - sp.Rational(9, 4) * s**3 + sp.Rational(3, 16) * s**5
    norm = sp.integrate(p_s, (s, 0, 2))
    mean_s = sp.integrate(s * p_s, (s, 0, 2))
    mean_s2 = sp.integrate(s**2 * p_s, (s, 0, 2))
    # Verify non-negativity on [0, 2]: factor p_s
    p_factored = sp.factor(p_s)
    # Check roots on [0, 2]
    roots = [str(r) for r in sp.solve(p_s, s)]
    # Check asymptotic scaling exponents:
    # r_n ~ n^2, C6 ~ n^11
    # Fixed gamma_0: r_b ~ n^(11/6) => r_b / r_n ~ n^(-1/6) (SHRINKS with n!)
    # Radiative gamma ~ n^-3: r_b ~ (n^14)^(1/6) = n^(7/3) => r_b / r_n ~ n^(+1/3) (GROWS with n!)
    # Also check Khazali (1702.01213) ratio: r_n / V_b = r_n / r_b^3 ~ n^2 / n^(7) = n^-5 (or r_n^3 / V_b ~ n^6 / n^7 = n^-1!)
    exp_rb_fixed = sp.Rational(11, 6)
    exp_rb_rad = sp.Rational(14, 6)
    return {
        "pdf_expr": str(p_s),
        "pdf_factored": str(p_factored),
        "norm_exact": str(norm),
        "mean_r_over_R": str(mean_s),
        "mean_r2_over_R2": str(mean_s2),
        "roots": roots,
        "exp_rb_fixed_gamma": str(exp_rb_fixed),
        "exp_rb_over_rn_fixed_gamma": str(exp_rb_fixed - 2),
        "exp_rb_rad_gamma": str(exp_rb_rad),
        "exp_rb_over_rn_rad_gamma": str(exp_rb_rad - 2),
        "exp_rn3_over_VB_rad_gamma": str(6 - 3 * exp_rb_rad),
        "khazali_note": "r_n^3 / V_b scales as n^(-1) (volume ratio), while linear ratio r_n / r_b scales as n^(-1/3) for radiative gamma ~ n^-3 and n^(+1/6) for fixed phonon-floor gamma!",
        "norm_is_one": norm == 1,
    }


def sphere_avg_g2_mp(alpha_ratio: mp.mpf) -> mp.mpf:
    """Exact spatial average of resonant two-exciton leakage over a uniform sphere:
    <g^(2)(0)>_geom = int_0^2 p(s) / (1 + (alpha / s)^12) ds
    where alpha = r_b / R = (C6 / gamma_eff)^(1/6) / R, matching the exact H=(U/2)a^dag^2 a^2
    resonant Kerr law g^(2)(0) = 1 / (1 + (V(r) / gamma_eff)^2).
    """
    a12 = alpha_ratio**12

    def integrand(s):
        p = 3 * s**2 - mp.mpf(9) / 4 * s**3 + mp.mpf(3) / 16 * s**5
        s12 = s**12
        return p * s12 / (s12 + a12)

    return mp.quad(integrand, [0, mp.mpf("0.25"), mp.mpf("0.75"), mp.mpf("1.5"), 2])


def solve_alpha_for_g2(target: mp.mpf) -> mp.mpf:
    """Bisection for alpha = r_b / R such that sphere_avg_g2_mp(alpha) = target."""
    lo = mp.mpf("0.3")
    hi = mp.mpf("4.0")
    for _ in range(120):
        mid = (lo + hi) / 2
        if sphere_avg_g2_mp(mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def main() -> None:
    pdf_info = sphere_pair_pdf_proof()

    # Exact Table I np-np coefficients from Walther, Krueger, Scheel, Pohl 2018 (1807.05896)
    # C6(n) = n^11 * (c0 + c1*n + c2*n^2), table header gives (c0/2pi)*10^1, (c1/2pi)*10^2, (c2/2pi)*10^3 in [mHz um^6]
    # Note: h * 1 mHz in meV:
    e_C = arb("1.602176634e-19")
    h_J_s = arb("6.62607015e-34")
    h_mHz_to_meV = (h_J_s / e_C) * arb("1e3") * arb("1e-3")  # h * 1 mHz = h * 1e-3 J -> meV = (h/e)*1000*1e-3 = h/e!
    # Double check: h = 6.626e-34 J s, 1 mHz = 1e-3 s^-1 => h*1mHz = 6.626e-37 J = 4.13567e-18 eV = 4.13567e-15 meV!
    h_mHz_to_meV = (h_J_s / e_C)

    # All 5 np-np asymptotes from Table I of 1807.05896 (visually verified from PNG 1807_p4_table.png!)
    np_channels = [
        {"M": 2, "label": "|n11,n11>", "c0_t": "1.257", "c1_t": "3.641", "c2_t": "-0.666"},
        {"M": 1, "label": "asym(|n10,n11>-|n11,n10>)", "c0_t": "5.853", "c1_t": "8.372", "c2_t": "-1.503"},
        {"M": 1, "label": "sym(|n10,n11>+|n11,n10>)", "c0_t": "-3.574", "c1_t": "0.680", "c2_t": "-0.160"},
        {"M": 0, "label": "mix1(|n11,n1-1>,|n10,n10>)", "c0_t": "8.159", "c1_t": "11.549", "c2_t": "-2.067"},
        {"M": 0, "label": "asym(|n11,n1-1>-|n1-1,n11>)", "c0_t": "-3.456", "c1_t": "-0.205", "c2_t": "0.006"},
        {"M": 0, "label": "mix2(|n11,n1-1>,|n10,n10>)", "c0_t": "-4.371", "c1_t": "0.608", "c2_t": "-0.143"},
    ]

    def C6_channel_meV_um6(ch: dict, n: int) -> arb:
        c0 = arb(ch["c0_t"]) / arb(10)
        c1 = arb(ch["c1_t"]) / arb(100)
        c2 = arb(ch["c2_t"]) / arb(1000)
        return (arb(n) ** 11) * (c0 + c1 * arb(n) + c2 * (arb(n) ** 2)) * h_mHz_to_meV

    # Compute exact alpha = r_b / R thresholds for sphere-averaged <g^(2)(0)>_geom
    alpha_05 = solve_alpha_for_g2(mp.mpf("0.5"))
    alpha_01 = solve_alpha_for_g2(mp.mpf("0.1"))
    # Strict zero-leakage corner bound (max r_12 = 2R): V(2R) >= gamma_eff => r_b / R >= 2.0 (V_mode <= V_b / 8!)
    alpha_strict_05 = mp.mpf(2)
    # Naive V_mode = V_b gives R = r_b => alpha = 1.0; evaluate actual <g^(2)(0)>_geom at alpha = 1.0!
    g2_at_naive_alpha_1 = sphere_avg_g2_mp(mp.mpf(1))
    # Strict worst-case corner g2 at R = r_b (alpha = 1): 1 / (1 + 1 / 2^12) = 4096/4097
    g2_worst_corner_alpha_1 = mp.mpf(1) / (1 + mp.mpf(1) / mp.mpf(2**12))
    # Volume ratio (R_max(g2<0.5) / r_b)^3 = alpha_05^-3
    vol_factor_05 = float(alpha_05 ** (-3))
    vol_factor_01 = float(alpha_01 ** (-3))

    # Build Table I C6(n) comparison for n = 12..25 (validity range stated in 1807.05896)
    c6_table = []
    for n in [12, 15, 18, 20, 22, 24, 25]:
        vals = {f"M{ch['M']}_{idx}": arb_mid(C6_channel_meV_um6(ch, n), 12) for idx, ch in enumerate(np_channels)}
        m2 = C6_channel_meV_um6(np_channels[0], n)
        c6_rule = arb("1e-15") * (arb(n) ** 11)
        c6_table.append(
            {
                "n": n,
                "C6_rule_meV_um6": arb_mid(c6_rule, 14),
                "C6_M2_meV_um6": arb_mid(m2, 14),
                "ratio_M2_over_rule": arb_mid(m2 / c6_rule, 12),
                "min_abs_C6_meV_um6": min(abs(v) for v in vals.values()),
                "max_abs_C6_meV_um6": max(abs(v) for v in vals.values()),
                "channels": vals,
            }
        )

    # Non-confinement window vs cavity volume & linewidth!
    # Exciton radius r_n = (1/2) * a0 * (3n^2 - 2) with a0 = 1.103 nm (Ry*=86 meV, eps_r=7.5)
    a0_um = arb("1.1034e-3")
    # Also compute using empirical Makhonin scaling: U_1(n, V) = beta_n * |X|^2 / (2 * V)
    # Wait: check exact factor for LP shift at |X|^2 = |C|^2 = 0.5:
    # Omega(rho) = Omega(0) - beta * rho, with LP at -Omega/2 => Delta E_LP = +(1/2)*beta*rho = +(1/2)*beta*(|X|^2/V)
    # At |X|^2 = 0.5: U_1 = beta / (4 * V). Require U_1 >= gamma / 2 => V_max = beta / (2 * gamma)!
    beta7_ueV_um3 = arb("0.4")
    h_meV_THz = (h_J_s / e_C) * arb("1e15")
    gamma_scan_ueV = [1.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0]

    # Exact feasibility matrix across n in [7, 10, 12, 15, 20, 25]
    feasibility_emp = []
    for n in [7, 10, 12, 15, 20, 25]:
        rn_um = arb("0.5") * a0_um * (arb(3) * arb(n) ** 2 - arb(2))
        V_min_conf_um3 = arb(4) * arb.pi() / arb(3) * (rn_um**3)  # hard exciton-radius sphere
        # Conservative non-confinement: R >= 2 * r_n => V >= 8 * V_min_conf
        V_min_2rn_um3 = arb(8) * V_min_conf_um3
        beta_c = beta7_ueV_um3 * ((arb(n) / arb(7)) ** arb("4.4"))
        beta_lo = beta7_ueV_um3 * ((arb(n) / arb(7)) ** arb("2.6"))
        beta_hi = beta7_ueV_um3 * ((arb(n) / arb(7)) ** arb("6.2"))
        # For g^(2)(0) < 0.5 at resonant single-mode Kerr: U_1 / gamma >= 1.0 => V_max = beta / (4 * gamma)
        row_g = {}
        for g_ueV in [10.0, 50.0, 100.0, 500.0]:
            ga = arb(str(g_ueV))
            Vmax_emp = beta_c / (arb(4) * ga)
            Vmax_lo = beta_lo / (arb(4) * ga)
            Vmax_hi = beta_hi / (arb(4) * ga)
            # Compare with microscopic sphere-averaged blockade volume (using C6_M2 for n>=12, else rule)
            if n >= 12:
                C6_meV = C6_channel_meV_um6(np_channels[0], n)
            else:
                C6_meV = arb("1e-15") * (arb(n) ** 11)
            rb_um = (C6_meV / (ga * arb("1e-3"))) ** (arb(1) / arb(6))
            R_max_g2_05 = rb_um / arb(mp.nstr(alpha_05, 40))
            V_max_vdw_um3 = arb(4) * arb.pi() / arb(3) * (R_max_g2_05**3)
            window_open = bool((R_max_g2_05 - arb(2) * rn_um).lower() > arb(0))
            row_g[f"gamma_{int(g_ueV)}ueV"] = {
                "Vmax_emp_central_um3": arb_mid(Vmax_emp, 12),
                "Vmax_emp_lo_um3": arb_mid(Vmax_lo, 12),
                "Vmax_emp_hi_um3": arb_mid(Vmax_hi, 12),
                "rb_um": arb_mid(rb_um, 12),
                "R_max_g2_05_um": arb_mid(R_max_g2_05, 12),
                "V_max_vdw_g2_05_um3": arb_mid(V_max_vdw_um3, 12),
                "window_open_Rmax_gt_2rn": window_open,
                "required_Q_at_2p17eV": arb_mid(arb("2.17e6") / ga, 12),
            }
        feasibility_emp.append(
            {
                "n": n,
                "rn_um": arb_mid(rn_um, 14),
                "diameter_2rn_um": arb_mid(arb(2) * rn_um, 14),
                "V_sphere_rn_um3": arb_mid(V_min_conf_um3, 14),
                "V_sphere_2rn_um3": arb_mid(V_min_2rn_um3, 14),
                "beta_emp_central_ueV_um3": arb_mid(beta_c, 14),
                "gammas": row_g,
            }
        )

    # Exact minimum n_min where R_max(g2<0.5) > 2 * r_n as a function of gamma (using C6_M2 for n>=12, rule for n<12)
    # Wait: remember at fixed gamma, rb / rn ~ n^(-1/6) DECREASES with n! Verify numerically!
    wall_by_gamma = []
    for g_ueV in gamma_scan_ueV:
        ga = arb(str(g_ueV))
        ratios = {}
        for n in [12, 15, 20, 25]:
            C6_meV = C6_channel_meV_um6(np_channels[0], n)
            rb_um = (C6_meV / (ga * arb("1e-3"))) ** (arb(1) / arb(6))
            rn_um = arb("0.5") * a0_um * (arb(3) * arb(n) ** 2 - arb(2))
            ratios[str(n)] = arb_mid((rb_um / arb(mp.nstr(alpha_05, 40))) / (arb(2) * rn_um), 12)
        # Critical gamma_max where R_max(g2<0.5) = 2 * r_n at n=25 (exact closed-form!)
        C6_25 = C6_channel_meV_um6(np_channels[0], 25)
        r25_um = arb("0.5") * a0_um * (arb(3) * arb(25) ** 2 - arb(2))
        wall_by_gamma.append({"gamma_ueV": g_ueV, "Rmax_over_2rn": ratios})

    # Exact maximum linewidth gamma_max_ueV allowing R_max(g2<0.5) >= 2 * r_n (and >= r_n!) at n = 12, 15, 20, 25
    gamma_ceilings = []
    for n in [12, 15, 20, 25]:
        C6_meV = C6_channel_meV_um6(np_channels[0], n)
        rn_um = arb("0.5") * a0_um * (arb(3) * arb(n) ** 2 - arb(2))
        R_min_1 = rn_um
        R_min_2 = arb(2) * rn_um
        g_max_1_ueV = C6_meV / ((arb(mp.nstr(alpha_05, 40)) * R_min_1) ** 6) * arb(1000)
        g_max_2_ueV = C6_meV / ((arb(mp.nstr(alpha_05, 40)) * R_min_2) ** 6) * arb(1000)
        gamma_rad_ueV = h_meV_THz * arb(28) / (arb(n) ** 3) * arb(1000)
        gamma_ceilings.append(
            {
                "n": n,
                "gamma_rad_ueV": arb_mid(gamma_rad_ueV, 12),
                "gamma_max_for_R_ge_rn_ueV": arb_mid(g_max_1_ueV, 12),
                "gamma_max_for_R_ge_2rn_ueV": arb_mid(g_max_2_ueV, 12),
                "Q_min_for_R_ge_2rn": arb_mid(arb("2.17e6") / g_max_2_ueV, 12),
                "rad_beats_2rn_wall": bool((g_max_2_ueV - gamma_rad_ueV).lower() > arb(0)),
            }
        )

    # Check Ohadi 2026 sub-um^3 micropillar note against 2*r_25:
    r25_um_val = arb_mid(arb("0.5") * a0_um * (arb(3) * arb(25) ** 2 - arb(2)), 14)
    sphere_1um3_R = arb_mid((arb(3) / (arb(4) * arb.pi())) ** (arb(1) / arb(3)), 14)

    # Reference check for Khazali et al. 2017 (1702.01213): n=24, Gamma(24) = 28*24^-3 THz
    g24_GHz = arb_mid(arb(28000) / (arb(24) ** 3), 14)
    g24_ueV = arb_mid(h_meV_THz * arb(28) / (arb(24) ** 3) * arb(1000), 14)

    out = {
        "schema": "pc-1570-t3/1",
        "symbolic_sphere_pdf": pdf_info,
        "arb_precision_dps": 80,
        "sphere_blockade_constants": {
            "alpha_g2_avg_0p5": float(mp.nstr(alpha_05, 17)),
            "alpha_g2_avg_0p1": float(mp.nstr(alpha_01, 17)),
            "alpha_strict_corner_0p5": float(mp.nstr(alpha_strict_05, 17)),
            "vol_factor_avg_0p5_over_naive_VB": vol_factor_05,
            "vol_factor_avg_0p1_over_naive_VB": vol_factor_01,
            "g2_avg_at_naive_R_eq_rb": float(mp.nstr(g2_at_naive_alpha_1, 17)),
            "g2_worst_corner_at_R_eq_rb": float(mp.nstr(g2_worst_corner_alpha_1, 17)),
        },
        "sub_um3_vs_n25_exciton": {
            "r25_um": r25_um_val,
            "diameter_2r25_um": 2.0 * r25_um_val,
            "sphere_1um3_radius_um": sphere_1um3_R,
            "sphere_1um3_diameter_um": 2.0 * sphere_1um3_R,
            "V_sphere_r25_um3": arb_mid(arb(4) * arb.pi() / arb(3) * (arb(str(r25_um_val)) ** 3), 14),
            "exceeds_1um3_cavity": (2.0 * r25_um_val) > (2.0 * sphere_1um3_R),
        },
        "khazali_n24_check": {
            "gamma_24_GHz": g24_GHz,
            "gamma_24_reported_GHz": 2.0,
            "gamma_24_ueV": g24_ueV,
            "crystal_side_um": 4.0,
            "crystal_volume_um3": 64.0,
        },
        "c6_table1_1807": c6_table,
        "feasibility_atlas": feasibility_emp,
        "wall_by_gamma": wall_by_gamma,
        "gamma_ceilings_vdw_M2": gamma_ceilings,
        "cpp_reference": {
            "alpha_test": 1.0,
            "g2_avg_alpha_1": float(mp.nstr(g2_at_naive_alpha_1, 17)),
            "alpha_g2_0p5": float(mp.nstr(alpha_05, 17)),
        },
    }
    Path("data/results_t3.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T3 DONE | alpha(0.5)={out['sphere_blockade_constants']['alpha_g2_avg_0p5']:.5f} (g2@naive R=rb = {out['sphere_blockade_constants']['g2_avg_at_naive_R_eq_rb']:.5f}) | 2*r25={2*r25_um_val:.3f} um vs D(1um3)={2*sphere_1um3_R:.3f} um | g_max(n=25,2rn)={gamma_ceilings[-1]['gamma_max_for_R_ge_2rn_ueV']:.2f} ueV")


if __name__ == "__main__":
    main()
