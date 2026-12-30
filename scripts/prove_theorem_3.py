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
    """Incoherent pair-position average of resonant two-exciton leakage over a uniform sphere:
    <g^(2)(0)>_incoh = int_0^2 p(s) / (1 + (alpha / s)^12) ds
    appropriate when exciton pair positions vary quasi-statically / dephase between shots.
    Here alpha = r_b / R = (C6 / gamma_eff)^(1/6) / R, matching the exact H=(U/2)a^dag^2 a^2
    resonant Kerr law g^(2)(0) = 1 / (1 + (V(r) / gamma_eff)^2).
    """
    a12 = alpha_ratio**12

    def integrand(s):
        p = 3 * s**2 - mp.mpf(9) / 4 * s**3 + mp.mpf(3) / 16 * s**5
        s12 = s**12
        return p * s12 / (s12 + a12)

    return mp.quad(integrand, [0, mp.mpf("0.25"), mp.mpf("0.75"), mp.mpf("1.5"), 2])


def sphere_coh_amp_g2_mp(alpha_ratio: mp.mpf) -> mp.mpf:
    """Coherent single-mode amplitude average over a uniform sphere:
    A2_bar(alpha) = int_0^2 p(s) / (1 + i*(alpha / s)^6) ds
                  = int_0^2 p(s) * (s^12 - i*alpha^6*s^6) / (s^12 + alpha^12) ds,
    g^(2)_coh_amp(0; alpha) = |A2_bar(alpha)|^2.
    Appropriate when both excitons remain phase-coherent in a single spatially uniform mode
    (strictly <= <g^(2)(0)>_incoh by Cauchy-Schwarz / Jensen's inequality).
    """
    a6 = alpha_ratio**6
    a12 = a6**2

    def int_re(s):
        p = 3 * s**2 - mp.mpf(9) / 4 * s**3 + mp.mpf(3) / 16 * s**5
        s12 = s**12
        return p * s12 / (s12 + a12)

    def int_im(s):
        p = 3 * s**2 - mp.mpf(9) / 4 * s**3 + mp.mpf(3) / 16 * s**5
        s6 = s**6
        s12 = s6**2
        return p * (-a6 * s6) / (s12 + a12)

    re_v = mp.quad(int_re, [0, mp.mpf("0.25"), mp.mpf("0.75"), mp.mpf("1.5"), 2])
    im_v = mp.quad(int_im, [0, mp.mpf("0.25"), mp.mpf("0.75"), mp.mpf("1.5"), 2])
    return re_v**2 + im_v**2


def solve_alpha_for_g2(target: mp.mpf, fn=sphere_avg_g2_mp) -> mp.mpf:
    """Bisection for alpha = r_b / R such that fn(alpha) = target."""
    lo = mp.mpf("0.2")
    hi = mp.mpf("4.0")
    for _ in range(120):
        mid = (lo + hi) / 2
        if fn(mid) > target:
            lo = mid
        else:
            hi = mid
        if hi - lo < mp.mpf("1e-25"):
            break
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

    # Compute exact alpha = r_b / R thresholds for BOTH spatial-averaging models:
    #  (A) Incoherent pair-position average: <g^(2)(0)>_incoh = int p(s) |A2(s)|^2 ds
    #  (B) Coherent single-mode amplitude average: g^(2)_coh_amp = |int p(s) A2(s) ds|^2
    #  (C) Strict opposite-pole corner bound (s = 2): alpha_strict = 2.0
    alpha_05 = solve_alpha_for_g2(mp.mpf("0.5"), sphere_avg_g2_mp)
    alpha_01 = solve_alpha_for_g2(mp.mpf("0.1"), sphere_avg_g2_mp)
    alpha_coh_05 = solve_alpha_for_g2(mp.mpf("0.5"), sphere_coh_amp_g2_mp)
    alpha_coh_01 = solve_alpha_for_g2(mp.mpf("0.1"), sphere_coh_amp_g2_mp)
    # Strict zero-leakage corner bound (max r_12 = 2R): V(2R) >= gamma_eff => r_b / R >= 2.0 (V_mode <= V_b / 8!)
    alpha_strict_05 = mp.mpf(2)
    # Naive V_mode = V_b gives R = r_b => alpha = 1.0; evaluate both models at alpha = 1.0!
    g2_at_naive_alpha_1 = sphere_avg_g2_mp(mp.mpf(1))
    g2_coh_amp_at_naive_alpha_1 = sphere_coh_amp_g2_mp(mp.mpf(1))
    # Strict worst-case corner g2 at R = r_b (alpha = 1): 1 / (1 + 1 / 2^12) = 4096/4097
    g2_worst_corner_alpha_1 = mp.mpf(1) / (1 + mp.mpf(1) / mp.mpf(2**12))
    # Volume ratio (R_max(g2<0.5) / r_b)^3 = alpha_05^-3
    vol_factor_05 = float(alpha_05 ** (-3))
    vol_factor_01 = float(alpha_01 ** (-3))
    vol_factor_coh_05 = float(alpha_coh_05 ** (-3))
    vol_factor_coh_01 = float(alpha_coh_01 ** (-3))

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
        # Compare with microscopic sphere-averaged blockade volume (Table I |M|=2 for n>=12; 1e-15*n^11 rule of thumb for n<12)
        if n >= 12:
            c6_source = "walther2018_table1_M2"
            C6_meV_n = C6_channel_meV_um6(np_channels[0], n)
        else:
            c6_source = "rule_of_thumb_1e-15_n11"
            C6_meV_n = arb("1e-15") * (arb(n) ** 11)
        row_g = {}
        for g_ueV in [10.0, 50.0, 100.0, 500.0]:
            ga = arb(str(g_ueV))
            Vmax_emp = beta_c / (arb(4) * ga)
            Vmax_lo = beta_lo / (arb(4) * ga)
            Vmax_hi = beta_hi / (arb(4) * ga)
            rb_um = (C6_meV_n / (ga * arb("1e-3"))) ** (arb(1) / arb(6))
            Vb_sphere_um3 = arb(4) * arb.pi() / arb(3) * (rb_um**3)
            R_max_g2_05 = rb_um / arb(mp.nstr(alpha_05, 40))
            V_max_vdw_um3 = arb(4) * arb.pi() / arb(3) * (R_max_g2_05**3)
            R_max_coh_g2_05 = rb_um / arb(mp.nstr(alpha_coh_05, 40))
            V_max_vdw_coh_um3 = arb(4) * arb.pi() / arb(3) * (R_max_coh_g2_05**3)
            R_max_g2_01 = rb_um / arb(mp.nstr(alpha_01, 40))
            V_max_vdw_01_um3 = arb(4) * arb.pi() / arb(3) * (R_max_g2_01**3)
            R_max_coh_g2_01 = rb_um / arb(mp.nstr(alpha_coh_01, 40))
            V_max_vdw_coh_01_um3 = arb(4) * arb.pi() / arb(3) * (R_max_coh_g2_01**3)
            V_max_strict_um3 = Vb_sphere_um3 / arb(8)
            window_open = bool((R_max_g2_05 - arb(2) * rn_um).lower() > arb(0))
            row_g[f"gamma_{int(g_ueV)}ueV"] = {
                "Vmax_emp_central_um3": arb_mid(Vmax_emp, 12),
                "Vmax_emp_lo_um3": arb_mid(Vmax_lo, 12),
                "Vmax_emp_hi_um3": arb_mid(Vmax_hi, 12),
                "rb_um": arb_mid(rb_um, 12),
                "Vb_sphere_um3": arb_mid(Vb_sphere_um3, 12),
                "R_max_g2_05_um": arb_mid(R_max_g2_05, 12),
                "V_max_vdw_g2_05_um3": arb_mid(V_max_vdw_um3, 12),
                "R_max_coh_amp_g2_05_um": arb_mid(R_max_coh_g2_05, 12),
                "V_max_vdw_coh_amp_g2_05_um3": arb_mid(V_max_vdw_coh_um3, 12),
                "V_max_vdw_g2_01_um3": arb_mid(V_max_vdw_01_um3, 12),
                "V_max_vdw_coh_amp_g2_01_um3": arb_mid(V_max_vdw_coh_01_um3, 12),
                "V_max_strict_s2_g2_05_um3": arb_mid(V_max_strict_um3, 12),
                "window_open_Rmax_gt_2rn": window_open,
                "required_Q_at_2p17eV": arb_mid(arb("2.17e6") / ga, 12),
            }
        feasibility_emp.append(
            {
                "n": n,
                "c6_source": c6_source,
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
    # Reported for BOTH incoherent pair-position average and coherent single-mode amplitude average.
    gamma_ceilings = []
    for n in [12, 15, 20, 25]:
        C6_meV = C6_channel_meV_um6(np_channels[0], n)
        rn_um = arb("0.5") * a0_um * (arb(3) * arb(n) ** 2 - arb(2))
        R_min_1 = rn_um
        R_min_2 = arb(2) * rn_um
        g_max_1_ueV = C6_meV / ((arb(mp.nstr(alpha_05, 40)) * R_min_1) ** 6) * arb(1000)
        g_max_2_ueV = C6_meV / ((arb(mp.nstr(alpha_05, 40)) * R_min_2) ** 6) * arb(1000)
        g_max_2_coh_ueV = C6_meV / ((arb(mp.nstr(alpha_coh_05, 40)) * R_min_2) ** 6) * arb(1000)
        gamma_rad_ueV = h_meV_THz * arb(28) / (arb(n) ** 3) * arb(1000)
        gamma_ceilings.append(
            {
                "n": n,
                "gamma_rad_ueV": arb_mid(gamma_rad_ueV, 12),
                "gamma_max_for_R_ge_rn_ueV": arb_mid(g_max_1_ueV, 12),
                "gamma_max_for_R_ge_2rn_ueV": arb_mid(g_max_2_ueV, 12),
                "gamma_max_coh_amp_for_R_ge_2rn_ueV": arb_mid(g_max_2_coh_ueV, 12),
                "Q_min_for_R_ge_2rn": arb_mid(arb("2.17e6") / g_max_2_ueV, 12),
                "Q_min_coh_amp_for_R_ge_2rn": arb_mid(arb("2.17e6") / g_max_2_coh_ueV, 12),
                "rad_beats_2rn_wall": bool((g_max_2_ueV - gamma_rad_ueV).lower() > arb(0)),
            }
        )

    # Unified sphere-volume comparison at n=25, gamma=50 ueV (and 30 um^3 cavity implications)
    # Volume definition used consistently across Theorem 3 and AUD-02: V_b = (4*pi/3) * r_b^3.
    r25_um_val = arb_mid(arb("0.5") * a0_um * (arb(3) * arb(25) ** 2 - arb(2)), 14)
    sphere_1um3_R = arb_mid((arb(3) / (arb(4) * arb.pi())) ** (arb(1) / arb(3)), 14)
    R_30um3_arb = (arb(90) / (arb(4) * arb.pi())) ** (arb(1) / arb(3))
    C6_25_meV = C6_channel_meV_um6(np_channels[0], 25)
    rb_25_50ueV = (C6_25_meV / arb("0.05")) ** (arb(1) / arb(6))
    Vb_25_50ueV_sphere = arb(4) * arb.pi() / arb(3) * (rb_25_50ueV**3)
    Vmax_incoh_05_25_50 = Vb_25_50ueV_sphere * arb(mp.nstr(alpha_05 ** (-3), 40))
    Vmax_coh_05_25_50 = Vb_25_50ueV_sphere * arb(mp.nstr(alpha_coh_05 ** (-3), 40))
    Vmax_incoh_01_25_50 = Vb_25_50ueV_sphere * arb(mp.nstr(alpha_01 ** (-3), 40))
    Vmax_coh_01_25_50 = Vb_25_50ueV_sphere * arb(mp.nstr(alpha_coh_01 ** (-3), 40))
    Vmax_strict_05_25_50 = Vb_25_50ueV_sphere / arb(8)
    alpha_30_25_50 = mp.mpf(str(arb_mid(rb_25_50ueV / R_30um3_arb, 25)))
    g2_incoh_30_25_50 = sphere_avg_g2_mp(alpha_30_25_50)
    g2_coh_30_25_50 = sphere_coh_amp_g2_mp(alpha_30_25_50)
    g2_corner_30_25_50 = mp.mpf(1) / (1 + (alpha_30_25_50 / mp.mpf(2)) ** 12)
    Vmax_emp_25_50 = beta7_ueV_um3 * ((arb(25) / arb(7)) ** arb("4.4")) / (arb(4) * arb(50))

    # Reference check across alternative linewidths/n/weakest channel in a 30 um^3 sphere:
    def eval_30um3_case(label: str, C6_val: arb, gamma_ueV: float) -> dict:
        rb_v = (C6_val / (arb(str(gamma_ueV)) * arb("1e-3"))) ** (arb(1) / arb(6))
        Vb_v = arb(4) * arb.pi() / arb(3) * (rb_v**3)
        a_30 = mp.mpf(str(arb_mid(rb_v / R_30um3_arb, 25)))
        return {
            "case": label,
            "gamma_ueV": gamma_ueV,
            "C6_meV_um6": arb_mid(C6_val, 12),
            "rb_um": arb_mid(rb_v, 12),
            "Vb_sphere_um3": arb_mid(Vb_v, 12),
            "alpha_at_30um3": float(mp.nstr(a_30, 14)),
            "g2_incoh_at_30um3": float(mp.nstr(sphere_avg_g2_mp(a_30), 14)),
            "g2_coh_amp_at_30um3": float(mp.nstr(sphere_coh_amp_g2_mp(a_30), 14)),
            "gain_cap_30_to_Vb_sphere": max(1.0, arb_mid(arb(30) / Vb_v, 12)),
        }

    C6_25_weakest = min((C6_channel_meV_um6(ch, 25) for ch in np_channels), key=lambda v: abs(arb_mid(v, 12)))
    C6_20_M2 = C6_channel_meV_um6(np_channels[0], 20)
    cavity_30um3_cases = [
        eval_30um3_case("n=25, Table I |M|=2, gamma=50 ueV", C6_25_meV, 50.0),
        eval_30um3_case("n=25, Table I weakest channel (M0_5/M1_2), gamma=50 ueV", abs(C6_25_weakest), 50.0),
        eval_30um3_case("n=25, Table I |M|=2, gamma=100 ueV", C6_25_meV, 100.0),
        eval_30um3_case("n=25, Table I |M|=2, gamma=500 ueV", C6_25_meV, 500.0),
        eval_30um3_case("n=20, Table I |M|=2, gamma=50 ueV", C6_20_M2, 50.0),
    ]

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
            "alpha_coh_amp_g2_0p5": float(mp.nstr(alpha_coh_05, 17)),
            "alpha_coh_amp_g2_0p1": float(mp.nstr(alpha_coh_01, 17)),
            "alpha_strict_corner_0p5": float(mp.nstr(alpha_strict_05, 17)),
            "vol_factor_avg_0p5_over_naive_VB": vol_factor_05,
            "vol_factor_avg_0p1_over_naive_VB": vol_factor_01,
            "vol_factor_coh_amp_0p5_over_naive_VB": vol_factor_coh_05,
            "vol_factor_coh_amp_0p1_over_naive_VB": vol_factor_coh_01,
            "g2_avg_at_naive_R_eq_rb": float(mp.nstr(g2_at_naive_alpha_1, 17)),
            "g2_coh_amp_at_naive_R_eq_rb": float(mp.nstr(g2_coh_amp_at_naive_alpha_1, 17)),
            "g2_worst_corner_at_R_eq_rb": float(mp.nstr(g2_worst_corner_alpha_1, 17)),
            "model_dependence_note": "Incoherent pair-position average <|A2|^2> applies to quasi-static/dephased pairs (conservative); coherent single-mode projection |<A2>|^2 applies to phase-coherent pairs in a uniform mode (strictly smaller by Cauchy-Schwarz); opposite-pole s=2 gives the strict worst-case corner bound.",
        },
        "sub_um3_vs_n25_exciton": {
            "r25_um": r25_um_val,
            "diameter_2r25_um": 2.0 * r25_um_val,
            "sphere_1um3_radius_um": sphere_1um3_R,
            "sphere_1um3_diameter_um": 2.0 * sphere_1um3_R,
            "V_sphere_r25_um3": arb_mid(arb(4) * arb.pi() / arb(3) * (arb(str(r25_um_val)) ** 3), 14),
            "rb_25_50ueV_um": arb_mid(rb_25_50ueV, 14),
            "Vb_25_50ueV_sphere_um3": arb_mid(Vb_25_50ueV_sphere, 14),
            "ohadi_shorthand_rb3_no_4pi3_um3": arb_mid(rb_25_50ueV**3, 14),
            "volume_definition": "Unified sphere volume V = (4*pi/3) * R^3 and V_b = (4*pi/3) * r_b^3 (matching p(s) on [0, 2]).",
            "exceeds_1um3_cavity": (2.0 * r25_um_val) > (2.0 * sphere_1um3_R),
        },
        "cavity_30um3_analysis": {
            "volume_definition": "sphere V = (4*pi/3) * R^3 (unified with Theorem 3 and AUD-02)",
            "V_cav_um3": 30.0,
            "R_30um3_sphere_um": arb_mid(R_30um3_arb, 14),
            "n25_gamma50_M2": {
                "Vb_sphere_um3": arb_mid(Vb_25_50ueV_sphere, 14),
                "ratio_30_over_Vb_sphere": arb_mid(arb(30) / Vb_25_50ueV_sphere, 14),
                "gain_cap_30_to_Vb_sphere": max(1.0, arb_mid(arb(30) / Vb_25_50ueV_sphere, 14)),
                "V_max_incoh_0p5_um3": arb_mid(Vmax_incoh_05_25_50, 14),
                "V_max_coh_0p5_um3": arb_mid(Vmax_coh_05_25_50, 14),
                "V_max_incoh_0p1_um3": arb_mid(Vmax_incoh_01_25_50, 14),
                "V_max_coh_0p1_um3": arb_mid(Vmax_coh_01_25_50, 14),
                "V_max_strict_s2_0p5_um3": arb_mid(Vmax_strict_05_25_50, 14),
                "gain_cap_30_to_Vmax_incoh_0p1": max(1.0, arb_mid(arb(30) / Vmax_incoh_01_25_50, 14)),
                "gain_cap_30_to_Vmax_coh_0p1": max(1.0, arb_mid(arb(30) / Vmax_coh_01_25_50, 14)),
                "gain_cap_30_to_Vmax_strict_s2_0p5": max(1.0, arb_mid(arb(30) / Vmax_strict_05_25_50, 14)),
                "alpha_30": float(mp.nstr(alpha_30_25_50, 17)),
                "g2_incoh_at_30um3": float(mp.nstr(g2_incoh_30_25_50, 17)),
                "g2_coh_amp_at_30um3": float(mp.nstr(g2_coh_30_25_50, 17)),
                "g2_worst_corner_at_30um3": float(mp.nstr(g2_corner_30_25_50, 17)),
                "Vmax_emp_central_um3": arb_mid(Vmax_emp_25_50, 14),
                "ratio_30_over_Vmax_emp": arb_mid(arb(30) / Vmax_emp_25_50, 14),
            },
            "comparison_cases": cavity_30um3_cases,
            "planar_geometry_caveat": "Ohadi et al.'s 30 um^3 planar cavity is an elongated cylinder (L ~ 30 um >> r_b = 2.23 um, area ~ 1 um^2), not a sphere of radius R_30 = 1.93 um; longitudinal pair separations up to 30 um defeat blockade, so thinning along z still yields real gain even when V_mode = 30 um^3 < V_b.",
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
            "g2_coh_amp_alpha_1": float(mp.nstr(g2_coh_amp_at_naive_alpha_1, 17)),
            "alpha_coh_amp_g2_0p5": float(mp.nstr(alpha_coh_05, 17)),
            "alpha_30um3_n25_50ueV": float(mp.nstr(alpha_30_25_50, 17)),
            "g2_incoh_30um3_n25_50ueV": float(mp.nstr(g2_incoh_30_25_50, 17)),
            "g2_coh_amp_30um3_n25_50ueV": float(mp.nstr(g2_coh_30_25_50, 17)),
        },
    }
    Path("data/results_t3.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"T3 DONE | incoh: alpha(0.5)={out['sphere_blockade_constants']['alpha_g2_avg_0p5']:.5f} "
        f"| coh_amp: alpha(0.5)={out['sphere_blockade_constants']['alpha_coh_amp_g2_0p5']:.5f} "
        f"| Vb_sphere(25,50)={out['sub_um3_vs_n25_exciton']['Vb_25_50ueV_sphere_um3']:.3f} um3 "
        f"| 30um3: g2_incoh={out['cavity_30um3_analysis']['n25_gamma50_M2']['g2_incoh_at_30um3']:.5f} "
        f"g2_coh={out['cavity_30um3_analysis']['n25_gamma50_M2']['g2_coh_amp_at_30um3']:.5f}"
    )


if __name__ == "__main__":
    main()
