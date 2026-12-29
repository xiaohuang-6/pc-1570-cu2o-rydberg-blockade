#!/usr/bin/env python3
"""Theorem 1: Exact dissipative polariton Rabi splitting, beta_n Jacobian,
critical-collapse amplification, Rydberg vs Pauli blockade scaling, and n2(omega).

Primary source equations: Makhonin et al., arXiv:2401.02868v2 (Light Sci. Appl. 13, 47, 2024),
Eqs. (1), (S7)-(S20), (S22)-(S26), Fig. 3b, Fig. S11(a)-(c).
"""
from __future__ import annotations

import json
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp
from flint import arb, ctx

ctx.dps = 80
mp.mp.dps = 80


def arb_mid(x: arb, digits: int = 18) -> float:
    return float(x.mid().str(digits, radius=False))


def arb_str(x: arb, digits: int = 18) -> str:
    return x.str(digits, radius=True)


def arb_log10(x: arb) -> arb:
    return x.log() / arb(10).log()


def symbolic_proofs() -> dict:
    G, k, g, D, x, rho = sp.symbols("G kappa gamma Delta x rho", positive=True)
    Dr = sp.symbols("Delta_r", real=True)
    Q = sp.symbols("Q", real=True)

    # Eq. (S7) denominator with Q = 0, expressed directly in x = Delta^2
    denom_x = (k / 2 + G**2 * (g / 2) / (g**2 / 4 + x)) ** 2 + x * (
        1 - G**2 / (g**2 / 4 + x)
    ) ** 2
    d_denom_dx = sp.factor(sp.diff(denom_x, x))
    Lam = sp.sqrt(sp.Rational(1, 2) * g * (k + g) + G**2)
    Om_S8 = 2 * sp.sqrt(G * Lam - sp.Rational(1, 4) * g**2)
    x_S8 = sp.simplify((Om_S8 / 2) ** 2)
    # Check x_S8 solves d|D|^2/dx = 0 identically
    stationarity_res = sp.simplify(d_denom_dx.subs(x, x_S8))
    num_factor = sp.simplify(sp.numer(d_denom_dx).subs(x, x_S8))

    # Strong-coupling spectral-doublet threshold: G*Lam = g^2/4 => G^4 + (1/2)g(k+g)G^2 - g^4/16 = 0
    u = sp.symbols("u", positive=True)  # u = G^2
    thresh_roots = sp.solve(u**2 + sp.Rational(1, 2) * g * (k + g) * u - sp.Rational(1, 16) * g**4, u)
    # Choose positive root
    u_crit_expr = sp.simplify(
        (-sp.Rational(1, 2) * g * (k + g) + sp.sqrt(sp.Rational(1, 4) * g**2 * (k + g) ** 2 + sp.Rational(1, 4) * g**4)) / 2
    )
    thresh_res = sp.simplify(
        (u**2 + sp.Rational(1, 2) * g * (k + g) * u - sp.Rational(1, 16) * g**4).subs(u, u_crit_expr)
    )

    # Compare against non-Hermitian Hamiltonian exceptional point (EP):
    # H_eff = [[ -i k/2, G ], [ G, -i g/2 ]] => eigenvalues -i(k+g)/4 +/- sqrt(G^2 - (k-g)^2/16)
    H_eff = sp.Matrix([[-sp.I * k / 2, G], [G, -sp.I * g / 2]])
    evals = list(H_eff.eigenvals().keys())
    ep_cond = sp.simplify(G**2 - (k - g) ** 2 / 16)
    # At equal linewidths k = g: G_EP = 0, while G_crit = (g/2)*((sqrt(5)-1)/2)^(1/2) ... wait:
    u_crit_equal = sp.simplify(u_crit_expr.subs(k, g))
    g_crit_equal_ratio = sp.simplify(sp.sqrt(u_crit_equal) / g)
    # Check numeric value of G_crit/g at k=g: ((-1 + sqrt(5))/4)^(1/2) = sqrt(2/(1+sqrt(5))) / sqrt(2)
    # Actually u_crit_equal = g^2 * (sqrt(5) - 2) / 4
    g_crit_equal_closed = sp.Rational(1, 2) * sp.sqrt(sp.sqrt(5) - 2)
    g_crit_equal_diff = sp.simplify(g_crit_equal_ratio - g_crit_equal_closed)

    # Exact derivative Eq. (S11): dOmega/dG and dOmega/dgamma
    dOm_dG = sp.diff(Om_S8, G)
    dOm_dg = sp.diff(Om_S8, g)
    rhs_dG = 2 * (Lam**2 + G**2) / (Om_S8 * Lam)
    # Exact dOmega/dgamma = (G*(kappa/2 + gamma) - gamma*Lambda) / (Omega*Lambda)
    rhs_dg_exact = (G * (sp.Rational(1, 2) * k + g) - g * Lam) / (Om_S8 * Lam)
    s11_dG_res = sp.simplify(dOm_dG - rhs_dG)
    s11_dg_exact_res = sp.simplify(dOm_dg - rhs_dg_exact)
    s11_dg_printed = 2 * G * (sp.Rational(1, 2) * k + g) / (Om_S8 * Lam)
    s11_dg_diff = sp.simplify(dOm_dg - s11_dg_printed)

    # Check eta = (Lam^2 + G^2) / (Om_S8 * Lam) asymptotics at G -> infinity
    eps = sp.symbols("eps", positive=True)
    eta_expr = (Lam**2 + G**2) / (Om_S8 * Lam)
    eta_asymp = sp.series(eta_expr.subs(G, 1 / eps), eps, 0, 5).removeO()

    # Exact n2(omega) extremum from Eq. (S26): f(d) = d / (d^2 + g^2/4)
    d = sp.symbols("d", real=True)
    f_disp = d / (d**2 + g**2 / 4)
    df_disp = sp.factor(sp.diff(f_disp, d))
    crit_d = sp.solve(df_disp, d)
    f_peak = sp.simplify(f_disp.subs(d, g / 2))

    # Exact 2p momentum-space wavefunction normalization check from Eq. (S16)
    xi = sp.symbols("xi", positive=True)
    # l=1, n=2: C_0^(2) = 1
    psi_210_rad_sq = (sp.Rational(2, 6)) * (2**5 * 2 * sp.pi * xi / (xi**2 + 1) ** 3) ** 2
    norm_2p = sp.simplify(sp.integrate(xi**2 * psi_210_rad_sq / (2 * sp.pi) ** 3, (xi, 0, sp.oo)))
    # l=1, n=3: C_1^(2)(t) = 4t
    t_var = (xi**2 - 1) / (xi**2 + 1)
    psi_310_rad_sq = (sp.Rational(3, 24)) * (4 * t_var * 2**5 * 2 * sp.pi * xi / (xi**2 + 1) ** 3) ** 2
    norm_3p = sp.simplify(sp.integrate(xi**2 * psi_310_rad_sq / (2 * sp.pi) ** 3, (xi, 0, sp.oo)))

    return {
        "stationarity_res_zero": str(stationarity_res),
        "num_factor_zero": str(num_factor),
        "u_crit_expr": str(u_crit_expr),
        "thresh_res_zero": str(thresh_res),
        "g_crit_equal_k_closed": str(g_crit_equal_closed),
        "g_crit_equal_k_diff": str(g_crit_equal_diff),
        "g_crit_equal_k_float": float(sp.N(g_crit_equal_closed, 25)),
        "ep_cond": str(ep_cond),
        "s11_dG_res_zero": str(s11_dG_res),
        "s11_dg_exact_res_zero": str(s11_dg_exact_res),
        "s11_dg_printed_minus_exact": str(s11_dg_diff),
        "s11_dg_exact_note": "Eq. (S11) has a factor-of-2 error on dgamma_n/drho and omits -gamma_n*Lambda_n/(Omega_n*Lambda_n) = -gamma_n/Omega_n (exact: (G*(k/2+g)-g*Lam)/(Om*Lam); printed: 2*G*(k/2+g)/(Om*Lam)).",
        "eta_large_G_series": str(sp.simplify(eta_asymp)),
        "n2_peak_detuning": "pm gamma_n / 2",
        "n2_f_peak": str(f_peak),
        "psi_2p_norm_exact": str(norm_2p),
        "psi_3p_norm_exact": str(norm_3p),
        "eq_S8_verified": stationarity_res == 0 and num_factor == 0,
        "eq_S11_dG_verified": s11_dG_res == 0,
        "eq_S11_dg_exact_verified": s11_dg_exact_res == 0,
        "eq_S11_dg_discrepancy_nonzero": s11_dg_diff != 0,
        "psi_norms_unit": (norm_2p == 1) and (norm_3p == 1),
    }


def arb_G_crit(kappa: arb, gamma: arb) -> arb:
    disc = (gamma**2 * (kappa + gamma) ** 2 + gamma**4) / arb(4)
    u = (-arb("0.5") * gamma * (kappa + gamma) + disc.sqrt()) / arb(2)
    return u.sqrt()


def arb_Omega(G: arb, kappa: arb, gamma: arb) -> tuple[arb, arb, arb]:
    Lam = (arb("0.5") * gamma * (kappa + gamma) + G**2).sqrt()
    rad = G * Lam - arb("0.25") * gamma**2
    Om = arb(2) * rad.sqrt()
    eta = (Lam**2 + G**2) / (Om * Lam)
    return Om, Lam, eta


def pauli_fn_mp(n: int) -> mp.mpf:
    """Exact Eq. (S20) Pauli blockade integral f_n for yellow p-excitons (l=1)."""
    def integrand(xi):
        t = (xi * xi - 1) / (xi * xi + 1)
        C = mp.gegenbauer(n - 2, 2, t)
        return (xi**6) * (C**4) / (1 + xi * xi) ** 12

    val = mp.quad(integrand, [0, mp.mpf("0.5"), 1, 2, 5, 15, mp.inf])
    pref = mp.mpf(9) * (mp.mpf(2) ** 20) * (mp.mpf(n) ** 3) / (10 * (mp.mpf(n) ** 2 - 1) ** 2)
    return pref * val


def main() -> None:
    sym = symbolic_proofs()

    # Exact constants (SI 2019 + Cu2O)
    e_C = arb("1.602176634e-19")
    eps0 = arb("8.8541878128e-12")
    h_J_s = arb("6.62607015e-34")
    c_m_s = arb("299792458")
    eps_r = arb("7.5")
    Ry_star_meV = arb("86")  # Walther et al. 2018 (1807.05896) ~86 meV
    Ry_p_meV = arb("92")     # effective yellow p-series (~92-97 meV depending on quantum defect)
    a0_makhonin_nm = arb("0.83")

    # Bohr radius a0 = e^2 / (4 pi eps0 eps_r * 2 Ry*)
    def a0_from_Ry(Ry_meV: arb) -> arb:
        return e_C / (arb(8) * arb.pi() * eps0 * eps_r * Ry_meV * arb("1e-3")) * arb("1e9")

    a0_86_nm = a0_from_Ry(Ry_star_meV)
    a0_92_nm = a0_from_Ry(Ry_p_meV)
    a0_97_nm = a0_from_Ry(arb("97"))
    Ry_implied_083_meV = e_C / (arb(8) * arb.pi() * eps0 * eps_r * a0_makhonin_nm * arb("1e-9")) * arb("1e3")

    # Verify spectral doublet vs EP threshold at equal linewidths k = g = 1.0 meV
    k_eq = arb("1.0")
    g_eq = arb("1.0")
    G_crit_eq = arb_G_crit(k_eq, g_eq)
    G_crit_eq_closed = arb("0.5") * (arb(5).sqrt() - arb(2)).sqrt()
    crit_eq_err = abs(G_crit_eq - G_crit_eq_closed)

    # Also evaluate Makhonin et al. regime: kappa = 1.8 meV (typical Fig. S7 near 2.165-2.170 eV)
    # and G_n^(0) = 2.29 * sqrt((n^2 - 1)/n^5) meV (SI Sec. 7.2)
    kappa_ref = arb("1.8")
    C6_rule = arb("1e-15")  # meV * um^6, Fig. 3 caption C_6 approx 10^-15 n^11 meV um^6
    # Radiative/empirical exciton linewidth estimate: Gamma(n) = 28 n^-3 THz (1702.01213 Sec. 7)
    # h * 1 THz = 4.135667697 meV
    h_meV_THz = (h_J_s / e_C) * arb("1e15")

    rows = []
    # Also compute exact Pauli f_n for n=3..7, 10, 15, 20, 25
    n_list = [3, 4, 5, 6, 7, 10, 15, 20, 25]
    # Note: for n=3..7, compute both gamma_rad = h * 28 n^-3 THz and fixed phonon-floor gamma_0 = 0.05 meV
    # Note: for n >= 8, G_n^(0) drops below G_crit(kappa=1.8 meV, gamma_n) -- record strong_coupling flag dynamically!
    for n in n_list:
        na = arb(n)
        Gn_meV = arb("2.29") * ((na**2 - arb(1)) / na**5).sqrt()
        gamma_rad_meV = h_meV_THz * arb(28) / (na**3)
        gamma_0_meV = arb("0.05")  # representative 50 ueV phonon/disorder floor
        G_crit_rad = arb_G_crit(kappa_ref, gamma_rad_meV)
        G_crit_floor = arb_G_crit(kappa_ref, gamma_0_meV)
        G_ep_floor = abs(kappa_ref - gamma_0_meV) / arb(4)
        sc_floor = bool((Gn_meV - G_crit_floor).lower() > arb(0))
        Om_floor = None
        eta_floor = None
        if sc_floor:
            om_a, _, eta_a = arb_Omega(Gn_meV, kappa_ref, gamma_0_meV)
            Om_floor = arb_mid(om_a, 14)
            eta_floor = arb_mid(eta_a, 14)

        # Rydberg blockade volume (full step-function Eq. S13) using C6_rule and gamma_n
        C6_meV_um6 = C6_rule * (na**11)
        rC_rad_um = (C6_meV_um6 / gamma_rad_meV) ** (arb(1) / arb(6))
        VB_rad_um3 = arb(4) * arb.pi() / arb(3) * (rC_rad_um**3)
        rC_floor_um = (C6_meV_um6 / gamma_0_meV) ** (arb(1) / arb(6))
        VB_floor_um3 = arb(4) * arb.pi() / arb(3) * (rC_floor_um**3)

        # Bare beta_G = G_n^(0) * VB (in ueV * um^3)
        beta_bare_rad = Gn_meV * arb(1000) * VB_rad_um3
        beta_bare_floor = Gn_meV * arb(1000) * VB_floor_um3

        # Pauli f_n from exact Eq. (S20)
        fn_mp = pauli_fn_mp(n)
        fn_arb = arb(mp.nstr(fn_mp, 40))
        fn_over_n4 = fn_arb / (na**4)
        VB_pauli_083 = fn_arb * (a0_makhonin_nm * arb("1e-3")) ** 3
        VB_pauli_110 = fn_arb * (a0_86_nm * arb("1e-3")) ** 3
        beta_pauli_bare_083 = Gn_meV * arb(1000) * VB_pauli_083
        beta_pauli_bare_110 = Gn_meV * arb(1000) * VB_pauli_110

        # Exciton mean radius r_n = (1/2) a0 (3 n^2 - 2) (2401.02868v2 p. 27)
        rn_083_um = arb("0.5") * a0_makhonin_nm * arb("1e-3") * (arb(3) * na**2 - arb(2))
        rn_86_um = arb("0.5") * a0_86_nm * arb("1e-3") * (arb(3) * na**2 - arb(2))

        rows.append(
            {
                "n": n,
                "Gn_meV": arb_mid(Gn_meV, 14),
                "gamma_rad_meV": arb_mid(gamma_rad_meV, 14),
                "G_crit_floor_meV": arb_mid(G_crit_floor, 14),
                "G_crit_rad_meV": arb_mid(G_crit_rad, 14),
                "G_ep_floor_meV": arb_mid(G_ep_floor, 14),
                "strong_coupling_at_kappa_1p8_floor_0p05": sc_floor,
                "Omega_floor_meV": Om_floor,
                "eta_floor": eta_floor,
                "C6_rule_meV_um6": arb_mid(C6_meV_um6, 14),
                "rC_rad_um": arb_mid(rC_rad_um, 14),
                "VB_rad_um3": arb_mid(VB_rad_um3, 14),
                "rC_floor_um": arb_mid(rC_floor_um, 14),
                "VB_floor_um3": arb_mid(VB_floor_um3, 14),
                "beta_bare_rad_ueV_um3": arb_mid(beta_bare_rad, 14),
                "beta_bare_floor_ueV_um3": arb_mid(beta_bare_floor, 14),
                "pauli_fn": arb_mid(fn_arb, 14),
                "pauli_fn_over_n4": arb_mid(fn_over_n4, 14),
                "beta_pauli_bare_083_ueV_um3": arb_mid(beta_pauli_bare_083, 14),
                "beta_pauli_bare_110_ueV_um3": arb_mid(beta_pauli_bare_110, 14),
                "pauli_ratio_110_over_083": arb_mid((a0_86_nm / a0_makhonin_nm) ** 3, 14),
                "rn_083_um": arb_mid(rn_083_um, 14),
                "rn_86_um": arb_mid(rn_86_um, 14),
            }
        )

    # Check exact power-law OLS slopes in log-log space over n=3..7 and n=12..25
    def loglog_slope(ns: list[int], vals: list[float]) -> float:
        xs = [arb(ni).log() for ni in ns]
        ys = [arb(str(v)).log() for v in vals]
        mx = sum(xs, arb(0)) / arb(len(xs))
        my = sum(ys, arb(0)) / arb(len(ys))
        num = sum(((xi - mx) * (yi - my) for xi, yi in zip(xs, ys)), arb(0))
        den = sum(((xi - mx) ** 2 for xi in xs), arb(0))
        return arb_mid(num / den, 14)

    r37 = [r for r in rows if 3 <= r["n"] <= 7]
    r1525 = [r for r in rows if r["n"] >= 15]
    slopes = {
        "beta_bare_rad_n3_7": loglog_slope([r["n"] for r in r37], [r["beta_bare_rad_ueV_um3"] for r in r37]),
        "beta_bare_rad_n15_25": loglog_slope([r["n"] for r in r1525], [r["beta_bare_rad_ueV_um3"] for r in r1525]),
        "beta_bare_floor_n3_7": loglog_slope([r["n"] for r in r37], [r["beta_bare_floor_ueV_um3"] for r in r37]),
        "beta_bare_floor_n15_25": loglog_slope([r["n"] for r in r1525], [r["beta_bare_floor_ueV_um3"] for r in r1525]),
        "beta_pauli_bare_n3_7": loglog_slope([r["n"] for r in r37], [r["beta_pauli_bare_083_ueV_um3"] for r in r37]),
        "beta_pauli_bare_n15_25": loglog_slope([r["n"] for r in r1525], [r["beta_pauli_bare_083_ueV_um3"] for r in r1525]),
        "pauli_fn_n3_7": loglog_slope([r["n"] for r in r37], [r["pauli_fn"] for r in r37]),
        "pauli_fn_n15_25": loglog_slope([r["n"] for r in r1525], [r["pauli_fn"] for r in r1525]),
    }

    # Check finite-n Makhonin extrapolation (25/7)^(4.4 +/- 1.8)
    ratio_25_7 = arb(25) / arb(7)
    extrap_central = ratio_25_7 ** arb("4.4")
    extrap_low = ratio_25_7 ** arb("2.6")
    extrap_high = ratio_25_7 ** arb("6.2")

    # Arb verification of Eq. (S8) stationarity residual at benchmark point (G=0.5, k=1.8, g=0.05)
    Gb, kb, gb = arb("0.5"), arb("1.8"), arb("0.05")
    Omb, Lamb, etab = arb_Omega(Gb, kb, gb)
    xb = (Omb / arb(2)) ** 2
    denom_prime_num = (
        -arb(16) * Gb**4
        - arb(8) * Gb**2 * gb**2
        - arb(8) * Gb**2 * gb * kb
        + gb**4
        + arb(8) * gb**2 * xb
        + arb(16) * xb**2
    )
    # Finite-difference check of dOmega/dG vs Eq. (S11)
    h_fd = arb("1e-25")
    Om_p, _, _ = arb_Omega(Gb + h_fd, kb, gb)
    Om_m, _, _ = arb_Omega(Gb - h_fd, kb, gb)
    dOm_dG_fd = (Om_p - Om_m) / (arb(2) * h_fd)
    dOm_dG_eq = arb(2) * etab
    fd_res = abs(dOm_dG_fd - dOm_dG_eq)
    # Finite-difference check of dOmega/dgamma vs exact (G*(k/2+g)-g*Lam)/(Om*Lam) and printed Eq. (S11)
    Om_gp, _, _ = arb_Omega(Gb, kb, gb + h_fd)
    Om_gm, _, _ = arb_Omega(Gb, kb, gb - h_fd)
    dOm_dg_fd = (Om_gp - Om_gm) / (arb(2) * h_fd)
    dOm_dg_exact = (Gb * (arb("0.5") * kb + gb) - gb * Lamb) / (Omb * Lamb)
    dOm_dg_printed = arb(2) * Gb * (arb("0.5") * kb + gb) / (Omb * Lamb)
    dg_exact_res = abs(dOm_dg_fd - dOm_dg_exact)
    dg_printed_err = abs(dOm_dg_fd - dOm_dg_printed)

    # Check Pauli Eq. (S20) scaling constant lim_{n->inf} fn / n^4 at n=25 vs n=40 (quick check)
    # Note: keep fast; n=25 takes ~0.1s at dps=80, use dps=40 temporarily for n=30
    with mp.workdps(45):
        f30_over_n4 = float(pauli_fn_mp(30) / (mp.mpf(30) ** 4))

    # Cross-check benchmark point at (G=0.4155, k=1.8, g=0.20) for C++17 comparison
    G_cc, k_cc, g_cc = arb("0.4155"), arb("1.8"), arb("0.2")
    Om_cc, Lam_cc, eta_cc = arb_Omega(G_cc, k_cc, g_cc)
    Gcrit_cc = arb_G_crit(k_cc, g_cc)

    # Also evaluate Eq. (S26) peak factor for n=3..7 using Fig. 4 caption formula beta = 1.41e-5 * n^5.5
    fig4_beta = {str(n): arb_mid(arb("1.41e-5") * (arb(n) ** arb("5.5")), 12) for n in [3, 4, 5, 6, 7]}

    out = {
        "schema": "pc-1570-t1/1",
        "symbolic": sym,
        "arb_precision_dps": 80,
        "bohr_radius_audit": {
            "eps_r": 7.5,
            "a0_from_Ry_86meV_nm": arb_mid(a0_86_nm, 16),
            "a0_from_Ry_92meV_nm": arb_mid(a0_92_nm, 16),
            "a0_from_Ry_97meV_nm": arb_mid(a0_97_nm, 16),
            "a0_makhonin_nm": 0.83,
            "Ry_implied_by_083nm_meV": arb_mid(Ry_implied_083_meV, 16),
            "pauli_VB_ratio_86meV_over_083nm": arb_mid((a0_86_nm / a0_makhonin_nm) ** 3, 16),
            "pauli_VB_ratio_92meV_over_083nm": arb_mid((a0_92_nm / a0_makhonin_nm) ** 3, 16),
        },
        "arb_checks": {
            "G_crit_equal_k1_g1_arb": arb_str(G_crit_eq, 22),
            "G_crit_equal_k1_g1_err": float(crit_eq_err.upper()),
            "eq_S8_stationarity_res_at_bench": float(abs(denom_prime_num).upper()),
            "eq_S11_dOm_dG_fd_res": float(fd_res.upper()),
            "eq_S11_dOm_dg_exact_fd_res": float(dg_exact_res.upper()),
            "eq_S11_dOm_dg_printed_err": float(dg_printed_err.upper()),
            "bench_Omega_meV": arb_mid(Omb, 16),
            "bench_eta": arb_mid(etab, 16),
        },
        "cpp_reference": {
            "G_meV": 0.4155,
            "kappa_meV": 1.8,
            "gamma_meV": 0.2,
            "Omega_meV": arb_mid(Om_cc, 17),
            "Lambda_meV": arb_mid(Lam_cc, 17),
            "eta": arb_mid(eta_cc, 17),
            "G_crit_meV": arb_mid(Gcrit_cc, 17),
            "pauli_f3": rows[0]["pauli_fn"],
        },
        "extrapolation_n7_to_n25": {
            "central_4p4": arb_mid(extrap_central, 16),
            "low_2p6": arb_mid(extrap_low, 16),
            "high_6p2": arb_mid(extrap_high, 16),
            "span_high_over_low": arb_mid(extrap_high / extrap_low, 16),
            "ohadi_reported_approx": 270.0,
        },
        "fig4_beta_formula_ueV_um3": fig4_beta,
        "slopes": slopes,
        "pauli_f30_over_n4": f30_over_n4,
        "n_table": rows,
        "max_n_strong_coupling_kappa_1p8_floor_0p05": max(
            (r["n"] for r in rows if r["strong_coupling_at_kappa_1p8_floor_0p05"]), default=0
        ),
    }
    Path("data/results_t1.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T1 DONE | eq_S8={sym['eq_S8_verified']} | eq_S11_dG={sym['eq_S11_dG_verified']} | dg_err={out['arb_checks']['eq_S11_dOm_dg_printed_err']:.3e} | a0(86meV)={out['bohr_radius_audit']['a0_from_Ry_86meV_nm']:.4f} nm | extrap={out['extrapolation_n7_to_n25']['central_4p4']:.2f} [{out['extrapolation_n7_to_n25']['low_2p6']:.1f}, {out['extrapolation_n7_to_n25']['high_6p2']:.1f}]")


if __name__ == "__main__":
    main()
