#!/usr/bin/env python3
"""Theorem 2: Exact Lindblad single-polariton Kerr blockade g^(2)(0) with loss
and pure dephasing, two-mode coupled exciton-cavity blockade vs unconventional
(interference) photon blockade (UPB), and finite-n_bar breakdown.

Conventions (explicit):
  H_Kerr = Delta a^dag a + (U/2) a^dag a^dag a a + F (a + a^dag)
  L[rho] = -i[H, rho] + kappa D[a]rho + 2*gamma_phi D[a^dag a]rho
  where D[O]rho = O rho O^dag - (1/2){O^dag O, rho}.
  Thus single-mode optical coherence decays at rate Gamma_tot/2 = kappa/2 + gamma_phi,
  so the FWHM linewidth is Gamma_tot = kappa + 2*gamma_phi (and when gamma_phi = 0,
  FWHM = kappa).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import sympy as sp
from flint import arb, ctx

ctx.dps = 80


def arb_mid(x: arb, digits: int = 18) -> float:
    return float(x.mid().str(digits, radius=False))


def build_lindblad_matrix(H: np.ndarray, jumps: list[np.ndarray]) -> np.ndarray:
    d = H.shape[0]
    I = np.eye(d, dtype=np.complex128)
    # Column-stacking vec(A rho B) = (B^T \otimes A) vec(rho)
    L = -1j * (np.kron(I, H) - np.kron(H.T, I))
    for O in jumps:
        OdO = O.conj().T @ O
        L += np.kron(O.conj(), O) - 0.5 * (np.kron(I, OdO) + np.kron(OdO.T, I))
    return L


def solve_steady_state(L: np.ndarray, d: int) -> np.ndarray:
    A = L.copy()
    trace_row = np.zeros(d * d, dtype=np.complex128)
    for k in range(d):
        trace_row[k * d + k] = 1.0
    A[0, :] = trace_row
    b = np.zeros(d * d, dtype=np.complex128)
    b[0] = 1.0
    vec_rho = np.linalg.solve(A, b)
    rho = vec_rho.reshape((d, d), order="F")
    return rho


def kerr_g2_numeric(Delta: float, U: float, kappa: float, gamma_phi: float, F: float, N_cut: int = 6) -> tuple[float, float, float]:
    d = N_cut + 1
    a = np.zeros((d, d), dtype=np.complex128)
    for n in range(1, d):
        a[n - 1, n] = np.sqrt(n)
    ad = a.conj().T
    num = ad @ ad @ a @ a
    n_op = ad @ a
    H = Delta * n_op + 0.5 * U * num + F * (a + ad)
    jumps = [np.sqrt(kappa) * a]
    if gamma_phi > 0:
        jumps.append(np.sqrt(2.0 * gamma_phi) * n_op)
    L = build_lindblad_matrix(H, jumps)
    rho = solve_steady_state(L, d)
    nbar = float(np.real(np.trace(n_op @ rho)))
    n2 = float(np.real(np.trace(num @ rho)))
    g2 = n2 / (nbar * nbar) if nbar > 0 else 1.0
    tr_err = float(abs(np.trace(rho) - 1.0))
    return g2, nbar, tr_err


def symbolic_kerr_and_twomode() -> dict:
    D, U, k, gp, F = sp.symbols("Delta U kappa gamma_phi F", real=True)
    kp = sp.symbols("kp", positive=True)
    gp_p = sp.symbols("gp", nonnegative=True)

    # 1. Exact weak-drive Kerr steady state WITH pure dephasing via full Lindblad truncated to N=2 (3x3 rho -> 9 vars)
    # Using exact hierarchy:
    # d/dt rho_10 = -(i*D + k/2 + gp_p) rho_10 - i*F*(rho_00 - rho_11) -> rho_10 = -i*F / (i*D + k/2 + gp_p) + O(F^3)
    # Wait: check sign of -i[H, rho]: (H rho - rho H)_10 = D*rho_10 + F*(rho_00 - rho_11), times -i => -i*D*rho_10 - i*F*(rho_00 - rho_11)
    # So rho_10 = -i*F / (kp/2 + gp_p + i*D)
    g1 = kp / 2 + gp_p
    rho_10 = -sp.I * F / (g1 + sp.I * D)
    rho_01 = sp.conjugate(rho_10)
    # d/dt rho_11 = -kp*rho_11 - i*F*(rho_01 - rho_10) = 0 => rho_11 = (2*F/kp)*Im(rho_10) -> wait: -i*(rho_01 - rho_10) = -2*Im(rho_10)
    rho_11 = sp.simplify(-sp.I * F * (rho_01 - rho_10) / kp)
    # Check positivity of rho_11:
    # rho_20: (H rho - rho H)_20 = (2*D + U)*rho_20 + sqrt(2)*F*rho_10
    # Dephasing rate of |2><0|: (2-0)^2 = 4 => 4 * gp_p (since D[n]rho = n rho n - 0.5{n^2, rho} gives -(n-m)^2 * 0.5 * 2*gp_p = -gp_p*(n-m)^2!)
    # Decay rate of |2><0|: (2+0)/2 * kp = kp
    g20 = kp + 4 * gp_p
    rho_20 = -sp.I * sp.sqrt(2) * F * rho_10 / (g20 + sp.I * (2 * D + U))
    rho_02 = sp.conjugate(rho_20)
    # rho_21: (H rho - rho H)_21 = (D + U)*rho_21 + sqrt(2)*F*rho_11 - F*rho_20
    # Dephasing rate of |2><1|: (2-1)^2 * gp_p = gp_p! Decay rate: (2+1)/2 * kp = 3*kp/2
    g21 = sp.Rational(3, 2) * kp + gp_p
    rho_21 = -sp.I * F * (sp.sqrt(2) * rho_11 - rho_20) / (g21 + sp.I * (D + U))
    rho_12 = sp.conjugate(rho_21)
    # rho_22: 0 = -2*kp*rho_22 - i*sqrt(2)*F*(rho_12 - rho_21)
    rho_22 = sp.simplify(-sp.I * sp.sqrt(2) * F * (rho_12 - rho_21) / (2 * kp))
    # Compute exact weak-drive g^(2)(0) = 2 * rho_22 / rho_11^2!
    # First substitute explicit real/imag parts by writing D, U real, kp > 0, gp_p >= 0
    g2_deph = sp.simplify(2 * rho_22 / rho_11**2)
    # Exact coherent (gp_p = 0) limit
    g2_coh = sp.factor(sp.simplify(g2_deph.subs(gp_p, 0)))
    g2_coh_expected = (D**2 + kp**2 / 4) / ((D + U / 2) ** 2 + kp**2 / 4)
    g2_coh_res = sp.simplify(g2_coh - g2_coh_expected)

    # Exact resonant (D = 0) pure-dephasing formula:
    g2_res_deph = sp.factor(sp.simplify(g2_deph.subs(D, 0)))
    # High-U limit (U -> infinity) at D = 0 with pure dephasing:
    u_inf = sp.symbols("u_inf", positive=True)
    g2_floor_Uinf = sp.simplify(sp.limit(g2_res_deph.subs(U, u_inf), u_inf, sp.oo))
    # Exact leading U^-2 coefficient: lim_{U->oo} U^2 * g^(2)(0) = (kp + 2*gp_p)*(kp + gp_p)
    g2_asymp_coeff = sp.factor(sp.simplify(sp.limit((u_inf**2) * g2_res_deph.subs(U, u_inf), u_inf, sp.oo)))
    asymp_expected = (kp + 2 * gp_p) * (kp + gp_p)

    # Also check high-U limit at arbitrary detuning D (also 0, independent of D!)
    g2_floor_gen = sp.simplify(sp.limit(g2_deph.subs(U, u_inf), u_inf, sp.oo))

    # Optimal detuning minimizing coherent g2_coh(D):
    dg2_dD = sp.factor(sp.diff(g2_coh_expected, D))
    crit_D = sp.solve(sp.numer(dg2_dD), D)
    Up = sp.symbols("Up", positive=True)
    D_min_root = min(crit_D, key=lambda r: float(g2_coh_expected.subs({U: 1, kp: 1, D: r}).evalf()))
    g2_min_coh = sp.simplify(g2_coh_expected.subs(D, D_min_root).subs(U, Up))

    # Two-mode coupled exciton-cavity weak-drive non-Hermitian (gamma_phi = 0) g^(2)(0):
    # H_2 = Dc a^dag a + Dx b^dag b + G (a^dag b + b^dag a) + (Ux/2) b^dag b^dag b b + F(a + a^dag)
    # Effective Hamiltonian with d_c = Dc - i*k/2, d_x = Dx - i*g/2
    dc, dx, G, Ux = sp.symbols("dc dx G Ux")
    # 1-excitation sector: [[dc, G], [G, dx]] * [c10, c01] = [-F, 0]
    M1 = sp.Matrix([[dc, G], [G, dx]])
    c1 = M1.LUsolve(sp.Matrix([-F, 0]))
    c10, c01 = sp.simplify(c1[0]), sp.simplify(c1[1])
    # 2-excitation basis: |2,0>, |1,1>, |0,2>
    M2 = sp.Matrix(
        [
            [2 * dc, sp.sqrt(2) * G, 0],
            [sp.sqrt(2) * G, dc + dx, sp.sqrt(2) * G],
            [0, sp.sqrt(2) * G, 2 * dx + Ux],
        ]
    )
    c2 = M2.LUsolve(sp.Matrix([-sp.sqrt(2) * F * c10, -F * c01, 0]))
    c20 = sp.simplify(c2[0])
    # Weak-drive g^(2)(0) = 2 * |c20|^2 / |c10|^4 -> ratio A2 = sqrt(2)*c20 / c10^2
    A2 = sp.simplify(sp.sqrt(2) * c20 / (c10**2))
    # Condition for PERFECT destructive interference (unconventional photon blockade, c20 = 0):
    # Numerator of A2 = 0 (linear in Ux!)
    A2_num = sp.numer(sp.together(A2))
    Ux_UPB = sp.simplify(sp.solve(A2_num, Ux)[0])

    # Check exact optimal UPB point at resonant cavity/exciton (Dc = Dx = D_r, k = g = 1, G = 3):
    # Solve Ux_UPB to be purely real => Im(Ux_UPB) = 0!
    Dr, kr, gr, Gr = sp.symbols("Dr kr gr Gr", real=True)
    Ux_UPB_sub = Ux_UPB.subs({dc: Dr - sp.I * kr / 2, dx: Dr - sp.I * gr / 2, G: Gr})

    return {
        "kerr_g2_coherent_formula": str(g2_coh_expected),
        "kerr_g2_coh_residual_zero": str(g2_coh_res),
        "kerr_g2_resonant_deph_formula": str(g2_res_deph),
        "kerr_g2_dephasing_floor_Uinf_D0": str(g2_floor_Uinf),
        "kerr_g2_dephasing_floor_Uinf_gen": str(g2_floor_gen),
        "kerr_g2_dephasing_floor_indep_of_D": sp.simplify(g2_floor_gen - g2_floor_Uinf) == 0,
        "kerr_g2_dephasing_U2_coeff": str(g2_asymp_coeff),
        "dephasing_asymp_exact": sp.simplify(g2_asymp_coeff - asymp_expected) == 0,
        "kerr_D_opt_coherent": str(sp.simplify(D_min_root.subs(U, Up))),
        "kerr_g2_min_coherent": str(g2_min_coh),
        "twomode_A2_formula": str(A2),
        "twomode_Ux_UPB_exact": str(Ux_UPB),
        "kerr_coh_exact_match": g2_coh_res == 0,
        "dephasing_floor_zero_exact": g2_floor_Uinf == 0 and g2_floor_gen == 0,
    }


def main() -> None:
    sym = symbolic_kerr_and_twomode()

    # Exact 80-dps Arb verification of single-mode Kerr g^(2)(0) with dephasing vs full Lindblad matrix solve!
    def kerr_g2_analytic_arb(Delta: arb, U: arb, kappa: arb, gp: arb) -> arb:
        g1 = kappa / arb(2) + gp
        r10 = -1j  # compute via real/imag directly in arb
        # r10 = -i F / (g1 + i D) = F * (-D - i g1) / (g1^2 + D^2)
        denom1 = g1**2 + Delta**2
        r10_re, r10_im = -Delta / denom1, -g1 / denom1
        r11 = -arb(2) * r10_im / kappa
        # r20 = -i sqrt(2) F r10 / (g20 + i d20)
        g20 = kappa + arb(4) * gp
        d20 = arb(2) * Delta + U
        denom20 = g20**2 + d20**2
        # -i * (r10_re + i r10_im) = r10_im - i r10_re
        num20_re, num20_im = arb(2).sqrt() * r10_im, -arb(2).sqrt() * r10_re
        # divide by (g20 + i d20)
        r20_re = (num20_re * g20 + num20_im * d20) / denom20
        r20_im = (num20_im * g20 - num20_re * d20) / denom20
        # r21 = -i F (sqrt(2)*r11 - r20) / (g21 + i d21)
        g21 = arb("1.5") * kappa + gp
        d21 = Delta + U
        denom21 = g21**2 + d21**2
        s_re = arb(2).sqrt() * r11 - r20_re
        s_im = -r20_im
        num21_re, num21_im = s_im, -s_re
        r21_re = (num21_re * g21 + num21_im * d21) / denom21
        r21_im = (num21_im * g21 - num21_re * d21) / denom21
        r22 = -arb(2).sqrt() * r21_im / kappa
        return arb(2) * r22 / (r11**2)

    # Check weak-drive analytic vs full numerical Lindblad (F=1e-4, N_cut=5) across 5 cases
    test_cases = [
        {"name": "coh_res_U1", "Delta": 0.0, "U": 1.0, "kappa": 1.0, "gamma_phi": 0.0},
        {"name": "coh_res_U0p5", "Delta": 0.0, "U": 0.5, "kappa": 1.0, "gamma_phi": 0.0},
        {"name": "coh_det_U1", "Delta": -0.3, "U": 1.0, "kappa": 1.0, "gamma_phi": 0.0},
        {"name": "deph_res_U5_gp0p5", "Delta": 0.0, "U": 5.0, "kappa": 1.0, "gamma_phi": 0.5},
        {"name": "deph_det_U10_gp1", "Delta": -0.4, "U": 10.0, "kappa": 1.0, "gamma_phi": 1.0},
    ]
    lindblad_checks = []
    max_lindblad_err = 0.0
    for tc in test_cases:
        g2_num, nbar, tr_err = kerr_g2_numeric(tc["Delta"], tc["U"], tc["kappa"], tc["gamma_phi"], F=1e-4, N_cut=5)
        g2_ana = arb_mid(kerr_g2_analytic_arb(arb(tc["Delta"]), arb(tc["U"]), arb(tc["kappa"]), arb(tc["gamma_phi"])), 17)
        err = abs(g2_num - g2_ana)
        max_lindblad_err = max(max_lindblad_err, err)
        lindblad_checks.append(
            {
                **tc,
                "g2_analytic": g2_ana,
                "g2_lindblad": g2_num,
                "abs_err": err,
                "nbar": nbar,
                "tr_err": tr_err,
            }
        )

    # Check exact U/kappa thresholds for g^(2)(0) = 0.5 and 0.1 (resonant vs optimal detuning, gamma_phi = 0)
    # Resonant: g2(0) = 1 / (1 + (U/k)^2) => U/k = sqrt(1/g2_t - 1)
    u_thresh_res_05 = (arb(1) / arb("0.5") - arb(1)).sqrt()
    u_thresh_res_01 = (arb(1) / arb("0.1") - arb(1)).sqrt()
    # Optimal detuning: g2_min = (sqrt((u/2)^2+1) - u/2)^2 where u = U/k => u = (1 - g2_t) / sqrt(g2_t)
    def u_opt_for_g2(g2_t: arb) -> arb:
        return (arb(1) - g2_t) / g2_t.sqrt()

    u_thresh_opt_05 = u_opt_for_g2(arb("0.5"))
    u_thresh_opt_01 = u_opt_for_g2(arb("0.1"))

    # Pure dephasing: EXACT finite-U thresholds at Delta = 0 AND large-U asymptotic tail check at U/k = 1000.
    # Asymptotic law (valid only for |U| >> kappa, gamma_phi):
    #   g2(0) ~ (1 + 2*gp/k)*(1 + gp/k) / (U/k)^2
    # At finite U (especially g2(0) = 0.5), the exact quartic-in-U (quadratic in U^2) Lindblad
    # denominator gives strictly larger |U|/kappa than scaling U_0=1 by sqrt((1+2gp/k)(1+gp/k))!
    def solve_deph_u_for_g2(ga_p: arb, g2_target: arb) -> arb:
        lo = arb("0.1")
        hi = arb("100.0")
        while kerr_g2_analytic_arb(arb(0), hi, arb(1), ga_p).mid() > g2_target.mid():
            hi *= arb(2)
        for _ in range(180):
            mid = (lo + hi) / arb(2)
            val = kerr_g2_analytic_arb(arb(0), mid, arb(1), ga_p)
            if val.mid() > g2_target.mid():
                lo = mid
            else:
                hi = mid
            if (hi - lo).mid() < arb("1e-45"):
                break
        return (lo + hi) / arb(2)

    deph_scan = []
    max_deph_thresh_lindblad_err = 0.0
    for gp_val in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]:
        ga_p = arb(str(gp_val))
        g2_u1000 = arb_mid(kerr_g2_analytic_arb(arb(0), arb(1000), arb(1), ga_p), 16)
        g2_asymp_u1000 = arb_mid((arb(1) + arb(2) * ga_p) * (arb(1) + ga_p) / (arb(1000) ** 2), 16)
        asymp_fac = ((arb(1) + arb(2) * ga_p) * (arb(1) + ga_p)).sqrt()
        u05_arb = solve_deph_u_for_g2(ga_p, arb("0.5"))
        u01_arb = solve_deph_u_for_g2(ga_p, arb("0.1"))
        u05_res = arb_mid(abs(kerr_g2_analytic_arb(arb(0), u05_arb, arb(1), ga_p) - arb("0.5")), 12)
        u01_res = arb_mid(abs(kerr_g2_analytic_arb(arb(0), u01_arb, arb(1), ga_p) - arb("0.1")), 12)
        u05_f = arb_mid(u05_arb, 16)
        u01_f = arb_mid(u01_arb, 16)
        g2_u05_num, _, _ = kerr_g2_numeric(0.0, u05_f, 1.0, gp_val, F=1e-4, N_cut=5)
        max_deph_thresh_lindblad_err = max(max_deph_thresh_lindblad_err, abs(g2_u05_num - 0.5))
        deph_scan.append(
            {
                "gp_over_kappa": gp_val,
                "g2_at_U1000": g2_u1000,
                "g2_asymp_U1000": g2_asymp_u1000,
                "asymp_largeU_penalty_factor": arb_mid(asymp_fac, 16),
                "u_0p5_exact_finiteU": u05_f,
                "u_0p5_analytic_res": u05_res,
                "u_0p5_lindblad_check": g2_u05_num,
                "u_0p5_from_asymp_tail": arb_mid(asymp_fac / arb("0.5").sqrt(), 16),
                "u_0p1_exact_finiteU": u01_f,
                "u_0p1_analytic_res": u01_res,
                "u_0p1_from_asymp_tail": arb_mid(asymp_fac / arb("0.1").sqrt(), 16),
            }
        )

    # Optimal-detuning weak-drive g2_min and Delta* at u = |U|/kappa = 1e-3 (gamma_phi = 0):
    u_curr = arb("1e-3")
    g2_curr_res = arb(1) / (arb(1) + u_curr**2)
    g2_curr_opt = (((u_curr / arb(2)) ** 2 + arb(1)).sqrt() - u_curr / arb(2)) ** 2
    D_opt_curr = ((u_curr**2 + arb(4)).sqrt() - u_curr) / arb(4)
    T_ratio_opt_vs_res = arb("0.25") / (D_opt_curr**2 + arb("0.25"))

    # Finite n_bar breakdown curve at U/kappa = 5.0, Delta = 0, gamma_phi = 0, N_cut = 10
    nbar_breakdown = []
    for F_val in [0.01, 0.1, 0.3, 0.5, 0.8, 1.2, 1.6, 2.0, 2.5]:
        g2_v, nbar_v, tr_e = kerr_g2_numeric(0.0, 5.0, 1.0, 0.0, F=F_val, N_cut=10)
        nbar_breakdown.append({"F_over_kappa": F_val, "nbar": nbar_v, "g2_0": g2_v, "tr_err": tr_e})

    # Exact UPB point in two-mode coupled cavity-exciton system (G = 2.0, kappa = 1.0, gamma = 1.0, Dc = Dx = D_r):
    # Find real D_r where Im(Ux_UPB) = 0 (algebraic cubic/quadratic -> solve cleanly via high-precision complex scan/root!)
    def twomode_A2_and_Ux_upb(Dr: float, kr: float, gr: float, Gr: float) -> tuple[complex, complex]:
        dc = Dr - 0.5j * kr
        dx = Dr - 0.5j * gr
        # Numerator of c20 = 0 => linear equation for Ux:
        # From M2 * c2 = [-sqrt(2)*F*c10, -F*c01, 0]:
        c10_n = dx
        c01_n = -Gr
        # Using Cramer's rule at Ux:
        def c20_of_Ux(Ux_val: complex) -> complex:
            M2 = np.array(
                [
                    [2 * dc, np.sqrt(2) * Gr, 0.0],
                    [np.sqrt(2) * Gr, dc + dx, np.sqrt(2) * Gr],
                    [0.0, np.sqrt(2) * Gr, 2 * dx + Ux_val],
                ],
                dtype=np.complex128,
            )
            rhs = np.array([-np.sqrt(2) * c10_n, -c01_n, 0.0], dtype=np.complex128)
            return np.linalg.solve(M2, rhs)[0]

        # Exact linear fraction: A2 = (a + b*Ux) / (c + d*Ux) => solve root via cofactor!
        # Let D0 = 2*dx, then det = (dc+dx)*(2*dc)*(2*dx+Ux) - 2*Gr^2*(2*dx+Ux) - 2*Gr^2*(2*dc)
        # c20 numerator: (2*dx+Ux)*[-sqrt(2)*c10_n*(dc+dx) + sqrt(2)*Gr*c01_n] + 2*sqrt(2)*Gr^2*c10_n
        alpha = -np.sqrt(2) * c10_n * (dc + dx) + np.sqrt(2) * Gr * c01_n
        beta_c = 2 * np.sqrt(2) * (Gr**2) * c10_n
        Ux_opt = -(2 * dx + beta_c / alpha)
        A2_val = np.sqrt(2) * c20_of_Ux(0.0) * (dc * dx - Gr**2) / (c10_n**2)
        return A2_val, Ux_opt

    # Find UPB root for G=2.0, k=1.0, g=1.0 near D_r in [0.1, 3.0] via bisection on Im(Ux_opt)
    def find_upb_root(Gr: float, kr: float, gr: float, lo: float, hi: float) -> dict:
        flo = twomode_A2_and_Ux_upb(lo, kr, gr, Gr)[1].imag
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            fm = twomode_A2_and_Ux_upb(mid, kr, gr, Gr)[1].imag
            if (flo > 0) == (fm > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        Dr_star = 0.5 * (lo + hi)
        _, Ux_star = twomode_A2_and_Ux_upb(Dr_star, kr, gr, Gr)
        # Verify exact g2(0) at (Dr_star, Ux_star.real)
        dc = Dr_star - 0.5j * kr
        dx = Dr_star - 0.5j * gr
        M1 = np.array([[dc, Gr], [Gr, dx]], dtype=np.complex128)
        c10, c01 = np.linalg.solve(M1, np.array([-1.0, 0.0], dtype=np.complex128))
        M2 = np.array(
            [
                [2 * dc, np.sqrt(2) * Gr, 0.0],
                [np.sqrt(2) * Gr, dc + dx, np.sqrt(2) * Gr],
                [0.0, np.sqrt(2) * Gr, 2 * dx + Ux_star.real],
            ],
            dtype=np.complex128,
        )
        c20 = np.linalg.solve(M2, np.array([-np.sqrt(2) * c10, -c01, 0.0], dtype=np.complex128))[0]
        g2_upb = float(2.0 * abs(c20) ** 2 / abs(c10) ** 4)
        # Measure FWHM detuning width where g2(Dr) < 0.5
        def g2_at_Dr(Dr_v: float) -> float:
            dcv = Dr_v - 0.5j * kr
            dxv = Dr_v - 0.5j * gr
            c1v = np.linalg.solve(np.array([[dcv, Gr], [Gr, dxv]]), np.array([-1.0, 0.0]))
            M2v = np.array(
                [
                    [2 * dcv, np.sqrt(2) * Gr, 0.0],
                    [np.sqrt(2) * Gr, dcv + dxv, np.sqrt(2) * Gr],
                    [0.0, np.sqrt(2) * Gr, 2 * dxv + Ux_star.real],
                ]
            )
            c2v = np.linalg.solve(M2v, np.array([-np.sqrt(2) * c1v[0], -c1v[1], 0.0]))[0]
            return float(2.0 * abs(c2v) ** 2 / abs(c1v[0]) ** 4)

        step = 1e-3
        wl = 0.0
        while wl < 2.0 and g2_at_Dr(Dr_star - wl) < 0.5:
            wl += step
        wr = 0.0
        while wr < 2.0 and g2_at_Dr(Dr_star + wr) < 0.5:
            wr += step
        return {
            "G": Gr,
            "kappa": kr,
            "gamma": gr,
            "Delta_UPB": Dr_star,
            "Ux_UPB": float(Ux_star.real),
            "Ux_UPB_imag_res": float(abs(Ux_star.imag)),
            "g2_at_UPB": g2_upb,
            "width_g2_lt_0p5": wl + wr,
            "g2_at_LP_resonance_Dr_minus_G": g2_at_Dr(-Gr),
        }

    # Check sign of Im(Ux_opt) on a coarse scan for G=2.0, k=1.0, g=1.0
    upb_case = None
    grid_vals = [0.05 + 0.05 * i for i in range(60)]
    ims = [twomode_A2_and_Ux_upb(d_v, 1.0, 1.0, 2.0)[1].imag for d_v in grid_vals]
    for i in range(len(grid_vals) - 1):
        if ims[i] * ims[i + 1] <= 0:
            upb_case = find_upb_root(2.0, 1.0, 1.0, grid_vals[i], grid_vals[i + 1])
            break
    if upb_case is None:
        # Try negative detuning
        grid_vals = [-0.05 - 0.05 * i for i in range(60)]
        ims = [twomode_A2_and_Ux_upb(d_v, 1.0, 1.0, 2.0)[1].imag for d_v in grid_vals]
        for i in range(len(grid_vals) - 1):
            if ims[i] * ims[i + 1] <= 0:
                upb_case = find_upb_root(2.0, 1.0, 1.0, grid_vals[i + 1], grid_vals[i])
                break

    # Delteil et al. 2019 (arXiv:1805.04020v2) GaAs fiber-cavity benchmark — exact weak-drive PULSED Kerr model.
    # Sign convention: Delteil defines Delta_Delteil = hbar*omega_L0 - E_LP (red detuning is negative).
    # In our rotating-frame Hamiltonian H = Delta_rot a^dag a + (U/2) a^dag^2 a^2 + F(t)(a + a^dag),
    # Delta_rot = E_LP - hbar*omega_L0 = -Delta_Delteil, so red detuning corresponds to Delta_rot > 0 for U > 0.
    # Integrated pulsed HBT correlation (Methods):
    #   dc1/dt = -i*(Delta_rot - i*Gamma_p/2)/hbar * c1 - i*F(t)
    #   dc2/dt = -i*(2*Delta_rot + U - i*Gamma_p)/hbar * c2 - i*sqrt(2)*F(t)*c1
    #   delta_c2(t) = sqrt(2)*c2(t) - c1(t)^2  (identically 0 for U = 0!)
    #   g2_int[0] = 1 + [(2*hbar/Gamma_p) int |delta_c2|^2 dt + 4 Re int conj(c1) delta_c2 I_tail dt] / (int |c1|^2 dt)^2
    #   where I_tail(t) = int_t^inf conj(c1(s)) exp(-i*d_tilde*(s-t)) ds.
    h_J_s = arb("6.62607015e-34")
    e_C = arb("1.602176634e-19")
    hbar_ueV_ps = arb_mid((h_J_s / (arb(2) * arb.pi() * e_C)) * arb("1e18"), 16)

    def g2_cw_delteil(d_delteil_ueV: float, U_ueV: float, Gam_ueV: float) -> float:
        d_rot = -d_delteil_ueV
        return float((d_rot**2 + 0.25 * Gam_ueV**2) / ((d_rot + 0.5 * U_ueV) ** 2 + 0.25 * Gam_ueV**2))

    def g2_pulsed_delteil(d_delteil_ueV: float, U_ueV: float, Gam_ueV: float, tau_L_fwhm_ps: float, nt: int = 2001) -> float:
        d_rot = -d_delteil_ueV
        sigma_t = tau_L_fwhm_ps / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        tau_p = hbar_ueV_ps / Gam_ueV
        T = max(6.5 * sigma_t, 9.0 * tau_p)
        t = np.linspace(-T, T, nt)
        dt = float(t[1] - t[0])
        d_tilde = (d_rot - 0.5j * Gam_ueV) / hbar_ueV_ps
        d2_tilde = (2.0 * d_rot + U_ueV - 1.0j * Gam_ueV) / hbar_ueV_ps
        inv_4sig2 = 1.0 / (4.0 * sigma_t**2)
        c1 = np.zeros(nt, dtype=np.complex128)
        c2 = np.zeros(nt, dtype=np.complex128)
        for k in range(nt - 1):
            tk = float(t[k])
            s1, s2 = c1[k], c2[k]
            f1 = np.exp(-(tk * tk) * inv_4sig2)
            k1_1 = -1j * d_tilde * s1 - 1j * f1
            k1_2 = -1j * d2_tilde * s2 - 1j * np.sqrt(2.0) * f1 * s1
            tm = tk + 0.5 * dt
            fm = np.exp(-(tm * tm) * inv_4sig2)
            m1_1, m1_2 = s1 + 0.5 * dt * k1_1, s2 + 0.5 * dt * k1_2
            k2_1 = -1j * d_tilde * m1_1 - 1j * fm
            k2_2 = -1j * d2_tilde * m1_2 - 1j * np.sqrt(2.0) * fm * m1_1
            m2_1, m2_2 = s1 + 0.5 * dt * k2_1, s2 + 0.5 * dt * k2_2
            k3_1 = -1j * d_tilde * m2_1 - 1j * fm
            k3_2 = -1j * d2_tilde * m2_2 - 1j * np.sqrt(2.0) * fm * m2_1
            tn = tk + dt
            fn = np.exp(-(tn * tn) * inv_4sig2)
            e1_s, e2_s = s1 + dt * k3_1, s2 + dt * k3_2
            k4_1 = -1j * d_tilde * e1_s - 1j * fn
            k4_2 = -1j * d2_tilde * e2_s - 1j * np.sqrt(2.0) * fn * e1_s
            c1[k + 1] = s1 + (dt / 6.0) * (k1_1 + 2.0 * k2_1 + 2.0 * k3_1 + k4_1)
            c2[k + 1] = s2 + (dt / 6.0) * (k1_2 + 2.0 * k2_2 + 2.0 * k3_2 + k4_2)
        dc2 = np.sqrt(2.0) * c2 - c1**2
        norm1 = float(np.trapezoid(np.abs(c1) ** 2, t))
        e1 = np.exp(-1j * d_tilde * dt)
        lam = -1j * d_tilde
        phi0 = (e1 - 1.0) / lam
        phi1 = (e1 * (lam * dt - 1.0) + 1.0) / (lam * lam * dt)
        I_tail = np.zeros(nt, dtype=np.complex128)
        for k in range(nt - 2, -1, -1):
            a_v = np.conj(c1[k])
            b_v = np.conj(c1[k + 1])
            I_tail[k] = e1 * I_tail[k + 1] + a_v * phi0 + (b_v - a_v) * phi1
        term_bb = (2.0 * hbar_ueV_ps / Gam_ueV) * float(np.trapezoid(np.abs(dc2) ** 2, t))
        term_ab = 4.0 * float(np.real(np.trapezoid(np.conj(c1) * dc2 * I_tail, t)))
        return float(1.0 + (term_bb + term_ab) / (norm1 * norm1))

    def g2_pulsed_delteil_2d_check(d_delteil_ueV: float, U_ueV: float, Gam_ueV: float, tau_L_fwhm_ps: float, nt: int = 321) -> float:
        d_rot = -d_delteil_ueV
        sigma_t = tau_L_fwhm_ps / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        tau_p = hbar_ueV_ps / Gam_ueV
        T = max(6.0 * sigma_t, 8.0 * tau_p)
        t = np.linspace(-T, T, nt)
        dt = float(t[1] - t[0])
        d_tilde = (d_rot - 0.5j * Gam_ueV) / hbar_ueV_ps
        d2_tilde = (2.0 * d_rot + U_ueV - 1.0j * Gam_ueV) / hbar_ueV_ps
        inv_4sig2 = 1.0 / (4.0 * sigma_t**2)
        c1 = np.zeros(nt, dtype=np.complex128)
        c2 = np.zeros(nt, dtype=np.complex128)
        for k in range(nt - 1):
            tk = float(t[k])
            s1, s2 = c1[k], c2[k]
            f1 = np.exp(-(tk * tk) * inv_4sig2)
            k1_1 = -1j * d_tilde * s1 - 1j * f1
            k1_2 = -1j * d2_tilde * s2 - 1j * np.sqrt(2.0) * f1 * s1
            tm = tk + 0.5 * dt
            fm = np.exp(-(tm * tm) * inv_4sig2)
            m1_1, m1_2 = s1 + 0.5 * dt * k1_1, s2 + 0.5 * dt * k1_2
            k2_1 = -1j * d_tilde * m1_1 - 1j * fm
            k2_2 = -1j * d2_tilde * m1_2 - 1j * np.sqrt(2.0) * fm * m1_1
            m2_1, m2_2 = s1 + 0.5 * dt * k2_1, s2 + 0.5 * dt * k2_2
            k3_1 = -1j * d_tilde * m2_1 - 1j * fm
            k3_2 = -1j * d2_tilde * m2_2 - 1j * np.sqrt(2.0) * fm * m2_1
            tn = tk + dt
            fn = np.exp(-(tn * tn) * inv_4sig2)
            e1_s, e2_s = s1 + dt * k3_1, s2 + dt * k3_2
            k4_1 = -1j * d_tilde * e1_s - 1j * fn
            k4_2 = -1j * d2_tilde * e2_s - 1j * np.sqrt(2.0) * fn * e1_s
            c1[k + 1] = s1 + (dt / 6.0) * (k1_1 + 2.0 * k2_1 + 2.0 * k3_1 + k4_1)
            c2[k + 1] = s2 + (dt / 6.0) * (k1_2 + 2.0 * k2_2 + 2.0 * k3_2 + k4_2)
        dc2 = np.sqrt(2.0) * c2 - c1**2
        dt_mat = t[None, :] - t[:, None]
        mask = (dt_mat >= 0).astype(float)
        np.fill_diagonal(mask, 0.5)
        prop = np.where(dt_mat >= 0, np.exp(-1j * d_tilde * np.maximum(dt_mat, 0.0)), 0.0)
        G2 = np.abs(c1[:, None] * c1[None, :] + dc2[:, None] * prop) ** 2
        num_2d = 2.0 * float(np.sum(G2 * mask)) * dt * dt
        den_2d = float(np.trapezoid(np.abs(c1) ** 2, t)) ** 2
        return num_2d / den_2d

    Gam_11ps = hbar_ueV_ps / 11.0  # 59.8375 ueV from reported tau_LP = hbar / Gamma_p approx 11 ps
    Gam_hom_0p6 = 0.4 * 28.0 + 0.6 * 40.0  # 35.2 ueV homogeneous weighted linewidth at |c_x|^2 = 0.6
    tau_L_3tauLP = 33.0  # p. 4: pulse width tau_L approx 3 * tau_LP
    tau_L_TL_20ueV = float(4.0 * np.log(2.0) * hbar_ueV_ps / 20.0)  # 91.246 ps transform-limited Gaussian 20 ueV FWHM
    tau_L_hom_3tau = 3.0 * hbar_ueV_ps / Gam_hom_0p6

    sanity_u0 = g2_pulsed_delteil(-0.75 * Gam_11ps, 0.0, Gam_11ps, tau_L_3tauLP)
    g2_check_33 = g2_pulsed_delteil(-0.75 * Gam_11ps, 13.0, Gam_11ps, tau_L_3tauLP)
    g2_check_33_2d = g2_pulsed_delteil_2d_check(-0.75 * Gam_11ps, 13.0, Gam_11ps, tau_L_3tauLP)
    det_fracs = [-1.0, -0.75, -0.5, 0.0, 0.5]

    scan_11ps_33ps = []
    scan_11ps_91ps = []
    scan_hom35p2_3tau = []
    for frac in det_fracs:
        scan_11ps_33ps.append({
            "Delta_over_Gamma_p": frac,
            "g2_cw_U13": g2_cw_delteil(frac * Gam_11ps, 13.0, Gam_11ps),
            "g2_pulsed_U7": g2_pulsed_delteil(frac * Gam_11ps, 7.0, Gam_11ps, tau_L_3tauLP),
            "g2_pulsed_U13": g2_pulsed_delteil(frac * Gam_11ps, 13.0, Gam_11ps, tau_L_3tauLP),
            "g2_pulsed_U19": g2_pulsed_delteil(frac * Gam_11ps, 19.0, Gam_11ps, tau_L_3tauLP),
        })
        scan_11ps_91ps.append({
            "Delta_over_Gamma_p": frac,
            "g2_pulsed_U7": g2_pulsed_delteil(frac * Gam_11ps, 7.0, Gam_11ps, tau_L_TL_20ueV),
            "g2_pulsed_U13": g2_pulsed_delteil(frac * Gam_11ps, 13.0, Gam_11ps, tau_L_TL_20ueV),
            "g2_pulsed_U19": g2_pulsed_delteil(frac * Gam_11ps, 19.0, Gam_11ps, tau_L_TL_20ueV),
        })
        scan_hom35p2_3tau.append({
            "Delta_over_Gamma_p": frac,
            "g2_cw_U13": g2_cw_delteil(frac * Gam_hom_0p6, 13.0, Gam_hom_0p6),
            "g2_pulsed_U13": g2_pulsed_delteil(frac * Gam_hom_0p6, 13.0, Gam_hom_0p6, tau_L_hom_3tau),
        })
    g2_91_m0p75_u13 = scan_11ps_91ps[1]["g2_pulsed_U13"]

    out = {
        "schema": "pc-1570-t2/1",
        "symbolic": sym,
        "arb_precision_dps": 80,
        "max_lindblad_analytic_err": max_lindblad_err,
        "max_deph_thresh_lindblad_err": max_deph_thresh_lindblad_err,
        "lindblad_checks": lindblad_checks,
        "thresholds": {
            "U_over_kappa_res_g2_0p5": arb_mid(u_thresh_res_05, 16),
            "U_over_kappa_res_g2_0p1": arb_mid(u_thresh_res_01, 16),
            "U_over_kappa_opt_g2_0p5": arb_mid(u_thresh_opt_05, 16),
            "U_over_kappa_opt_g2_0p1": arb_mid(u_thresh_opt_01, 16),
            "current_Cu2O_U_over_gamma_ohadi2026": 1e-3,
            "gap_to_resonant_g2_0p5_threshold": 1.0 / 1e-3,
            "gap_to_optimal_det_g2_0p5_threshold": arb_mid(u_thresh_opt_05 / u_curr, 16),
            "g2_at_U_over_kappa_1e-3_coh": arb_mid(g2_curr_res, 17),
            "g2_at_U_over_kappa_1e-3_opt_coh": arb_mid(g2_curr_opt, 17),
            "D_opt_over_kappa_at_U_1e-3": arb_mid(D_opt_curr, 16),
            "single_photon_T_ratio_opt_vs_res_at_U_1e-3": arb_mid(T_ratio_opt_vs_res, 16),
        },
        "dephasing_scan": deph_scan,
        "nbar_breakdown_U5": nbar_breakdown,
        "upb_discriminator": upb_case,
        "delteil2019_pulsed_benchmark": {
            "hbar_ueV_ps": hbar_ueV_ps,
            "U_LP_ueV": 13.0,
            "U_LP_unc_ueV": 6.0,
            "kappa_ueV": 28.0,
            "gamma_x_ueV": 40.0,
            "exciton_content_cx2": 0.6,
            "tau_LP_reported_ps": 11.0,
            "Gamma_p_from_11ps_ueV": Gam_11ps,
            "Gamma_p_hom_0p6_ueV": Gam_hom_0p6,
            "monochromator_bw_ueV": 20.0,
            "tau_L_3tauLP_ps": tau_L_3tauLP,
            "tau_L_TL_gaussian_20ueV_ps": tau_L_TL_20ueV,
            "tau_L_hom_3tauLP_ps": tau_L_hom_3tau,
            "Delta_exp_over_Gamma_p": -0.75,
            "g2_measured_delteil_m0p75": 0.95,
            "g2_measured_unc": 0.02,
            "g2_measured_zero_det_qualitative": "above unity (thermal localized-exciton bath, Fig. 3b)",
            "sanity_U0_g2": sanity_u0,
            "sanity_U0_err": abs(sanity_u0 - 1.0),
            "direct_2d_check_m0p75_33ps": g2_check_33_2d,
            "direct_2d_cross_err": abs(g2_check_33 - g2_check_33_2d),
            "scan_Gam11ps_tauL33ps": scan_11ps_33ps,
            "scan_Gam11ps_tauL91p25ps": scan_11ps_91ps,
            "scan_Gam35p2_3tauLP": scan_hom35p2_3tau,
            "retracted_rev0_note": "Retracted Rev-0 zero-detuning CW evaluation with added 20 ueV cavity width (1/(1+(13/54)^2)=0.9452): arXiv:1805.04020v2 measures at Delta=-0.75*Gamma_p under pulsed excitation (monochromator sets laser pulse width, not cavity linewidth) and reports >1 at Delta=0.",
            "note": "Exact weak-drive pulsed single-mode Kerr model reproduces red-detuned antibunching and blue-detuned bunching (Delteil Fig. 3a). At Delta=-0.75*Gamma_p with Gamma_p=hbar/11ps=59.84 ueV and U_LP=13+/-6 ueV, tau_L=3*tau_LP=33.0 ps gives 0.8833 and transform-limited 20 ueV Gaussian (91.25 ps) gives 0.9621; at Delta=0 pure Kerr yields <1, confirming an external thermal localized-exciton bath is required for the measured bunching >1.",
        },
        "cpp_reference": {
            "Delta": -0.4,
            "U": 10.0,
            "kappa": 1.0,
            "gamma_phi": 1.0,
            "g2_analytic": lindblad_checks[4]["g2_analytic"],
            "g2_coh_U5_F0p8_nbar": nbar_breakdown[4]["nbar"],
            "g2_coh_U5_F0p8_g2": nbar_breakdown[4]["g2_0"],
            "delteil_pulsed_m0p75_33ps_U13": g2_check_33,
            "delteil_pulsed_m0p75_91ps_U13": g2_91_m0p75_u13,
            "deph_u05_gp0p5": deph_scan[3]["u_0p5_exact_finiteU"],
            "deph_u05_gp1p0": deph_scan[4]["u_0p5_exact_finiteU"],
            "deph_u05_gp2p0": deph_scan[5]["u_0p5_exact_finiteU"],
        },
    }
    Path("data/results_t2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"T2 DONE | max_lindblad_err={max_lindblad_err:.3e} | deph_u05(0.5,1,2)="
        f"{deph_scan[3]['u_0p5_exact_finiteU']:.4f},{deph_scan[4]['u_0p5_exact_finiteU']:.4f},{deph_scan[5]['u_0p5_exact_finiteU']:.4f} "
        f"(num_err={max_deph_thresh_lindblad_err:.2e}) | g2_opt(1e-3)={out['thresholds']['g2_at_U_over_kappa_1e-3_opt_coh']:.9f} | "
        f"UPB={upb_case['Ux_UPB'] if upb_case else None:.4f} | Delteil(-0.75G): 33ps={g2_check_33:.4f} 91ps={g2_91_m0p75_u13:.4f}"
    )


if __name__ == "__main__":
    main()
