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

    # Pure dephasing asymptotic check at U/k = 1000:
    # Exact large-U law: g2(0) ~ (1 + 2*gp/k)*(1 + gp/k) / (U/k)^2
    deph_scan = []
    for gp_val in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]:
        ga_p = arb(str(gp_val))
        g2_u1000 = arb_mid(kerr_g2_analytic_arb(arb(0), arb(1000), arb(1), ga_p), 16)
        g2_asymp_u1000 = arb_mid((arb(1) + arb(2) * ga_p) * (arb(1) + ga_p) / (arb(1000) ** 2), 16)
        penalty_fac = arb_mid(((arb(1) + arb(2) * ga_p) * (arb(1) + ga_p)).sqrt(), 16)
        deph_scan.append(
            {
                "gp_over_kappa": gp_val,
                "g2_at_U1000": g2_u1000,
                "g2_asymp_U1000": g2_asymp_u1000,
                "u_threshold_penalty_factor": penalty_fac,
            }
        )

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

    # Delteil et al. 2019 (arXiv:1805.04020) GaAs benchmark:
    # ER = 3.5 meV, kappa = 28 ueV, gamma_x = 40 ueV, at zero detuning Gamma_LP = (28+40)/2 = 34 ueV
    # Exact Kerr resonant formula for H = (U/2) a^dag^2 a^2: g2(0) = 1 / (1 + (U/Gamma)^2)
    U_del = arb("13")
    Gam_del = arb("34")
    g2_delteil_coh = arb(1) / (arb(1) + (U_del / Gam_del) ** 2)
    U_over_G_del = arb("13") / arb("34")
    g2_delteil_20uev_filter = arb(1) / (arb(1) + (U_del / arb("54")) ** 2)

    out = {
        "schema": "pc-1570-t2/1",
        "symbolic": sym,
        "arb_precision_dps": 80,
        "max_lindblad_analytic_err": max_lindblad_err,
        "lindblad_checks": lindblad_checks,
        "thresholds": {
            "U_over_kappa_res_g2_0p5": arb_mid(u_thresh_res_05, 16),
            "U_over_kappa_res_g2_0p1": arb_mid(u_thresh_res_01, 16),
            "U_over_kappa_opt_g2_0p5": arb_mid(u_thresh_opt_05, 16),
            "U_over_kappa_opt_g2_0p1": arb_mid(u_thresh_opt_01, 16),
            "current_Cu2O_U_over_gamma_ohadi2026": 1e-3,
            "gap_to_resonant_g2_0p5_threshold": 1.0 / 1e-3,
            "g2_at_U_over_kappa_1e-3_coh": arb_mid(arb(1) / (arb(1) + arb("1e-3") ** 2), 17),
        },
        "dephasing_scan": deph_scan,
        "nbar_breakdown_U5": nbar_breakdown,
        "upb_discriminator": upb_case,
        "delteil2019_benchmark": {
            "U_LP_ueV": 13.0,
            "U_LP_unc_ueV": 6.0,
            "kappa_ueV": 28.0,
            "gamma_x_ueV": 40.0,
            "Gamma_LP_zero_det_ueV": 34.0,
            "g2_measured_delteil": 0.95,
            "g2_measured_unc": 0.02,
            "g2_kerr_ideal_34ueV": arb_mid(g2_delteil_coh, 16),
            "g2_kerr_broadened_54ueV": arb_mid(g2_delteil_20uev_filter, 16),
            "U_over_Gamma_LP_34ueV": arb_mid(U_over_G_del, 16),
            "note": "With the exact H=(U/2)a^dag^2 a^2 resonant Kerr formula 1/(1+(U/Gamma)^2), Gamma_LP=34 ueV yields 0.8725 and broadened 54 ueV (with 20 ueV filter) yields 0.9452, closely matching Delteil et al.'s measured g^(2)(0)=0.95+/-0.02.",
        },
        "cpp_reference": {
            "Delta": -0.4,
            "U": 10.0,
            "kappa": 1.0,
            "gamma_phi": 1.0,
            "g2_analytic": lindblad_checks[4]["g2_analytic"],
            "g2_coh_U5_F0p8_nbar": nbar_breakdown[4]["nbar"],
            "g2_coh_U5_F0p8_g2": nbar_breakdown[4]["g2_0"],
        },
    }
    Path("data/results_t2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T2 DONE | max_lindblad_err={max_lindblad_err:.3e} | UPB={upb_case['Ux_UPB'] if upb_case else None:.4f} g2={upb_case['g2_at_UPB'] if upb_case else None:.2e} | U/k(0.5)={out['thresholds']['U_over_kappa_res_g2_0p5']:.4f}")


if __name__ == "__main__":
    main()
