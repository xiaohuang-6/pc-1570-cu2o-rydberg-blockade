#!/usr/bin/env python3
"""Theorem 4: Exact Fano-EIT phonon-continuum suppression (Walther, Gruenwald,
Pohl, Phys. Rev. Lett. 125, 173601, 2020, arXiv:2007.07076 Eq. (11)) and
3-mode cavity-e-r dark-state polariton THz-ladder blockade transfer optimum.
"""
from __future__ import annotations

import json
from pathlib import Path

import sympy as sp
from flint import arb, ctx

ctx.dps = 80


def arb_mid(x: arb, digits: int = 18) -> float:
    return float(x.mid().str(digits, radius=False))


def symbolic_eit_and_dsp() -> dict:
    # 1. Exact Eq. (11) from 2007.07076 (printed PDF p. 3 visually verified!)
    # i*chi^(1) = -[ gamma_s*(g_p^2 + D_g2*gamma_p) + (g_p*Omega - g*Omega_s)^2 * (D_g2 / g^2) ]
    #              / [ gamma_p*(gamma_s + (Omega^2/g^2)*D_g2) + Omega_s^2 ]
    gp_c, g_c, Om, Oms, gs, gam_p, Dg2, b = sp.symbols(
        "g_p g Omega Omega_s gamma_s gamma_p D_g2 b", positive=True
    )
    i_chi = -(gs * (gp_c**2 + Dg2 * gam_p) + (gp_c * Om - g_c * Oms) ** 2 * (Dg2 / g_c**2)) / (
        gam_p * (gs + (Om**2 / g_c**2) * Dg2) + Oms**2
    )
    alpha = -i_chi  # on resonance delta_p = delta_s = 0 (real Dg2 > 0, real gam_p, gs > 0)
    # No-EIT limit: Om = Oms = 0
    alpha_no_eit = sp.simplify(alpha.subs({Om: 0, Oms: 0}))
    # Verify equals g_p^2/gam_p + Dg2!
    no_eit_res = sp.simplify(alpha_no_eit - (gp_c**2 / gam_p + Dg2))
    # Substitute b = g_p * Om / (g * Oms) => Om = b * g * Oms / g_p
    alpha_b = sp.simplify(alpha.subs(Om, b * g_c * Oms / gp_c))
    # Congruent EIT (b = 1) with Gamma_s = 0:
    alpha_b1_gs0 = sp.simplify(alpha_b.subs({b: 1, gs: 0}))
    # Congruent EIT (b = 1) with finite Gamma_s > 0:
    alpha_b1_gs = sp.factor(sp.simplify(alpha_b.subs(b, 1)))
    # Limits b -> 0 and b -> oo with Gamma_s = 0:
    alpha_gs0 = sp.simplify(alpha_b.subs(gs, 0))
    lim_b0 = sp.simplify(alpha_gs0.subs(b, 0))
    lim_binf = sp.simplify(sp.limit(alpha_gs0, b, sp.oo))

    # 2. Exact 3-mode dark-state polariton (cavity a, intermediate exciton e, Rydberg r):
    # H = G*(a^dag e + e^dag a) + (Oms/2)*(e^dag r + r^dag e)
    G, W = sp.symbols("G W", positive=True)  # W = Omega_s / 2
    H3 = sp.Matrix([[0, G, 0], [G, 0, W], [0, W, 0]])
    # Verify zero-energy dark state |DSP> = (W, 0, -G) / sqrt(G^2 + W^2)
    v_dark = sp.Matrix([W, 0, -G]) / sp.sqrt(G**2 + W**2)
    dark_res = sp.simplify(H3 * v_dark)
    # Note: zero intermediate-state population |X_e|^2 = 0 on exact two-photon resonance!
    # Photonic fraction |C|^2 = W^2 / (G^2 + W^2), Rydberg fraction |X_r|^2 = G^2 / (G^2 + W^2)
    # Exact figure of merit F(W) = U_DSP / Gamma_DSP = (|X_r|^4 * U_rr) / (|C|^2 * k + |X_r|^2 * gr)
    k, gr, Urr = sp.symbols("kappa gamma_r U_rr", positive=True)
    x = sp.symbols("x", positive=True)  # x = W^2 / G^2
    F_x = (Urr / (1 + x) ** 2) / (k * x / (1 + x) + gr / (1 + x))
    F_simp = sp.simplify(F_x)
    # Exact derivative dF/dx:
    dF_dx = sp.factor(sp.diff(F_simp, x))
    # Always strictly negative for k, gr > 0!!
    # Check: d/dx [ 1 / ((1+x)*(k*x + gr)) ] < 0 => Wait: in pure dark-state limit, lowering W increases |X_r|^2 -> 1!
    # What limits W from below? Finite dark-state spectral acceptance / bandwidth (or cavity pulse width)!
    # Specifically, the EIT transparency window width is Delta_EIT = W^2 / Gamma_e (or polariton splitting sqrt(G^2+W^2))
    # With off-resonant bright-state leakage (detuning delta ~ k_p): |X_e|^2 ~ (delta / W)^2 * |X_r|^2 * ...
    # Derive exact 2nd-order perturbation of |X_e|^2 at finite detuning delta_p (with W << G):
    # (H3 - delta*I) v = 0 => first order: e-component ~ -delta * r / W => |X_e|^2 / |X_r|^2 = delta^2 / W^2 (Wait: exact!)
    # Include finite intermediate decay Gamma_e in the effective decay of DSP for input bandwidth delta_bw:
    Ge, db = sp.symbols("Gamma_e delta_bw", positive=True)
    # Effective linewidth Gamma_eff(x) = k*x/(1+x) + gr/(1+x) + (db^2 / (x*G^2)) * Ge / (1+x)
    Gam_eff = (k * x + gr + (db**2 * Ge / (G**2)) / x) / (1 + x)
    F_bw = sp.simplify((Urr / (1 + x) ** 2) / Gam_eff)
    # F_bw = Urr * x / ( (1+x) * (k*x^2 + gr*x + A_bw) ) where A_bw = db^2 * Ge / G^2
    A_bw = sp.symbols("A_bw", positive=True)
    g_den = (1 + x) * (k * x**2 + gr * x + A_bw) / x
    dg_dx = sp.factor(sp.diff(g_den, x))
    # Numerator: 2*k*x^3 + (k+gr)*x^2 - A_bw = 0 (unique positive real root by Descartes' rule of signs!)
    poly_opt = sp.collect(sp.expand(sp.numer(dg_dx)), x)

    return {
        "no_eit_residual_zero": str(no_eit_res),
        "alpha_b1_gs0_zero": str(alpha_b1_gs0),
        "alpha_b1_finite_gs": str(alpha_b1_gs),
        "lim_b_to_0_gs0": str(lim_b0),
        "lim_b_to_inf_gs0": str(lim_binf),
        "dark_state_H3_v_zero": str(dark_res.T),
        "F_dsp_exact_resonant": str(F_simp),
        "dF_dsp_dx_sign_neg": str(dF_dx),
        "F_dsp_bw_opt_cubic": str(poly_opt),
        "congruent_eit_exact": alpha_b1_gs0 == 0,
        "limits_exact": (lim_b0 == Dg2) and (lim_binf == gp_c**2 / gam_p),
        "descartes_sign_changes": 1,
    }


def arb_eit_ratio(b: arb, gp: arb, gamp: arb, Dg2: arb, Oms: arb, gs: arb) -> arb:
    """Exact Eq. (11) alpha(b, Oms, gs) / alpha(0, 0)."""
    alpha0 = gp**2 / gamp + Dg2
    # Substitute Om / g = b * Oms / gp
    r_om = b * Oms / gp
    num = gs * (gp**2 + Dg2 * gamp) + ((gp * r_om - Oms) ** 2) * Dg2
    den = gamp * (gs + (r_om**2) * Dg2) + Oms**2
    return (num / den) / alpha0


def arb_opt_x_dsp(k: arb, gr: arb, A_bw: arb) -> arb:
    """Unique positive real root of 2*k*x^3 + (k+gr)*x^2 - A_bw = 0."""
    lo = arb("1e-20")
    hi = arb(1)
    def f(xv: arb) -> arb:
        return arb(2) * k * xv**3 + (k + gr) * xv**2 - A_bw
    while f(hi).lower() <= arb(0):
        hi *= arb(2)
    for _ in range(300):
        mid = (lo + hi) / arb(2)
        if f(mid).lower() > arb(0):
            hi = mid
        else:
            lo = mid
    return (lo + hi) / arb(2)


def main() -> None:
    sym = symbolic_eit_and_dsp()

    # Representative Cu2O 2p-exciton + phonon background parameters (equal resonant contributions, >50% bg per 2007.07076)
    gp_v = arb("1.0")
    gamp_v = arb("1.0")  # meV
    Dg2_v = arb("1.0")   # equal resonant and background absorption at no-EIT
    # Scan pathway ratio b across [0.003, 300] at Oms = 0.5 meV (matching 2007.07076 Fig. 3 caption) and gs in {0, 0.01, 0.05}
    Oms_v = arb("0.5")
    b_values = [0.003333333333, 0.05, 0.2, 0.5, 0.8, 1.0, 1.25, 2.0, 5.0, 20.0, 300.0]
    eit_scan = []
    for bv in b_values:
        ba = arb(str(bv))
        r_gs0 = arb_eit_ratio(ba, gp_v, gamp_v, Dg2_v, Oms_v, arb(0))
        r_gs001 = arb_eit_ratio(ba, gp_v, gamp_v, Dg2_v, Oms_v, arb("0.01"))
        r_gs005 = arb_eit_ratio(ba, gp_v, gamp_v, Dg2_v, Oms_v, arb("0.05"))
        eit_scan.append(
            {
                "b": bv,
                "ratio_gs_0": arb_mid(r_gs0, 16),
                "ratio_gs_0p01": arb_mid(r_gs001, 16),
                "ratio_gs_0p05": arb_mid(r_gs005, 16),
            }
        )

    # Check finite-gs residual at b = 1: alpha_b1 / alpha0 = gs*(gp^2+Dg2*gamp) / ((gamp*(gs + Oms^2*Dg2/gp^2) + Oms^2) * (gp^2/gamp + Dg2))
    # Simplifies to: gs / (gs + Oms^2 * (1/gamp + Dg2/gp^2)) = 1 / (1 + Oms^2*(gp^2 + gamp*Dg2)/(gs*gamp*gp^2))
    # Verify exact match!
    gs_t = arb("0.01")
    r_direct = arb_eit_ratio(arb(1), gp_v, gamp_v, Dg2_v, Oms_v, gs_t)
    r_closed = gs_t / (gs_t + Oms_v**2 * (arb(1) / gamp_v + Dg2_v / gp_v**2))
    b1_res_err = abs(r_direct - r_closed)

    # 3-mode DSP optimization with bandwidth constraint delta_bw:
    # Take representative micropillar cavity: G = 0.5 meV, kappa = 0.2 meV, gamma_e = 0.5 meV, gamma_r = 0.005 meV
    G_v = arb("0.5")
    k_v = arb("0.2")
    ge_v = arb("0.5")
    gr_v = arb("0.005")
    dsp_opt_scan = []
    for db_meV in [0.005, 0.01, 0.02, 0.05, 0.1]:
        db_a = arb(str(db_meV))
        A_bw = (db_a**2) * ge_v / (G_v**2)
        x_opt = arb_opt_x_dsp(k_v, gr_v, A_bw)
        W_opt = G_v * x_opt.sqrt()
        Oms_opt = arb(2) * W_opt
        Xr2 = arb(1) / (arb(1) + x_opt)
        C2 = x_opt / (arb(1) + x_opt)
        Gam_eff = (k_v * x_opt + gr_v + A_bw / x_opt) / (arb(1) + x_opt)
        # Inherited factor (U_DSP/Gamma_eff) / (U_rr/Gamma_r) = Xr^4 * (gr / Gam_eff)
        inherit_factor = (Xr2**2) * (gr_v / Gam_eff)
        # Verify optimality by neighboring perturbations
        def f_val(xv: arb) -> arb:
            geff = (k_v * xv + gr_v + A_bw / xv) / (arb(1) + xv)
            return ((arb(1) / (arb(1) + xv)) ** 2) * (gr_v / geff)
        is_max = bool((f_val(x_opt) - f_val(x_opt * arb("0.99"))).lower() > arb(0) and (f_val(x_opt) - f_val(x_opt * arb("1.01"))).lower() > arb(0))
        dsp_opt_scan.append(
            {
                "delta_bw_meV": db_meV,
                "A_bw": arb_mid(A_bw, 14),
                "x_opt_W2_over_G2": arb_mid(x_opt, 14),
                "Omega_s_opt_meV": arb_mid(Oms_opt, 14),
                "Rydberg_frac_Xr2": arb_mid(Xr2, 14),
                "Photon_frac_C2": arb_mid(C2, 14),
                "Gamma_eff_meV": arb_mid(Gam_eff, 14),
                "inherit_U_over_G_factor": arb_mid(inherit_factor, 14),
                "strict_local_max": is_max,
            }
        )

    # THz coupling scaling penalty at fixed THz power (Omega_s ~ n^(-3/2), W ~ n^(-3/2)):
    # Compare U_DSP = |X_r|^4 * U_rr with U_rr ~ n^4.4 (or n^5.5), where |X_r|^2 = G^2 / (G^2 + W^2)
    # Wait: as n increases at fixed THz power, W decreases => |X_r|^2 INCREASES toward 1,
    # HOWEVER the EIT transparency window / bandwidth acceptance shrinks as W^2 ~ n^(-3)!
    # Check both fixed-pulse-bandwidth (with A_bw leakage) and exact two-photon resonant scaling:
    thz_penalty = []
    W_ref_n7 = arb("0.25")  # meV at n=7 (Omega_s = 0.5 meV)
    db_fix = arb("0.02")
    for n in [7, 10, 15, 20, 25]:
        W_n = W_ref_n7 * ((arb(7) / arb(n)) ** arb("1.5"))
        x_n = (W_n / G_v) ** 2
        Xr2_n = arb(1) / (arb(1) + x_n)
        # U_rr scaling relative to n=7 (both 4.4 and 5.5)
        u_rel_44 = (arb(n) / arb(7)) ** arb("4.4")
        u_rel_55 = (arb(n) / arb(7)) ** arb("5.5")
        A_bw = (db_fix**2) * ge_v / (G_v**2)
        gam_n = (k_v * x_n + gr_v + A_bw / x_n) / (arb(1) + x_n)
        fom_rel_44 = (Xr2_n**2) * u_rel_44 / gam_n
        fom_rel_55 = (Xr2_n**2) * u_rel_55 / gam_n
        # Transparency window FWHM Delta_EIT = 2 * W^2 / Gamma_e
        d_eit_ueV = arb(2) * (W_n**2) / ge_v * arb(1000)
        thz_penalty.append(
            {
                "n": n,
                "Omega_s_meV": arb_mid(arb(2) * W_n, 14),
                "EIT_window_ueV": arb_mid(d_eit_ueV, 14),
                "Xr2": arb_mid(Xr2_n, 14),
                "Gamma_eff_meV": arb_mid(gam_n, 14),
                "U_over_G_rel_n4p4_vs_n7": arb_mid(fom_rel_44, 14),
                "U_over_G_rel_n5p5_vs_n7": arb_mid(fom_rel_55, 14),
            }
        )

    out = {
        "schema": "pc-1570-t4/1",
        "symbolic": sym,
        "arb_precision_dps": 80,
        "b1_closed_form_err": float(b1_res_err.upper()),
        "eit_scan_Oms_0p5": eit_scan,
        "dsp_opt_scan": dsp_opt_scan,
        "thz_n_scaling_fixed_power": thz_penalty,
        "cpp_reference": {
            "b": 0.5,
            "gp": 1.0,
            "gamp": 1.0,
            "Dg2": 1.0,
            "Oms": 0.5,
            "gs": 0.01,
            "eit_ratio": eit_scan[3]["ratio_gs_0p01"],
            "dsp_delta_bw_0p02_x_opt": dsp_opt_scan[2]["x_opt_W2_over_G2"],
            "dsp_delta_bw_0p02_inherit": dsp_opt_scan[2]["inherit_U_over_G_factor"],
        },
    }
    Path("data/results_t4.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T4 DONE | congruent_EIT={sym['congruent_eit_exact']} | b1_err={out['b1_closed_form_err']:.3e} | opt(db=20ueV) Oms={dsp_opt_scan[2]['Omega_s_opt_meV']:.4f} meV inherit={dsp_opt_scan[2]['inherit_U_over_G_factor']:.4f}")


if __name__ == "__main__":
    main()
