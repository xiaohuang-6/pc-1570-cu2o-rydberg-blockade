#!/usr/bin/env python3
"""Theorem 5: Experimental attribution and identifiability bounds for Cu2O
Rydberg-polariton blockade vs long-lived 1s/plasma pileup, Pauli saturation,
and background-contaminated HBT g^(2)(0) statistics.

Primary sources:
- Makhonin et al., arXiv:2401.02868v2 (1s paraexciton lifetime 13 us [43],
  Auger rate ~10^-4 um^3/ns [46], f_rep = 1 kHz, beta_exp ~ n^(4.4 +/- 1.8) 90% CL)
- Delteil et al., Nature Mater. 18, 219-222 (2019), arXiv:1805.04020 (f_rep = 80 MHz, g^(2)(0)=0.95)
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


def symbolic_proofs() -> dict:
    eta, r, S, g_sig = sp.symbols("eta r SBR g_sig", positive=True)
    # 1. Exact pulse-train geometric pileup ratio:
    # rho_bg = eta * rho_0 * sum_{m=1}^inf r^m = eta * rho_0 * r / (1 - r), where r = exp(-1/(f_rep * tau_1s))
    pileup = eta * r / (1 - r)
    # Solve pileup = eps for r: r = eps / (eps + eta) => f_max = 1 / (tau_1s * ln(1 + eta/eps))
    eps = sp.symbols("eps", positive=True)
    r_sol = sp.solve(pileup - eps, r)[0]
    r_sol_simp = sp.simplify(r_sol)

    # 2. Exact HBT background contamination for independent Poissonian background (g_bg^(2)(0) = 1):
    # I = I_s + I_b, SBR = I_s / I_b
    # G^(2)(0) = <I_s^2> + 2 I_s I_b + I_b^2 = g_sig I_s^2 + 2 I_s I_b + I_b^2
    # g_meas^(2)(0) = G^(2)(0) / (I_s + I_b)^2 = 1 - (S/(1+S))^2 * (1 - g_sig)
    Is, Ib = sp.symbols("I_s I_b", positive=True)
    g_meas = sp.simplify((g_sig * Is**2 + 2 * Is * Ib + Ib**2) / (Is + Ib) ** 2)
    g_meas_sbr = sp.simplify(g_meas.subs(Is, S * Ib))
    g_meas_expected = 1 - (S / (1 + S)) ** 2 * (1 - g_sig)
    sbr_res = sp.simplify(g_meas_sbr - g_meas_expected)
    # Solve g_meas(g_sig=0) = 1/2 for S:
    sbr_min_05 = [sp.simplify(sol) for sol in sp.solve(g_meas_expected.subs(g_sig, 0) - sp.Rational(1, 2), S) if sol.is_positive or float(sol.evalf()) > 0]
    sbr_min_05_expr = sbr_min_05[0]

    # 3. Exact OLS slope variance for power-law exponent alpha in ln(beta_k) = c + alpha * ln(n_k):
    # Var(alpha_hat) = sigma^2 / sum_k (ln n_k - mean(ln n))^2
    return {
        "pileup_ratio_expr": str(pileup),
        "r_max_expr": str(r_sol_simp),
        "g2_meas_sbr_expr": str(g_meas_expected),
        "g2_meas_sbr_residual_zero": str(sbr_res),
        "sbr_min_for_g2_0p5_exact": str(sbr_min_05_expr),
        "sbr_min_for_g2_0p5_float": float(sp.N(sbr_min_05_expr, 25)),
        "sbr_exact_match": sbr_res == 0,
    }


def main() -> None:
    sym = symbolic_proofs()

    # 1. Repetition-rate pileup table for 1s paraexciton lifetime tau_1s = 13 us (2401.02868v2 ref [43])
    # and effective relaxation branching eta_rel in {0.01, 0.1, 1.0}
    tau_1s_s = arb("13e-6")
    pileup_scan = []
    for f_Hz in [1e3, 1e4, 1e5, 1e6, 1e7, 8e7]:
        fa = arb(str(f_Hz))
        x = arb(1) / (fa * tau_1s_s)
        # Compute r / (1 - r) stably via 1 / expm1(x)!
        geom = arb(1) / x.expm1()
        pileup_scan.append(
            {
                "f_rep_Hz": f_Hz,
                "f_tau_1s": arb_mid(fa * tau_1s_s, 14),
                "geom_factor_r_over_1mr": arb_mid(geom, 14),
                "pileup_eta_0p01": arb_mid(arb("0.01") * geom, 14),
                "pileup_eta_0p1": arb_mid(arb("0.1") * geom, 14),
                "pileup_eta_1p0": arb_mid(geom, 14),
            }
        )

    # Exact maximum f_rep ensuring pileup <= 0.01 (1%) for eta_rel = 0.1 and 1.0:
    def f_max_Hz(eta_v: arb, eps_v: arb) -> arb:
        return arb(1) / (tau_1s_s * (arb(1) + eta_v / eps_v).log())

    f_max_eta01_eps001 = f_max_Hz(arb("0.1"), arb("0.01"))
    f_max_eta10_eps001 = f_max_Hz(arb("1.0"), arb("0.01"))

    # Auger plasma decay timescale check: dn/dt = -gamma_A * n^2 => t_half = 1 / (gamma_A * n0)
    # Using gamma_A = 1e-4 um^3 / ns (2401.02868v2 ref [46])
    gam_A = arb("1e-4")  # um^3 / ns
    auger_times = []
    for rho0 in [1.0, 1e2, 5.7e3, 2.6e4, 5.7e4]:
        t_half_ns = arb(1) / (gam_A * arb(str(rho0)))
        auger_times.append({"rho0_um3": rho0, "t_half_ns": arb_mid(t_half_ns, 14)})

    # 2. Power-law exponent identifiability (Rydberg 5.5 vs Pauli 2.5 or 3.5 vs floor 4.0)
    # Makhonin et al.: n = [3, 4, 5, 6, 7], df = 5 - 2 = 3, 90% CI half-width = 1.8
    # Exact two-sided Student-t quantile t_{0.95, df=3}:
    # Solve regularized incomplete beta I_{3/(3+t^2)}(3/2, 1/2) = 0.10 via mpmath!
    def t_two_sided_cdf_tail(t_val: mp.mpf, df: int) -> mp.mpf:
        z = mp.mpf(df) / (mp.mpf(df) + t_val**2)
        return mp.betainc(mp.mpf(df) / 2, mp.mpf("0.5"), 0, z, regularized=True)

    lo_t, hi_t = mp.mpf(1), mp.mpf(10)
    for _ in range(100):
        mid = (lo_t + hi_t) / 2
        if t_two_sided_cdf_tail(mid, 3) > mp.mpf("0.10"):
            lo_t = mid
        else:
            hi_t = mid
    t90_df3 = (lo_t + hi_t) / 2
    se_makhonin = mp.mpf("1.8") / t90_df3
    t_vs_pauli_25 = (mp.mpf("4.4") - mp.mpf("2.5")) / se_makhonin
    t_vs_pauli_35 = (mp.mpf("4.4") - mp.mpf("3.5")) / se_makhonin
    t_vs_rydberg_55 = (mp.mpf("4.4") - mp.mpf("5.5")) / se_makhonin
    p_vs_pauli_25 = t_two_sided_cdf_tail(abs(t_vs_pauli_25), 3)
    p_vs_pauli_35 = t_two_sided_cdf_tail(abs(t_vs_pauli_35), 3)
    p_vs_rydberg_55 = t_two_sided_cdf_tail(abs(t_vs_rydberg_55), 3)

    # Also compute exact OLS leverage S_xx = sum((ln n - mean)^2) for candidate measurement sets
    def ols_sigma_alpha(ns: list[int], sigma_ln_beta: float) -> tuple[float, float]:
        xs = [arb(ni).log() for ni in ns]
        mx = sum(xs, arb(0)) / arb(len(xs))
        sxx = sum(((xi - mx) ** 2 for xi in xs), arb(0))
        sig_a = arb(str(sigma_ln_beta)) / sxx.sqrt()
        return arb_mid(sxx, 14), arb_mid(sig_a, 14)

    design_matrix = []
    for label, ns in [
        ("n=3..7 (Makhonin)", [3, 4, 5, 6, 7]),
        ("n=3..10", list(range(3, 11))),
        ("n=3..15 (step 2)", [3, 5, 7, 9, 11, 13, 15]),
        ("n=5..20 (step 3)", [5, 8, 11, 14, 17, 20]),
        ("n=7..25 (5 pts)", [7, 11, 15, 20, 25]),
    ]:
        sxx_v, sig_a_20 = ols_sigma_alpha(ns, 0.20)
        # Required sigma_ln_beta for 5-sigma separation between alpha=5.5 (Rydberg) and alpha=3.5 (Pauli asymptote): delta=2.0
        req_sig_ln_beta_delta2 = 2.0 / (5.0 / (sxx_v**0.5))
        design_matrix.append(
            {
                "design": label,
                "n_points": len(ns),
                "S_xx": sxx_v,
                "sigma_alpha_at_20pct_beta_err": sig_a_20,
                "z_sep_5p5_vs_3p5_at_20pct": 2.0 / sig_a_20,
                "req_frac_err_beta_for_5sigma_5p5_vs_3p5": req_sig_ln_beta_delta2,
            }
        )

    # 3. HBT g^(2)(0) SBR contamination & coincidence-count sample size
    sbr_min_05 = arb(1) + arb(2).sqrt()
    sbr_min_01 = arb(1) / (arb(1) / (arb("0.9").sqrt()) - arb(1))  # (S/(1+S))^2 = 0.9 => S/(1+S) = sqrt(0.9) => S = sqrt(0.9)/(1-sqrt(0.9))
    sbr_table = []
    for sbr_v in [0.5, 1.0, 2.0, 2.414213562373095, 5.0, 10.0, 20.0]:
        sa = arb(str(sbr_v))
        frac = (sa / (arb(1) + sa)) ** 2
        sbr_table.append(
            {
                "SBR": sbr_v,
                "g2_meas_if_gsig_0": arb_mid(arb(1) - frac, 16),
                "g2_meas_if_gsig_0p5": arb_mid(arb(1) - arb("0.5") * frac, 16),
            }
        )

    # Exact Poisson coincidence counts N_c (at baseline g^(2)=1, N_0 = g2 * N_c, delta = 1 - g2)
    # Using exact normal approximation z = (N_c - N_0) / sqrt(N_0 + N_c_ref_var):
    # If reference baseline variance is negligible (many side-peaks), Var(g2_hat) = g2 / N_c => z = (1 - g2) * sqrt(N_c / g2)
    # Conservative two-bin ratio (equal window) has Var(g2_hat) = g2*(1 + g2) / N_c => N_c = z^2 * g2*(1+g2) / (1-g2)^2
    # Compute U/kappa = 1e-3 at BOTH Delta = 0 (resonant) AND Theorem 2 optimal detuning Delta* (80-dps Arb)!
    u_curr = arb("1e-3")
    g2_res_u1e3 = arb(1) / (arb(1) + u_curr**2)
    g2_opt_u1e3 = (((u_curr / arb(2)) ** 2 + arb(1)).sqrt() - u_curr / arb(2)) ** 2
    D_opt_u1e3 = ((u_curr**2 + arb(4)).sqrt() - u_curr) / arb(4)
    T_ratio_opt_u1e3 = arb("0.25") / (D_opt_u1e3**2 + arb("0.25"))

    hbt_counts = []
    for ga, det_str, label in [
        (g2_res_u1e3, "Delta = 0 (resonant)", "current Cu2O U/kappa=1e-3 at Delta=0"),
        (g2_opt_u1e3, f"Delta = Delta* = +{arb_mid(D_opt_u1e3, 6):.5f} kappa (Theorem 2 opt)", "current Cu2O U/kappa=1e-3 at optimal detuning Delta*"),
        (arb("0.95"), "Delta = -0.75 Gamma_p (empirical benchmark)", "Delteil 2019 (5% dip)"),
        (arb("0.90"), "generic target (10% dip)", "10% dip"),
        (arb("0.50"), "generic target (blockade threshold)", "blockade threshold 0.5"),
        (arb("0.10"), "generic target (strong blockade)", "strong blockade 0.1"),
    ]:
        nc_single = (arb(25) * ga) / ((arb(1) - ga) ** 2)
        nc_twobin = (arb(25) * ga * (arb(1) + ga)) / ((arb(1) - ga) ** 2)
        hbt_counts.append(
            {
                "label": label,
                "detuning": det_str,
                "g2_target": arb_mid(ga, 15),
                "N_c_5sigma_known_baseline": arb_mid(nc_single, 12),
                "N_c_5sigma_twobin_ratio": arb_mid(nc_twobin, 12),
            }
        )

    out = {
        "schema": "pc-1570-t5/1",
        "symbolic": sym,
        "arb_precision_dps": 80,
        "pileup_tau_1s_13us": pileup_scan,
        "f_rep_max_1pct_pileup_Hz": {
            "eta_0p1": arb_mid(f_max_eta01_eps001, 14),
            "eta_1p0": arb_mid(f_max_eta10_eps001, 14),
        },
        "auger_half_lives_ns": auger_times,
        "makhonin_exponent_test": {
            "alpha_hat": 4.4,
            "ci90_half_width": 1.8,
            "df": 3,
            "t90_df3": float(mp.nstr(t90_df3, 16)),
            "se_alpha": float(mp.nstr(se_makhonin, 16)),
            "t_stat_vs_pauli_2p5": float(mp.nstr(t_vs_pauli_25, 14)),
            "p_two_sided_vs_pauli_2p5": float(mp.nstr(p_vs_pauli_25, 14)),
            "t_stat_vs_pauli_3p5": float(mp.nstr(t_vs_pauli_35, 14)),
            "p_two_sided_vs_pauli_3p5": float(mp.nstr(p_vs_pauli_35, 14)),
            "t_stat_vs_rydberg_5p5": float(mp.nstr(t_vs_rydberg_55, 14)),
            "p_two_sided_vs_rydberg_5p5": float(mp.nstr(p_vs_rydberg_55, 14)),
        },
        "design_matrix_exponent_id": design_matrix,
        "sbr_thresholds": {
            "sbr_min_g2_0p5_ideal": arb_mid(sbr_min_05, 16),
            "sbr_min_g2_0p1_ideal": arb_mid(sbr_min_01, 16),
        },
        "sbr_table": sbr_table,
        "hbt_5sigma_counts": hbt_counts,
        "hbt_opt_vs_res_u1e3_note": {
            "g2_res_Delta0": arb_mid(g2_res_u1e3, 15),
            "g2_opt_Delta_star": arb_mid(g2_opt_u1e3, 15),
            "D_opt_over_kappa": arb_mid(D_opt_u1e3, 14),
            "nc_twobin_ratio_res_over_opt": arb_mid(
                arb(str(hbt_counts[0]["N_c_5sigma_twobin_ratio"])) / arb(str(hbt_counts[1]["N_c_5sigma_twobin_ratio"])), 12
            ),
            "single_photon_T_ratio_opt_vs_res": arb_mid(T_ratio_opt_u1e3, 14),
            "pair_rate_ratio_fixed_input_flux": arb_mid(T_ratio_opt_u1e3**2, 14),
            "integration_time_speedup_fixed_nbar": arb_mid(
                arb(str(hbt_counts[0]["N_c_5sigma_twobin_ratio"])) / arb(str(hbt_counts[1]["N_c_5sigma_twobin_ratio"])), 12
            ),
            "integration_time_speedup_fixed_flux": arb_mid(
                (arb(str(hbt_counts[0]["N_c_5sigma_twobin_ratio"])) / arb(str(hbt_counts[1]["N_c_5sigma_twobin_ratio"]))) * (T_ratio_opt_u1e3**2), 12
            ),
        },
        "cpp_reference": {
            "f_rep_Hz": 1e5,
            "tau_1s_s": 13e-6,
            "geom_factor": pileup_scan[2]["geom_factor_r_over_1mr"],
            "sbr_min_0p5": arb_mid(sbr_min_05, 17),
            "nc_5sigma_g2_0p95_twobin": hbt_counts[2]["N_c_5sigma_twobin_ratio"],
            "nc_5sigma_opt_u1e3_twobin": hbt_counts[1]["N_c_5sigma_twobin_ratio"],
        },
    }
    Path("data/results_t5.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"T5 DONE | t90(3)={out['makhonin_exponent_test']['t90_df3']:.4f} SE={out['makhonin_exponent_test']['se_alpha']:.4f} "
        f"t(vs2.5)={out['makhonin_exponent_test']['t_stat_vs_pauli_2p5']:.3f} | "
        f"Nc_5sig(u=1e-3): D0={hbt_counts[0]['N_c_5sigma_twobin_ratio']:.3e} D*={hbt_counts[1]['N_c_5sigma_twobin_ratio']:.3e} | "
        f"SBR_min(0.5)={out['sbr_thresholds']['sbr_min_g2_0p5_ideal']:.4f}"
    )


if __name__ == "__main__":
    main()
