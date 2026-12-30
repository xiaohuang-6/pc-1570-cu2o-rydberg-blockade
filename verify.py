#!/usr/bin/env python3
"""Independent verification harness for PC-1570.

Refuses python -O / PYTHONOPTIMIZE=1. Checks manifest SHA-256, all five
theorem bundles (T1-T5), dynamic printed-PDF audit integrity, and zero-dep
ISO C++17 (-std=c++17 -O2 -Wall -Wextra -Werror) cross-check agreement.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify_manifest(repo: Path) -> int:
    mpath = repo / "manifest.json"
    require(mpath.is_file(), "manifest.json missing")
    data = json.loads(mpath.read_text(encoding="utf-8"))
    require(data.get("schema") == "pc-manifest/1", "bad manifest schema")
    require(data.get("problem") == "PC-001570", "bad manifest problem id")
    files = data.get("files")
    require(isinstance(files, dict) and len(files) >= 15, "manifest files incomplete")
    for rel, meta in sorted(files.items()):
        p = repo / rel
        require(p.is_file(), f"manifest file missing: {rel}")
        raw = p.read_bytes()
        require(len(raw) == meta["bytes"], f"manifest size mismatch: {rel}")
        h = hashlib.sha256(raw).hexdigest()
        require(h == meta["sha256"], f"manifest sha256 mismatch: {rel}")
    return len(files)


def run_cpp_crosscheck(repo: Path) -> dict:
    src = repo / "cpp" / "crosscheck.cpp"
    require(src.is_file(), "cpp/crosscheck.cpp missing")
    with tempfile.TemporaryDirectory(prefix="pc1570_cc_") as td:
        exe = Path(td) / "crosscheck"
        c = subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(exe)],
            capture_output=True,
            text=True,
            check=False,
        )
        require(c.returncode == 0, f"C++17 compile failed: {c.stderr.strip()}")
        r = subprocess.run([str(exe)], capture_output=True, text=True, check=False)
        require(r.returncode == 0, f"C++17 run failed: {r.stderr.strip()}")
        return json.loads(r.stdout)


def verify_bundle(
    t1: dict,
    t2: dict,
    t3: dict,
    t4: dict,
    t5: dict,
    aud: dict,
    cpp: dict,
    *,
    check_manifest_flag: bool = True,
    run_cpp_live: bool = True,
    repo: Path = Path("."),
) -> dict:
    # Schema checks
    require(t1.get("schema") == "pc-1570-t1/1", "bad t1 schema")
    require(t2.get("schema") == "pc-1570-t2/1", "bad t2 schema")
    require(t3.get("schema") == "pc-1570-t3/1", "bad t3 schema")
    require(t4.get("schema") == "pc-1570-t4/1", "bad t4 schema")
    require(t5.get("schema") == "pc-1570-t5/1", "bad t5 schema")
    require(aud.get("schema") == "pc-1570-audit/1", "bad audit schema")
    require(cpp.get("schema") == "pc-1570-cpp/1", "bad cpp schema")

    # T1 checks
    s1 = t1["symbolic"]
    require(s1["stationarity_res_zero"] == "0" and s1["num_factor_zero"] == "0", "T1 Eq. (S8) stationarity failed")
    require(s1["s11_dG_res_zero"] == "0" and s1["s11_dg_exact_res_zero"] == "0", "T1 Eq. (S11) exact derivative residual nonzero")
    require(s1["psi_2p_norm_exact"] == "1" and s1["psi_3p_norm_exact"] == "1", "T1 wavefunction norm != 1")
    require(s1["thresh_res_zero"] == "0" and s1["g_crit_equal_k_diff"] == "0", "T1 G_crit identity failed")
    ac1 = t1["arb_checks"]
    require(ac1["G_crit_equal_k1_g1_err"] < 1e-70, "T1 Arb G_crit err too large")
    require(ac1["eq_S8_stationarity_res_at_bench"] < 1e-70, "T1 Arb Eq. (S8) res too large")
    require(ac1["eq_S11_dOm_dG_fd_res"] < 1e-45, "T1 FD dOm/dG mismatch")
    require(ac1["eq_S11_dOm_dg_exact_fd_res"] < 1e-45, "T1 FD dOm/dg exact mismatch")
    require(ac1["eq_S11_dOm_dg_printed_err"] > 1e-3, "T1 printed dOm/dg discrepancy vanished unexpectedly")
    ex1 = t1["extrapolation_n7_to_n25"]
    require(abs(ex1["central_4p4"] - (25.0 / 7.0) ** 4.4) < 1e-9, "T1 extrapolation mismatch")
    require(ex1["low_2p6"] < ex1["central_4p4"] < ex1["high_6p2"], "T1 extrapolation ordering violated")
    require(len(t1["n_table"]) == 9, "T1 n_table length mismatch")
    # Verify f_n/n^4 matches exact Eq. (S20) progression and Bohr radius relation
    ba = t1["bohr_radius_audit"]
    require(ba["a0_from_Ry_86meV_nm"] > ba["a0_makhonin_nm"], "T1 Bohr radius ordering violated")
    require(abs(ba["pauli_VB_ratio_86meV_over_083nm"] - (ba["a0_from_Ry_86meV_nm"] / 0.83) ** 3) < 1e-9, "T1 Pauli VB ratio mismatch")
    require(155.0 < t1["n_table"][-1]["pauli_fn_over_n4"] < 160.0, "T1 f_25/25^4 out of expected band")

    # T2 checks
    s2 = t2["symbolic"]
    require(s2["kerr_g2_coh_residual_zero"] == "0", "T2 coherent Kerr residual nonzero")
    require(s2["kerr_g2_dephasing_floor_indep_of_D"] is True, "T2 dephasing floor depends on D")
    require(s2["dephasing_floor_zero_exact"] is True and s2["dephasing_asymp_exact"] is True, "T2 dephasing asymptotic law mismatch")
    require(t2["max_lindblad_analytic_err"] < 1e-6, "T2 Lindblad vs analytic error too large")
    require(t2["max_deph_thresh_lindblad_err"] < 1e-5, "T2 dephased finite-U threshold Lindblad check failed")
    th2 = t2["thresholds"]
    require(abs(th2["U_over_kappa_res_g2_0p5"] - 1.0) < 1e-12, "T2 U/k(0.5) mismatch")
    require(abs(th2["U_over_kappa_res_g2_0p1"] - 3.0) < 1e-12, "T2 U/k(0.1) mismatch")
    require(abs(th2["U_over_kappa_opt_g2_0p5"] - 1.0 / math.sqrt(2.0)) < 1e-12, "T2 opt U/k(0.5) mismatch")
    require(abs(th2["gap_to_resonant_g2_0p5_threshold"] - 1000.0) < 1e-12, "T2 1000x gap mismatch")
    require(th2["g2_at_U_over_kappa_1e-3_opt_coh"] < th2["g2_at_U_over_kappa_1e-3_coh"] < 1.0, "T2 optimal detuning ordering at u=1e-3 failed")
    # Verify dephasing large-U asymptotic agreement AND exact finite-U threshold checks
    for row in t2["dephasing_scan"]:
        require(abs(row["g2_at_U1000"] - row["g2_asymp_U1000"]) / row["g2_asymp_U1000"] < 1e-4, "T2 dephasing U^-2 law violated")
        require(row["u_0p5_analytic_res"] < 1e-30 and row["u_0p1_analytic_res"] < 1e-30, "T2 dephasing finite-U root residual too large")
        require(abs(row["u_0p5_lindblad_check"] - 0.5) < 1e-5, "T2 dephasing finite-U Lindblad check != 0.5")
        if row["gp_over_kappa"] > 0:
            require(row["u_0p5_exact_finiteU"] > row["asymp_largeU_penalty_factor"], "T2 finite-U dephased threshold must exceed naive large-U scaled factor")
        require(row["u_0p1_exact_finiteU"] > row["u_0p5_exact_finiteU"], "T2 finite-U threshold ordering violated")
    upb = t2["upb_discriminator"]
    require(upb is not None and upb["g2_at_UPB"] < 1e-12 and upb["Ux_UPB_imag_res"] < 1e-10, "T2 UPB root invalid")
    require(upb["g2_at_LP_resonance_Dr_minus_G"] > 0.5, "T2 UPB should fail blockade at LP resonance")
    # Delteil 2019 pulsed benchmark checks (old CW zero-det + 20 ueV width retracted)
    require("delteil2019_benchmark" not in t2, "T2 retracted delteil2019_benchmark key still present")
    dp = t2["delteil2019_pulsed_benchmark"]
    require(dp["sanity_U0_err"] < 1e-6, "T2 pulsed U=0 sanity check failed")
    require(dp["direct_2d_cross_err"] < 1e-4, "T2 pulsed 2D quadrature cross-check failed")
    sc33 = {round(r["Delta_over_Gamma_p"], 2): r for r in dp["scan_Gam11ps_tauL33ps"]}
    require(sc33[-0.75]["g2_pulsed_U13"] < 1.0 and sc33[0.5]["g2_pulsed_U13"] > 1.0, "T2 pulsed Delteil sign wrong")
    require(sc33[0.0]["g2_pulsed_U13"] < 1.0, "T2 pulsed pure Kerr at Delta=0 should be < 1")

    # T3 checks
    sp3 = t3["symbolic_sphere_pdf"]
    require(sp3["norm_exact"] == "1", "T3 sphere PDF norm != 1")
    require(sp3["exp_rb_over_rn_fixed_gamma"] == "-1/6", "T3 fixed-gamma rb/rn exponent mismatch")
    require(sp3["exp_rb_over_rn_rad_gamma"] == "1/3", "T3 rad-gamma rb/rn exponent mismatch")
    sc3 = t3["sphere_blockade_constants"]
    require(1.0 < sc3["alpha_g2_avg_0p5"] < sc3["alpha_g2_avg_0p1"] < sc3["alpha_strict_corner_0p5"], "T3 alpha ordering violated")
    require(0.0 < sc3["alpha_coh_amp_g2_0p5"] < sc3["alpha_g2_avg_0p5"], "T3 coh-amp alpha(0.5) ordering violated")
    require(sc3["alpha_coh_amp_g2_0p5"] < sc3["alpha_coh_amp_g2_0p1"] < sc3["alpha_g2_avg_0p1"], "T3 coh-amp alpha(0.1) ordering violated")
    require(abs(sc3["alpha_strict_corner_0p5"] - 2.0) < 1e-12, "T3 strict alpha != 2")
    require(0.0 < sc3["g2_coh_amp_at_naive_R_eq_rb"] < sc3["g2_avg_at_naive_R_eq_rb"] < sc3["g2_worst_corner_at_R_eq_rb"], "T3 naive R=rb model ordering violated")
    require(0.5 < sc3["g2_avg_at_naive_R_eq_rb"], "T3 incoh naive R=rb should exceed 0.5")
    require(t3["sub_um3_vs_n25_exciton"]["exceeds_1um3_cavity"] is True, "T3 n=25 vs 1 um^3 check failed")
    require(t3["sub_um3_vs_n25_exciton"]["Vb_25_50ueV_sphere_um3"] > t3["sub_um3_vs_n25_exciton"]["V_sphere_r25_um3"], "T3 V_b(n=25,50ueV) sphere should exceed V(r_25)")
    c30 = t3["cavity_30um3_analysis"]["n25_gamma50_M2"]
    vb_chk = (4.0 * math.pi / 3.0) * (t3["sub_um3_vs_n25_exciton"]["rb_25_50ueV_um"] ** 3)
    require(abs(c30["Vb_sphere_um3"] - vb_chk) < 1e-6, "T3 V_b sphere definition inconsistent")
    require(c30["Vb_sphere_um3"] > 30.0 and c30["V_max_incoh_0p5_um3"] > 30.0 and c30["V_max_coh_0p5_um3"] > 30.0, "T3 n=25 50ueV sphere volumes should exceed 30 um^3")
    require(abs(c30["gain_cap_30_to_Vb_sphere"] - 1.0) < 1e-12, "T3 saturated 30->V_b sphere gain cap should equal 1.0")
    require(0.0 < c30["g2_coh_amp_at_30um3"] < c30["g2_incoh_at_30um3"] < 0.5, "T3 30 um^3 sphere g2 ordering violated")
    for row_f in t3["feasibility_atlas"]:
        expected_src = "walther2018_table1_M2" if row_f["n"] >= 12 else "rule_of_thumb_1e-15_n11"
        require(row_f.get("c6_source") == expected_src, f"T3 bad c6_source label for n={row_f['n']}")
    require(len(t3["c6_table1_1807"]) == 7, "T3 C6 table length mismatch")
    require(len(t3["gamma_ceilings_vdw_M2"]) == 4, "T3 gamma ceilings length mismatch")
    # Verify gamma_max decreases with n (since rb/rn ~ n^(-1/6) shrinks at fixed gamma!)
    gmaxs = [r["gamma_max_for_R_ge_2rn_ueV"] for r in t3["gamma_ceilings_vdw_M2"]]
    gmaxs_c = [r["gamma_max_coh_amp_for_R_ge_2rn_ueV"] for r in t3["gamma_ceilings_vdw_M2"]]
    require(all(gmaxs[i] > gmaxs[i + 1] for i in range(len(gmaxs) - 1)), "T3 gamma_max monotonicity violated")
    require(all(gmaxs_c[i] > gmaxs_c[i + 1] for i in range(len(gmaxs_c) - 1)), "T3 gamma_max coh_amp monotonicity violated")

    # T4 checks
    s4 = t4["symbolic"]
    require(s4["no_eit_residual_zero"] == "0", "T4 no-EIT residual nonzero")
    require(s4["alpha_b1_gs0_zero"] == "0", "T4 congruent EIT failed")
    require(s4["limits_exact"] is True, "T4 b->0/oo limits failed")
    require(t4["b1_closed_form_err"] < 1e-70, "T4 b=1 closed-form error too large")
    for row in t4["dsp_opt_scan"]:
        require(row["strict_local_max"] is True, "T4 DSP optimum not a local max")
        require(abs(row["Rydberg_frac_Xr2"] + row["Photon_frac_C2"] - 1.0) < 1e-12, "T4 DSP norm != 1")

    # T5 checks
    s5 = t5["symbolic"]
    require(s5["g2_meas_sbr_residual_zero"] == "0", "T5 SBR identity failed")
    require(abs(t5["sbr_thresholds"]["sbr_min_g2_0p5_ideal"] - (1.0 + math.sqrt(2.0))) < 1e-12, "T5 SBR_min(0.5) mismatch")
    mt = t5["makhonin_exponent_test"]
    require(mt["t_stat_vs_pauli_2p5"] < 3.0, "T5 Makhonin t-stat check failed")
    require(t5["f_rep_max_1pct_pileup_Hz"]["eta_0p1"] < 1e5, "T5 f_rep max too high")
    require(t5["pileup_tau_1s_13us"][0]["pileup_eta_1p0"] < 1e-30, "T5 1 kHz pileup not negligible")
    require(t5["pileup_tau_1s_13us"][-1]["pileup_eta_1p0"] > 100.0, "T5 80 MHz pileup not severe")
    hc = t5["hbt_5sigma_counts"]
    require(len(hc) == 6 and all("detuning" in r for r in hc), "T5 hbt_5sigma_counts missing detuning labels")
    require(4.5e13 < hc[0]["N_c_5sigma_twobin_ratio"] < 5.5e13 and "Delta = 0" in hc[0]["detuning"], "T5 Delta=0 count mismatch")
    require(4.5e7 < hc[1]["N_c_5sigma_twobin_ratio"] < 5.5e7 and "Delta*" in hc[1]["detuning"], "T5 optimal-detuning count mismatch")
    require(hc[1]["g2_target"] < hc[0]["g2_target"] < 1.0, "T5 optimal vs resonant g2 ordering failed")

    # Dynamic audit checks (recompute flagged/unflagged counts from entries!)
    checked = aud["checked_by_calculation"]
    manual = aud["manual_reading_only"]
    require(len(checked) == aud["counts"]["checked_by_calculation"], "audit checked count mismatch")
    require(len(manual) == aud["counts"]["manual_reading_only"], "audit manual count mismatch")
    actual_flagged = sum(1 for c in checked if c["flagged"] is True)
    require(actual_flagged == aud["counts"]["flagged"], "audit flagged count mismatch")
    require(len(checked) - actual_flagged == aud["counts"]["unflagged"], "audit unflagged count mismatch")
    forbidden_keys = {"verified", "confirmed", "passed", "ok"}
    for c in checked:
        require(forbidden_keys.isdisjoint(c.keys()), f"hardcoded boolean key in {c['id']}")
        require(isinstance(c["computed"], (int, float)) and math.isfinite(c["computed"]), f"non-finite computed in {c['id']}")
        require(isinstance(c["rel_diff"], (int, float)) and math.isfinite(c["rel_diff"]), f"non-finite rel_diff in {c['id']}")
    aud02 = [c for c in checked if c["id"] == "AUD-02"][0]
    require("capped_gain_at_n25_50ueV" not in aud02, "AUD-02 retracted mixed-definition capped_gain key still present")
    require(aud02["Vb_sphere_at_n25_50ueV_um3"] > aud02["V_sphere_r25_um3"], "AUD-02 V_b sphere vs V(r_25) check failed")
    require(aud02["Vb_sphere_at_n25_50ueV_um3"] > 30.0 and abs(aud02["gain_cap_30_to_Vb_sphere"] - 1.0) < 1e-12, "AUD-02 unified sphere gain cap mismatch")

    # Live C++17 cross-check (if requested)
    cpp_live = run_cpp_crosscheck(repo) if run_cpp_live else cpp
    for k_c in cpp:
        if k_c == "schema":
            continue
        require(abs(cpp_live[k_c] - cpp[k_c]) < 1e-12, f"live C++17 drifted vs saved cpp_results.json on {k_c}")

    r1 = t1["cpp_reference"]
    r2 = t2["cpp_reference"]
    r3 = t3["cpp_reference"]
    r4 = t4["cpp_reference"]
    r5 = t5["cpp_reference"]
    err_t1 = max(
        abs(cpp_live["t1_Omega_meV"] - r1["Omega_meV"]),
        abs(cpp_live["t1_Lambda_meV"] - r1["Lambda_meV"]),
        abs(cpp_live["t1_eta"] - r1["eta"]),
        abs(cpp_live["t1_G_crit_meV"] - r1["G_crit_meV"]),
        abs(cpp_live["t1_pauli_f3"] - r1["pauli_f3"]) / r1["pauli_f3"],
    )
    err_t2 = max(
        abs(cpp_live["t2_g2_deph_U10_gp1"] - r2["g2_analytic"]),
        abs(cpp_live["t2_g2_coh_U5_F0p8"] - r2["g2_coh_U5_F0p8_g2"]),
        abs(cpp_live["t2_delteil_pulsed_m0p75_33ps"] - r2["delteil_pulsed_m0p75_33ps_U13"]),
        abs(cpp_live["t2_delteil_pulsed_m0p75_91ps"] - r2["delteil_pulsed_m0p75_91ps_U13"]),
        abs(cpp_live["t2_deph_u05_gp0p5"] - r2["deph_u05_gp0p5"]),
        abs(cpp_live["t2_deph_u05_gp1p0"] - r2["deph_u05_gp1p0"]),
        abs(cpp_live["t2_deph_u05_gp2p0"] - r2["deph_u05_gp2p0"]),
    )
    err_t3 = max(
        abs(cpp_live["t3_g2_avg_alpha_1"] - r3["g2_avg_alpha_1"]),
        abs(cpp_live["t3_alpha_g2_0p5"] - r3["alpha_g2_0p5"]),
        abs(cpp_live["t3_g2_coh_amp_alpha_1"] - r3["g2_coh_amp_alpha_1"]),
        abs(cpp_live["t3_alpha_coh_amp_g2_0p5"] - r3["alpha_coh_amp_g2_0p5"]),
        abs(cpp_live["t3_g2_incoh_30um3_n25_50ueV"] - r3["g2_incoh_30um3_n25_50ueV"]),
        abs(cpp_live["t3_g2_coh_amp_30um3_n25_50ueV"] - r3["g2_coh_amp_30um3_n25_50ueV"]),
    )
    err_t4 = max(
        abs(cpp_live["t4_eit_ratio_b0p5"] - r4["eit_ratio"]),
        abs(cpp_live["t4_dsp_x_opt_db0p02"] - r4["dsp_delta_bw_0p02_x_opt"]),
        abs(cpp_live["t4_dsp_inherit_db0p02"] - r4["dsp_delta_bw_0p02_inherit"]),
    )
    err_t5 = max(
        abs(cpp_live["t5_geom_1e5"] - r5["geom_factor"]) / r5["geom_factor"],
        abs(cpp_live["t5_sbr_min_0p5"] - r5["sbr_min_0p5"]),
        abs(cpp_live["t5_nc_5sigma_0p95_twobin"] - r5["nc_5sigma_g2_0p95_twobin"]) / r5["nc_5sigma_g2_0p95_twobin"],
        abs(cpp_live["t5_nc_5sigma_opt_u1e3_twobin"] - r5["nc_5sigma_opt_u1e3_twobin"]) / r5["nc_5sigma_opt_u1e3_twobin"],
    )
    require(err_t1 < 1e-11, f"C++17 T1 err too large: {err_t1}")
    require(err_t2 < 1e-6, f"C++17 T2 err too large: {err_t2}")
    require(err_t3 < 1e-12, f"C++17 T3 err too large: {err_t3}")
    require(err_t4 < 1e-11, f"C++17 T4 err too large: {err_t4}")
    require(err_t5 < 1e-12, f"C++17 T5 err too large: {err_t5}")

    n_manifest = verify_manifest(repo) if check_manifest_flag else 0
    return {
        "audit_checked": len(checked),
        "audit_flagged": actual_flagged,
        "audit_manual": len(manual),
        "cpp_err_t1": float(f"{err_t1:.6e}"),
        "cpp_err_t2": float(f"{err_t2:.6e}"),
        "cpp_err_t3": float(f"{err_t3:.6e}"),
        "cpp_err_t4": float(f"{err_t4:.6e}"),
        "cpp_err_t5": float(f"{err_t5:.6e}"),
        "manifest_files_verified": n_manifest,
        "problem": "PC-001570",
    }


def main() -> None:
    repo = Path(__file__).resolve().parent
    t1 = json.loads((repo / "data/results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((repo / "data/results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((repo / "data/results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((repo / "data/results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((repo / "data/results_t5.json").read_text(encoding="utf-8"))
    aud = json.loads((repo / "data/audit_report.json").read_text(encoding="utf-8"))
    cpp = json.loads((repo / "data/cpp_results.json").read_text(encoding="utf-8"))
    summary = verify_bundle(t1, t2, t3, t4, t5, aud, cpp, check_manifest_flag=True, run_cpp_live=True, repo=repo)
    print("PC-1570 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
