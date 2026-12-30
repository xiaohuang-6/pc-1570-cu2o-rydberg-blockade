#!/usr/bin/env python3
"""Adversarial math, code, audit, and manifest SHA-256 tamper tests for PC-1570."""
from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, ".")
import verify as V


def load_all(repo: Path) -> dict:
    return {
        "t1": json.loads((repo / "data/results_t1.json").read_text(encoding="utf-8")),
        "t2": json.loads((repo / "data/results_t2.json").read_text(encoding="utf-8")),
        "t3": json.loads((repo / "data/results_t3.json").read_text(encoding="utf-8")),
        "t4": json.loads((repo / "data/results_t4.json").read_text(encoding="utf-8")),
        "t5": json.loads((repo / "data/results_t5.json").read_text(encoding="utf-8")),
        "aud": json.loads((repo / "data/audit_report.json").read_text(encoding="utf-8")),
        "cpp": json.loads((repo / "data/cpp_results.json").read_text(encoding="utf-8")),
    }


def main() -> None:
    repo = Path(__file__).resolve().parent
    base = load_all(repo)
    tests = []

    def add_mut(name: str, fn):
        def run():
            d = copy.deepcopy(base)
            fn(d)
            V.verify_bundle(d["t1"], d["t2"], d["t3"], d["t4"], d["t5"], d["aud"], d["cpp"], check_manifest_flag=False, run_cpp_live=False, repo=repo)
        tests.append((name, run))

    # T1 tampers (6)
    add_mut("t1_stationarity_nonzero", lambda d: d["t1"]["symbolic"].__setitem__("stationarity_res_zero", "1"))
    add_mut("t1_s11_dG_nonzero", lambda d: d["t1"]["symbolic"].__setitem__("s11_dG_res_zero", "x"))
    add_mut("t1_psi_norm_bad", lambda d: d["t1"]["symbolic"].__setitem__("psi_2p_norm_exact", "2"))
    add_mut("t1_gcrit_arb_err", lambda d: d["t1"]["arb_checks"].__setitem__("G_crit_equal_k1_g1_err", 1e-10))
    add_mut("t1_extrap_corrupt", lambda d: d["t1"]["extrapolation_n7_to_n25"].__setitem__("central_4p4", 270.0))
    add_mut("t1_bohr_ratio_corrupt", lambda d: d["t1"]["bohr_radius_audit"].__setitem__("pauli_VB_ratio_86meV_over_083nm", 1.0))

    # T2 tampers (6)
    add_mut("t2_kerr_res_nonzero", lambda d: d["t2"]["symbolic"].__setitem__("kerr_g2_coh_residual_zero", "Delta"))
    add_mut("t2_deph_floor_dep_D", lambda d: d["t2"]["symbolic"].__setitem__("kerr_g2_dephasing_floor_indep_of_D", False))
    add_mut("t2_lindblad_err_high", lambda d: d["t2"].__setitem__("max_lindblad_analytic_err", 1e-3))
    add_mut("t2_u_thresh_wrong", lambda d: d["t2"]["thresholds"].__setitem__("U_over_kappa_res_g2_0p5", 0.5))
    add_mut("t2_deph_asymp_violated", lambda d: d["t2"]["dephasing_scan"][3].__setitem__("g2_at_U1000", 0.1))
    add_mut("t2_upb_g2_high", lambda d: d["t2"]["upb_discriminator"].__setitem__("g2_at_UPB", 0.2))
    add_mut("t2_delteil_u0_bad", lambda d: d["t2"]["delteil2019_pulsed_benchmark"].__setitem__("sanity_U0_err", 1e-2))
    add_mut("t2_delteil_sign_flip", lambda d: d["t2"]["delteil2019_pulsed_benchmark"]["scan_Gam11ps_tauL33ps"][1].__setitem__("g2_pulsed_U13", 1.15))
    add_mut("t2_deph_finiteU_wrong", lambda d: d["t2"]["dephasing_scan"][3].__setitem__("u_0p5_exact_finiteU", 1.73205))
    add_mut("t2_deph_lindblad_0p5_bad", lambda d: d["t2"]["dephasing_scan"][4].__setitem__("u_0p5_lindblad_check", 0.45))

    # T3 tampers (7)
    add_mut("t3_pdf_norm_bad", lambda d: d["t3"]["symbolic_sphere_pdf"].__setitem__("norm_exact", "1/2"))
    add_mut("t3_exp_fixed_bad", lambda d: d["t3"]["symbolic_sphere_pdf"].__setitem__("exp_rb_over_rn_fixed_gamma", "1/6"))
    add_mut("t3_naive_alpha_bad", lambda d: d["t3"]["sphere_blockade_constants"].__setitem__("g2_avg_at_naive_R_eq_rb", 0.4))
    add_mut("t3_coh_amp_ordering_bad", lambda d: d["t3"]["sphere_blockade_constants"].__setitem__("g2_coh_amp_at_naive_R_eq_rb", 0.6))
    add_mut("t3_c6_source_label_bad", lambda d: d["t3"]["feasibility_atlas"][0].__setitem__("c6_source", "walther2018_table1_M2"))
    add_mut("t3_n25_flag_flipped", lambda d: d["t3"]["sub_um3_vs_n25_exciton"].__setitem__("exceeds_1um3_cavity", False))
    add_mut("t3_gmax_nonmono", lambda d: d["t3"]["gamma_ceilings_vdw_M2"][1].__setitem__("gamma_max_for_R_ge_2rn_ueV", 1e6))
    add_mut("t3_30um3_gain_cap_wrong", lambda d: d["t3"]["cavity_30um3_analysis"]["n25_gamma50_M2"].__setitem__("gain_cap_30_to_Vb_sphere", 2.71))
    add_mut("t3_30um3_g2_above_0p5", lambda d: d["t3"]["cavity_30um3_analysis"]["n25_gamma50_M2"].__setitem__("g2_incoh_at_30um3", 0.6))

    # T4 tampers (4)
    add_mut("t4_no_eit_nonzero", lambda d: d["t4"]["symbolic"].__setitem__("no_eit_residual_zero", "g"))
    add_mut("t4_congruent_eit_bad", lambda d: d["t4"]["symbolic"].__setitem__("alpha_b1_gs0_zero", "1"))
    add_mut("t4_b1_err_high", lambda d: d["t4"].__setitem__("b1_closed_form_err", 1e-10))
    add_mut("t4_dsp_not_local_max", lambda d: d["t4"]["dsp_opt_scan"][0].__setitem__("strict_local_max", False))

    # T5 tampers (3)
    add_mut("t5_sbr_res_nonzero", lambda d: d["t5"]["symbolic"].__setitem__("g2_meas_sbr_residual_zero", "1"))
    add_mut("t5_sbr_min_wrong", lambda d: d["t5"]["sbr_thresholds"].__setitem__("sbr_min_g2_0p5_ideal", 2.0))
    add_mut("t5_pileup_1khz_bad", lambda d: d["t5"]["pileup_tau_1s_13us"][0].__setitem__("pileup_eta_1p0", 0.1))
    add_mut("t5_opt_det_count_wrong", lambda d: d["t5"]["hbt_5sigma_counts"][1].__setitem__("N_c_5sigma_twobin_ratio", 5e13))

    # Audit & C++ tampers (3)
    add_mut("audit_hardcoded_verified_key", lambda d: d["aud"]["checked_by_calculation"][0].__setitem__("verified", True))
    add_mut("audit_flagged_count_tamper", lambda d: d["aud"]["counts"].__setitem__("flagged", 0))
    add_mut("audit_aud02_capped_gain_bad", lambda d: d["aud"]["checked_by_calculation"][1].__setitem__("gain_cap_30_to_Vb_sphere", 2.71))

    # Manifest SHA-256 tamper (1)
    def tamper_manifest_sha():
        with tempfile.TemporaryDirectory(prefix="pc1570_mf_") as td:
            tr = Path(td) / "repo"
            shutil.copytree(repo, tr, ignore=shutil.ignore_patterns(".git"))
            p = tr / "data/results_t1.json"
            p.write_text(p.read_text(encoding="utf-8") + " ", encoding="utf-8")
            V.verify_manifest(tr)

    tests.append(("manifest_sha256_tamper", tamper_manifest_sha))

    # C++17 drift tamper (1)
    add_mut("cpp_t1_drift", lambda d: d["cpp"].__setitem__("t1_Omega_meV", d["cpp"]["t1_Omega_meV"] + 1e-4))

    passed = 0
    for name, fn in tests:
        try:
            fn()
        except Exception:
            passed += 1
        else:
            raise AssertionError(f"Tamper test FAILED to reject: {name}")
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")
    if passed != len(tests):
        sys.exit(1)


if __name__ == "__main__":
    main()
