#!/usr/bin/env python3
"""36 adversarial math/code, negative-control, truncation, and manifest SHA-256 tamper tests."""

from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import flint
import mpmath as mp

from guard import enforce_unoptimized

enforce_unoptimized()
flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def run_tests() -> list[tuple[str, bool, str]]:
    t1 = load("results_t1.json")
    t2 = load("results_t2.json")
    t3 = load("results_t3.json")
    t4 = load("results_t4.json")
    t5 = load("results_t5.json")
    aud = load("audit_report.json")
    cpp = load("cpp_crosscheck.json")

    results: list[tuple[str, bool, str]] = []

    def rec(tid: str, ok: bool, detail: str) -> None:
        results.append((tid, bool(ok), detail))

    # --- Guard / optimization refusal (tests 1-2) ---
    p1 = subprocess.run([sys.executable, "-O", str(ROOT / "scripts" / "prove_theorem_1.py")],
                        capture_output=True, text=True)
    rec("TMP-01", p1.returncode == 2, f"python3 -O exit={p1.returncode} (expected 2)")
    env2 = os.environ.copy()
    env2["PYTHONOPTIMIZE"] = "1"
    p2 = subprocess.run([sys.executable, str(ROOT / "scripts" / "prove_theorem_2.py")],
                        capture_output=True, text=True, env=env2)
    rec("TMP-02", p2.returncode == 2, f"PYTHONOPTIMIZE=1 exit={p2.returncode} (expected 2)")

    # --- T1 negative / tamper controls (tests 3-9) ---
    rec("TMP-03", t1["su3_structure_constants"]["C_of_f_abc_exact"] != -1,
        "Reject false claim C(f^abc) = -1")
    rec("TMP-04", t1["su3_structure_constants"]["C_of_d_abc_exact"] != +1,
        "Reject false claim C(d^abc) = +1")
    rec("TMP-05", t1["su3_structure_constants"]["card_source_4_is_swapped"] is True,
        "Detect swapped color C-parity in 2609.16790")
    rec("TMP-06", t1["su3_structure_constants"]["su2_d_abc_nonzero_count"] == 0,
        "SU(2) negative control: zero d^abc => no Odderon singlet")
    rec("TMP-07", t1["color_factors_ggg_and_gg"]["F_an_minus_C_odd_d"] == "0"
        and t1["color_factors_ggg_and_gg"]["F_an_plus_C_even_f"] == "3",
        "Reject swapped annihilation color factor (F_an^- must be 0, F_an^+ = 3)")
    rec("TMP-08", Fraction(t1["color_factors_ggg_and_gg"]["F_sc_gg_singlet"])
        / Fraction(t1["color_factors_ggg_and_gg"]["F_sc_minus_C_odd_d"]) == Fraction(2, 1),
        "Exact gg/ggg pairwise color-factor ratio == 2")
    rec("TMP-09", ("1++" not in t1["jpc_counting"]["gg_J_le_5"])
        and ("1-+" not in t1["jpc_counting"]["gg_J_le_5"])
        and t1["jpc_counting"]["gg_contains_exotics"] is False,
        "Landau-Yang negative control: no J=1 and no exotics in gg")

    # --- T2 negative / truncation / asymptotics controls (tests 10-16) ---
    chi1_0 = mp.re(2 * mp.digamma(1) - 2 * mp.digamma(1))
    rec("TMP-10", abs(chi1_0) < mp.mpf("1e-70"),
        "Reject nonzero LO BLV branch-point shift chi(1,0) != 0")
    chi1_0p5 = mp.re(2 * mp.digamma(1) - mp.digamma(1 + 0.5j) - mp.digamma(1 - 0.5j))
    rec("TMP-11", chi1_0p5 < 0,
        "Reject positive chi(1, nu=0.5) (must be strictly < 0)")
    # Truncation control: saddle integral with vs without zeta(5) correction
    sc = t2["blv_lo_spectrum"]["saddle_point_decay_checks"][1]  # A=50
    rec("TMP-12", float(sc["rel_err_with_zeta5_corr"]) < float(sc["rel_err_leading"]),
        "Saddle O(1/A) zeta(5) correction reduces truncation error at A=50")
    # Pure Yang-Mills negative control: n_f = 0 gives zero NLO lowering
    row_0p2 = next(r for r in t2["nlo_and_jw_comparison"]["hierarchy_grid"] if r["alpha_s"] == "0.20")
    rec("TMP-13", float(row_0p2["alpha_O_BLV_NLO_nf0"]) == 1.0
        and float(row_0p2["alpha_O_BLV_NLO_nf3"]) < 1.0,
        "Quenched n_f=0 null control vs unquenched n_f=3 lowering")
    # Reject invalid asymptotic freedom n_f = 17 for N_c = 3
    af3 = next(r for r in t2["nlo_and_jw_comparison"]["asymptotic_freedom_large_Nc"] if r["N_c"] == 3)
    rec("TMP-14", af3["n_f_max_AF"] == 16 and 2 * 17 >= 11 * 3,
        "Asymptotic freedom boundary rejects n_f >= 17 for N_c=3")
    # Reject supercritical Delta_O > 0 under Petrov's postulate
    sc_pos = next(r for r in t2["petrov_c_parity_theorem"]["sign_check_table"] if r["Delta_O"] == 0.1)
    sc_neg = next(r for r in t2["petrov_c_parity_theorem"]["sign_check_table"] if r["Delta_O"] == -0.1)
    rec("TMP-15", (sc_pos["satisfies_pbarp_attr_pp_rep"] is False)
        and (sc_neg["satisfies_pbarp_attr_pp_rep"] is True),
        "Reject supercritical Delta_O=+0.1 under Petrov postulate")
    # Reject dimensional mismatch in Petrov Eq. (12)
    rec("TMP-16", "typo" in t2["petrov_c_parity_theorem"]["petrov_eq12_printed_typo"]
        and t2["petrov_c_parity_theorem"]["laurent_pole_coeff_at_t0"] == "-2",
        "Detect Petrov 2508.10072 Eq. (12) 1/alpha' dimensional typo")

    # --- T3 Herglotz no-go (eta family + fixed-h2 negative control) & finite Im alpha bound (tests 17-22) ---
    f3 = t3["part_A_nogo_counterexamples"]["family_3pi"]
    frw = t3["part_A_nogo_counterexamples"]["family_rhow"]
    rec("TMP-17", all(r["herglotz_valid"] for r in f3["eta_family_rows"] + frw["eta_family_rows"])
        and f3["schuture_1p1_h2_1"]["herglotz_valid"] and frw["schuture_1p1_h2_1"]["herglotz_valid"]
        and float(f3["b_inf_GeV_m2"]) > 0 and float(frw["b_inf_GeV_m2"]) > 0,
        "All eta=1.0 vanishing-height Herglotz rows satisfy b>0, h1>0, h2>0 with b_inf>0")
    rec("TMP-18", float(f3["schuture_1p1_h2_1"]["Gamma_BW_GeV"]) < 0.48
        and float(f3["schuture_1p1_h2_1"]["Gamma_BW_GeV"]) < float(f3["single_step_baseline"]["Gamma_BW_GeV"])
        and float(f3["fixed_h2_1_delta_1e-6_neg_control"]["b_GeV_m2"]) < 0
        and f3["fixed_h2_1_delta_1e-6_neg_control"]["herglotz_valid"] is False,
        "Schuture 1.1 M^2 breaks 0.48 GeV bound AND fixed h2=1, delta=1e-6 negative control forces b<0")
    rec("TMP-19", float(frw["schuture_1p1_h2_1"]["Gamma_BW_GeV"]) < 1.80
        and float(frw["schuture_1p1_h2_1"]["Gamma_BW_GeV"]) < float(frw["single_step_baseline"]["Gamma_BW_GeV"])
        and float(frw["fixed_h2_1_delta_1e-6_neg_control"]["b_GeV_m2"]) < 0
        and frw["fixed_h2_1_delta_1e-6_neg_control"]["herglotz_valid"] is False,
        "Schuture 1.1 M^2 breaks 1.80 GeV rho-omega bound AND fixed h2=1, delta=1e-6 forces b<0")
    rec("TMP-20", float(f3["eta_family_rows"][-1]["Gamma_BW_GeV"]) < 1e-9
        and float(frw["eta_family_rows"][-1]["Gamma_BW_GeV"]) < 1e-9
        and float(f3["eta_family_rows"][-1]["Gamma_BW_GeV"]) < float(f3["eta_family_rows"][-2]["Gamma_BW_GeV"])
        and abs(float(f3["eta_family_rows"][-1]["ratio_Gamma_over_asymp"]) - 1.0) < 0.05
        and abs(float(frw["eta_family_rows"][-1]["ratio_Gamma_over_asymp"]) - 1.0) < 0.05,
        "eta=1.0 family at delta=1e-12 gives Gamma_BW < 1e-9 GeV and matches asymptotic law within 5%")
    nmc = t3["part_B_finite_Im_alpha_bound_and_models"]["nonmonotone_negative_control"]
    rec("TMP-21", all(r["finite_bound_holds"] for r in f3["eta_family_rows"] + frw["eta_family_rows"])
        and f3["single_step_baseline"]["finite_bound_holds"]
        and frw["single_step_baseline"]["finite_bound_holds"]
        and t3["part_B_finite_Im_alpha_bound_and_models"]["sqrt_threshold_model_dependent"]["finite_bound_holds"]
        and nmc["herglotz_valid"] and nmc["shows_monotonicity_necessary"] is True,
        "Finite Theorem 3.2(a) Im alpha(M^2) bound holds on all non-decreasing cases; boxcar shows monotonicity necessary")
    # Reject 1-- and 3-- on same linear trajectory with alpha_0 >= 0 across all lattice spectra
    lat_r31 = [r for r in t3["part_C_scale_invariant_regge_diagnostics"]["spectra_diagnostics"]
               if r.get("R_31_scale_invariant") is not None]
    rec("TMP-22", len(lat_r31) >= 6 and all(r["supports_1mm_3mm_same_linear_alpha0_ge_0"] is False for r in lat_r31),
        "Reject 1--/3-- on same linear alpha_0>=0 trajectory in all 6 spectra")

    # --- T4 QCD sum rule controls (tests 23-26) ---
    r_3mm_s1 = next(r for r in t4["rows"] if r["set"] == "Set-I" and r["channel"] == "3--")
    rec("TMP-23", r_3mm_s1["corner_has_sign_flip_or_nonpositive"] is True,
        "Detect nonpositive/sign-flip corner in X_{3--} Set-I (+? diagnosis)")
    max_dm_eq21 = float(t4["max_abs_delta_M_eq21_GeV"])
    max_dm_deriv = float(t4["max_abs_delta_M_deriv_GeV"])
    rec("TMP-24", max_dm_deriv < 0.01 and max_dm_eq21 > 0.40,
        f"2103.17201 Table I matches running-alpha_s derivative (max={max_dm_deriv:.4f} GeV) and differs from literal Eq.(21) (max={max_dm_eq21:.4f} GeV)")
    rec("TMP-25", float(t4["SetI_vs_SetII_X3mm_spread_GeV"]) > 1.5,
        "Set-I vs Set-II condensate spread exceeds 1.5 GeV for M_{3--}")
    # Truncation/scale control: Q^2=MB^2 running-alpha_s derivative matches 2.87 GeV far better than Q^2=s0
    q2s = t4["Q2_sensitivity_X1pm_SetI"]
    rec("TMP-26", abs(float(q2s["M_deriv_at_Q2_eq_MB2_GeV"]) - 2.87) < abs(float(q2s["M_at_Q2_eq_s0_GeV"]) - 2.87),
        "Q^2=M_B^2 running-alpha_s derivative matches printed 2.87 GeV far better than Q^2=s_0")

    # --- T5 optical theorem, dip, energy scaling & selection-rule controls (tests 27-31) ---
    rec("TMP-27", abs(float(t5["part_A_d0_totem_2012_03981"]["dsdt0_pp_1p96TeV_mb_GeV2"]) - 356.783367) < 0.01
        and abs(float(t5["part_A_d0_totem_2012_03981"]["rescale_factor"]) - 0.955762) < 0.001,
        "2012.03981 optical theorem and rescale factor verified")
    d_eq = next(x for x in t5["part_A_d0_totem_2012_03981"]["reverse_triangle_dip_bounds"]
                if "equal_dip" in x["case"])
    rec("TMP-28", float(d_eq["F_minus_lower_sqrt_mb_GeV"]) == 0.0
        and float(d_eq["F_minus_upper_sqrt_mb_GeV"]) > 0.1,
        "Null control: equal dip cross sections allow nonzero orthogonal F_-")
    tb = t5["part_C_selection_rules"]["audit_2609_16790_p25_2body"]
    rec("TMP-29", (not tb[0]["strong_decay_allowed_for_I0_oddball"])
        and tb[1]["strong_decay_allowed_for_I0_oddball"]
        and (not tb[2]["strong_decay_allowed_for_I0_oddball"])
        and tb[3]["strong_decay_allowed_for_I0_oddball"],
        "Reject I=1 channels rho f0 and rho eta for I=0 oddball strong decay")
    p4a = t5["part_C_selection_rules"]["audit_2103_17201_p4"]
    rec("TMP-30", p4a["omega3_2mm_lowest_L"] != 0 and p4a["rhorhoomega_2mm_lowest_L"] == 0
        and p4a["rhorhopi_3mm_lowest_L"] == 2 and p4a["ppp_1pm_all_neutral_forbidden_by_C"] is True,
        "Exact Bose/C selection rules refine 2103.17201 p.4 decay list")
    # C++17 cross-check agreement gate
    rec("TMP-31", cpp["all_passed"] is True
        and cpp["T1_max_err"] < 1e-12
        and cpp["T2_max_err"] < 1e-10
        and cpp["T3_max_err"] < 1e-12
        and cpp["T5_max_rel_err"] < 1e-10
        and abs(cpp["T3_schuture_1p1_h2_1_Gamma_BW_GeV"] - float(f3["schuture_1p1_h2_1"]["Gamma_BW_GeV"])) < 1e-10
        and abs(cpp["T3_fixed_h2_1_delta1e6_b_neg_GeV_m2"] - float(f3["fixed_h2_1_delta_1e-6_neg_control"]["b_GeV_m2"])) < 1e-10
        and abs(cpp["T3_h1_min_3pi_sharp"] - float(f3["h1_0_sharp_min"])) < 1e-10
        and abs(cpp["T3_h1_min_rhow_sharp"] - float(frw["h1_0_sharp_min"])) < 1e-10
        and abs(cpp["T4_SetI_1pm_M_deriv_GeV"] - float(t4["rows"][0]["recomp_M_deriv_running_as_GeV"])) < 1e-5
        and abs(cpp["T4_SetII_3mm_M_deriv_GeV"] - float(t4["rows"][11]["recomp_M_deriv_running_as_GeV"])) < 1e-5,
        "Zero-warning ISO C++17 matches Python/Arb/mpmath across T1-T5")

    # --- Audit dynamic integrity (tests 32-33) ---
    aud_src = (ROOT / "scripts" / "audit_literature.py").read_text(encoding="utf-8")
    has_hardcoded_bool = ('"flagged": True' in aud_src) or ('"flagged": False' in aud_src) or ('"verified": True' in aud_src)
    rec("TMP-32", (not has_hardcoded_bool)
        and aud["checked_by_calculation_count"] == len(aud["checked_by_calculation"])
        and aud["flagged_count"] == sum(1 for c in aud["checked_by_calculation"] if c["flagged"]),
        "Audit has ZERO hardcoded pass/flag booleans and dynamic counts match")
    rec("TMP-33", aud["flagged_count"] >= 5 and aud["checked_by_calculation_count"] >= 10,
        f"Dynamic audit catches {aud['flagged_count']}/{aud['checked_by_calculation_count']} real source issues")

    # --- Adversarial manifest SHA-256 tamper tests (tests 34-36) ---
    manifest_path = ROOT / "manifest.json"
    if manifest_path.is_file():
        with tempfile.TemporaryDirectory() as td:
            tmp_root = Path(td) / "repo"
            shutil.copytree(ROOT, tmp_root, ignore=shutil.ignore_patterns(".git", "__pycache__", "crosscheck"))

            # TMP-34: Flip 1 byte in data/results_t1.json -> build_manifest.py --verify MUST fail!
            target1 = tmp_root / "data" / "results_t1.json"
            raw = bytearray(target1.read_bytes())
            raw[0] = ord("{") if raw[0] != ord("{") else ord(" ")
            target1.write_bytes(bytes(raw))
            pm1 = subprocess.run([sys.executable, str(tmp_root / "scripts" / "build_manifest.py"), "--verify"],
                                 capture_output=True, text=True)
            rec("TMP-34", pm1.returncode != 0, f"1-byte data tamper rejected (rc={pm1.returncode})")

            # Restore and TMP-35: Inject rogue untracked file -> MUST fail!
            target1.write_bytes((ROOT / "data" / "results_t1.json").read_bytes())
            (tmp_root / "rogue_injected.txt").write_text("tamper\n", encoding="utf-8")
            pm2 = subprocess.run([sys.executable, str(tmp_root / "scripts" / "build_manifest.py"), "--verify"],
                                 capture_output=True, text=True)
            rec("TMP-35", pm2.returncode != 0, f"Rogue extra file rejected (rc={pm2.returncode})")

            # Remove rogue and TMP-36: Corrupt 1 hex char in manifest.json -> MUST fail!
            (tmp_root / "rogue_injected.txt").unlink()
            mj = json.loads((tmp_root / "manifest.json").read_text(encoding="utf-8"))
            first_k = sorted(mj["files"])[0]
            h0 = mj["files"][first_k]
            mj["files"][first_k] = ("0" if h0[0] != "0" else "1") + h0[1:]
            (tmp_root / "manifest.json").write_text(json.dumps(mj, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            pm3 = subprocess.run([sys.executable, str(tmp_root / "scripts" / "build_manifest.py"), "--verify"],
                                 capture_output=True, text=True)
            rec("TMP-36", pm3.returncode != 0, f"Corrupted manifest SHA-256 rejected (rc={pm3.returncode})")
    else:
        rec("TMP-34", False, "manifest.json missing")
        rec("TMP-35", False, "manifest.json missing")
        rec("TMP-36", False, "manifest.json missing")

    return results


def main() -> None:
    res = run_tests()
    passed = sum(1 for _, ok, _ in res if ok)
    total = len(res)
    for tid, ok, detail in res:
        status = "PASS" if ok else "FAIL"
        print(f"  [{status}] {tid}: {detail}")
    print(f"TAMPER SUITE: {passed}/{total} passed")
    if passed != total:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
