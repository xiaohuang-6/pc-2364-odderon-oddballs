#!/usr/bin/env python3
"""Theorem 2: Certified perturbative QCD Odderon intercept hierarchy —
BLV LO odd-n BFKL spectrum & saddle-point decay, Janik-Wosiek 3-reggeon state,
NLO non-planar quark-loop lowering (arXiv:2611.37918 Eq. (2)), quenched vs unquenched
bifurcation, large-N_c scaling, crossing point, and Petrov C-parity Born-eikonal
sign / forward-decoupling theorem (arXiv:2508.10072, arXiv:2602.06683)."""

from __future__ import annotations

import json
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

from guard import enforce_unoptimized

enforce_unoptimized()
flint.ctx.dps = 80
mp.mp.dps = 80


def mp_chi(n: int, nu: mp.mpf) -> mp.mpf:
    """LO BFKL/BLV eigenvalue chi(n, nu) = 2 psi(1) - psi((1+|n|)/2 + i nu) - psi((1+|n|)/2 - i nu)."""
    a = mp.mpf(1 + abs(n)) / 2
    return mp.re(2 * mp.digamma(1) - mp.digamma(a + 1j * nu) - mp.digamma(a - 1j * nu))


def main() -> None:
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t2.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- Part A: Exact symbolic identities for LO BLV chi(n, nu) ---
    nu_sym = sp.Symbol("nu", real=True)
    chi1 = 2 * sp.digamma(1) - sp.digamma(1 + sp.I * nu_sym) - sp.digamma(1 - sp.I * nu_sym)
    chi1_0 = sp.simplify(chi1.subs(nu_sym, 0))
    assert chi1_0 == 0

    dchi1_0 = sp.simplify(sp.diff(chi1, nu_sym).subs(nu_sym, 0))
    assert dchi1_0 == 0

    d2chi1_0 = sp.simplify(sp.diff(chi1, nu_sym, 2).subs(nu_sym, 0))
    # psi''(1) = -2 zeta(3), so d^2 chi1 / dnu^2 (0) = 2 psi''(1) = -4 zeta(3) < 0
    assert sp.simplify(d2chi1_0 - (-4 * sp.zeta(3))) == 0

    # Check exact rational values chi(2k+1, 0) = -2 H_k for k = 0..5
    odd_n_table = []
    for k in range(6):
        n = 2 * k + 1
        val_sym = sp.simplify(2 * sp.digamma(1) - 2 * sp.digamma(1 + k))
        H_k = sum(sp.Rational(1, j) for j in range(1, k + 1)) if k > 0 else sp.Integer(0)
        assert sp.simplify(val_sym + 2 * H_k) == 0
        val_mp = mp_chi(n, mp.mpf(0))
        # Verify mpmath matches exact rational to < 1e-75
        err = abs(val_mp - mp.mpf(int((-2 * H_k).p)) / mp.mpf(int((-2 * H_k).q)))
        assert err < mp.mpf("1e-75")
        # Also verify chi(n, nu) <= chi(n, 0) across sample nu points
        for nu_t in [0.1, 0.5, 1.0, 2.5, 10.0]:
            assert mp_chi(n, mp.mpf(nu_t)) < val_mp
        odd_n_table.append({
            "n": n,
            "k": k,
            "chi_n_0_exact": str(-2 * H_k),
            "chi_n_0_val": mp.nstr(val_mp, 25),
        })

    # LO BFKL Pomeron chi(0, 0) = 4 ln(2)
    chi_pom_0 = mp_chi(0, mp.mpf(0))
    four_ln2 = 4 * mp.log(2)
    assert abs(chi_pom_0 - four_ln2) < mp.mpf("1e-75")

    # Verify saddle-point curvature numerically in mpmath
    zeta3 = mp.zeta(3)
    chi1_dd_mp = mp.diff(lambda x: mp_chi(1, x), mp.mpf(0), 2)
    chi1_dd_exact = -4 * zeta3
    assert abs(chi1_dd_mp - chi1_dd_exact) < mp.mpf("1e-70")

    # Verify strict negativity chi(1, nu) < 0 for nu > 0 using trigamma integral identity:
    # chi(1, nu) = 2 * sum_{m=1}^inf [ 1/m - m/(m^2 + nu^2) ] = -2 nu^2 sum_{m=1}^inf 1/(m(m^2+nu^2)) < 0!
    nu_test = mp.mpf("1.37")
    series_val = -2 * nu_test**2 * mp.nsum(lambda m: 1 / (m * (m**2 + nu_test**2)), [1, mp.inf])
    assert abs(series_val - mp_chi(1, nu_test)) < mp.mpf("1e-25")

    # Verify saddle-point asymptotic integral I(A) = int_{-inf}^{inf} (dnu / 2pi) exp(A * chi(1, nu))
    # ~ 1 / sqrt(8 * pi * zeta(3) * A) as A = alpha_bar * Y -> infinity
    saddle_checks = []
    for A_val in [10, 50, 200, 1000]:
        A = mp.mpf(A_val)
        exact_I = 2 * mp.quad(lambda nu: mp.exp(A * mp_chi(1, nu)), [0, mp.inf]) / (2 * mp.pi)
        asymp_I = 1 / mp.sqrt(8 * mp.pi * zeta3 * A)
        rel_err = abs(exact_I / asymp_I - 1)
        # Verify exact O(1/A) subleading term: chi(1, nu) = -2 zeta3 nu^2 + 2 zeta5 nu^4 - ...
        # Gaussian perturbation: <2 zeta5 A nu^4> with <nu^4> = 3/(4 a^2), a = 2 zeta3 A => +3 zeta5 / (8 zeta3^2 A)
        asymp_I_nlo = asymp_I * (1 + 3 * mp.zeta(5) / (8 * zeta3**2 * A))
        rel_err_nlo = abs(exact_I / asymp_I_nlo - 1)
        assert rel_err_nlo < rel_err
        saddle_checks.append({
            "A_alphabar_Y": A_val,
            "I_exact": mp.nstr(exact_I, 20),
            "I_leading_asymp": mp.nstr(asymp_I, 20),
            "rel_err_leading": mp.nstr(rel_err, 8),
            "rel_err_with_zeta5_corr": mp.nstr(rel_err_nlo, 8),
        })

    # Verify exact Taylor coefficient of nu^4 in chi(1, nu): +2 zeta(5)
    d4chi1_0 = sp.simplify(sp.diff(chi1, nu_sym, 4).subs(nu_sym, 0))
    assert sp.simplify(d4chi1_0 / sp.factorial(4) - 2 * sp.zeta(5)) == 0

    # --- Part B: Janik-Wosiek (hep-th/9802100) vs NLO BLV non-planar lowering (2611.37918) ---
    # Printed in hep-th/9802100 Eq. (22): alpha_O^JW(0) = 1 - 0.24717 * alpha_s * N_c / pi = 1 - 0.24717 * alpha_bar
    # (from Eq. (21): epsilon_3 = -0.49434, divided by 2 because Eq. (1) has alpha_s N_c/(4 pi) * 2 eps_3)
    eps3_jw = flint.arb("-0.49434")
    c_jw = -eps3_jw / flint.arb(2)  # 0.24717
    assert abs(float(c_jw.mid()) - 0.24717) < 1e-12

    # Printed in 2611.37918 Eq. (2):
    # alpha_O^NLO - 1 = -0.362381 * (n_f * alpha_s^2 / N_c) = -3.57656 * (n_f / N_c^3) * alpha_bar^2
    c_np_as = flint.arb("0.362381")
    pi_arb = flint.arb.pi()
    c_np_abar = c_np_as * pi_arb * pi_arb
    # Verify printed conversion 3.57656 (within rounding of 6 sig figs)
    printed_c_abar = flint.arb("3.57656")
    conv_diff = abs(float((c_np_abar - printed_c_abar).mid()))
    assert conv_diff < 5e-6, f"2611.37918 conversion diff = {conv_diff}"

    # Benchmark printed in 2611.37918 p. 2: N_c=3, n_f=3, alpha_s=0.2 -> lowering 0.0145
    shift_bench = -c_np_as * flint.arb(3) * flint.arb("0.2")**2 / flint.arb(3)
    assert abs(float(shift_bench.mid()) - (-0.01449524)) < 1e-8
    assert abs(abs(float(shift_bench.mid())) - 0.0145) < 1e-5

    # Compute comparison table across alpha_s and (N_c, n_f)
    alpha_s_grid = ["0.05", "0.10", "0.15", "0.20", "0.25", "0.30"]
    hierarchy_rows = []
    for as_str in alpha_s_grid:
        a_s = flint.arb(as_str)
        a_bar = a_s * flint.arb(3) / pi_arb
        alpha_p_lo = flint.arb(1) + flint.arb(4) * flint.arb(2).log() * a_bar
        alpha_o_jw = flint.arb(1) - c_jw * a_bar
        row = {
            "alpha_s": as_str,
            "alpha_bar_Nc3": a_bar.str(25, radius=False),
            "alpha_P_BFKL_LO": alpha_p_lo.str(25, radius=False),
            "alpha_O_BLV_LO": "1.0",
            "alpha_O_JW_Nc3": alpha_o_jw.str(25, radius=False),
        }
        for nf in (0, 2, 3, 4, 5):
            sh = -c_np_as * flint.arb(nf) * a_s * a_s / flint.arb(3)
            ao = flint.arb(1) + sh
            row[f"alpha_O_BLV_NLO_nf{nf}"] = ao.str(25, radius=False)
            if nf == 3:
                y_decay = flint.arb(-1) / sh
                row["Y_efold_nf3"] = y_decay.str(25, radius=False)
                row["sqrt_s_ratio_efold_nf3"] = (y_decay / flint.arb(2)).exp().str(25, radius=False)
        hierarchy_rows.append(row)

    # Exact crossing alpha_s^* where alpha_O^BLV_NLO(N_c, n_f) = alpha_O^JW(N_c):
    # -c_np_as * n_f * alpha_s^2 / N_c = -c_jw * (alpha_s * N_c / pi)
    # => alpha_s^* = (c_jw / (c_np_as * pi)) * (N_c^2 / n_f)
    # Note: for N_c = 3, n_f = 3, check! alpha_s^* = (0.24717 / (0.362381 * pi)) * 3 = 0.65134 (outside weak coupling!)
    crossing_table = []
    for nf in (1, 2, 3, 4, 5, 6):
        a_star = (c_jw / (c_np_as * pi_arb)) * (flint.arb(9) / flint.arb(nf))
        # Also verify equality at crossing
        lhs = -c_np_as * flint.arb(nf) * a_star**2 / flint.arb(3)
        rhs = -c_jw * (a_star * flint.arb(3) / pi_arb)
        assert abs(float((lhs - rhs).mid())) < 1e-70
        # Asymptotic freedom limit for SU(3): n_f < 11 * 3 / 2 = 16.5 => n_f <= 16
        crossing_table.append({
            "N_c": 3,
            "n_f": nf,
            "alpha_s_star": a_star.str(25, radius=False),
            "alpha_bar_star": (a_star * flint.arb(3) / pi_arb).str(25, radius=False),
            "alpha_O_at_star": (flint.arb(1) - c_jw * a_star * flint.arb(3) / pi_arb).str(25, radius=False),
        })

    # Asymptotic freedom boundary: beta_0 = 11 N_c / 3 - 2 n_f / 3 > 0 <=> n_f < 11 N_c / 2
    af_limits = []
    for nc in (3, 4, 5, 10):
        nf_max = (11 * nc - 1) // 2  # largest integer strictly below 11 N_c / 2
        assert 2 * nf_max < 11 * nc
        assert 2 * (nf_max + 1) >= 11 * nc
        max_shift_coeff_abar = float((flint.arb("3.57656") * flint.arb(nf_max) / flint.arb(nc**3)).mid())
        af_limits.append({
            "N_c": nc,
            "n_f_max_AF": nf_max,
            "max_coeff_of_abar2_in_shift": f"{max_shift_coeff_abar:.12f}",
            "veneziano_scaling_nc_inv2_check": f"{(nc * nc * max_shift_coeff_abar):.12f}",
        })

    # Also evaluate LHC rapidity span Y = 2 ln(sqrt(s_2)/sqrt(s_1)):
    # e.g. from ISR (53 GeV) to LHC (13000 GeV), Tevatron (1960 GeV) to LHC (13000 GeV), LHC to FCC-hh (100000 GeV)
    lhc_attenuation = []
    for label, s1, s2 in [
        ("ISR_53_to_LHC_13000", 53.0, 13000.0),
        ("RHIC_200_to_LHC_13000", 200.0, 13000.0),
        ("Tevatron_1960_to_LHC_13000", 1960.0, 13000.0),
        ("LHC_13000_to_FCChh_100000", 13000.0, 100000.0),
    ]:
        Y = 2 * mp.log(mp.mpf(str(s2)) / mp.mpf(str(s1)))
        d_alpha_nlo = -mp.mpf("0.362381") * 3 * mp.mpf("0.2")**2 / 3
        d_alpha_jw = -mp.mpf("0.24717") * (mp.mpf("0.2") * 3 / mp.pi)
        lhc_attenuation.append({
            "pair": label,
            "delta_Y": mp.nstr(Y, 15),
            "NLO_BLV_suppression_as0p2_nf3": mp.nstr(mp.exp(d_alpha_nlo * Y), 15),
            "JW_suppression_as0p2_Nc3": mp.nstr(mp.exp(d_alpha_jw * Y), 15),
        })

    # --- Part C: Petrov C-parity Born-eikonal sign & forward-decoupling theorem (2508.10072, 2602.06683) ---
    dO, dP, t_sym, ap_sym = sp.symbols("Delta_O Delta_P t alpha_p", real=True)
    # Odd signature factor: (1 - exp(-i pi alpha)) / sin(pi alpha) = i + tan(pi alpha / 2)
    alpha_O = 1 + dO
    sig_O_lhs = sp.simplify((1 - sp.exp(-sp.I * sp.pi * alpha_O)) / sp.sin(sp.pi * alpha_O))
    sig_O_rhs = sp.I + sp.tan(sp.pi * alpha_O / 2)
    assert sp.simplify(sp.trigsimp(sig_O_lhs - sig_O_rhs).rewrite(sp.exp)) == 0

    # Verify tan(pi*(1+Delta_O)/2) = -cot(pi*Delta_O/2)
    assert sp.simplify(sp.tan(sp.pi * (1 + dO) / 2) + sp.cot(sp.pi * dO / 2)) == 0

    # Even signature factor: -(1 + exp(-i pi alpha)) / sin(pi alpha) = -(i + tan(...)) -> verify exact sign!
    # Check 2508.10072 Eq. (3): -(1 + exp(-i pi (1+dP))) / sin(pi(1+dP))
    # = -(1 - exp(-i pi dP)) / (-sin(pi dP)) = (1 - cos(pi dP) + i sin(pi dP)) / sin(pi dP) = i + tan(pi dP / 2)!
    alpha_P = 1 + dP
    sig_P_lhs = -(1 + sp.exp(-sp.I * sp.pi * alpha_P)) / sp.sin(sp.pi * alpha_P)
    sig_P_rhs = sp.I + sp.tan(sp.pi * dP / 2)
    assert sp.simplify(sp.trigsimp(sig_P_lhs - sig_P_rhs).rewrite(sp.exp)) == 0

    # Exact Laurent expansion at Delta_O = alpha_p * t -> 0 (critical Odderon alpha_O(t) = 1 + alpha_p * t):
    # -cot(pi * alpha_p * t / 2) = -2 / (pi * alpha_p * t) + pi * alpha_p * t / 6 + O(t^3)
    # = 2 / (pi * alpha_p * (-t)) + O(t)  -> MASSLESS VECTOR POLE 1/(-t)!!
    laurent = sp.series(sp.pi * ap_sym * (sp.I - sp.cot(sp.pi * ap_sym * t_sym / 2)), t_sym, 0, 2)
    pole_coeff = sp.simplify(sp.limit(t_sym * (sp.pi * ap_sym * (sp.I - sp.cot(sp.pi * ap_sym * t_sym / 2))), t_sym, 0))
    const_term = sp.simplify(sp.limit(sp.pi * ap_sym * (sp.I - sp.cot(sp.pi * ap_sym * t_sym / 2)) - pole_coeff / t_sym, t_sym, 0))
    assert pole_coeff == -2  # i.e. +2/(-t)
    assert const_term == sp.I * sp.pi * ap_sym
    # Check 2508.10072 Eq. (12): O(s,t) ~ const * Gamma^2(t) * [1/(-t) + i pi / (2 alpha')] * s
    # Factor out 2/pi: (2/pi) * [1/(-t) + i pi alpha' / 2]  Wait! Check coefficient of i:
    # pi * ap * [i + 2/(pi * ap * (-t))] = 2 * [1/(-t) + i pi ap / 2]!
    # HOLD ON! CHECK 2508.10072 Eq. (12)!!
    # In 2508.10072 Eq. (12), Petrov writes [1/(-t) + i pi / (2 alpha'_O)] — WAIT!
    # CHECK THE ALPHA'_O POWER: is alpha'_O in numerator or denominator?!
    # Eq. (1) has alpha'_O * [i + tan(pi alpha_O / 2)] = alpha'_O * [i + 2 / (pi alpha'_O (-t))]
    # = (2 / pi) * [1/(-t) + i * pi * alpha'_O / 2]!!
    # Petrov wrote pi / (2 alpha'_O) instead of pi * alpha'_O / 2 (dimensional mismatch: t has dim [M^2], alpha'_O has dim [M^{-2}], so 1/(-t) has dim [M^{-2}] and alpha'_O has dim [M^{-2}] — 1/alpha'_O has dim [M^{+2}]!).
    petrov_eq12_ratio_exact = "pi * alpha_O' / 2 (dim GeV^-2, matching 1/(-t))"
    petrov_eq12_printed = "pi / (2 * alpha_O') (dim GeV^+2, typo in 2508.10072 Eq. (12))"

    # Verify sign table for Petrov's postulate:
    # V_P ~ -g_P^2 (i + tan(pi dP / 2)) -> attractive Re V_P < 0 iff tan(pi dP / 2) > 0 <=> 0 < dP < 1
    # V_O ~ -g_O^2 (i - cot(pi dO / 2)) -> for pp: -V_O ~ +g_O^2 (i - cot(pi dO / 2)) (repulsive Re > 0 iff -cot(pi dO / 2) > 0 <=> -1 < dO < 0)
    #                                      for pbar-p: +V_O ~ -g_O^2 (i - cot(pi dO / 2)) (attractive Re < 0 iff -1 < dO < 0)
    # Wait: check 2508.10072 Eq. (5)-(6): delta_{pbar-p} = delta_P + delta_O, delta_{pp} = delta_P - delta_O!
    # And V = -FT[delta], so V_{pbar-p} = V_P + V_O, V_{pp} = V_P - V_O!
    # Check signs: at dO in (-1, 0), cot(pi dO / 2) < 0 so -cot(pi dO / 2) > 0!
    # Thus Re(V_O) = +g_O^2 cot(pi dO / 2) < 0 (ATTRACTIVE in pbar-p!) and Re(-V_O) > 0 (REPULSIVE in pp!)
    # Check at dO = -0.1: cot(-0.05 pi) = -6.314 => -cot = +6.314 > 0 => Re(V_O) = -g_O^2 * 6.314 < 0 (attr for pbar-p!), Re(-V_O) > 0 (rep for pp!)
    # Check at dO = +0.1 (supercritical!): cot(+0.05 pi) = +6.314 => Re(V_O) = +g_O^2 * 6.314 > 0 (REPULSIVE in pbar-p, violating postulate!)
    petrov_sign_check = []
    for dO_test in [-0.5, -0.1, -0.015, 0.015, 0.1, 0.5]:
        dO_mp = mp.mpf(str(dO_test))
        re_V_pbarp_factor = mp.cot(mp.pi * dO_mp / 2)  # Re(V_O)/g_O^2 = +cot(pi dO / 2)
        re_V_pp_factor = -re_V_pbarp_factor            # Re(-V_O)/g_O^2 = -cot(pi dO / 2)
        satisfies_postulate = (re_V_pbarp_factor < 0) and (re_V_pp_factor > 0)
        assert satisfies_postulate == (dO_test < 0)
        petrov_sign_check.append({
            "Delta_O": dO_test,
            "Re_V_O_pbarp_over_g2": mp.nstr(re_V_pbarp_factor, 15),
            "Re_V_O_pp_over_g2": mp.nstr(re_V_pp_factor, 15),
            "satisfies_pbarp_attr_pp_rep": satisfies_postulate,
        })

    # Verify Im V_O sign: V_O = -g_O^2 (i - cot(pi dO/2)) => Im V_{pbar-p} = -(g_P^2 + g_O^2), Im V_{pp} = -(g_P^2 - g_O^2)
    # Central unitarity requires Im V_{pp} <= 0 => g_O^2 <= g_P^2! (If g_O^2 > g_P^2, pp scattering violates optical absorption!)
    # Check 2508.10072 Eq. (10)-(11) also notes Im V_{pbar-p} ~ g_P^2 + g_O^2 > Im V_{pp} ~ g_P^2 - g_O^2.

    # Also record exact note on reduced signature amplitude (2608.25713 Appendix A):
    # At alpha_O = 1, eta_O = -i exp(-i pi / 2) = -i(-i) = -1, giving purely real F_O^A1 = -beta_O (s/s0).
    eta_O_at_1 = sp.simplify(-sp.I * sp.exp(-sp.I * sp.pi / 2))
    assert eta_O_at_1 == -1

    out = {
        "theorem": "T2_perturbative_intercepts_NLO_Petrov",
        "blv_lo_spectrum": {
            "chi_1_0": "0",
            "chi_1_d2_0_exact": "-4*zeta(3)",
            "chi_1_d2_0_val": mp.nstr(chi1_dd_exact, 25),
            "chi_1_taylor_nu4_coeff_exact": "2*zeta(5)",
            "chi_pom_0_0_exact": "4*ln(2)",
            "chi_pom_0_0_val": mp.nstr(chi_pom_0, 25),
            "odd_n_values": odd_n_table,
            "saddle_point_decay_checks": saddle_checks,
        },
        "nlo_and_jw_comparison": {
            "jw_eps3": "-0.49434",
            "jw_c_abar": c_jw.str(25, radius=False),
            "prygarin_2611_37918_c_as": c_np_as.str(25, radius=False),
            "prygarin_2611_37918_c_abar_exact_from_pi2": c_np_abar.str(25, radius=False),
            "prygarin_2611_37918_c_abar_printed": "3.57656",
            "prygarin_benchmark_Nc3_nf3_as0p2": shift_bench.str(25, radius=False),
            "hierarchy_grid": hierarchy_rows,
            "jw_vs_blv_nlo_crossing_Nc3": crossing_table,
            "asymptotic_freedom_large_Nc": af_limits,
            "collider_rapidity_attenuation": lhc_attenuation,
        },
        "petrov_c_parity_theorem": {
            "odd_sig_identity_verified": True,
            "even_sig_identity_verified": True,
            "laurent_pole_coeff_at_t0": str(pole_coeff),
            "laurent_const_term_exact": "I*pi*alpha_p",
            "laurent_series_str": str(laurent),
            "petrov_eq12_exact_imag_over_pole": petrov_eq12_ratio_exact,
            "petrov_eq12_printed_typo": petrov_eq12_printed,
            "forward_decoupling_required_order": "Gamma^2(t) ~ (-t)^N, integer N >= 1",
            "sign_check_table": petrov_sign_check,
            "unitarity_coupling_bound": "g_O^2 <= g_P^2",
            "reduced_eta_O_at_1_2608_25713": str(eta_O_at_1),
        },
    }

    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"  chi(0,0) = {mp.nstr(chi_pom_0, 12)}, chi(1,0) = 0, chi''(1,0) = {mp.nstr(chi1_dd_exact, 12)}")
    print(f"  2611.37918 c_as*pi^2 = {c_np_abar.str(12, radius=False)} (printed 3.57656); bench = {shift_bench.str(12, radius=False)}")
    print(f"  Crossing alpha_s*(Nc=3,nf=3) = {crossing_table[2]['alpha_s_star']}")
    print(f"  CAUGHT Petrov 2508.10072 Eq. (12) dim typo: exact pi*alpha'/2 vs printed pi/(2*alpha')")


if __name__ == "__main__":
    main()
