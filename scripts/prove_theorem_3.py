#!/usr/bin/env python3
"""Theorem 3: Rigorous Herglotz (Nevanlinna-Pick) dispersion analysis of the
spacelike-to-timelike Regge trajectory continuation.
  - Part A: Exact No-Go Theorem (inf Gamma_BW = 0 without an upper bound on Re alpha'(M^2)),
            proved rigorously via the explicit vanishing-height family
            h2(delta) = eta / ln(1/delta) for any fixed 0 < eta < eta_max,
            verified across delta in [1e-1, 1e-12] (with exact asymptotic ratio -> 1),
            plus the fixed-h2 negative control (h2=1, delta=1e-6 => b < 0) and
            exact second-sheet complex pole locations.
  - Part B: Exact, finite, sharp lower bound on Im alpha(M^2) for non-decreasing
            absorptive parts (no divergent I_</I_> splitting!), plus non-monotone
            negative control (rho(M^2)=0 with E_obs < 0) and model-dependent
            square-root threshold benchmark.
  - Part C: Exact scale-setting-invariant Regge-trajectory diagnostics (R_31, R_53)
            and OLS audit of hep-ph/0507205 across lattice and model spectra."""

from __future__ import annotations

import json
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp

from guard import enforce_unoptimized

enforce_unoptimized()
flint.ctx.dps = 80
mp.mp.dps = 80


def step_re(t: mp.mpf, s_c: mp.mpf) -> mp.mpf:
    """Real part of (t/pi) * int_{s_c}^inf ds / (s(s-t)) = -(1/pi) ln|1 - t/s_c|."""
    return -mp.log(abs(1 - t / s_c)) / mp.pi


def step_re_deriv(t: mp.mpf, s_c: mp.mpf) -> mp.mpf:
    """Derivative of Re[(t/pi) * int_{s_c}^inf ds / (s(s-t))] = 1 / (pi * (s_c - t))."""
    return 1 / (mp.pi * (s_c - t))


def step_complex_sheet1(z: mp.mpc, s_c: mp.mpf) -> mp.mpc:
    """Principal-branch (sheet I) Herglotz function -(1/pi) log(1 - z/s_c), cut on [s_c, inf)."""
    return -mp.log(1 - z / s_c) / mp.pi


def D_plus(t0: mp.mpf, t1: mp.mpf, M2: mp.mpf) -> mp.mpf:
    """Exact finite constant-step kernel factor (1/pi)*[M^2/(t0 - t1) + ln(M^2/t0 - 1)]."""
    return (M2 / (t0 - t1) + mp.log(M2 / t0 - 1)) / mp.pi


def solve_two_step(
    alpha0: mp.mpf,
    t1: mp.mpf,
    ap_t1: mp.mpf,
    M: mp.mpf,
    J: mp.mpf,
    s1: mp.mpf,
    s2: mp.mpf,
    h2: mp.mpf,
    find_pole: bool = True,
) -> dict:
    """Solve alpha(t) = alpha0 + b*t + h1*K(t,s1) + h2*K(t,s2) for (b, h1) matching
    alpha'(t1) = ap_t1 and Re alpha(M^2) = J. Check Herglotz positivity b>=0, h1>=0, h2>=0."""
    M2 = M * M
    a11, a12 = mp.mpf(1), step_re_deriv(t1, s1)
    a21, a22 = M2, step_re(M2, s1)
    r1 = ap_t1 - h2 * step_re_deriv(t1, s2)
    r2 = J - alpha0 - h2 * step_re(M2, s2)
    det = a11 * a22 - a12 * a21
    b = (r1 * a22 - a12 * r2) / det
    h1 = (a11 * r2 - r1 * a21) / det

    res_ap = abs(b + h1 * step_re_deriv(t1, s1) + h2 * step_re_deriv(t1, s2) - ap_t1)
    res_re = abs(alpha0 + b * M2 + h1 * step_re(M2, s1) + h2 * step_re(M2, s2) - J)
    assert res_ap < mp.mpf("1e-70") and res_re < mp.mpf("1e-70")

    re_ap_M2 = b + h1 * step_re_deriv(M2, s1) + h2 * step_re_deriv(M2, s2)
    im_M2 = h1  # since s1 < M2 < s2
    gamma_bw = im_M2 / (M * re_ap_M2)

    pole_found = False
    pole_M = None
    pole_G = None
    if find_pole and re_ap_M2 > 0 and b >= 0 and h1 >= 0:
        def alpha_II(z: mp.mpc) -> mp.mpc:
            k1 = step_complex_sheet1(z, s1) + 2j  # continued from Im z > 0 into Im z < 0 across (s1, s2)
            k2 = step_complex_sheet1(z, s2)       # analytic at M2 since M2 < s2
            return alpha0 + b * z + h1 * k1 + h2 * k2

        assert abs(alpha_II(M2 - mp.mpc(0, "1e-30")) - (alpha0 + b * M2 + h1 * (step_re(M2, s1) + 1j) + h2 * step_re(M2, s2))) < mp.mpf("1e-25")
        z_guess = mp.mpc(M2, -im_M2 / re_ap_M2)
        try:
            z_p = mp.findroot(lambda z: alpha_II(z) - J, z_guess, tol=mp.mpf("1e-40"), maxsteps=100)
            if mp.im(z_p) < 0 and mp.re(z_p) > s1 and abs(alpha_II(z_p) - J) < mp.mpf("1e-35"):
                w_p = mp.sqrt(z_p)
                pole_M = mp.re(w_p)
                pole_G = -2 * mp.im(w_p)
                pole_found = True
        except Exception:
            pole_found = False

    return {
        "s1_GeV2": mp.nstr(s1, 10),
        "s2_over_M2": mp.nstr(s2 / M2, 16),
        "h2": mp.nstr(h2, 12),
        "b_GeV_m2": mp.nstr(b, 15),
        "h1_Im_alpha_M2": mp.nstr(h1, 15),
        "Re_alphap_M2": mp.nstr(re_ap_M2, 15),
        "herglotz_valid": bool(b >= 0 and h1 >= 0 and h2 >= 0),
        "Gamma_BW_GeV": mp.nstr(gamma_bw, 15),
        "pole_II_found": pole_found,
        "pole_M_GeV": mp.nstr(pole_M, 12) if pole_found and pole_M is not None else None,
        "pole_Gamma_GeV": mp.nstr(pole_G, 12) if pole_found and pole_G is not None else None,
        "_exact": {"b": b, "h1": h1, "h2": h2, "s2": s2, "re_ap_M2": re_ap_M2, "gamma_bw": gamma_bw},
    }


def analyze_eta_family(
    alpha0: mp.mpf,
    t1: mp.mpf,
    ap_t1: mp.mpf,
    M: mp.mpf,
    J: mp.mpf,
    s1: mp.mpf,
    eta: mp.mpf,
    deltas: list[str],
    threshold_label: str,
) -> dict:
    """Construct exact valid Herglotz family h2(delta) = eta / ln(1/delta) with rigorous
    limits b -> b_inf > 0, h1 -> h1_inf > 0, Gamma_BW / Gamma_BW_asymp -> 1."""
    M2 = M * M
    # Single-step baseline (h2 = 0)
    base = solve_two_step(alpha0, t1, ap_t1, M, J, s1, mp.mpf("1.1") * M2, mp.mpf(0), find_pole=True)
    b0 = base["_exact"]["b"]
    h1_0 = base["_exact"]["h1"]
    Dp = D_plus(s1, t1, M2)
    K1p_t1 = step_re_deriv(t1, s1)
    assert Dp > 0 and b0 > 0 and h1_0 > 0

    # Verify exact single-step formula h1_0 = -E_obs / D_plus(s1, t1, M^2)
    E_obs = J - alpha0 - ap_t1 * M2
    assert abs(h1_0 - (-E_obs / Dp)) < mp.mpf("1e-70")

    # Exact upper limit on eta guaranteeing b_inf > 0:
    # b(delta) -> b0 - (K1'(t1) / D_plus) * (eta / pi) > 0  <=>  eta < pi * b0 * D_plus / K1'(t1)
    eta_max = mp.pi * b0 * Dp / K1p_t1
    assert mp.mpf(0) < eta < eta_max
    b_inf = b0 - (K1p_t1 / Dp) * (eta / mp.pi)
    h1_inf = h1_0 + (eta / mp.pi) / Dp
    assert b_inf > 0 and h1_inf > 0

    family_rows = []
    for d_str in deltas:
        delta = mp.mpf(d_str)
        h2 = eta / mp.log(1 / delta)
        s2 = (1 + delta) * M2
        row = solve_two_step(alpha0, t1, ap_t1, M, J, s1, s2, h2, find_pole=(delta >= mp.mpf("1e-6")))
        ex = row.pop("_exact")
        assert row["herglotz_valid"] is True, f"Family violated Herglotz positivity at delta={d_str}: {row}"
        assert ex["b"] > 0 and ex["h1"] > 0 and ex["h2"] > 0
        # Exact leading asymptotic Gamma_BW_asymp(delta) = (pi * M * h1_inf / eta) * delta * ln(1/delta)
        gamma_asymp = (mp.pi * M * h1_inf / eta) * delta * mp.log(1 / delta)
        ratio = ex["gamma_bw"] / gamma_asymp
        # Finite Theorem 3.2(a) check: Im alpha(M^2) = h1 >= -E_obs / D_plus = h1_0
        assert ex["h1"] >= h1_0 - mp.mpf("1e-70")
        row["delta"] = d_str
        row["threshold"] = threshold_label
        row["Gamma_BW_asymp_GeV"] = mp.nstr(gamma_asymp, 12)
        row["ratio_Gamma_over_asymp"] = mp.nstr(ratio, 12)
        row["b_minus_b_inf"] = mp.nstr(ex["b"] - b_inf, 10)
        row["h1_minus_h1_inf"] = mp.nstr(ex["h1"] - h1_inf, 10)
        row["finite_Im_alpha_bound_h1_min"] = mp.nstr(h1_0, 12)
        row["finite_bound_holds"] = bool(ex["h1"] >= h1_0 - mp.mpf("1e-70"))
        family_rows.append(row)

    # Check convergence of Gamma_BW / Gamma_BW_asymp -> 1 as delta -> 0
    last_ratio_err = abs(mp.mpf(family_rows[-1]["ratio_Gamma_over_asymp"]) - 1)
    assert last_ratio_err < mp.mpf("0.05"), f"Asymptotic ratio did not converge: {family_rows[-1]['ratio_Gamma_over_asymp']}"

    # Also verify exact baseline row cleanly
    base_ex = base.pop("_exact")
    base["delta"] = "inf (h2=0)"
    base["threshold"] = threshold_label
    base["finite_Im_alpha_bound_h1_min"] = mp.nstr(h1_0, 12)
    base["finite_bound_holds"] = bool(base_ex["h1"] >= h1_0 - mp.mpf("1e-70"))

    # Reviewer Schuture's fixed-point example (s2 = 1.1 M^2, h2 = 1.0)
    schut = solve_two_step(alpha0, t1, ap_t1, M, J, s1, mp.mpf("1.1") * M2, mp.mpf("1.0"), find_pole=True)
    schut_ex = schut.pop("_exact")
    assert schut["herglotz_valid"] is True
    schut["delta"] = "0.1 (Schuture fixed h2=1)"
    schut["threshold"] = threshold_label
    schut["finite_Im_alpha_bound_h1_min"] = mp.nstr(h1_0, 12)
    schut["finite_bound_holds"] = bool(schut_ex["h1"] >= h1_0 - mp.mpf("1e-70"))

    # Explicit negative control: fixed h2 = 1.0 at delta = 1e-6 violates b >= 0!
    neg_fixed = solve_two_step(alpha0, t1, ap_t1, M, J, s1, (1 + mp.mpf("1e-6")) * M2, mp.mpf("1.0"), find_pole=False)
    neg_ex = neg_fixed.pop("_exact")
    assert neg_ex["b"] < 0 and neg_fixed["herglotz_valid"] is False
    neg_fixed["delta"] = "1e-6 (fixed h2=1 NEGATIVE CONTROL)"
    neg_fixed["threshold"] = threshold_label
    neg_fixed["eta_effective"] = mp.nstr(mp.mpf("1.0") * mp.log(mp.mpf("1e6")), 10)

    return {
        "threshold": threshold_label,
        "s1_GeV2": mp.nstr(s1, 10),
        "eta": mp.nstr(eta, 10),
        "eta_max": mp.nstr(eta_max, 12),
        "D_plus_t0_t1_M2": mp.nstr(Dp, 12),
        "b0_GeV_m2": mp.nstr(b0, 12),
        "h1_0_sharp_min": mp.nstr(h1_0, 12),
        "b_inf_GeV_m2": mp.nstr(b_inf, 12),
        "h1_inf": mp.nstr(h1_inf, 12),
        "single_step_baseline": base,
        "schuture_1p1_h2_1": schut,
        "fixed_h2_1_delta_1e-6_neg_control": neg_fixed,
        "eta_family_rows": family_rows,
    }


def main() -> None:
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t3.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- Symbolic verification of once-subtracted Herglotz kernels ---
    t, s = sp.symbols("t s", positive=True)
    K = t / (s * (s - t))
    assert sp.simplify(sp.diff(K, t) - 1 / (s - t)**2) == 0
    assert sp.simplify(sp.diff(K, t, 2) - 2 / (s - t)**3) == 0
    # Verify exact sign of g(s) = M^2/(s*(s-M^2)) - M^2/(s-t1)^2 for t1 <= 0:
    # Rewrite at t1 = 0: M^2/(s*(s-M^2)) - M^2/s^2 = M^4 / (s^2*(s-M^2))
    M2 = sp.Symbol("M2", positive=True)
    g0 = sp.simplify(M2 / (s * (s - M2)) - M2 / s**2)
    assert g0 == M2**2 / (s**2 * (s - M2))

    # --- Part A & B: Rigorous vanishing-h2(delta) family + finite Theorem 3.2(a) bound ---
    alpha0 = mp.mpf("0.95")
    t1 = mp.mpf("-0.6")
    ap_t1 = mp.mpf("0.25")
    M = mp.mpf("4.2")
    J = mp.mpf("3")
    m_pi = mp.mpf("0.13957039")
    s1_3pi = 9 * m_pi * m_pi
    s1_rhow = (mp.mpf("0.77526") + mp.mpf("0.78266")) ** 2
    eta = mp.mpf("1.0")
    deltas = ["1e-1", "1e-2", "1e-4", "1e-6", "1e-9", "1e-12"]

    fam_3pi = analyze_eta_family(alpha0, t1, ap_t1, M, J, s1_3pi, eta, deltas, "3pi (9 m_pi^2)")
    fam_rhow = analyze_eta_family(alpha0, t1, ap_t1, M, J, s1_rhow, eta, deltas, "rho-omega")

    # Verify exact integral identity for constant step h=1 on [s1, inf):
    # PV int_{s1}^inf [M^2/(s(s-M^2)) - M^2/(s-t1)^2] ds = -pi * D_plus(s1, t1, M^2)
    M2_mp = M * M
    for s1_chk in (s1_3pi, s1_rhow):
        lhs_re = step_re(M2_mp, s1_chk) - M2_mp * step_re_deriv(t1, s1_chk)
        rhs_re = -D_plus(s1_chk, t1, M2_mp)
        assert abs(lhs_re - rhs_re) < mp.mpf("1e-70")

    # Verify pointwise sign of g(s) = M^2/(s(s-M^2)) - M^2/(s-t1)^2 on both sides of M^2
    for s_lo in (s1_3pi, mp.mpf("1.0"), mp.mpf("10.0"), M2_mp - mp.mpf("0.01")):
        g_lo = M2_mp / (s_lo * (s_lo - M2_mp)) - M2_mp / (s_lo - t1) ** 2
        assert g_lo < 0
    for s_hi in (M2_mp + mp.mpf("0.01"), mp.mpf("20.0"), mp.mpf("100.0")):
        g_hi = M2_mp / (s_hi * (s_hi - M2_mp)) - M2_mp / (s_hi - t1) ** 2
        assert g_hi > 0

    # Non-monotone negative control for Theorem 3.2(a):
    # A finite boxcar rho(s) = h_box on [s1, s2_box] with s2_box < M^2 has Im alpha(M^2) = 0,
    # yet matches alpha(0)=0.95, alpha'(t1)=0.25, Re alpha(M^2)=3 with b >= 0 and h_box >= 0!
    # This proves the non-decreasing hypothesis on rho(s) is genuinely necessary for Im alpha(M^2) > 0.
    s_a, s_b = s1_3pi, mp.mpf("10.0")  # strictly below M^2 = 17.64!
    # K_box(t) = (1/pi) ln|((s_b - t)*s_a) / ((s_a - t)*s_b)|; K'_box(t) = (1/pi)[1/(s_a-t) - 1/(s_b-t)]
    k_box_M2 = (step_re(M2_mp, s_a) - step_re(M2_mp, s_b))
    dk_box_t1 = (step_re_deriv(t1, s_a) - step_re_deriv(t1, s_b))
    det_box = k_box_M2 - M2_mp * dk_box_t1
    b_box = (ap_t1 * k_box_M2 - dk_box_t1 * (J - alpha0)) / det_box
    h_box = (J - alpha0 - M2_mp * ap_t1) / det_box
    assert abs(b_box + h_box * dk_box_t1 - ap_t1) < mp.mpf("1e-70")
    assert abs(alpha0 + b_box * M2_mp + h_box * k_box_M2 - J) < mp.mpf("1e-70")
    assert b_box >= 0 and h_box > 0
    nonmonotone_neg_control = {
        "description": "Boxcar rho(s) = h_box on [9 m_pi^2, 10.0 GeV^2] (strictly below M^2 = 17.64 GeV^2)",
        "s_a_GeV2": mp.nstr(s_a, 10),
        "s_b_GeV2": mp.nstr(s_b, 10),
        "b_GeV_m2": mp.nstr(b_box, 12),
        "h_box": mp.nstr(h_box, 12),
        "Im_alpha_M2": "0.0",
        "E_obs_t1": mp.nstr(J - alpha0 - ap_t1 * M2_mp, 12),
        "herglotz_valid": bool(b_box >= 0 and h_box > 0),
        "shows_monotonicity_necessary": True,
    }

    # Explicit D_+(t0, 0, M^2) = 0 critical ratio x_0 = 1 + W_0(e^{-1}) ~ 1.27846454
    x0_crit = 1 + mp.lambertw(mp.exp(-1))
    assert abs(x0_crit + mp.log(x0_crit - 1)) < mp.mpf("1e-70")

    # Conditional slope-capped lower bound on Gamma_BW GIVEN non-decreasing rho AND Re alpha'(M^2) <= Lambda'
    h1_min_3pi = mp.mpf(fam_3pi["h1_0_sharp_min"])
    h1_min_rhow = mp.mpf(fam_rhow["h1_0_sharp_min"])
    conditional_slope_table = []
    for lp_str in ["0.15", "0.25", "0.50", "1.00", "2.00", "5.00"]:
        lp = mp.mpf(lp_str)
        conditional_slope_table.append({
            "Lambda_prime_GeV_m2": lp_str,
            "Gamma_min_3pi_nondec_GeV": mp.nstr(h1_min_3pi / (M * lp), 10),
            "Gamma_min_rhow_nondec_GeV": mp.nstr(h1_min_rhow / (M * lp), 10),
        })

    # Smooth model-dependent benchmark: Im alpha(s) = c * sqrt(s - s0) * Theta(s - s0) (s0 = rho-omega)
    s0_test = mp.mpf("2.426")
    t_test = mp.mpf("1.0")
    num_half = (t_test / mp.pi) * mp.quad(lambda s: mp.sqrt(s - s0_test) / (s * (s - t_test)), [s0_test, mp.inf])
    ana_half = mp.sqrt(s0_test) - mp.sqrt(s0_test - t_test)
    assert abs(num_half - ana_half) < mp.mpf("1e-20")
    dK_half_t1 = mp.mpf(1) / (2 * mp.sqrt(s0_test - t1))
    K_half_M2 = mp.sqrt(s0_test)
    det_h = K_half_M2 - M2_mp * dK_half_t1
    b_h = (ap_t1 * K_half_M2 - dK_half_t1 * (J - alpha0)) / det_h
    c_h = ((J - alpha0) - M2_mp * ap_t1) / det_h
    im_half = c_h * mp.sqrt(M2_mp - s0_test)
    # Check Theorem 3.2(a) holds on the non-decreasing square-root model too!
    assert im_half >= -((J - alpha0 - ap_t1 * M2_mp) / D_plus(s0_test, t1, M2_mp))
    sqrt_model = {
        "model": "Im_alpha(s) = c * sqrt(s - s0) * Theta(s - s0) (model-dependent benchmark, s0=rho-omega)",
        "s0_GeV2": mp.nstr(s0_test, 10),
        "b_GeV_m2": mp.nstr(b_h, 12),
        "c_GeV_m1": mp.nstr(c_h, 12),
        "herglotz_valid": bool(b_h >= 0 and c_h >= 0),
        "Im_alpha_M2": mp.nstr(im_half, 12),
        "Re_alphap_M2": mp.nstr(b_h, 12),
        "Gamma_BW_GeV": mp.nstr(im_half / (M * b_h), 12),
        "finite_bound_holds": bool(im_half >= -((J - alpha0 - ap_t1 * M2_mp) / D_plus(s0_test, t1, M2_mp))),
        "note": "Exact closed-form square-root model; yields much larger Gamma_BW than single-step model because Im alpha grows as sqrt(s) while Re alpha' stays constant = b above threshold.",
    }

    # --- Part C: Scale-setting-invariant Regge-trajectory diagnostics & lattice/model atlas ---
    spectra = [
        {
            "name": "Morningstar_Peardon_1999",
            "source": "arXiv:hep-lat/9901004 Table VII (PRD 60, 034509)",
            "M_1mm": 3.85, "M_1mm_stat": 0.05, "M_1mm_sys": 0.19,
            "M_2mm": 3.93, "M_3mm": 4.13, "M_3mm_stat": 0.09, "M_3mm_sys": 0.20,
            "M_5mm": None, "M_7mm": None,
            "r0M_1mm": 9.40, "r0M_3mm": 10.06, "r0M_1mm_stat": 0.06, "r0M_3mm_stat": 0.21,
        },
        {
            "name": "Meyer_2005",
            "source": "arXiv:hep-lat/0508002 Table 7.12 (sqrt(sigma)=440(20) MeV)",
            "M_1mm": 3.24, "M_1mm_stat": 0.33, "M_1mm_sys": 0.15,
            "M_2mm": 3.66, "M_3mm": 4.33, "M_3mm_stat": 0.26, "M_3mm_sys": 0.20,
            "M_5mm": None, "M_7mm": None,
            "r0M_1mm": None, "r0M_3mm": None,
        },
        {
            "name": "Chen_et_al_2006",
            "source": "arXiv:hep-lat/0510074 Table XXI (PRD 73, 014516, r0^-1=410(20) MeV)",
            "M_1mm": 3.83, "M_1mm_stat": 0.04, "M_1mm_sys": 0.19,
            "M_2mm": 4.01, "M_3mm": 4.20, "M_3mm_stat": 0.045, "M_3mm_sys": 0.20,
            "M_5mm": None, "M_7mm": None,
            "r0M_1mm": 9.34, "r0M_3mm": 10.25, "r0M_1mm_stat": 0.04, "r0M_3mm_stat": 0.04,
        },
        {
            "name": "Athenodorou_Teper_2020",
            "source": "arXiv:2007.06422 Table 18 (JHEP 11 (2020) 172, r0=0.472(5) fm)",
            "M_1mm": 4.03, "M_1mm_stat": 0.07, "M_1mm_sys": 0.0,
            "M_2mm": 3.92, "M_3mm": None, "M_3mm_stat": None, "M_3mm_sys": None,
            "M_5mm": None, "M_7mm": None,
        },
        {
            "name": "Llanes_Estrada_Heff_2006",
            "source": "arXiv:hep-ph/0507205 Table I (Coulomb gauge H_eff^g)",
            "M_1mm": 3.95, "M_1mm_stat": 0.20, "M_1mm_sys": 0.0,
            "M_2mm": 4.15, "M_3mm": 4.15, "M_3mm_stat": 0.21, "M_3mm_sys": 0.0,
            "M_5mm": 5.05, "M_7mm": 5.90,
        },
        {
            "name": "Llanes_Estrada_HM_2006",
            "source": "arXiv:hep-ph/0507205 Table I (Constituent H_M)",
            "M_1mm": 3.49, "M_1mm_stat": 0.17, "M_1mm_sys": 0.0,
            "M_2mm": 3.66, "M_3mm": 3.92, "M_3mm_stat": 0.20, "M_3mm_sys": 0.0,
            "M_5mm": 5.15, "M_7mm": 6.14,
        },
        {
            "name": "Chen_Zhu_QCDSR_SetII_2021",
            "source": "arXiv:2103.17201 Table I (PRD 103, L091503, Set-II)",
            "M_1mm": 5.05, "M_1mm_stat": 0.17, "M_1mm_sys": 0.0,
            "M_2mm": 4.72, "M_3mm": 5.45, "M_3mm_stat": 0.32, "M_3mm_sys": 0.0,
            "M_5mm": None, "M_7mm": None,
        },
    ]

    regge_diagnostics = []
    for sp_row in spectra:
        m1, m3, m5 = sp_row["M_1mm"], sp_row["M_3mm"], sp_row["M_5mm"]
        rec = {
            "name": sp_row["name"],
            "source": sp_row["source"],
            "M_1mm_GeV": m1,
            "M_3mm_GeV": m3,
            "M_5mm_GeV": m5,
        }
        if m1 is not None and m3 is not None:
            r31 = m3 / m1
            r31_sq = r31 * r31
            ap_13 = 2.0 / (m3 * m3 - m1 * m1)
            a0_13 = (r31_sq - 3.0) / (r31_sq - 1.0)
            rec["R_31_scale_invariant"] = f"{r31:.6f}"
            rec["R_31_sq"] = f"{r31_sq:.6f}"
            rec["R_31_needed_for_alpha0_ge_0"] = f"{float(mp.sqrt(3)):.6f}"
            rec["alpha_p_if_1mm_3mm_linear_GeV_m2"] = f"{ap_13:.6f}"
            rec["alpha_0_if_1mm_3mm_linear"] = f"{a0_13:.6f}"
            rec["supports_1mm_3mm_same_linear_alpha0_ge_0"] = bool(r31_sq >= 3.0)
            if sp_row.get("r0M_1mm") is not None and sp_row.get("r0M_3mm") is not None:
                rm1, rm3 = sp_row["r0M_1mm"], sp_row["r0M_3mm"]
                s1_e, s3_e = sp_row["r0M_1mm_stat"], sp_row["r0M_3mm_stat"]
                r_dim = rm3 / rm1
                r_err = r_dim * float(mp.sqrt((s3_e / rm3) ** 2 + (s1_e / rm1) ** 2))
                rec["R_31_from_r0M"] = f"{r_dim:.6f} +/- {r_err:.6f}"
                rec["sigma_below_sqrt3"] = f"{(float(mp.sqrt(3)) - r_dim) / r_err:.2f}"
        if m3 is not None:
            rec["alpha_p_crit_for_alpha0_0p95"] = f"{(3.0 - 0.95) / (m3 * m3):.6f}"
            rec["alpha_p_crit_for_alpha0_1p00"] = f"{(3.0 - 1.00) / (m3 * m3):.6f}"
            rec["E_at_alpha0_0p95_ap_0p25"] = f"{3.0 - 0.95 - 0.25 * m3 * m3:.6f}"
            rec["E_at_alpha0_1p00_ap_0p25"] = f"{3.0 - 1.00 - 0.25 * m3 * m3:.6f}"
            rec["alpha_0_if_linear_ap_0p25"] = f"{3.0 - 0.25 * m3 * m3:.6f}"
        if m3 is not None and m5 is not None:
            r53 = m5 / m3
            r53_sq = r53 * r53
            ap_35 = 2.0 / (m5 * m5 - m3 * m3)
            a0_35 = (3.0 * r53_sq - 5.0) / (r53_sq - 1.0)
            rec["R_53_scale_invariant"] = f"{r53:.6f}"
            rec["alpha_p_35_linear_GeV_m2"] = f"{ap_35:.6f}"
            rec["alpha_0_35_linear"] = f"{a0_35:.6f}"
        regge_diagnostics.append(rec)

    ols_audits = []
    for label, masses, printed_ap, printed_a0 in [
        ("H_eff^g (hep-ph/0507205)", [(3, 4.15), (5, 5.05), (7, 5.90)], 0.23, -0.88),
        ("H_M (hep-ph/0507205)", [(3, 3.92), (5, 5.15), (7, 6.14)], 0.18, 0.25),
    ]:
        xs = np.array([m * m for _, m in masses], dtype=np.float64)
        ys = np.array([j for j, _ in masses], dtype=np.float64)
        slope, intercept = np.polyfit(xs, ys, 1)
        ols_audits.append({
            "model": label,
            "points_J_M": masses,
            "ols_alpha_p": f"{slope:.6f}",
            "ols_alpha_0": f"{intercept:.6f}",
            "printed_alpha_p": printed_ap,
            "printed_alpha_0": printed_a0,
            "delta_alpha_p": f"{slope - printed_ap:.6f}",
            "delta_alpha_0": f"{intercept - printed_a0:.6f}",
        })

    m2pp_from_line = mp.sqrt((mp.mpf("2") - mp.mpf("1.08")) / mp.mpf("0.25"))
    assert abs(float(m2pp_from_line) - 1.9183326) < 1e-6

    out = {
        "theorem": "T3_Herglotz_continuation_nogo_finite_Im_bound_scale_invariant_Regge",
        "symbolic_identities_verified": True,
        "part_A_nogo_counterexamples": {
            "statement": "For any strictly interior single-step baseline (b0 > 0, h1_0 > 0), any fixed 0 < eta < eta_max = pi * b0 * D_plus / K1'(t1), and s2(delta) = (1 + delta) M^2 with h2(delta) = eta / ln(1/delta), there exists delta_0(eta) > 0 such that for all 0 < delta < delta_0(eta), b(delta) > 0, h1(delta) > 0, h2(delta) > 0 (valid Herglotz, non-decreasing rho), Re alpha'(M^2) ~ eta / (pi M^2 delta ln(1/delta)) -> +inf, and Gamma_BW(delta) ~ (pi M h1_inf / eta) delta ln(1/delta) -> 0+. Thus inf Gamma_BW = 0 without an explicit upper bound on Re alpha'(M^2). By contrast, holding h2 fixed as delta -> 0 forces b(delta) -> -inf (violating Herglotz positivity).",
            "credit": "Explicitly acknowledges reviewer Schuture's two-step counterexample on #11705 (comment 8168690381) and revision-1 critique on #14784 (comment 8215621187).",
            "family_3pi": fam_3pi,
            "family_rhow": fam_rhow,
        },
        "part_B_finite_Im_alpha_bound_and_models": {
            "statement": "For any once-subtracted Herglotz function with b >= 0, non-decreasing rho(s) on [t0, inf), finite Re alpha(M^2) = J, and D_plus(t0, t1, M^2) = (1/pi)*[M^2/(t0 - t1) + ln(M^2/t0 - 1)] > 0 (with t1 <= 0 < t0 < M^2), the subtracted integrand [rho(s) - rho(M^2)]*[M^2/(s(s-M^2)) - M^2/(s-t1)^2] is pointwise >= 0 everywhere on (t0, inf) \\ {M^2}, proving the exact, finite, sharp lower bound Im alpha(M^2) >= -E_obs(t1) / D_plus(t0, t1, M^2) = [alpha(0) + alpha'(t1) M^2 - J] / D_plus(t0, t1, M^2) (equality holds iff rho(s) = h1_0 * Theta(s - t0)). No divergent splitting I_</I_> is used.",
            "x0_crit_t1_zero": mp.nstr(x0_crit, 12),
            "E_obs_t1_GeV": mp.nstr(J - alpha0 - ap_t1 * M2_mp, 12),
            "nonmonotone_negative_control": nonmonotone_neg_control,
            "conditional_slope_capped_Gamma_min": conditional_slope_table,
            "sqrt_threshold_model_dependent": sqrt_model,
        },
        "part_C_scale_invariant_regge_diagnostics": {
            "spectra_diagnostics": regge_diagnostics,
            "ols_audit_hep_ph_0507205": ols_audits,
            "pomeron_2609_16790_p24_check": {
                "formula": "1.08 + 0.25 * M^2 = 2",
                "exact_M_GeV": mp.nstr(m2pp_from_line, 12),
                "printed_2609_16790_p24": "2.1-2.2 GeV",
                "discrepancy_flag": True,
            },
        },
    }

    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"  3pi eta=1.0 (eta_max={fam_3pi['eta_max']}): b_inf={fam_3pi['b_inf_GeV_m2']}, h1_inf={fam_3pi['h1_inf']}, h1_0_sharp_min={fam_3pi['h1_0_sharp_min']}")
    print(f"    delta=1e-12: b={fam_3pi['eta_family_rows'][-1]['b_GeV_m2']}, Gamma_BW={fam_3pi['eta_family_rows'][-1]['Gamma_BW_GeV']}, ratio={fam_3pi['eta_family_rows'][-1]['ratio_Gamma_over_asymp']}")
    print(f"    fixed h2=1, delta=1e-6 NEG CONTROL: b={fam_3pi['fixed_h2_1_delta_1e-6_neg_control']['b_GeV_m2']} (valid={fam_3pi['fixed_h2_1_delta_1e-6_neg_control']['herglotz_valid']})")
    print(f"  rho-omega eta=1.0 (eta_max={fam_rhow['eta_max']}): b_inf={fam_rhow['b_inf_GeV_m2']}, h1_0_sharp_min={fam_rhow['h1_0_sharp_min']}, delta=1e-12 Gamma_BW={fam_rhow['eta_family_rows'][-1]['Gamma_BW_GeV']}")
    print(f"  nonmonotone boxcar NEG CONTROL: b={nonmonotone_neg_control['b_GeV_m2']}, h_box={nonmonotone_neg_control['h_box']}, Im_alpha(M^2)=0")


if __name__ == "__main__":
    main()
