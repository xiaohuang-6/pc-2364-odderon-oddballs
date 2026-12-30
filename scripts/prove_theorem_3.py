#!/usr/bin/env python3
"""Theorem 3: Rigorous Herglotz (Nevanlinna-Pick) dispersion analysis of the
spacelike-to-timelike Regge trajectory continuation.
  - Part A: Exact No-Go Theorem (inf Gamma_BW = 0 without an upper bound on Re alpha'(M^2)),
            verified via explicit two-step counterexamples (crediting reviewer Schuture
            on #11705) and exact second-sheet complex pole locations.
  - Part B: Exact Unconditional Herglotz Convexity & Nonlinearity-Excess E(M^2) Lower Bound
            (counterexample-proof across arbitrary spectral structure above M^2), plus
            explicitly conditional slope-capped width bound and single-step model benchmark.
  - Part C: Exact scale-setting-invariant Regge-trajectory diagnostics (R_31, R_53, R_20, R_42)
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


def solve_two_step(
    alpha0: mp.mpf,
    t1: mp.mpf,
    ap_t1: mp.mpf,
    M: mp.mpf,
    J: mp.mpf,
    s1: mp.mpf,
    s2: mp.mpf,
    h2: mp.mpf,
) -> dict[str, str]:
    """Solve alpha(t) = alpha0 + b*t + h1*K(t,s1) + h2*K(t,s2) for (b, h1) matching
    alpha'(t1) = ap_t1 and Re alpha(M^2) = J. Check Herglotz positivity b>=0, h1>=0, h2>=0."""
    M2 = M * M
    # Linear system:
    #   b + h1 * step_re_deriv(t1, s1) = ap_t1 - h2 * step_re_deriv(t1, s2)
    #   b * M2 + h1 * step_re(M2, s1) = J - alpha0 - h2 * step_re(M2, s2)
    a11, a12 = mp.mpf(1), step_re_deriv(t1, s1)
    a21, a22 = M2, step_re(M2, s1)
    r1 = ap_t1 - h2 * step_re_deriv(t1, s2)
    r2 = J - alpha0 - h2 * step_re(M2, s2)
    det = a11 * a22 - a12 * a21
    b = (r1 * a22 - a12 * r2) / det
    h1 = (a11 * r2 - r1 * a21) / det

    # Check exact matching residuals
    res_ap = abs(b + h1 * step_re_deriv(t1, s1) + h2 * step_re_deriv(t1, s2) - ap_t1)
    res_re = abs(alpha0 + b * M2 + h1 * step_re(M2, s1) + h2 * step_re(M2, s2) - J)
    assert res_ap < mp.mpf("1e-70") and res_re < mp.mpf("1e-70")

    re_ap_M2 = b + h1 * step_re_deriv(M2, s1) + h2 * step_re_deriv(M2, s2)
    im_M2 = h1  # since s1 < M2 < s2
    gamma_bw = im_M2 / (M * re_ap_M2)

    # Check exact second-sheet pole: analytically continue across (s1, s2) where Im alpha = +h1:
    # alpha^{II}(z) = alpha0 + b*z + h1 * (step_complex_sheet1(z, s1) - 2j) + h2 * step_complex_sheet1(z, s2)
    # Note: for Im z < 0, step_complex_sheet1(z, s1) has Im in (-1, 0), matching analytic continuation from Im z > 0!
    # Wait: verify! As z crosses (s1, s2) from upper to lower half-plane, arg(1 - z/s1) goes from -pi to +pi,
    # so -ln(1 - z/s1)/pi = -ln|...|/pi - i*arg/pi jumps by -2i when staying on principal branch!
    # Therefore sheet-II continuation from the upper half-plane (Im z > 0) into Im z < 0 is:
    #   K^{II}(z, s1) = -(1/pi) * (log(1 - z/s1) - 2*pi*i) = -(1/pi)*log(1 - z/s1) + 2i?
    # Check sign! At z = M2 + i*eps: 1 - z/s1 = -(M2/s1 - 1) - i*eps => arg = -pi => K(z) = -ln|...|/pi + i (+1).
    # At z = M2 - i*eps: 1 - z/s1 = -(M2/s1 - 1) + i*eps => arg = +pi => principal K = -ln|...|/pi - i (+1).
    # To match K(M2 + i*eps) continuously, add +2i to principal K when Im z < 0!
    def alpha_II(z: mp.mpc) -> mp.mpc:
        k1 = step_complex_sheet1(z, s1) + 2j  # continued from Im z > 0 into Im z < 0 across (s1, s2)
        k2 = step_complex_sheet1(z, s2)       # analytic at M2 since M2 < s2!
        return alpha0 + b * z + h1 * k1 + h2 * k2

    # Check continuity across (s1, s2):
    assert abs(alpha_II(M2 - mp.mpc(0, "1e-30")) - (alpha0 + b * M2 + h1 * (step_re(M2, s1) + 1j) + h2 * step_re(M2, s2))) < mp.mpf("1e-25")

    pole_found = False
    pole_M = None
    pole_G = None
    if re_ap_M2 > 0 and b >= 0 and h1 >= 0:
        z_guess = mp.mpc(M2, -im_M2 / re_ap_M2)
        try:
            z_p = mp.findroot(lambda z: alpha_II(z) - J, z_guess, tol=mp.mpf("1e-40"), maxsteps=100)
            if mp.im(z_p) < 0 and mp.re(z_p) > s1 and abs(alpha_II(z_p) - J) < mp.mpf("1e-35"):
                # Convert t_p = (M_p - i Gamma_p / 2)^2 = M_p^2 - Gamma_p^2/4 - i M_p Gamma_p
                w_p = mp.sqrt(z_p)
                pole_M = mp.re(w_p)
                pole_G = -2 * mp.im(w_p)
                pole_found = True
        except Exception:
            pole_found = False

    return {
        "s1_GeV2": mp.nstr(s1, 10),
        "s2_over_M2": mp.nstr(s2 / M2, 10),
        "h2": mp.nstr(h2, 10),
        "b_GeV_m2": mp.nstr(b, 15),
        "h1_Im_alpha_M2": mp.nstr(h1, 15),
        "Re_alphap_M2": mp.nstr(re_ap_M2, 15),
        "herglotz_valid": bool(b >= 0 and h1 >= 0 and h2 >= 0),
        "Gamma_BW_GeV": mp.nstr(gamma_bw, 15),
        "pole_II_found": pole_found,
        "pole_M_GeV": mp.nstr(pole_M, 12) if pole_found and pole_M is not None else None,
        "pole_Gamma_GeV": mp.nstr(pole_G, 12) if pole_found and pole_G is not None else None,
        "excess_E_M2": mp.nstr(J - alpha0 - (b + h1 * step_re_deriv(0, s1) + h2 * step_re_deriv(0, s2)) * M2, 12),
        "_exact": {"b": b, "h1": h1, "h2": h2, "s2": s2},
    }


def main() -> None:
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t3.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- Symbolic verification of once- and twice-subtracted Herglotz kernels ---
    t, s, M2 = sp.symbols("t s M2", positive=True)
    # 1/(s*(s-t)) - 1/s^2 = t / (s^2*(s-t))
    diff_id = sp.simplify(t / (s * (s - t)) - t / s**2 - t**2 / (s**2 * (s - t)))
    assert diff_id == 0
    # Derivatives of K(t,s) = t / (s*(s-t)) for t < s:
    K = t / (s * (s - t))
    assert sp.simplify(sp.diff(K, t) - 1 / (s - t)**2) == 0
    assert sp.simplify(sp.diff(K, t, 2) - 2 / (s - t)**3) == 0

    # --- Part A: Explicit two-step counterexamples (No-Go: inf Gamma_BW = 0) ---
    alpha0 = mp.mpf("0.95")
    t1 = mp.mpf("-0.6")
    ap_t1 = mp.mpf("0.25")
    M = mp.mpf("4.2")
    J = mp.mpf("3")
    m_pi = mp.mpf("0.13957039")
    s1_3pi = 9 * m_pi * m_pi
    s1_rhow = (mp.mpf("0.77526") + mp.mpf("0.78266")) ** 2

    # First reproduce reviewer Schuture's diagnostic points on #11705 (s2 = 1.1 M^2, h2 = 1.0)
    # and then show Gamma_BW -> 0 monotonically as s2 -> M^2+ with h2 -> 0 properly!
    counterexamples_3pi = []
    for label, s2_fac, h2_str in [
        ("single_step_h2_0", "1.1", "0.0"),
        ("schuture_1p1_h2_1", "1.1", "1.0"),
        ("delta_0p05_h2_0p6", "1.05", "0.6"),
        ("delta_0p01_h2_0p35", "1.01", "0.35"),
        ("delta_0p001_h2_0p2", "1.001", "0.2"),
        ("delta_1e-4_h2_0p15", "1.0001", "0.15"),
        ("delta_1e-6_h2_0p10", "1.000001", "0.10"),
    ]:
        row = solve_two_step(alpha0, t1, ap_t1, M, J, s1_3pi, mp.mpf(s2_fac) * M * M, mp.mpf(h2_str))
        row["label"] = label
        row["threshold"] = "3pi (9 m_pi^2)"
        assert row["herglotz_valid"] is True, f"Invalid Herglotz counterexample: {row}"
        counterexamples_3pi.append(row)

    counterexamples_rhow = []
    for label, s2_fac, h2_str in [
        ("single_step_h2_0", "1.1", "0.0"),
        ("schuture_1p1_h2_1", "1.1", "1.0"),
        ("delta_0p01_h2_0p35", "1.01", "0.35"),
        ("delta_1e-4_h2_0p15", "1.0001", "0.15"),
        ("delta_1e-6_h2_0p10", "1.000001", "0.10"),
    ]:
        row = solve_two_step(alpha0, t1, ap_t1, M, J, s1_rhow, mp.mpf(s2_fac) * M * M, mp.mpf(h2_str))
        row["label"] = label
        row["threshold"] = "rho-omega"
        assert row["herglotz_valid"] is True, f"Invalid Herglotz counterexample: {row}"
        counterexamples_rhow.append(row)

    # Confirm strict monotone collapse of Gamma_BW well below single-step value AND toward 0!
    g_single_3pi = float(counterexamples_3pi[0]["Gamma_BW_GeV"])
    g_schut_3pi = float(counterexamples_3pi[1]["Gamma_BW_GeV"])
    g_tiny_3pi = float(counterexamples_3pi[-1]["Gamma_BW_GeV"])
    assert g_schut_3pi < g_single_3pi
    assert g_tiny_3pi < 1e-4

    # Also verify exact second-sheet pole narrows as well (Wait: check delta_0p05 vs single_step;
    # for tiny delta << h1/Re alpha', the pole sits in the shadow of the s2 branch point so we report pole_II_found honestly!)
    # Check asymptotic theorem for fixed h2 = eta / ln(1/delta) with delta -> 0:
    #   delta Re alpha(M^2) = (h2/pi) ln((1+delta)/delta) ~ eta/pi (O(1))
    #   delta Re alpha'(M^2) = h2 / (pi * M^2 * delta) ~ eta / (pi * M^2 * delta * ln(1/delta)) -> +inf!
    #   => Gamma_BW -> 0 unconditionally for ANY fixed alpha0, t1, ap_t1, M, J, s1!

    # --- Part B: Unconditional Nonlinearity-Excess E(M^2) & Conditional Slope-Capped Bounds ---
    # Exact identity: E(M^2) = J - alpha(0) - alpha'(0)*M^2 = (M^4/pi) PV int_{t0}^inf rho(s)/(s^2*(s-M^2)) ds
    # Check numerically on the counterexamples (at full 80-dps!) that the sub-M^2 integral strictly satisfies the bound!
    excess_checks = []
    for row in counterexamples_3pi:
        ex = row.pop("_exact")
        h1_val = ex["h1"]
        h2_val = ex["h2"]
        b_val = ex["b"]
        s2_val = ex["s2"]
        ap0_val = b_val + h1_val * step_re_deriv(0, s1_3pi) + h2_val * step_re_deriv(0, s2_val)
        E_val = J - alpha0 - ap0_val * M * M
        I_h1 = h1_val * (step_re(M * M, s1_3pi) - step_re_deriv(0, s1_3pi) * M * M)
        I_h2 = h2_val * (step_re(M * M, s2_val) - step_re_deriv(0, s2_val) * M * M)
        assert abs((I_h1 + I_h2) - E_val) < mp.mpf("1e-65")
        assert I_h2 >= 0
        assert -I_h1 >= -E_val - mp.mpf("1e-65")
        assert ap0_val >= ap_t1 - mp.mpf("1e-65")
        E_obs = J - alpha0 - ap_t1 * M * M
        assert -I_h1 >= -E_obs - mp.mpf("1e-65")
        excess_checks.append({
            "label": row["label"],
            "alpha_p_0": mp.nstr(ap0_val, 12),
            "E_at_0": mp.nstr(E_val, 12),
            "E_obs_t1": mp.nstr(E_obs, 12),
            "neg_I_h1_below_M2_plus_tail": mp.nstr(-I_h1, 12),
            "I_h2_above_M2": mp.nstr(I_h2, 12),
            "h1_min_if_single_step": mp.nstr((-E_obs) / (step_re_deriv(0, s1_3pi) * M * M - step_re(M * M, s1_3pi)), 12),
            "bound_holds": bool(-I_h1 >= -E_obs - mp.mpf("1e-65")),
        })
    for row in counterexamples_rhow:
        row.pop("_exact", None)

    # Exact theorem for ANY Herglotz function with Im alpha(s) >= 0 and s2 > M^2:
    #   Decompose Im alpha(s) = rho_<(s) on [t0, M^2) + rho_>(s) on [M^2, inf)
    #   Then for any alpha(t) with Re alpha(M^2) = J:
    #     E_obs(t1) = J - alpha(0) - alpha'(t1)*M^2 >= J - alpha(0) - alpha'(0)*M^2
    #               = I_<(M^2) + I_>(M^2) >= I_<(M^2),
    #   where I_>(M^2) = (M^4/pi) int_{M^2}^inf rho_>(s)/(s^2*(s-M^2)) ds >= 0.
    #   Wait: if rho(s) has a jump at s1 and stays >= h_flat on [M^2 - eps, M^2 + eps], split off the constant
    #   h_0 = rho(M^2) on [s1, inf): even simpler, the ONCE-subtracted excess using K(M^2, s) - M^2 K'(0, s)
    #   is STRICTLY POSITIVE for every s > M^2! Prove symbolically via series / inequality:
    #   For u = s/M^2 > 1: f(u) = 1/(u(u-1)) - 1/u^2 = 1/(u^2(u-1)) > 0 identically!
    u = sp.Symbol("u", real=True)
    f_u = sp.simplify(1 / (u * (u - 1)) - 1 / u**2)
    assert f_u == 1 / (u**2 * (u - 1))
    # Also verify for step at s_c = u * M^2 (u > 1): -ln(1 - 1/u) - 1/u = sum_{k=2}^inf 1/(k * u^k) > 0 strictly!
    for u_val in [1.0001, 1.01, 1.1, 2.0, 10.0]:
        val_u = -mp.log(1 - 1 / mp.mpf(str(u_val))) - 1 / mp.mpf(str(u_val))
        assert val_u > 0

    # Conditional lower bound on Gamma_BW GIVEN a user-declared slope ceiling Re alpha'(M^2) <= Lambda'
    # AND a declared constant-step-equivalent Im alpha(M^2) = h1:
    # For the single-step benchmark (h2 = 0), compute the exact model-dependent (h1, Gamma_BW) AND
    # the exact conditional curve Gamma_min(Lambda') = h1_single / (M * Lambda').
    conditional_slope_table = []
    E_obs_3pi = J - alpha0 - ap_t1 * M * M
    # Exact kernel for constant step starting at t0: D(t0, M2) = M2/(pi*t0) - (1/pi)*ln(M2/t0 - 1)
    # Wait: include exact t1=-0.6 constraint too! Using solve_two_step with h2=0:
    ss_3pi = counterexamples_3pi[0]
    ss_rhow = counterexamples_rhow[0]
    for lp_str in ["0.15", "0.25", "0.50", "1.00", "2.00", "5.00"]:
        lp = mp.mpf(lp_str)
        conditional_slope_table.append({
            "Lambda_prime_GeV_m2": lp_str,
            "Gamma_if_Im_eq_h1_3pi_GeV": mp.nstr(mp.mpf(ss_3pi["h1_Im_alpha_M2"]) / (M * lp), 10),
            "Gamma_if_Im_eq_h1_rhow_GeV": mp.nstr(mp.mpf(ss_rhow["h1_Im_alpha_M2"]) / (M * lp), 10),
        })

    # Also test a smooth, non-decreasing power-law spectral model Im alpha(s) = c * (s - s0)^p * Theta(s - s0)
    # (explicitly labeled MODEL-DEPENDENT benchmark, p = 1/2 two-body phase space!)
    # For p = 1/2, (t/pi) int_{s0}^inf sqrt(s-s0)/(s*(s-t)) ds has exact closed form (subtracted at 0):
    # Let x = sqrt(s - s0): 2*t/pi int_0^inf x^2/((x^2+s0)(x^2+s0-t)) dx
    # For t < s0: = (2/pi) * [ pi/2 * (sqrt(s0) - sqrt(s0 - t)) ] = sqrt(s0) - sqrt(s0 - t)? Wait: check at t->0!
    # Derivative at t=0: 1/(2 sqrt(s0)). For t > s0 (t+i0+): sqrt(s0 - t - i0+) = -i sqrt(t - s0), so
    #   I_{1/2}(t) = c * [sqrt(s0) + i sqrt(t - s0)]! Check real part for t > s0: Re I_{1/2}(t) = c sqrt(s0) (CONSTANT!).
    # Wait: that converges with 1 subtraction (Im ~ sqrt(s)), giving Re = const for t > s0! Verify numerically with mpmath.quad!
    s0_test = mp.mpf("2.426")
    t_test = mp.mpf("1.0")
    num_half = (t_test / mp.pi) * mp.quad(lambda s: mp.sqrt(s - s0_test) / (s * (s - t_test)), [s0_test, mp.inf])
    ana_half = mp.sqrt(s0_test) - mp.sqrt(s0_test - t_test)
    assert abs(num_half - ana_half) < mp.mpf("1e-20")
    # Notice: for p = 1/2, Re I_{1/2}(M^2) = c sqrt(s0) is independent of M^2, so matching alpha(0), alpha'(t1), Re alpha(M^2)
    # gives a linear system with exact closed form (test b >= 0, c >= 0!):
    M2 = M * M
    dK_half_t1 = mp.mpf(1) / (2 * mp.sqrt(s0_test - t1))
    K_half_M2 = mp.sqrt(s0_test)
    # b + c * dK_half_t1 = ap_t1, b*M2 + c * K_half_M2 = J - alpha0
    det_h = K_half_M2 - M2 * dK_half_t1
    b_h = (ap_t1 * K_half_M2 - dK_half_t1 * (J - alpha0)) / det_h
    c_h = ((J - alpha0) - M2 * ap_t1) / det_h
    sqrt_model = {
        "model": "Im_alpha(s) = c * sqrt(s - s0) * Theta(s - s0) (model-dependent benchmark, s0=rho-omega)",
        "s0_GeV2": mp.nstr(s0_test, 10),
        "b_GeV_m2": mp.nstr(b_h, 12),
        "c_GeV_m1": mp.nstr(c_h, 12),
        "herglotz_valid": bool(b_h >= 0 and c_h >= 0),
        "Im_alpha_M2": mp.nstr(c_h * mp.sqrt(M2 - s0_test), 12),
        "Re_alphap_M2": mp.nstr(b_h, 12),
        "Gamma_BW_GeV": mp.nstr(c_h * mp.sqrt(M2 - s0_test) / (M * b_h), 12),
        "note": "Exact closed-form square-root model; yields different (larger) Gamma_BW than single-step model because Im alpha grows as sqrt(s) while Re alpha' stays constant = b above threshold!",
    }

    # --- Part C: Scale-setting-invariant Regge-trajectory diagnostics & lattice/model atlas ---
    # Primary source masses read directly from PDFs:
    spectra = [
        # (name, source, M_1mm, err_1mm_stat, M_2mm, M_3mm, err_3mm_stat, M_5mm, units, scale_note)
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
        m1 = sp_row["M_1mm"]
        m3 = sp_row["M_3mm"]
        m5 = sp_row["M_5mm"]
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
            # Same linear trajectory (J=1, J=3): alpha' = 2/(M3^2 - M1^2), alpha0 = (R31^2 - 3)/(R31^2 - 1)
            ap_13 = 2.0 / (m3 * m3 - m1 * m1)
            a0_13 = (r31_sq - 3.0) / (r31_sq - 1.0)
            rec["R_31_scale_invariant"] = f"{r31:.6f}"
            rec["R_31_sq"] = f"{r31_sq:.6f}"
            rec["R_31_needed_for_alpha0_ge_0"] = f"{float(mp.sqrt(3)):.6f}"
            rec["alpha_p_if_1mm_3mm_linear_GeV_m2"] = f"{ap_13:.6f}"
            rec["alpha_0_if_1mm_3mm_linear"] = f"{a0_13:.6f}"
            rec["supports_1mm_3mm_same_linear_alpha0_ge_0"] = bool(r31_sq >= 3.0)
            # Propagate statistical uncertainty on R_31 using dimensionless r0M if available
            if sp_row.get("r0M_1mm") is not None and sp_row.get("r0M_3mm") is not None:
                rm1, rm3 = sp_row["r0M_1mm"], sp_row["r0M_3mm"]
                s1, s3 = sp_row["r0M_1mm_stat"], sp_row["r0M_3mm_stat"]
                r_dim = rm3 / rm1
                r_err = r_dim * float(mp.sqrt((s3 / rm3) ** 2 + (s1 / rm1) ** 2))
                rec["R_31_from_r0M"] = f"{r_dim:.6f} +/- {r_err:.6f}"
                rec["sigma_below_sqrt3"] = f"{(float(mp.sqrt(3)) - r_dim) / r_err:.2f}"
        if m3 is not None:
            # Critical slope alpha'_crit = (3 - alpha0) / M_3^2 separating E > 0 from E < 0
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

    # OLS linear fits to hep-ph/0507205 Table I (J = 3, 5, 7) vs printed equations on p. 4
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

    # Verify Pomeron trajectory check in Card Source 4 (2609.16790 p. 24):
    # alpha_P(t) = 1.08 + 0.25 t = 2 => M_2++ = sqrt(0.92 / 0.25) = 1.91833 GeV (vs printed "2.1-2.2 GeV")
    m2pp_from_line = mp.sqrt((mp.mpf("2") - mp.mpf("1.08")) / mp.mpf("0.25"))
    assert abs(float(m2pp_from_line) - 1.9183326) < 1e-6

    out = {
        "theorem": "T3_Herglotz_continuation_nogo_excess_scale_invariant_Regge",
        "symbolic_identities_verified": True,
        "part_A_nogo_counterexamples": {
            "statement": "For any alpha(0) < J, t1 <= 0, alpha'(t1) > 0, t0 < M^2, and eps > 0, there exists a Herglotz function with Im alpha >= 0 and c_inf >= 0 matching alpha(0), alpha'(t1), and Re alpha(M^2) = J whose narrow-width ratio Gamma_BW = Im alpha(M^2) / (M Re alpha'(M^2)) < eps. Thus inf Gamma_BW = 0 without an added upper bound on Re alpha'(M^2).",
            "credit": "Explicitly acknowledges reviewer Schuture's two-step counterexample on OpenRSI issue #11705 (comment 8168690381).",
            "threshold_3pi": counterexamples_3pi,
            "threshold_rhow": counterexamples_rhow,
        },
        "part_B_unconditional_excess_and_conditional_models": {
            "statement": "E_obs(t1) = J - alpha(0) - alpha'(t1)*M^2 >= E(0) = I_<(M^2) + I_>(M^2) >= I_<(M^2) unconditionally, since the twice-subtracted kernel 1/(u^2*(u-1)) > 0 for all u = s/M^2 > 1.",
            "excess_checks_3pi": excess_checks,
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
    print(f"  3pi single-step Gamma_BW = {g_single_3pi:.4f} GeV; Schuture 1.1*M^2 h2=1 -> {g_schut_3pi:.4f} GeV; delta=1e-6 -> {g_tiny_3pi:.3e} GeV")
    print(f"  2609.16790 p.24 Pomeron M_2++ exact = {mp.nstr(m2pp_from_line, 6)} GeV (vs printed 2.1-2.2 GeV)")
    for d in regge_diagnostics[:3]:
        print(f"  {d['name']}: R_31={d.get('R_31_scale_invariant')}, alpha0_13={d.get('alpha_0_if_1mm_3mm_linear')}")


if __name__ == "__main__":
    main()
