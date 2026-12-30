#!/usr/bin/env python3
"""Theorem 5: Model-independent spacelike-timelike link —
  - Part A: D0+TOTEM (arXiv:2012.03981) optical-theorem, reverse-triangle |F_-| lower bound,
            phase-angle ambiguity, and Stouffer/Fisher significance audit.
  - Part B: Energy-scaling discrimination matrix from RHIC (200 GeV) to FCC-hh (100 TeV)
            separating omega/rho, Coulomb-gauge H_M, Janik-Wosiek, NLO BLV (2611.37918),
            LO BLV cut, critical pole, and Maximal Odderon.
  - Part C: Exact isospin I=0, G=-1, C=-1 strong-decay selection-rule matrix across PPP,
            VPP, VVP, VVV and 2-body isobar channels (auditing 2103.17201 p. 4 and
            2609.16790 p. 25)."""

from __future__ import annotations

import json
from pathlib import Path

import flint
import mpmath as mp

from guard import enforce_unoptimized

enforce_unoptimized()
flint.ctx.dps = 80
mp.mp.dps = 80


def norm_cdf(z: mp.mpf) -> mp.mpf:
    return mp.mpf("0.5") * (1 + mp.erf(z / mp.sqrt(2)))


def inv_norm_sf_two_sided(p: mp.mpf) -> mp.mpf:
    # Solve 2*(1 - Phi(z)) = p => erfc(z/sqrt(2)) = p
    return mp.findroot(lambda z: mp.erfc(z / mp.sqrt(2)) - p, mp.mpf("3.4"), tol=mp.mpf("1e-50"))


def inv_norm_sf_one_sided(p: mp.mpf) -> mp.mpf:
    return mp.findroot(lambda z: mp.mpf("0.5") * mp.erfc(z / mp.sqrt(2)) - p, mp.mpf("3.2"), tol=mp.mpf("1e-50"))


def main() -> None:
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t5.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- Part A: D0+TOTEM (arXiv:2012.03981) optical theorem & significance checks ---
    # Exact conversion: hbar*c = 0.1973269804 GeV*fm, 1 fm^2 = 10 mb => (hbar*c)^2 = 0.3893793721... mb*GeV^2
    hbarc_GeV_fm = flint.arb("0.1973269804")
    hbarc2_mb_GeV2 = (hbarc_GeV_fm ** 2) * flint.arb(10)

    sigma_tot_pp = flint.arb("82.7")      # mb (2012.03981 p. 7)
    sigma_tot_err = flint.arb("3.1")      # mb
    rho_1p96 = flint.arb("0.145")         # COMPETE extrapolation (2012.03981 p. 7)
    dsdt0_pp = (flint.arb(1) + rho_1p96**2) * (sigma_tot_pp**2) / (flint.arb(16) * flint.arb.pi() * hbarc2_mb_GeV2)
    dsdt0_err_prop = dsdt0_pp * flint.arb(2) * (sigma_tot_err / sigma_tot_pp)
    d0_op = flint.arb("341")              # mb/GeV^2 (2012.03981 p. 7)
    d0_op_err = flint.arb("49")
    rescale = d0_op / dsdt0_pp
    # Note: 2012.03981 states rescale uncertainty 0.071 comes from TOTEM extrapolated OP uncertainty (26/357 = 0.0728)
    rescale_err_totem_only = rescale * (flint.arb("26") / flint.arb("357"))

    # Significance check on p = 0.00061 (2012.03981 p. 7)
    p_dip = mp.mpf("0.00061")
    z_dip_two = inv_norm_sf_two_sided(p_dip)
    z_dip_one = inv_norm_sf_one_sided(p_dip)
    # Check Stouffer combination Z_comb = (Z1 + Z2) / sqrt(2) with TOTEM 13 TeV rho+sigma_tot Z2 in [3.4, 4.6]
    stouffer_two_lo = (z_dip_two + mp.mpf("3.4")) / mp.sqrt(2)
    stouffer_two_hi = (z_dip_two + mp.mpf("4.6")) / mp.sqrt(2)
    stouffer_one_hi = (z_dip_one + mp.mpf("4.6")) / mp.sqrt(2)
    # Fisher combination: -2 (ln p1 + ln p2) ~ chi2(dof=4), using two-sided p values
    p_totem_lo = mp.erfc(mp.mpf("3.4") / mp.sqrt(2))
    p_totem_hi = mp.erfc(mp.mpf("4.6") / mp.sqrt(2))
    fisher_stat_lo = -2 * (mp.log(p_dip) + mp.log(p_totem_lo))
    fisher_stat_hi = -2 * (mp.log(p_dip) + mp.log(p_totem_hi))
    # For chi2(4), exact upper-tail p = (1 + x/2) * exp(-x/2)!
    p_fisher_lo = (1 + fisher_stat_lo / 2) * mp.exp(-fisher_stat_lo / 2)
    p_fisher_hi = (1 + fisher_stat_hi / 2) * mp.exp(-fisher_stat_hi / 2)
    z_fisher_lo = inv_norm_sf_two_sided(p_fisher_lo)
    z_fisher_hi = inv_norm_sf_two_sided(p_fisher_hi)

    # Exact reverse-triangle lower bound on |F_- / s| from differential cross sections:
    # dsigma^{pbarp, pp}/dt = |F_+ +/- F_-|^2 / s^2  (with F_{+-} in sqrt(mb)/GeV units)
    # => (1/2) |sqrt(s'_pbarp) - sqrt(s'_pp)| <= |F_-/s| <= (1/2) (sqrt(s'_pbarp) + sqrt(s'_pp))
    # Verify numerically at representative dip cross sections (and benchmark ratios R_pp = 1.77, R_pbarp = 1.0):
    dip_bounds = []
    for label, sp_pp, sp_pbarp in [
        ("dip_ratio_example_0p02_vs_0p05", 0.020, 0.050),
        ("dip_ratio_example_0p02_vs_0p04", 0.020, 0.040),
        ("dip_ratio_example_0p025_vs_0p035", 0.025, 0.035),
        ("equal_dip_0p030_vs_0p030_perp_phase", 0.030, 0.030),
    ]:
        s_pp_r = mp.sqrt(mp.mpf(str(sp_pp)))
        s_pb_r = mp.sqrt(mp.mpf(str(sp_pbarp)))
        fmin = mp.mpf("0.5") * abs(s_pb_r - s_pp_r)
        fmax = mp.mpf("0.5") * (s_pb_r + s_pp_r)
        # Convert |F_-|/s in sqrt(mb)/GeV to mb via sqrt(16*pi*(hbarc)^2) (optical normalization Im F/s = sigma_tot)
        conv_mb = mp.sqrt(16 * mp.pi * mp.mpf(hbarc2_mb_GeV2.str(40, radius=False)))
        # Exact identity test with F_+ = 0.5*(s_pb_r + s_pp_r), F_- = 0.5*(s_pb_r - s_pp_r) (real collinear)
        assert abs((fmax + fmin) ** 2 - mp.mpf(str(sp_pbarp))) < mp.mpf("1e-50")
        assert abs((fmax - fmin) ** 2 - mp.mpf(str(sp_pp))) < mp.mpf("1e-50")
        dip_bounds.append({
            "case": label,
            "dsdt_pp_mb_GeV2": sp_pp,
            "dsdt_pbarp_mb_GeV2": sp_pbarp,
            "F_minus_lower_sqrt_mb_GeV": mp.nstr(fmin, 12),
            "F_minus_upper_sqrt_mb_GeV": mp.nstr(fmax, 12),
            "Im_or_abs_Fminus_lower_mb_optnorm": mp.nstr(fmin * conv_mb, 12),
            "Im_or_abs_Fminus_upper_mb_optnorm": mp.nstr(fmax * conv_mb, 12),
        })

    # Also quantify the D0 vs TOTEM bump-to-dip ratio gap: R_pp = 1.77 +- 0.01 vs R_pbarp = 1.0 +- 0.2 (2012.03981 Fig. 2)
    z_R_gap = (mp.mpf("1.77") - mp.mpf("1.0")) / mp.sqrt(mp.mpf("0.01")**2 + mp.mpf("0.2")**2)

    # --- Part B: Energy-scaling discrimination matrix (RHIC 200 -> Tevatron 1960 -> LHC 13000 -> FCC-hh 100000 GeV) ---
    # Ratios |F_-(s_2)/s_2| / |F_-(s_1)/s_1| relative to Tevatron (1.96 TeV) and across full span (200 GeV -> 100 TeV)
    s0_GeV = mp.mpf("1.0")
    models = [
        ("omega_Reggeon_alpha_0p44", "power", mp.mpf("0.44")),
        ("omega_Reggeon_alpha_0p50", "power", mp.mpf("0.50")),
        ("Coulomb_gauge_HM_alpha_0p25", "power", mp.mpf("0.25")),
        ("Janik_Wosiek_as0p2_alpha_0p9528", "power", 1 - mp.mpf("0.24717") * mp.mpf("0.2") * 3 / mp.pi),
        ("NLO_BLV_2611_37918_as0p2_nf3", "power", 1 - mp.mpf("0.362381") * 3 * mp.mpf("0.2")**2 / 3),
        ("LO_BLV_cut_inv_sqrt_ln_s", "blv_cut", mp.mpf("1.0")),
        ("Critical_Odderon_pole_alpha_1p0", "power", mp.mpf("1.0")),
        ("Maximal_Odderon_ln_s", "log1", mp.mpf("1.0")),
        ("Maximal_Odderon_ln2_s", "log2", mp.mpf("1.0")),
    ]

    def odd_amp_norm(sqrts: mp.mpf, kind: str, param: mp.mpf) -> mp.mpf:
        s_val = sqrts * sqrts
        L = mp.log(s_val / (s0_GeV * s0_GeV))
        if kind == "power":
            return s_val ** (param - 1)
        if kind == "blv_cut":
            return 1 / mp.sqrt(L)
        if kind == "log1":
            return L
        if kind == "log2":
            return L * L
        raise ValueError(kind)

    energies = [200.0, 546.0, 1960.0, 7000.0, 13000.0, 100000.0]
    ref_e = mp.mpf("1960.0")
    scaling_matrix = []
    for name, kind, param in models:
        a_ref = odd_amp_norm(ref_e, kind, param)
        ratios = {f"{int(e)}_GeV": mp.nstr(odd_amp_norm(mp.mpf(str(e)), kind, param) / a_ref, 10) for e in energies}
        full_span = odd_amp_norm(mp.mpf("100000.0"), kind, param) / odd_amp_norm(mp.mpf("200.0"), kind, param)
        scaling_matrix.append({
            "model": name,
            "kind": kind,
            "param": mp.nstr(param, 10),
            "ratios_relative_to_1960_GeV": ratios,
            "ratio_100TeV_over_200GeV": mp.nstr(full_span, 10),
        })

    # Compute pairwise minimum relative precision needed to distinguish two models at 5-sigma
    # using Tevatron (1.96 TeV) vs LHC (13 TeV) AND RHIC (200 GeV) vs FCC-hh (100 TeV):
    def pair_ratio_sep(name_a: str, name_b: str, e1: float, e2: float) -> dict[str, str]:
        ma = next(m for m in models if m[0] == name_a)
        mb = next(m for m in models if m[0] == name_b)
        ra = odd_amp_norm(mp.mpf(str(e2)), ma[1], ma[2]) / odd_amp_norm(mp.mpf(str(e1)), ma[1], ma[2])
        rb = odd_amp_norm(mp.mpf(str(e2)), mb[1], mb[2]) / odd_amp_norm(mp.mpf(str(e1)), mb[1], mb[2])
        fac = ra / rb if ra >= rb else rb / ra
        # If measured ratio has fractional error delta, 5 sigma requires |ln(fac)| / (sqrt(2)*delta) >= 5 (approx)
        delta_5sig = abs(mp.log(fac)) / (5 * mp.sqrt(2))
        return {
            "pair": f"{name_a} vs {name_b}",
            "energies_GeV": f"{int(e1)} -> {int(e2)}",
            "ratio_factor": mp.nstr(fac, 10),
            "single_energy_frac_err_for_5sigma": mp.nstr(delta_5sig, 8),
        }

    discrimination_pairs = [
        pair_ratio_sep("Critical_Odderon_pole_alpha_1p0", "NLO_BLV_2611_37918_as0p2_nf3", 1960.0, 13000.0),
        pair_ratio_sep("Critical_Odderon_pole_alpha_1p0", "NLO_BLV_2611_37918_as0p2_nf3", 200.0, 100000.0),
        pair_ratio_sep("Critical_Odderon_pole_alpha_1p0", "LO_BLV_cut_inv_sqrt_ln_s", 1960.0, 13000.0),
        pair_ratio_sep("Critical_Odderon_pole_alpha_1p0", "Janik_Wosiek_as0p2_alpha_0p9528", 1960.0, 13000.0),
        pair_ratio_sep("Critical_Odderon_pole_alpha_1p0", "omega_Reggeon_alpha_0p50", 1960.0, 13000.0),
        pair_ratio_sep("Critical_Odderon_pole_alpha_1p0", "Maximal_Odderon_ln2_s", 1960.0, 13000.0),
    ]

    # --- Part C: Exact I=0, G=-1, C=-1 strong-decay selection-rule matrix ---
    # Meson quantum numbers (I, G, P, C_if_neutral, mass_GeV):
    mesons = {
        "pi":    {"I": 1, "G": -1, "J": 0, "P": -1, "C": +1, "m": 0.13957},
        "eta":   {"I": 0, "G": +1, "J": 0, "P": -1, "C": +1, "m": 0.54786},
        "etap":  {"I": 0, "G": +1, "J": 0, "P": -1, "C": +1, "m": 0.95778},
        "rho":   {"I": 1, "G": +1, "J": 1, "P": -1, "C": -1, "m": 0.77526},
        "omega": {"I": 0, "G": -1, "J": 1, "P": -1, "C": -1, "m": 0.78266},
        "phi":   {"I": 0, "G": -1, "J": 1, "P": -1, "C": -1, "m": 1.01946},
        "f0":    {"I": 0, "G": +1, "J": 0, "P": +1, "C": +1, "m": 0.99000},
    }

    def can_couple_isospin_0(i_list: list[int]) -> bool:
        """Exact Clebsch-Gordan reachability of total I = 0 from a list of integer isospins."""
        cur = {0}
        for ii in i_list:
            nxt = set()
            for j in cur:
                for k in range(abs(j - ii), j + ii + 1):
                    nxt.add(k)
            cur = nxt
        return 0 in cur

    def can_form_J_P_3body(m1: str, m2: str, m3: str, J_target: int, P_target: int, G_target: int = -1, max_L: int = 2) -> dict:
        """Check I=0, G=-1, and lowest orbital sum L_min = l12 + l3 achieving (J_target, P_target).
        Also checks identical-particle Bose symmetry for neutral/isospin-symmetric pairs (simplified exact check on identical pair spin/isospin)."""
        info = [mesons[m1], mesons[m2], mesons[m3]]
        G_prod = info[0]["G"] * info[1]["G"] * info[2]["G"]
        I0_ok = can_couple_isospin_0([x["I"] for x in info])
        P_int = info[0]["P"] * info[1]["P"] * info[2]["P"]
        mass_sum = sum(x["m"] for x in info)

        # Neutral-only C-parity check (when all three are neutral self-conjugate)
        all_self_conj_C = info[0]["C"] * info[1]["C"] * info[2]["C"]
        # Check lowest L = l12 + l3 such that P_int * (-1)^L == P_target and S_tot couples with L to J_target
        # Note: for three identical spin-0 bosons (e.g. pi0 pi0 pi0), C=+1 forbids C=-1; for pi+pi-pi0, G=-1 allows I=0!
        # Check charged pi+pi-pi0 vs pure neutral:
        s1, s2, s3 = info[0]["J"], info[1]["J"], info[2]["J"]
        s12_vals = list(range(abs(s1 - s2), s1 + s2 + 1))
        S_vals = set()
        for s12 in s12_vals:
            for S in range(abs(s12 - s3), s12 + s3 + 1):
                S_vals.add(S)

        allowed_L = []
        if I0_ok and G_prod == G_target:
            for L in range(max_L + 1):
                if P_int * ((-1) ** L) != P_target:
                    continue
                # Check if J_target can be reached from S_tot in S_vals and orbital sum L (with l12, l3 >= 0, l12+l3=L)
                ok_L = False
                for l12 in range(L + 1):
                    l3 = L - l12
                    # Bose check for identical pair (m1 == m2):
                    #   If I_12 = 0 (symmetric) or I_1 = 0: (-1)^{l12 + s12} must be +1!
                    #   If I_1 = I_2 = 1 and I_3 = 1 (so I_12 = 1 antisymmetric to couple with I_3=1 to I=0):
                    #     (-1)^{l12 + s12} must be -1!
                    #   If I_1 = I_2 = 1 and I_3 = 0 (so I_12 = 0 symmetric): (-1)^{l12 + s12} must be +1!
                    for s12 in s12_vals:
                        if m1 == m2:
                            if info[0]["I"] == 1 and info[2]["I"] == 1:
                                if ((-1) ** (l12 + s12)) != -1:
                                    continue
                            elif ((-1) ** (l12 + s12)) != +1:
                                continue
                        # For three identical bosons (m1==m2==m3), check if any I=0 state exists:
                        #   3 pi: I_12=1 antisym + pi0 => totally antisym in isospin => need totally antisym spatial-spin?
                        #     Wait: 3 identical bosons => totally SYMMETRIC overall! Since I=0 of 3 isovectors is eps_{abc} (totally antisym),
                        #     spatial-spin MUST be totally antisym! Thus for L=0, S=0 (spin-0 -> none), for omega*3 (I=0, spin-1),
                        #     I=0 is totally sym so spatial-spin must be totally sym: S=3 (J=3) or S=1 (J=1) at L=0!
                        #     Specifically for 3 identical pi at L=1: possible for 1+- (l12=1,l3=0 gives P=+, J=1), forbidden at L=0 (P=-)!
                        #     For 3 identical omega at L=0: S_tot in {1, 3} ONLY (S=2 is mixed [21], forbidden at L=0 symmetric)!
                        if m1 == m2 == m3 and info[0]["J"] == 1 and info[0]["I"] == 0 and L == 0:
                            # Only totally symmetric spin [3] => S in {1, 3}!
                            for S in (1, 3):
                                if S == J_target:
                                    ok_L = True
                            continue
                        if m1 == m2 == m3 and info[0]["J"] == 1 and info[0]["I"] == 0 and L == 1:
                            # Mixed spin [21] (S=1,2) can pair with mixed L=1 [21] -> J in {0,1,2,3}
                            # Check: L=1, S in {1,2} => J in {0,1,2,3}
                            if J_target in (0, 1, 2, 3):
                                ok_L = True
                            continue
                        for S in range(abs(s12 - s3), s12 + s3 + 1):
                            for L_tot in range(abs(l12 - l3), l12 + l3 + 1):
                                if abs(L_tot - S) <= J_target <= L_tot + S:
                                    ok_L = True
                if ok_L:
                    allowed_L.append(L)

        return {
            "channel": f"{m1} {m2} {m3}",
            "I0_ok": I0_ok,
            "G_prod": G_prod,
            "C_all_neutral": all_self_conj_C,
            "threshold_GeV": round(mass_sum, 5),
            "lowest_L": allowed_L[0] if allowed_L else None,
            "allowed_L_le_2": allowed_L,
        }

    # Test all representative 3-body PPP, VPP, VVP, VVV channels for all six J^{PC} = 1+-, 1--, 2+-, 2--, 3+-, 3--
    triples = [
        ("pi", "pi", "pi"),         # PPP (I=0, G=-1!)
        ("eta", "eta", "eta"),      # PPP (G=+1, forbidden!)
        ("omega", "pi", "pi"),      # VPP (I=0, G=-1!)
        ("omega", "eta", "eta"),    # VPP (I=0, G=-1!)
        ("rho", "pi", "eta"),       # VPP (I=0, G=-1!)
        ("rho", "rho", "pi"),       # VVP (I=0, G=-1!)
        ("omega", "omega", "eta"),  # VVP (G=+1, forbidden!)
        ("rho", "omega", "pi"),     # VVP (G=+1, forbidden!)
        ("omega", "omega", "omega"),# VVV (I=0, G=-1!)
        ("rho", "rho", "omega"),    # VVV (I=0, G=-1!)
        ("phi", "phi", "omega"),    # VVV (I=0, G=-1!)
        ("rho", "rho", "rho"),      # VVV (G=+1, forbidden!)
    ]
    jpc_list = [
        ("1--", 1, -1),
        ("1+-", 1, +1),
        ("2--", 2, -1),
        ("2+-", 2, +1),
        ("3--", 3, -1),
        ("3+-", 3, +1),
    ]
    decay_matrix = {}
    for label, J_t, P_t in jpc_list:
        decay_matrix[label] = [can_form_J_P_3body(a, b, c, J_t, P_t) for (a, b, c) in triples]

    # Audit specific 2103.17201 p. 4 claims:
    #   - 3-- -> VVV (S-wave): omega omega omega has L=0, rho rho omega has L=0! ALLOWED!
    #   - 2-- -> VVV (S-wave): omega omega omega has L=0 FORBIDDEN by Bose symmetry (only S=1,3 in [3]!),
    #                          but rho rho omega HAS L=0 allowed (since rho != omega, rho_1 rho_2 with I_12=0, s12=2 or 0)!
    om3_2mm_L0 = next(x for x in decay_matrix["2--"] if x["channel"] == "omega omega omega")["lowest_L"]
    rro_2mm_L0 = next(x for x in decay_matrix["2--"] if x["channel"] == "rho rho omega")["lowest_L"]
    assert om3_2mm_L0 != 0 and rro_2mm_L0 == 0
    #   - 3-- -> VVP: printed in 2103.17201 p. 4 as absent for 3-- (only VVV S-wave)!
    #     Check rho rho pi: P_int = (-1)^3 = -1, so L=0 gives P=-1, J=3 via S_tot=2? NO! s(rho)+s(rho)+s(pi) max S = 2 < 3!
    #     So 3-- -> rho rho pi needs L=2 (D-wave), NOT S-wave!
    rrp_3mm = next(x for x in decay_matrix["3--"] if x["channel"] == "rho rho pi")
    assert rrp_3mm["lowest_L"] == 2
    #   - 1+- -> PPP: 3pi has G=-1, I=0, P_int=-1, L=1 gives P=+1, J=1 (pi+ pi- pi0 ALLOWED, pi0 pi0 pi0 FORBIDDEN by C=+1!).
    ppp_1pm = next(x for x in decay_matrix["1+-"] if x["channel"] == "pi pi pi")
    assert ppp_1pm["lowest_L"] == 1 and ppp_1pm["C_all_neutral"] == +1

    # Audit Card Source 4 (2609.16790 p. 25) 2-body examples: rho f0, omega f0, rho eta, omega eta
    twobody_audit = []
    for a, b in [("rho", "f0"), ("omega", "f0"), ("rho", "eta"), ("omega", "eta")]:
        ia, ib = mesons[a]["I"], mesons[b]["I"]
        ga, gb = mesons[a]["G"], mesons[b]["G"]
        i0_ok = can_couple_isospin_0([ia, ib])
        g_prod = ga * gb
        twobody_audit.append({
            "channel": f"{a} {b}",
            "I_pair": [ia, ib],
            "can_form_I0": i0_ok,
            "G_prod": g_prod,
            "strong_decay_allowed_for_I0_oddball": bool(i0_ok and g_prod == -1),
        })
    # Verify rho f0 and rho eta are ISOSPIN-FORBIDDEN (I=1, G=+1)!
    assert twobody_audit[0]["strong_decay_allowed_for_I0_oddball"] is False
    assert twobody_audit[1]["strong_decay_allowed_for_I0_oddball"] is True
    assert twobody_audit[2]["strong_decay_allowed_for_I0_oddball"] is False
    assert twobody_audit[3]["strong_decay_allowed_for_I0_oddball"] is True

    out = {
        "theorem": "T5_spacelike_timelike_link_scaling_selection_rules",
        "part_A_d0_totem_2012_03981": {
            "hbarc2_mb_GeV2": hbarc2_mb_GeV2.str(25, radius=False),
            "dsdt0_pp_1p96TeV_mb_GeV2": dsdt0_pp.str(25, radius=False),
            "dsdt0_err_prop_mb_GeV2": dsdt0_err_prop.str(25, radius=False),
            "printed_dsdt0_pp": "357 +/- 26 mb/GeV^2",
            "d0_op_mb_GeV2": "341 +/- 49",
            "rescale_factor": rescale.str(25, radius=False),
            "rescale_err_totem_only": rescale_err_totem_only.str(25, radius=False),
            "printed_rescale": "0.954 +/- 0.071",
            "p_dip": "0.00061",
            "Z_dip_two_sided": mp.nstr(z_dip_two, 12),
            "Z_dip_one_sided": mp.nstr(z_dip_one, 12),
            "stouffer_Z_with_3p4_two_sided": mp.nstr(stouffer_two_lo, 12),
            "stouffer_Z_with_4p6_two_sided": mp.nstr(stouffer_two_hi, 12),
            "stouffer_Z_with_4p6_one_sided": mp.nstr(stouffer_one_hi, 12),
            "fisher_Z_with_3p4_two_sided": mp.nstr(z_fisher_lo, 12),
            "fisher_Z_with_4p6_two_sided": mp.nstr(z_fisher_hi, 12),
            "R_bump_dip_Z_gap": mp.nstr(z_R_gap, 12),
            "reverse_triangle_dip_bounds": dip_bounds,
        },
        "part_B_energy_scaling_matrix": {
            "matrix": scaling_matrix,
            "discrimination_pairs_5sigma": discrimination_pairs,
        },
        "part_C_selection_rules": {
            "decay_matrix_3body": decay_matrix,
            "audit_2103_17201_p4": {
                "omega3_2mm_lowest_L": om3_2mm_L0,
                "rhorhoomega_2mm_lowest_L": rro_2mm_L0,
                "rhorhopi_3mm_lowest_L": rrp_3mm["lowest_L"],
                "ppp_1pm_lowest_L_I0_charged": ppp_1pm["lowest_L"],
                "ppp_1pm_all_neutral_forbidden_by_C": True,
            },
            "audit_2609_16790_p25_2body": twobody_audit,
        },
    }

    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"  2012.03981 ds/dt(0) = {float(dsdt0_pp.mid()):.2f} +/- {float(dsdt0_err_prop.mid()):.2f} (printed 357+/-26), rescale = {float(rescale.mid()):.4f} (printed 0.954)")
    print(f"  Z_dip(two-sided) = {mp.nstr(z_dip_two, 5)}, Stouffer(+4.6) = {mp.nstr(stouffer_two_hi, 5)}, Fisher(+4.6) = {mp.nstr(z_fisher_hi, 5)}")
    print(f"  2609.16790 p.25 2-body: rho f0 allowed={twobody_audit[0]['strong_decay_allowed_for_I0_oddball']}, rho eta allowed={twobody_audit[2]['strong_decay_allowed_for_I0_oddball']}")
    print(f"  2103.17201 p.4: 2-- -> omega^3 L_min={om3_2mm_L0} (rho rho omega L_min={rro_2mm_L0}), 3-- -> rho rho pi L_min={rrp_3mm['lowest_L']}")


if __name__ == "__main__":
    main()
