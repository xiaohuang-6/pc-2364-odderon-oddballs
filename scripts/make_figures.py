#!/usr/bin/env python3
"""Generate 4 publication-quality PNG figures strictly from repo data/*.json."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from guard import enforce_unoptimized

enforce_unoptimized()

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 150,
})


def fig1_herglotz() -> None:
    t3 = json.loads((DATA / "results_t3.json").read_text(encoding="utf-8"))
    f3 = t3["part_A_nogo_counterexamples"]["family_3pi"]
    frw = t3["part_A_nogo_counterexamples"]["family_rhow"]
    rows_3pi = f3["eta_family_rows"]
    rows_rw = frw["eta_family_rows"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left: Exact vanishing-height family h2(delta) = eta / ln(1/delta) (eta = 1.0) vs asymptotic law
    deltas_3pi = [float(r["delta"]) for r in rows_3pi]
    gam_3pi = [float(r["Gamma_BW_GeV"]) for r in rows_3pi]
    asymp_3pi = [float(r["Gamma_BW_asymp_GeV"]) for r in rows_3pi]
    deltas_rw = [float(r["delta"]) for r in rows_rw]
    gam_rw = [float(r["Gamma_BW_GeV"]) for r in rows_rw]

    ax1.loglog(deltas_3pi, gam_3pi, "o-", color="#1f77b4", lw=2, ms=5.5, label=r"$t_0 = 9m_\pi^2$, $h_2=1/\ln(1/\delta)$")
    ax1.loglog(deltas_3pi, asymp_3pi, ":", color="#1f77b4", lw=1.3, label=r"Asymp. $(\pi M h_{1,\infty}/\eta)\,\delta\ln(1/\delta)$")
    ax1.loglog(deltas_rw, gam_rw, "s--", color="#d62728", lw=2, ms=5.5, label=r"$t_0 = \rho\omega$, $h_2=1/\ln(1/\delta)$")
    ax1.axhline(float(f3["single_step_baseline"]["Gamma_BW_GeV"]), color="#1f77b4", ls="-.", lw=0.9, alpha=0.6, label=r"Single-step $9m_\pi^2$ ($0.482$ GeV)")
    ax1.axhline(float(frw["single_step_baseline"]["Gamma_BW_GeV"]), color="#d62728", ls="-.", lw=0.9, alpha=0.6, label=r"Single-step $\rho\omega$ ($1.800$ GeV)")
    ax1.invert_xaxis()
    ax1.set_xlabel(r"Second-step gap $\delta = s_2 / M^2 - 1$")
    ax1.set_ylabel(r"Narrow-width $\Gamma_{\mathrm{BW}}$ [GeV]")
    ax1.set_title(r"(a) Exact No-Go ($\eta=1.0$): $\Gamma_{\mathrm{BW}} \sim \delta\ln(1/\delta) \to 0$")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=7.0)

    # Right: Chew-Frautschi plot (M^2, J) of lattice & model oddballs vs Pomeron/omega
    spectra = t3["part_C_scale_invariant_regge_diagnostics"]["spectra_diagnostics"]
    t_grid = np.linspace(-1.0, 38.0, 200)
    ax2.plot(t_grid, 1.08 + 0.25 * t_grid, "--", color="gray", lw=1.4, label=r"Pomeron $1.08 + 0.25t$")
    ax2.plot(t_grid, 0.44 + 0.90 * t_grid, ":", color="black", lw=1.3, label=r"$\omega$ meson $0.44 + 0.90t$")
    ax2.plot(t_grid, 0.25 + 0.18 * t_grid, "-", color="#2ca02c", lw=1.5, label=r"$H_M$ fit ($0.25 + 0.18t$)")
    ax2.plot(t_grid, -0.88 + 0.23 * t_grid, "-", color="#9467bd", lw=1.5, label=r"$H_{\mathrm{eff}}^g$ fit ($-0.88 + 0.23t$)")

    markers = {
        "Morningstar_Peardon_1999": ("o", "#1f77b4", "MP 1999 (lat)"),
        "Chen_et_al_2006": ("s", "#ff7f0e", "Chen+ 2006 (lat)"),
        "Meyer_2005": ("^", "#8c564b", "Meyer 2005 (lat)"),
        "Llanes_Estrada_Heff_2006": ("D", "#9467bd", r"$H_{\mathrm{eff}}^g$ 2006"),
        "Llanes_Estrada_HM_2006": ("v", "#2ca02c", r"$H_M$ 2006"),
    }
    for sp_r in spectra:
        nm = sp_r["name"]
        if nm not in markers:
            continue
        mk, col, lbl = markers[nm]
        xs, ys = [], []
        for j, k in [(1, "M_1mm_GeV"), (3, "M_3mm_GeV"), (5, "M_5mm_GeV")]:
            if sp_r.get(k) is not None:
                xs.append(float(sp_r[k]) ** 2)
                ys.append(j)
        ax2.plot(xs, ys, mk, color=col, ms=6.5, label=lbl)

    ax2.set_xlim(-1, 32)
    ax2.set_ylim(-1.2, 6.0)
    ax2.axhline(0, color="black", lw=0.6)
    ax2.axvline(0, color="black", lw=0.6)
    ax2.set_xlabel(r"$t = M^2$ [GeV$^2$]")
    ax2.set_ylabel(r"Spin / Regge trajectory $J = \mathrm{Re}\,\alpha(t)$")
    ax2.set_title(r"(b) $J^{--}$ oddballs: $3^{--}$ leads, $1^{--}$ is daughter")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", ncol=1, fontsize=7.5)

    fig.tight_layout()
    fig.savefig(FIGS / "fig1_herglotz_continuation.png", metadata={"Software": None})
    plt.close(fig)


def fig2_perturbative() -> None:
    t2 = json.loads((DATA / "results_t2.json").read_text(encoding="utf-8"))
    grid = t2["nlo_and_jw_comparison"]["hierarchy_grid"]
    as_vals = [float(r["alpha_s"]) for r in grid]
    a_jw = [float(r["alpha_O_JW_Nc3"]) for r in grid]
    a_nf0 = [float(r["alpha_O_BLV_NLO_nf0"]) for r in grid]
    a_nf3 = [float(r["alpha_O_BLV_NLO_nf3"]) for r in grid]
    a_nf5 = [float(r["alpha_O_BLV_NLO_nf5"]) for r in grid]
    a_pom = [float(r["alpha_P_BFKL_LO"]) for r in grid]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    ax1.plot(as_vals, a_nf0, "k--", lw=1.8, label=r"BLV LO / NLO pure YM ($n_f=0$)")
    ax1.plot(as_vals, a_nf3, "o-", color="#d62728", lw=2, label=r"BLV NLO ($N_c=3, n_f=3$, 2611.37918)")
    ax1.plot(as_vals, a_nf5, "s-", color="#ff7f0e", lw=2, label=r"BLV NLO ($N_c=3, n_f=5$, 2611.37918)")
    ax1.plot(as_vals, a_jw, "^-", color="#1f77b4", lw=2, label=r"Janik–Wosiek (hep-th/9802100)")
    ax1.set_xlabel(r"Fixed strong coupling $\alpha_s$")
    ax1.set_ylabel(r"Odderon intercept / branch point $\alpha_O(0)$")
    ax1.set_title(r"(a) Perturbative Odderon hierarchy ($N_c = 3$)")
    ax1.set_ylim(0.90, 1.015)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="lower left")

    # Right: Comparison of exact LO BLV chi(1, nu) vs quadratic curvature approximation -2*zeta(3)*nu^2
    nu = np.linspace(-2.5, 2.5, 200)
    zeta3 = 1.2020569031595943
    # Compute chi(1, nu) = -2 nu^2 sum_{m=1}^{2000} 1/(m(m^2+nu^2))
    m = np.arange(1, 2001, dtype=np.float64)[:, None]
    chi1 = -2.0 * (nu ** 2) * np.sum(1.0 / (m * (m * m + nu[None, :] ** 2)), axis=0)
    chi1_quad = -2.0 * zeta3 * (nu ** 2)

    ax2.plot(nu, chi1, "-", color="#1f77b4", lw=2, label=r"Exact LO BLV $\chi(1, \nu)$")
    ax2.plot(nu, chi1_quad, "--", color="#d62728", lw=1.6, label=r"Saddle $-2\zeta(3)\nu^2$")
    ax2.axhline(0, color="black", lw=0.6)
    ax2.set_xlabel(r"Conformal variable $\nu$")
    ax2.set_ylabel(r"Eigenvalue $\chi(1, \nu)$")
    ax2.set_title(r"(b) LO BLV eigenvalue ($n=\pm 1$): $\chi(1,0)=0$, $\chi''(1,0)=-4\zeta(3)$")
    ax2.set_ylim(-4.0, 0.25)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="lower center")

    # Inset note for BFKL Pomeron ratio (placed cleanly in empty upper-left region)
    ax2.text(0.02, 0.80, f"LO BFKL Pomeron:\n$\\chi(0,0)=4\\ln 2=2.77$\n($\\alpha_P={a_pom[0]:.3f}$ at $\\alpha_s=0.05$)",
             transform=ax2.transAxes, fontsize=7.2, va="top",
             bbox=dict(boxstyle="round", fc="#f7f7f7", ec="#cccccc"))

    fig.tight_layout()
    fig.savefig(FIGS / "fig2_perturbative_intercepts.png", metadata={"Software": None})
    plt.close(fig)


def fig3_sum_rules() -> None:
    t4 = json.loads((DATA / "results_t4.json").read_text(encoding="utf-8"))
    rows = t4["rows"]

    labels = [f"{r['channel']}\n({r['set']})" for r in rows]
    x = np.arange(len(rows))
    m_eq21 = [float(r["recomp_M_mid_GeV"]) for r in rows]
    m_deriv = [float(r["recomp_M_deriv_running_as_GeV"]) for r in rows]
    m_pr = [float(r["printed_M_GeV"].split()[0]) for r in rows]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), gridspec_kw={"width_ratios": [1.45, 1.0]})

    ax1.plot(x, m_eq21, "^-", color="#d62728", lw=1.4, ms=6, label=r"Literal Eq. (21) ratio (+0.41 to +0.62 GeV)")
    ax1.plot(x, m_deriv, "o", color="#1f77b4", ms=7, mfc="none", mew=1.8, label=r"$M_B^4 d(\ln\Pi)/dM_B^2$ w/ $d\alpha_s/dM_B^2$")
    ax1.plot(x, m_pr, "x", color="#000000", ms=6, mew=1.5, label=r"Printed Table I (diff $\leq 0.005$ GeV)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=7.5, rotation=35, ha="right")
    ax1.set_ylabel(r"Odderon mass $M_X$ [GeV]")
    ax1.set_title(r"(a) Discovery in arXiv:2103.17201 Table I vs Eq. (21)")
    ax1.grid(True, axis="y", alpha=0.25)
    ax1.legend(loc="upper left", fontsize=7.5)

    # Right: Scale-setting-invariant R_31 = M_{3--} / M_{1--} vs sqrt(3) threshold
    t3 = json.loads((DATA / "results_t3.json").read_text(encoding="utf-8"))
    s_diag = [r for r in t3["part_C_scale_invariant_regge_diagnostics"]["spectra_diagnostics"] if r.get("R_31_scale_invariant") is not None]
    names_short = [r["name"].replace("_", "\n").replace("2006", "").replace("1999", "").replace("2005", "").replace("2021", "") for r in s_diag]
    r31_vals = [float(r["R_31_scale_invariant"]) for r in s_diag]
    y_pos = np.arange(len(s_diag))

    ax2.barh(y_pos, r31_vals, color="#1f77b4", alpha=0.82, height=0.6)
    ax2.axvline(math.sqrt(3.0), color="#d62728", ls="--", lw=2, label=r"$\sqrt{3} = 1.732$ ($\alpha_0 \geq 0$ limit)")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(names_short, fontsize=7.5)
    ax2.set_xlabel(r"Scale-invariant ratio $R_{31} = M_{3^{--}} / M_{1^{--}}$")
    ax2.set_title(r"(b) Same-trajectory test ($1^{--}, 3^{--}$)")
    ax2.set_xlim(0.9, 1.85)
    ax2.grid(True, axis="x", alpha=0.25)
    ax2.legend(loc="lower right", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(FIGS / "fig3_sum_rules_lattice_audit.png", metadata={"Software": None})
    plt.close(fig)


def fig4_scaling() -> None:
    t5 = json.loads((DATA / "results_t5.json").read_text(encoding="utf-8"))
    matrix = t5["part_B_energy_scaling_matrix"]["matrix"]
    energies = [200, 546, 1960, 7000, 13000, 100000]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    style_map = {
        "Coulomb_gauge_HM_alpha_0p25": ("#8c564b", ":", r"Coulomb $H_M$ ($\alpha=0.25$)"),
        "omega_Reggeon_alpha_0p50": ("#2ca02c", "--", r"$\omega$ Reggeon ($\alpha=0.50$)"),
        "Janik_Wosiek_as0p2_alpha_0p9528": ("#1f77b4", "-.", r"JW ($\alpha_s=0.2, \alpha=0.953$)"),
        "NLO_BLV_2611_37918_as0p2_nf3": ("#d62728", "-", r"NLO BLV ($\alpha=0.9855$)"),
        "LO_BLV_cut_inv_sqrt_ln_s": ("#9467bd", "--", r"LO BLV cut ($\ln^{-1/2}s$)"),
        "Critical_Odderon_pole_alpha_1p0": ("#000000", "-", r"Critical pole ($\alpha=1$)"),
        "Maximal_Odderon_ln2_s": ("#ff7f0e", "-.", r"Maximal ($\ln^2 s$)"),
    }
    for row in matrix:
        nm = row["model"]
        if nm not in style_map:
            continue
        col, ls, lbl = style_map[nm]
        ys = [float(row["ratios_relative_to_1960_GeV"][f"{e}_GeV"]) for e in energies]
        ax1.loglog(energies, ys, color=col, ls=ls, lw=1.9, marker="o", ms=3.5, label=lbl)

    ax1.axvline(1960, color="gray", ls=":", lw=1)
    ax1.axvline(13000, color="gray", ls=":", lw=1)
    ax1.set_xlabel(r"Center-of-mass energy $\sqrt{s}$ [GeV]")
    ax1.set_ylabel(r"$|F_-(s)/s| / |F_-(1.96\,\mathrm{TeV})/s|$")
    ax1.set_title(r"(a) $C$-odd energy scaling (normalized at $1.96$ TeV)")
    ax1.set_ylim(1e-3, 10)
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="lower left", fontsize=7.2)

    # Right: Reverse-triangle lower bound vs phase-orthogonal upper bound at dip
    dbounds = t5["part_A_d0_totem_2012_03981"]["reverse_triangle_dip_bounds"]
    idx = np.arange(len(dbounds))
    fmin = [float(r["Im_or_abs_Fminus_lower_mb_optnorm"]) for r in dbounds]
    fmax = [float(r["Im_or_abs_Fminus_upper_mb_optnorm"]) for r in dbounds]
    case_lbl = [
        "0.020 vs\n0.050",
        "0.020 vs\n0.040",
        "0.025 vs\n0.035",
        "0.030 vs\n0.030\n(perp.)",
    ]
    ax2.bar(idx - 0.18, fmin, width=0.35, color="#1f77b4", label=r"Phase-free lower bound")
    ax2.bar(idx + 0.18, fmax, width=0.35, color="#ff7f0e", alpha=0.85, label=r"Phase-orthogonal upper bound")
    ax2.set_xticks(idx)
    ax2.set_xticklabels(case_lbl, fontsize=8.5)
    ax2.set_ylim(0, 1.04)
    ax2.set_ylabel(r"$|F_-(s, t)| / s$ [mb, optical norm.]")
    ax2.set_title(r"(b) Phase ambiguity of single-energy dip difference")
    ax2.grid(True, axis="y", alpha=0.25)
    ax2.legend(loc="upper right", fontsize=8)

    fig.tight_layout()
    fig.savefig(FIGS / "fig4_energy_scaling_dip.png", metadata={"Software": None})
    plt.close(fig)


def main() -> None:
    fig1_herglotz()
    fig2_perturbative()
    fig3_sum_rules()
    fig4_scaling()
    print("Generated 4 PNG figures in figures/")


if __name__ == "__main__":
    main()
