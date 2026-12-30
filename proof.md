# PC-2364 Proof & Certified Technical Report

**Problem:** [PC-2364 · Odderon intercept and its connection to C-odd glueball resonances](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2364) (`PC-002364`).

**Claim:** **Partial result.** The physical $t = 0$ Odderon intercept and direct experimental identification of heavy isoscalar $C = -1$ glueball ($J^{--}$ oddball) resonances remain strictly open and require new experimental measurements.

---

## 1. Theorem 1 — Exact $SU(N_c)$ Color-Singlet $C$-Parity, Color Factors, and Helicity Selection Rules

Implemented in `scripts/prove_theorem_1.py` $\to$ `data/results_t1.json`; cross-checked in `cpp/crosscheck.cpp`.

### 1.1 Proof that $C(f^{abc}) = +1$ and $C(d^{abc}) = -1$

In $SU(3)$ Yang–Mills theory, write $G_{\mu\nu} = G_{\mu\nu}^a T^a$ with $T^a = \lambda_a/2$ and $\mathrm{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$. Charge conjugation acts as $G_{\mu\nu} \mapsto -G_{\mu\nu}^T$, so $G_{\mu\nu}^a \mapsto -c_a G_{\mu\nu}^a$ where $c_a = +1$ for symmetric generators ($a \in \{1,3,4,6,8\}$) and $c_a = -1$ for antisymmetric generators ($a \in \{2,5,7\}$).

Using $\mathrm{Tr}(T^a T^b T^c) = \frac{1}{4}(d^{abc} + i f^{abc})$:

$$2\,\mathrm{Tr}([G_1, G_2] G_3) = i f^{abc} G_1^a G_2^b G_3^c \xrightarrow{C} -2\,\mathrm{Tr}(G_3 [G_2, G_1]) = +2\,\mathrm{Tr}([G_1, G_2] G_3) \implies C(f^{abc}) = +1,$$

$$2\,\mathrm{Tr}(\{G_1, G_2\} G_3) = d^{abc} G_1^a G_2^b G_3^c \xrightarrow{C} -2\,\mathrm{Tr}(G_3 \{G_2, G_1\}) = -2\,\mathrm{Tr}(\{G_1, G_2\} G_3) \implies C(d^{abc}) = -1.$$

Exact evaluation over all $8^3 = 512$ triples in the exact algebraic ring $\mathbb{Q}(\sqrt{3})$ confirms:
- $54$ nonzero $f^{abc}$ triples, all satisfying $-c_a c_b c_c = +1$, with $f^{abc}f^{abc} = 24$.
- $58$ nonzero $d^{abc}$ triples, all satisfying $-c_a c_b c_c = -1$, with $d^{abc}d^{abc} = 40/3$.
- Exact orthogonality $d^{abc} f^{abc} = 0$, and exact $SU(3)$ invariance $(T_1^e + T_2^e + T_3^e) C = 0$ for all $e = 1,\dots,8$.
- For $SU(2)$ Pauli matrices, $f^{abc} \ne 0$ for $6$ triples while $d^{abc} \equiv 0$ ($0$ triples), proving no $C = -1$ three-gluon Odderon singlet exists in $SU(2)$.

**Primary-source error caught (`AUD-01`):** Card source 4 (`arXiv:2609.16790v1`, Table I & Sec. IIA, p. 6) prints the exact reverse: $f^{abc} \mapsto C = -1$ and $d^{abc} \mapsto C = +1$. Both `arXiv:hep-ph/0507205` (p. 2) and `arXiv:2103.17201v2` (p. 1–2) have the correct assignment.

### 1.2 Exact Color Factors, Flux-Tube Ratios, and $J^{PC}$ Counting

For general $N_c \ge 3$, $f^{abc}f^{abc} = N_c(N_c^2 - 1)$ and $d^{abc}d^{abc} = (N_c^2 - 4)(N_c^2 - 1)/N_c$ (vanishing at $N_c = 2$). Using exact $\mathbb{Q}(\sqrt{3})$ contractions:
- Pairwise exchange factor $\mathbf{T}_1 \cdot \mathbf{T}_2$: $F_{\mathrm{sc}}^+ = -3/2$, $F_{\mathrm{sc}}^- = -3/2$ (general: $-N_c/2$), vs $gg$ singlet $F_{\mathrm{sc}}^{gg} = -3$ (ratio $F_{\mathrm{sc}}^{gg}/F_{\mathrm{sc}}^{ggg} = 2$).
- Gluon-annihilation factor: $F_{\mathrm{an}}^+ = 3$ (general: $N_c$), $F_{\mathrm{an}}^- = 0$ (exact vanishing by $d^{abc}f^{bci} = 0$). Matches `arXiv:hep-ph/0507205` p. 3 verbatim.
- Flux-tube energy ratio (equilateral $\Delta$-triangle vs adjoint $Y$-junction): $E_\Delta/E_Y = 4\sqrt{3}/9 \approx 0.769800$ (SU(3) Casimir $C_A/C_F = 9/4$) and $\sqrt{3}/2 \approx 0.866025$ (large $N_c$).
- Closed-string slope ratio relative to open $q\bar{q}$ mesons: $2/9 \approx 0.2222$ (Casimir) and $1/4 = 0.25$ (large $N_c$), compared with phenomenological $\alpha'_P/\alpha'_M = 0.25/0.90 \approx 0.2778$.
- Landau–Yang & Bose symmetry for two massless transverse gluons yield $0^{\pm+}, 2^{\pm+}, 3^{++}, 4^{\pm+}, 5^{++}$ for $J \le 5$: strictly $C = +1$, no $J = 1$, and zero $q\bar{q}$-exotic states (the exotics for $J \le 4$ are $0^{+-}, 0^{--}, 1^{-+}, 2^{+-}, 3^{-+}, 4^{+-}$).
- In the massive-gluon $L = 0$ spin space $\mathbf{3}^{\otimes 3} = \mathbf{10}_{[3]} \oplus \mathbf{16}_{[21]} \oplus \mathbf{1}_{[111]}$, symmetric $d^{abc}$ pairs with $[3]$ to yield $1^{--}$ and $3^{--}$, antisymmetric $f^{abc}$ pairs with $[111]$ to yield $0^{-+}$, while $S = 2$ belongs strictly to mixed symmetry $[21]$ and requires a mixed-symmetry spatial wavefunction.

---

## 2. Theorem 2 — Perturbative Odderon Intercept Hierarchy, NLO Lowering, and Petrov's Sign Constraint

Implemented in `scripts/prove_theorem_2.py` $\to$ `data/results_t2.json`; cross-checked in `cpp/crosscheck.cpp`.

### 2.1 LO BLV Odd-$n$ BFKL Spectrum and Saddle-Point Decay

For the Bartels–Lipatov–Vacca (BLV) three-reggeon cut (`arXiv:hep-ph/9912423`, `arXiv:2611.37918` Eq. (1)),

$$\chi(n, \nu) = 2\psi(1) - \psi\!\left(\frac{1+|n|}{2} + i\nu\right) - \psi\!\left(\frac{1+|n|}{2} - i\nu\right), \qquad n = \pm 1, \pm 3, \dots$$

SymPy and 80-dps `mpmath` prove:
- $\chi(1, 0) = 0$, $\chi'(1, 0) = 0$, $\chi''(1, 0) = -4\zeta(3) \approx -4.8082276126$, and $\nu^4$ Taylor coefficient $+2\zeta(5)$.
- Exact rational intercepts for odd $n = 2k+1$: $\chi(2k+1, 0) = -2H_k \in \{0, -2, -3, -11/3, -25/6, -137/30\}$ for $k = 0,\dots,5$, vs LO BFKL Pomeron $\chi(0, 0) = 4\ln 2 \approx 2.7725887222$.
- Strict negativity $\chi(1, \nu) = -2\nu^2 \sum_{m=1}^\infty [m(m^2+\nu^2)]^{-1} < 0$ for all $\nu \ne 0$.
- Saddle-point integral $I(A) = \int_{-\infty}^\infty \frac{d\nu}{2\pi} e^{A\chi(1,\nu)} \sim (8\pi\zeta(3)A)^{-1/2}\bigl[1 + \frac{3\zeta(5)}{8\zeta(3)^2 A}\bigr]$ ($A = \bar{\alpha}_s Y$, $\bar{\alpha}_s = \alpha_s N_c/\pi$); at $A = 1000$, leading relative error is $2.69\times 10^{-4}$, dropping to $1.50\times 10^{-7}$ with the $O(1/A)$ $\zeta(5)$ term.

### 2.2 Janik–Wosiek vs Non-Planar NLO Lowering (`arXiv:2611.37918`)

- Janik–Wosiek (`arXiv:hep-th/9802100`, Eqs. (20)–(22)): $\varepsilon_3 = -0.49434$, giving $\alpha_O^{\mathrm{JW}}(0) = 1 - 0.24717\,\bar{\alpha}_s$ (`0.95279` at $N_c = 3, \alpha_s = 0.2$).
- Prygarin, Sandeu, & Yusuf (`arXiv:2611.37918`, Nov/Dec 2026, Eq. (2)):

$$\alpha_O^{\mathrm{NLO}} - 1 = -0.362381\,\frac{n_f \alpha_s^2}{N_c} = -3.57656\,\frac{n_f}{N_c^3}\,\bar{\alpha}_s^2, \qquad 0 \le n_f < \frac{11 N_c}{2}.$$

  Certified 80-dps check: $0.362381\pi^2 = 3.5765571125$ (matches `3.57656`); at $N_c = 3, n_f = 3, \alpha_s = 0.2$, shift is `-0.01449524` (matches printed `0.0145`), giving $e$-folding rapidity $Y_{\mathrm{efold}} = 68.988$ ($\sqrt{s_2/s_1} = 9.56\times 10^{14}$).
- Across collider intervals ($\alpha_s = 0.2, N_c = 3, n_f = 3$): Tevatron $\to$ LHC ($\Delta Y = 3.784$) suppresses the NLO BLV amplitude by `0.9466` ($-5.3\%$) vs JW `0.8364` ($-16.4\%$); ISR $\to$ LHC ($\Delta Y = 11.005$) gives `0.8526` vs `0.5948`.
- Pure Yang–Mills ($n_f = 0$) leaves the branch point identically at $1$ through NLO (quenched vs unquenched bifurcation). The crossing $\alpha_O^{\mathrm{NLO}} = \alpha_O^{\mathrm{JW}}$ occurs at $\alpha_s^* = 0.6513$ ($n_f = 3$), $0.4885$ ($n_f = 4$), $0.3908$ ($n_f = 5$), $0.3257$ ($n_f = 6$) — outside weak coupling.

### 2.3 Petrov $C$-Parity Born-Eikonal Sign & Forward-Decoupling Audit

SymPy proves $(1 - e^{-i\pi\alpha_O})/\sin(\pi\alpha_O) = i + \tan(\pi\alpha_O/2) = i - \cot(\pi\Delta_O/2)$ ($\Delta_O = \alpha_O(0)-1$). Under the repulsive-$pp$ / attractive-$\bar{p}p$ quasipotential postulate (`arXiv:2508.10072v1`, `arXiv:2602.06683v5`), $\mathrm{Re}\,V_{\bar{p}p}^O/g_O^2 = \cot(\pi\Delta_O/2) < 0$ holds strictly for $\Delta_O \in (-1, 0)$ and reverses sign for $\Delta_O \in (0, 1)$, while central absorption positivity $\mathrm{Im}\,V_{pp} \le 0$ requires $g_O^2 \le g_P^2$.

At the critical trajectory $\alpha_O(t) = 1 + \alpha'_O t$, exact Laurent expansion gives

$$\alpha'_O\bigl[i - \cot(\pi\alpha'_O t/2)\bigr] = \frac{2}{\pi}\left[\frac{1}{-t} + i\frac{\pi\alpha'_O}{2}\right] + \frac{\pi(\alpha'_O)^2}{6}t + O(t^2),$$

requiring forward decoupling $\Gamma_{\alpha_O}^2(t) \sim (-t)^N$ ($N \ge 1$ integer) to avoid a massless vector pole.

**Primary-source typo caught (`AUD-08`):** `arXiv:2508.10072v1` Eq. (12) prints $[1/(-t) + i\pi/(2\alpha'_O)]$, inverting $\alpha'_O$ (dimension $\mathrm{GeV}^{+2}$ instead of $\mathrm{GeV}^{-2}$). The forward-decoupling conclusion itself is unaffected. We also note `arXiv:2608.25713v1` Appendix A explicitly clarifies that reduced crossing-phase amplitudes without $\tan(\pi\alpha_O/2)$ avoid the $1/t$ pole only by not continuing to a $t$-channel pole.

---

## 3. Theorem 3 — Exact Herglotz Continuation: No-Go Theorem, Excess Bound, and Scale-Invariant Regge Diagnostics

Implemented in `scripts/prove_theorem_3.py` $\to$ `data/results_t3.json`; cross-checked in `cpp/crosscheck.cpp`.

### 3.1 Exact No-Go Theorem ($\inf \Gamma_{\mathrm{BW}} = 0$)

For a once-subtracted Herglotz function $\alpha(t) = \alpha(0) + b t + \frac{t}{\pi}\int_{t_0}^\infty \frac{\rho(s)}{s(s-t)}\,ds$ ($b \ge 0$, $\rho(s) = \mathrm{Im}\,\alpha(s+i0^+) \ge 0$), matching $\alpha(0) = 0.95$, $\alpha'(-0.6\,\mathrm{GeV}^2) = 0.25\,\mathrm{GeV}^{-2}$, and $\mathrm{Re}\,\alpha(M^2) = 3$ ($M = 4.2\,\mathrm{GeV}$) with a two-step spectral function $\rho(s) = h_1\Theta(s-s_1) + h_2\Theta(s-s_2)$ ($s_2 = (1+\delta)M^2$) satisfies all Herglotz positivity constraints ($b, h_1, h_2 \ge 0$) yet drives $\Gamma_{\mathrm{BW}} = \mathrm{Im}\,\alpha(M^2)/[M\,\mathrm{Re}\,\alpha'(M^2)] \to 0$ as $\delta \to 0^+$:

| Case ($t_0 = 9m_\pi^2$) | $\delta = s_2/M^2 - 1$ | $h_2$ | $b$ [$\mathrm{GeV}^{-2}$] | $h_1$ | $\mathrm{Re}\,\alpha'(M^2)$ | $\Gamma_{\mathrm{BW}}$ [GeV] | Sheet-II pole $M_p - i\Gamma_p/2$ [GeV] |
|---|---:|---:|---:|---:|---:|---:|---|
| Single-step | — | 0.00 | 0.1387 | 0.2711 | 0.1338 | 0.4824 | $4.207 - i\,0.481/2$ |
| `Schuture` (`#11705`) | 0.10 | 1.00 | 0.1001 | 0.3265 | 0.2745 | **0.2831** | $4.234 - i\,0.281/2$ |
| Narrow gap | 0.01 | 0.35 | 0.1135 | 0.3178 | 0.7392 | 0.1024 | $4.250 - i\,0.023/2$ |
| Tiny gap | $10^{-6}$ | 0.10 | 0.1177 | 0.3180 | 1804.6 | **$4.196\times 10^{-5}$** | $4.604 - i\,0.452/2$ |

(For $t_0 = (m_\rho + m_\omega)^2$, single-step `1.7996 GeV` drops to `1.0369 GeV` at $(1.1 M^2, h_2 = 1)$ and `1.498e-4 GeV` at $\delta = 10^{-6}$.) This confirms and generalizes reviewer `Schuture`'s diagnostic on `#11705` (comment `8168690381`): no lower bound on $\Gamma_{\mathrm{BW}}$ follows from $\mathrm{Im}\,\alpha$ positivity alone without an explicit upper bound on $\mathrm{Re}\,\alpha'(M^2)$. Moreover, as $\delta \to 0$, the exact second-sheet pole decouples from $M = 4.2\text{ GeV}$ and stays broad (`0.452 GeV` at `4.604 GeV`), showing that $\Gamma_{\mathrm{BW}}$ itself breaks down near a branch point.

### 3.2 Unconditional Nonlinearity-Excess Bound & Model-Dependent Benchmark

Because $\alpha'(t) > 0$ and $\alpha''(t) > 0$ for all $t < t_0$, and the twice-subtracted kernel satisfies $1/(u(u-1)) - 1/u^2 = 1/[u^2(u-1)] > 0$ for all $u = s/M^2 > 1$, every Herglotz function obeys the **counterexample-proof** bound

$$\mathcal{E}_{\mathrm{obs}}(t_1) \equiv J - \alpha(0) - \alpha'(t_1)M^2 \ge \mathcal{E}(0) = I_<(M^2) + I_>(M^2) \ge I_<(M^2),$$

independent of all spectral structure above $M^2$. Verified across all two-step counterexamples ($\mathcal{E}_{\mathrm{obs}}(-0.6) = -2.36$, $-I_{h_1} \in [9.08, 10.93] \ge 2.36$, $I_{h_2} \ge 0$). By contrast, a smooth square-root benchmark $\mathrm{Im}\,\alpha(s) = c\sqrt{s-s_0}\,\Theta(s-s_0)$ ($s_0 = \rho\omega$) gives $\Gamma_{\mathrm{BW}} = 10.967\text{ GeV}$, underscoring strong functional-form dependence.

### 3.3 Scale-Setting-Invariant Regge Diagnostics

If $1^{--}$ and $3^{--}$ lay on a common linear trajectory $\alpha(t) = \alpha_0 + \alpha' t$, then $\alpha_0 = (R_{31}^2 - 3)/(R_{31}^2 - 1)$ depends purely on the scale-setting-invariant ratio $R_{31} = M_{3^{--}}/M_{1^{--}}$, requiring $R_{31} \ge \sqrt{3} \approx 1.7321$ for $\alpha_0 \ge 0$. All six spectra with both states violate this:
- Morningstar & Peardon (`hep-lat/9901004` Table VII): $R_{31}(r_0 M) = 1.0702 \pm 0.0234$ (**$28.33\sigma$ below $\sqrt{3}$**; $\alpha_0 = -12.27$).
- Chen et al. (`hep-lat/0510074` Table XXI): $R_{31}(r_0 M) = 1.0974 \pm 0.0064$ (**$99.81\sigma$ below $\sqrt{3}$**; $\alpha_0 = -8.87$).
- Meyer (`hep-lat/0508002` Table 7.12): $R_{31} = 1.3364$ ($\alpha_0 = -1.54$).
- Llanes-Estrada et al. (`hep-ph/0507205` Table I): $R_{31} = 1.0506$ ($H_{\mathrm{eff}}^g$), $1.1232$ ($H_M$); $R_{53} = 1.2169$ ($H_{\mathrm{eff}}^g$), $1.3138$ ($H_M$). OLS fits to $J = 3, 5, 7$ give $0.2272t - 0.8714$ (printed $0.23t - 0.88$) and $0.1791t + 0.2484$ (printed $0.18t + 0.25$).
- Chen, Chen, & Zhu (`2103.17201` Set-II): $R_{31} = 1.0792$ ($\alpha_0 = -11.14$).

**Primary-source discrepancy caught (`AUD-03`):** Card source 4 (`arXiv:2609.16790v1` Sec. VC, p. 24) states that $\alpha_P(t) = 1.08 + 0.25t$ at $J = 2$ gives $M \approx 2.1\text{–}2.2\text{ GeV}$; exact inversion yields $\sqrt{(2 - 1.08)/0.25} = 1.9183\text{ GeV}$.

---

## 4. Theorem 4 — Certified Audit & Running-$\alpha_s$ Derivative Discovery in `arXiv:2103.17201v2`

Implemented in `scripts/prove_theorem_4.py` $\to$ `data/results_t4.json`; cross-checked in `cpp/crosscheck.cpp`.

Evaluating all 6 spectral densities (Eqs. (22)–(27) of `arXiv:2103.17201v2`, *Phys. Rev. D* 103, L091503) in closed form via lower incomplete gamma functions at 80-dps Arb precision with $Q^2 = M_B^2$, $\Lambda_{\mathrm{QCD}} = 0.3\text{ GeV}$ reproduces:
1. **All 12 printed `PC[%]` windows to the exact integer percent** (e.g., $40.05\text{–}49.89\%$ vs `40–50%`, $40.06\text{–}72.81\%$ vs `40–73%`, $40.02\text{–}80.52\%$ vs `40–81%`, $39.97\text{–}58.09\%$ vs `40–58%`).
2. **All 12 printed Table I masses to $\le 0.0053\text{ GeV}$ — but only when differentiating the running coupling $\alpha_s(M_B^2)$ inside $M_B^4\,d(\ln\Pi)/dM_B^2$**, NOT from the literal integral ratio printed in Eq. (21):

$$M_B^4 \frac{d\ln\Pi(s_0, M_B^2)}{dM_B^2} = M_{\mathrm{Eq.(21)}}^2 + M_B^4 \frac{d\alpha_s(M_B^2)}{dM_B^2}\,\frac{\partial\Pi/\partial\alpha_s}{\Pi}, \qquad \frac{d\alpha_s}{dM_B^2} = -\frac{\alpha_s}{M_B^2\ln(M_B^2/\Lambda_{\mathrm{QCD}}^2)} < 0.$$

Because $\frac{d\alpha_s}{dM_B^2} < 0$, differentiating $\alpha_s^3(M_B^2)$ inside the OPE pulls **every** published mass downward by **$-0.4056$ to $-0.6229\text{ GeV}$** relative to Eq. (21) (`AUD-05`):
- `Set-I` $X_{1^{+-}}$: printed `2.87`, $M_{\mathrm{deriv}} = 2.8647$ ($\Delta = -0.0053$), literal Eq. (21) $= 3.3258$ ($\Delta = +0.4558$).
- `Set-I` $X_{3^{--}}$: printed `3.47 (+?/-0.50)`, $M_{\mathrm{deriv}} = 3.4652$ ($\Delta = -0.0048$), literal Eq. (21) $= 3.9686$ ($\Delta = +0.4986$).
- `Set-II` $X_{3^{--}}$: printed `5.45`, $M_{\mathrm{deriv}} = 5.4488$ ($\Delta = -0.0012$), literal Eq. (21) $= 6.0729$ ($\Delta = +0.6229$).
3. **Exact diagnosis of the printed `+?` in $X_{3^{--}}$ Set-I:** scanning $\langle\alpha_s GG\rangle/\pi \in [0.001, 0.009]\text{ GeV}^4$ shows $M_{\mathrm{Eq.(21)}}$ rising from `3.402 GeV` (`0.001`) to `3.969` (`0.005`), `5.224` (`0.007`), `9.296` (`0.008`), until $\Pi(s_0, M_B^2)$ turns negative at `0.009` (the exact $+1\sigma$ edge of Set-I), causing a pole divergence. Meanwhile, switching from Set-I to Set-II shifts $M_{3^{--}}$ by `2.1044 GeV`.

The analytic formula $M_B^4\,d(\ln\Pi)/dM_B^2$ agrees with 80-dps central finite differences to $< 10^{-20}$ and with ISO C++17 to $< 10^{-5}\text{ GeV}$.

---

## 5. Theorem 5 — Spacelike–Timelike Model-Independent Link, Energy Scaling, and Exact Strong-Decay Selection Rules

Implemented in `scripts/prove_theorem_5.py` $\to$ `data/results_t5.json`; cross-checked in `cpp/crosscheck.cpp`.

1. **D0+TOTEM (`arXiv:2012.03981v2`) audit (`AUD-09`):** Optical theorem at $\sigma_{\mathrm{tot}}^{pp}(1.96\text{ TeV}) = 82.7 \pm 3.1\text{ mb}$, $\rho = 0.145$ yields $d\sigma/dt(0) = 356.78 \pm 26.75\text{ mb/GeV}^2$ (printed `357 ± 26`), rescale `0.9558` (printed `0.954 ± 0.071`), two-sided $Z(p = 0.00061) = 3.4271$ (one-sided `3.2342`), Stouffer with `3.4`/`4.6` $\sigma$: `4.828` / `5.676` $\sigma$, Fisher: `4.511` / `5.439` $\sigma$, and bump-to-dip gap $Z_R = 3.845$.
2. **Phase-free reverse-triangle bound:** $|F_-/s| \ge \frac{1}{2}|\sqrt{\sigma'_{\bar{p}p}} - \sqrt{\sigma'_{pp}}|$, upper bound $\frac{1}{2}(\sqrt{\sigma'_{\bar{p}p}} + \sqrt{\sigma'_{pp}})$. At equal dip cross sections ($0.030$ vs $0.030\text{ mb/GeV}^2$), $|F_-/s|$ may still reach `0.766 mb` (optical norm.) if $F_+ \perp F_-$.
3. **Energy-scaling discrimination (`200 GeV` $\to$ `100 TeV`):** relative to `1.96 TeV`, $|F_-(13\text{ TeV})/s|/|F_-(1.96\text{ TeV})/s|$ equals `0.0585` ($H_M$), `0.1508` ($\omega$, $\alpha = 0.50$), `0.8364` (JW, $\alpha_s = 0.2$), `0.8946` (LO BLV cut), `0.9466` (NLO BLV `2611.37918`), `1.0000` (critical pole), `1.2496` ($\ln s$), and `1.5615` ($\ln^2 s$). Separating a critical pole from `2611.37918` NLO BLV at $5\sigma$ requires `0.78%` single-energy precision between `1.96` and `13 TeV` (relaxing to `2.55%` across `200 GeV` $\to$ `100 TeV`).
4. **Exact $I = 0, G = -1, C = -1$ strong-decay selection rules:**
   - **`AUD-02` (`arXiv:2609.16790v1` p. 25):** Both $\rho f_0$ and $\rho\eta$ carry $I = 1, G = +1$ and are **isospin-forbidden** strong decays of an $I = 0$ oddball; only $\omega f_0$ and $\omega\eta$ are allowed.
   - **`AUD-12` (`arXiv:2103.17201v2` p. 4):** For $2^{--} \to VVV$, identical $\omega\omega\omega$ is forbidden in $S$-wave ($L_{\min} = 2$ by Bose symmetry; only $\rho\rho\omega$ and $\phi\phi\omega$ allow $L = 0$). For $3^{--} \to \rho\rho\pi$, $L_{\min} = 2$ ($D$-wave). For $1^{+-} \to PPP$, charged $\pi^+\pi^-\pi^0$ is allowed at $L = 1$, while all-neutral $\pi^0\pi^0\pi^0$ is forbidden by $C = +1$.

---

## 6. Independent Cross-Checks, Dynamic Audit, and Figures

- **Zero-warning ISO C++17 (`cpp/crosscheck.cpp`):** Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`; matches Python/Arb/mpmath to machine precision (`T1=7.11e-15`, `T2=4.44e-16`, `T3=0.00e+00`, `T4_quad=1.20e-15`, `T5=3.19e-16`).
- **Dynamic literature audit (`data/audit_report.json`):** `12` `checked_by_calculation` (`7` flagged dynamically, zero hardcoded booleans), `17` `manual_reading_only`.
- **Figures (`figures/`):** `fig1_herglotz_continuation.png`, `fig2_perturbative_intercepts.png`, `fig3_sum_rules_lattice_audit.png`, `fig4_energy_scaling_dip.png`.
- **Adversarial tamper suite (`scripts/check_tamper.py`):** `36/36` math/code, guard, negative/null/truncation, and SHA-256 manifest tamper tests rejected.
