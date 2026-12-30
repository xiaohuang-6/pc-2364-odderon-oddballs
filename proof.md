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

## 3. Theorem 3 — Exact Herglotz Continuation: No-Go Theorem, Finite $\mathrm{Im}\,\alpha(M^2)$ Bound, and Scale-Invariant Regge Diagnostics

Implemented in `scripts/prove_theorem_3.py` $\to$ `data/results_t3.json`; cross-checked in `cpp/crosscheck.cpp`.

### 3.1 Exact No-Go Theorem ($\inf \Gamma_{\mathrm{BW}} = 0$) via Vanishing-Height Family

Consider a once-subtracted Herglotz function

$$\alpha(t) = \alpha(0) + b t + \frac{t}{\pi}\int_{t_0}^{\infty}\frac{\rho(s)}{s(s-t)}\,ds, \qquad b \ge 0,\quad \rho(s) = \mathrm{Im}\,\alpha(s+i0^+) \ge 0,$$

with two-step spectral density $\rho(s) = h_1\Theta(s-s_1) + h_2\Theta(s-s_2)$, where $t_1 \le 0 < s_1 < M^2 < s_2 = (1+\delta)M^2$ ($\delta > 0$). Each step kernel $K(t, s_c) = \frac{t}{\pi}\int_{s_c}^\infty \frac{ds}{s(s-t)} = -\frac{1}{\pi}\ln\!\left(1 - \frac{t}{s_c}\right)$ has real part $\mathrm{Re}\,K(M^2, s_1) = -\frac{1}{\pi}\ln(M^2/s_1 - 1)$, $\mathrm{Re}\,K(M^2, s_2) = \frac{1}{\pi}\ln\!\left(\frac{1+\delta}{\delta}\right)$, and derivative $K'(t_1, s_c) = \frac{1}{\pi(s_c - t_1)}$.

Define the constant-step kernel factor and observed nonlinearity deficit:

$$D_+(s_1, t_1, M^2) \equiv M^2 K'(t_1, s_1) - \mathrm{Re}\,K(M^2, s_1) = \frac{1}{\pi}\!\left[\frac{M^2}{s_1 - t_1} + \ln\!\left(\frac{M^2}{s_1} - 1\right)\right],$$

$$\mathcal{E}_{\mathrm{obs}}(t_1) \equiv J - \alpha(0) - \alpha'(t_1)M^2.$$

Assuming $D_+(s_1, t_1, M^2) > 0$ and a strictly interior single-step ($h_2 = 0$) baseline $h_{1,0} = -\mathcal{E}_{\mathrm{obs}}(t_1)/D_+ > 0$ and $b_0 = \alpha'_{t_1} - h_{1,0} K'(t_1, s_1) > 0$, solving the two matching conditions $\alpha'(t_1) = \alpha'_{t_1}$ and $\mathrm{Re}\,\alpha(M^2) = J$ exactly yields:

$$h_1(\delta) = h_{1,0} + \frac{h_2(\delta)}{D_+}\!\left[\mathrm{Re}\,K(M^2, s_2) - M^2 K'(t_1, s_2)\right],$$

$$b(\delta) = b_0 - \frac{h_2(\delta)}{D_+}\!\left[K'(t_1, s_1)\,\mathrm{Re}\,K(M^2, s_2) - K'(t_1, s_2)\,\mathrm{Re}\,K(M^2, s_1)\right].$$

**Why fixed $h_2 > 0$ fails.** Because $\mathrm{Re}\,K(M^2, s_2) = \frac{1}{\pi}[\ln(1/\delta) + \ln(1+\delta)] \to +\infty$ while $K'(t_1, s_2) \to \frac{1}{\pi(M^2 - t_1)} = O(1)$ as $\delta \to 0^+$, holding any fixed $h_2 > 0$ forces

$$b(\delta) = -\frac{h_2 K'(t_1, s_1)}{\pi D_+}\ln(1/\delta) + O(1) \xrightarrow{\delta\to 0^+} -\infty,$$

violating Herglotz positivity $b \ge 0$ (e.g., at $s_1 = 9m_\pi^2$, $h_2 = 1.0$, $\delta = 10^{-6}$, we get $b = -0.07158 < 0$, matching reviewer `Schuture`'s diagnostic on `#14784` comment `8215621187`).

**Proof of $\inf \Gamma_{\mathrm{BW}} = 0$ via $h_2(\delta) = \eta/\ln(1/\delta)$.** Fix any constant $\eta$ satisfying

$$0 < \eta < \eta_{\max} \equiv \frac{\pi b_0 D_+(s_1, t_1, M^2)}{K'(t_1, s_1)},$$

and set $s_2(\delta) = (1+\delta)M^2$, $h_2(\delta) = \eta/\ln(1/\delta) > 0$. As $\delta \to 0^+$, $h_2(\delta) \to 0^+$, $h_2(\delta)K'(t_1, s_2) = O(1/\ln(1/\delta)) \to 0^+$, and $h_2(\delta)\,\mathrm{Re}\,K(M^2, s_2) = \frac{\eta}{\pi}\bigl[1 + \frac{\ln(1+\delta)}{\ln(1/\delta)}\bigr] \to \frac{\eta}{\pi}$. Substituting into the exact linear solution gives the finite limits

$$h_1(\delta) \longrightarrow h_{1,\infty} = h_{1,0} + \frac{\eta}{\pi D_+} > h_{1,0} > 0, \qquad b(\delta) \longrightarrow b_\infty = b_0 - \frac{\eta K'(t_1, s_1)}{\pi D_+} > 0,$$

with $O(1/\ln(1/\delta))$ remainders. By continuity, there exists $\delta_0(\eta) > 0$ such that for all $0 < \delta < \delta_0(\eta)$, we have $b(\delta) > 0$, $h_1(\delta) > 0$, and $h_2(\delta) > 0$ simultaneously — defining a valid Herglotz function with non-decreasing $\rho(s)$. On $s_1 < M^2 < s_2$, $\mathrm{Im}\,\alpha(M^2) = h_1(\delta) \to h_{1,\infty} \in (0, \infty)$ while

$$\mathrm{Re}\,\alpha'(M^2) = b(\delta) + \frac{h_1(\delta)}{\pi(M^2 - s_1)} + \frac{h_2(\delta)}{\pi M^2\delta} = \frac{\eta}{\pi M^2\,\delta\ln(1/\delta)} + O(1) \xrightarrow{\delta\to 0^+} +\infty,$$

and therefore

$$\Gamma_{\mathrm{BW}}(\delta) = \frac{\mathrm{Im}\,\alpha(M^2)}{M\,\mathrm{Re}\,\alpha'(M^2)} = \frac{\pi M h_{1,\infty}}{\eta}\,\delta\ln(1/\delta)\,\bigl(1 + O(1/\ln(1/\delta))\bigr) \xrightarrow{\delta\to 0^+} 0^+.$$

For the benchmark $\alpha(0) = 0.95$, $\alpha'(-0.6\,\mathrm{GeV}^2) = 0.25\,\mathrm{GeV}^{-2}$, $\mathrm{Re}\,\alpha(M^2) = 3$ ($M = 4.2\,\mathrm{GeV}$, $E_{\mathrm{obs}}(-0.6) = -2.36$) at $s_1 = 9m_\pi^2 = 0.175319\,\mathrm{GeV}^2$, we have $D_+ = 8.706811$, $b_0 = 0.138719\,\mathrm{GeV}^{-2}$, $h_{1,0} = 0.271052$, and $\eta_{\max} = 9.242171$. Setting $\eta = 1.0$ yields $b_\infty = 0.123709\,\mathrm{GeV}^{-2}$, $h_{1,\infty} = 0.307611$:

| Case ($t_0 = 9m_\pi^2$) | $\delta = s_2/M^2 - 1$ | $h_2$ | $b$ [$\mathrm{GeV}^{-2}$] | $h_1$ | $\mathrm{Re}\,\alpha'(M^2)$ | $\Gamma_{\mathrm{BW}}$ [GeV] | $\Gamma_{\mathrm{BW}}/\Gamma_{\mathrm{asymp}}$ | Sheet-II pole [GeV] |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Single-step | — | 0.0000 | 0.1387 | 0.2711 | 0.1338 | 0.4824 | — | $4.207 - i\,0.481/2$ |
| `Schuture` (`#11705`) | 0.10 | 1.0000 | 0.1001 | 0.3265 | 0.2745 | **0.2831** | — | $4.234 - i\,0.281/2$ |
| $\eta = 1.0$ family | $10^{-1}$ | 0.4343 | 0.1219 | 0.2951 | 0.1949 | 0.3605 | 0.3857 | $4.234 - i\,0.372/2$ |
| $\eta = 1.0$ family | $10^{-2}$ | 0.2171 | 0.1230 | 0.3001 | 0.5094 | 0.1403 | 0.7504 | $4.355 - i\,0.270/2$ |
| $\eta = 1.0$ family | $10^{-4}$ | 0.1086 | 0.1234 | 0.3038 | 19.710 | $3.670\times 10^{-3}$ | 0.9816 | $4.455 - i\,0.416/2$ |
| $\eta = 1.0$ family | $10^{-6}$ | 0.0724 | 0.1235 | 0.3051 | 1306.2 | $5.560\times 10^{-5}$ | 0.9916 | $4.478 - i\,0.470/2$ |
| $\eta = 1.0$ family | $10^{-9}$ | 0.0483 | 0.1236 | 0.3059 | $8.707\times 10^5$ | $8.365\times 10^{-8}$ | 0.9945 | — |
| $\eta = 1.0$ family | $10^{-12}$ | 0.0362 | 0.1236 | 0.3063 | $6.531\times 10^8$ | **$1.117\times 10^{-10}$** | **0.9958** | — |
| Neg. control (fixed $h_2$) | $10^{-6}$ | 1.0000 | **$-0.0716$** | 0.7408 | 18044.7 | *(invalid: $b < 0$)* | — | — |

(For $t_0 = (m_\rho + m_\omega)^2 = 2.427115\,\mathrm{GeV}^2$, $D_+ = 2.439136$, $b_0 = 0.148259$, $h_{1,0} = 0.967556$, $\eta_{\max} = 10.804005$; at $\eta = 1.0$, $b_\infty = 0.134536$, $h_{1,\infty} = 1.098057$, $\Gamma_{\mathrm{BW}}$ drops from `1.7996 GeV` single-step and `1.0369 GeV` at $(1.1 M^2, h_2 = 1)$ to `3.987e-10 GeV` at $\delta = 10^{-12}$ with ratio `0.9958`, while fixed $h_2 = 1, \delta = 10^{-6}$ gives $b = -0.04551 < 0$.) This confirms and generalizes reviewer `Schuture`'s diagnostic on `#11705` (comment `8168690381`) and fixes the scaling omission noted in `#14784` (comment `8215621187`): no lower bound on $\Gamma_{\mathrm{BW}}$ follows from $\mathrm{Im}\,\alpha$ positivity or monotonicity alone without an explicit upper bound on $\mathrm{Re}\,\alpha'(M^2)$. Moreover, at $\delta = 10^{-6}$ ($\eta = 1.0$, $3\pi$), the exact second-sheet pole decouples from $M = 4.2\,\mathrm{GeV}$ and stays broad (`4.478 - i*0.470/2 GeV`), showing $\Gamma_{\mathrm{BW}}$ itself breaks down near a branch point.

### 3.2 Finite, Sharp Lower Bound on $\mathrm{Im}\,\alpha(M^2)$ (Theorem 3.2(a)) & Non-Monotone Control

*Revision-1 withdrawal:* In the previous revision we split $\mathcal{E}(0) = I_<(M^2) + I_>(M^2)$ and claimed $\mathcal{E}_{\mathrm{obs}}(t_1) \ge I_<(M^2)$. As reviewer `Schuture` correctly noted (`#14784`, comment `8215621187`), whenever $\mathrm{Im}\,\alpha(M^2) > 0$ the pieces $I_<$ and $I_>$ diverge separately ($I_< = -\infty$), making that statement vacuous. We **withdraw** the $I_</I_>$ inequality and replace it with the following exact, finite, sharp theorem requiring **no divergent splitting**.

**Theorem 3.2(a) (Finite sharp lower bound on $\mathrm{Im}\,\alpha(M^2)$).** Let $\alpha(t) = \alpha(0) + b t + \frac{t}{\pi}\int_{t_0}^\infty \frac{\rho(s)}{s(s-t)}\,ds$ be a once-subtracted Herglotz function with $b \ge 0$, $\rho(s) \ge 0$ non-decreasing on $[t_0, \infty)$ (with $\rho \equiv 0$ on $(-\infty, t_0)$ and $\int_{t_0}^\infty \rho(s)s^{-2}\,ds < \infty$), $t_1 \le 0 < t_0 < M^2$, finite boundary value $\mathrm{Re}\,\alpha(M^2) = \lim_{\varepsilon\to 0^+}\mathrm{Re}\,\alpha(M^2+i\varepsilon) = J$, and $D_+(t_0, t_1, M^2) > 0$. Then $\rho(M^2^-) = \rho(M^2^+) = \mathrm{Im}\,\alpha(M^2)$ is finite and obeys the **exact, finite, sharp** bound

$$\mathrm{Im}\,\alpha(M^2) \;\ge\; -\frac{\mathcal{E}_{\mathrm{obs}}(t_1)}{D_+(t_0, t_1, M^2)} \;=\; \frac{\alpha(0) + \alpha'(t_1) M^2 - J}{\frac{1}{\pi}\!\left[\frac{M^2}{t_0 - t_1} + \ln\!\left(\frac{M^2}{t_0} - 1\right)\right]},$$

with equality if and only if $\rho(s) = h_{1,0}\Theta(s - t_0)$ (single step).

*Proof.* Set $g_\varepsilon(s) \equiv \frac{M^2(s - M^2)}{s[(s - M^2)^2 + \varepsilon^2]} - \frac{M^2}{(s - t_1)^2}$ for $\varepsilon > 0$. Subtracting $\alpha(0) + M^2\alpha'(t_1)$ from $\mathrm{Re}\,\alpha(M^2 + i\varepsilon)$ cancels $b M^2$ identically, giving

$$\mathcal{E}_\varepsilon(t_1) \equiv \mathrm{Re}\,\alpha(M^2+i\varepsilon) - \alpha(0) - M^2\alpha'(t_1) = \frac{1}{\pi}\int_{t_0}^\infty \rho(s)\,g_\varepsilon(s)\,ds.$$

Both $\rho(s)g_\varepsilon(s)$ and $g_\varepsilon(s)$ are $O(s^{-2})$ times $\rho(s)$ (or $O(s^{-2})$) as $s\to\infty$, hence absolutely integrable on $[t_0, \infty)$. Adding $\rho(M^2)\bigl[-\frac{1}{\pi}\int_{t_0}^\infty g_\varepsilon(s)\,ds\bigr]$ to both sides (taking $\rho(M^2) \equiv \frac{1}{2}[\rho(M^2^-)+\rho(M^2^+)]$) yields

$$\mathcal{E}_\varepsilon(t_1) + \rho(M^2) D_\varepsilon = \frac{1}{\pi}\int_{t_0}^\infty \bigl[\rho(s) - \rho(M^2)\bigr]\,g_\varepsilon(s)\,ds,$$

where exact partial-fraction integration gives

$$D_\varepsilon \equiv -\frac{1}{\pi}\int_{t_0}^\infty g_\varepsilon(s)\,ds = \frac{M^2}{\pi(t_0 - t_1)} + \frac{M^4}{2\pi(M^4+\varepsilon^2)}\ln\!\frac{(M^2-t_0)^2+\varepsilon^2}{t_0^2} - \frac{M^2\varepsilon}{\pi(M^4+\varepsilon^2)}\!\left(\frac{\pi}{2}+\arctan\frac{M^2-t_0}{\varepsilon}\right) \xrightarrow{\varepsilon\to 0^+} D_+(t_0,t_1,M^2).$$

Check the pointwise sign of the integrand:
- On $(t_0, M^2)$: both terms of $g_\varepsilon(s)$ are strictly negative, and $\rho(s) - \rho(M^2) \le 0$ by monotonicity, so $[\rho(s)-\rho(M^2)]g_\varepsilon(s) \ge 0$ everywhere.
- On $(M^2, \infty)$: writing $\Delta = s - M^2 > 0$, $g_\varepsilon(s) < 0$ only where $s(\Delta^2+\varepsilon^2) > \Delta(s-t_1)^2$, i.e., a tiny strip $0 < \Delta \le O(\varepsilon^2)$ where $-g_\varepsilon(s) \le M^2/(s-t_1)^2$ and $0 \le \rho(s) - \rho(M^2) \le \rho(M^2+1)-\rho(M^2)$; its negative integral is $O(\varepsilon^2) \to 0$.
- In the limit $\varepsilon\to 0^+$, $g_\varepsilon(s) \to g(s) = \frac{M^2}{s(s-M^2)} - \frac{M^2}{(s-t_1)^2} = M^2\frac{s(M^2-2t_1)+t_1^2}{s(s-M^2)(s-t_1)^2}$, which satisfies $g(s) < 0$ for all $s \in (t_0, M^2)$ and $g(s) > 0$ for all $s > M^2$ (since $t_1 \le 0 \implies M^2 - 2t_1 > 0$). If $\rho(M^2^+) > \rho(M^2^-)$, then near $M^2$ the integrand diverges as $\frac{\rho(M^2^+)-\rho(M^2^-)}{2\pi|s-M^2|}$, sending $\mathcal{E}_\varepsilon(t_1) \to +\infty$ and contradicting finite $J$. Hence $\rho(M^2^-)=\rho(M^2^+)=\mathrm{Im}\,\alpha(M^2)$, and by Fatou's lemma $\mathcal{E}_{\mathrm{obs}}(t_1) + \mathrm{Im}\,\alpha(M^2)D_+(t_0,t_1,M^2) \ge \frac{1}{\pi}\int_{t_0}^\infty [\rho(s)-\rho(M^2)]g(s)\,ds \ge 0$. (Equivalently, with the symmetric Cauchy principal value $\mathrm{Re}\,\alpha(M^2) = \alpha(0) + b M^2 + \frac{M^2}{\pi}\lim_{\varepsilon\to 0^+}\int_{|s-M^2|>\varepsilon}\frac{\rho(s)}{s(s-M^2)}\,ds$, the integrand $[\rho(s)-\rho(M^2)]g(s)$ is pointwise $\ge 0$ everywhere on $(t_0,\infty)\setminus\{M^2\}$ and its Lebesgue integral is finite and equals $\pi[\mathcal{E}_{\mathrm{obs}}(t_1)+\mathrm{Im}\,\alpha(M^2)D_+]$.) Equality holds iff $\rho(s) = \rho(M^2)$ a.e. on $(t_0,\infty)$, i.e., $\rho(s) = h_{1,0}\Theta(s-t_0)$. $\square$

*Domain condition at $t_1 = 0$:* Setting $x = M^2/t_0 > 1$, $D_+(t_0, 0, M^2) = \frac{1}{\pi}[x + \ln(x-1)] > 0$ iff $x > x_0 = 1 + W_0(e^{-1}) \approx 1.27846454$.

*Numerical values & necessity of monotonicity:* For $\mathcal{E}_{\mathrm{obs}}(-0.6) = -2.36$, Theorem 3.2(a) yields the finite sharp bounds $\mathrm{Im}\,\alpha(M^2) \ge 0.271052$ ($3\pi$) and $\ge 0.967556$ ($\rho\omega$), satisfied across all valid two-step rows (`h1 >= h1_0`) and on the smooth square-root model $\mathrm{Im}\,\alpha(s) = c\sqrt{s-s_0}\,\Theta(s-s_0)$ ($s_0 = \rho\omega$, which gives $\mathrm{Im}\,\alpha(M^2) = 2.6205 \ge 0.9676$, $\Gamma_{\mathrm{BW}} = 10.967\,\mathrm{GeV}$). **Non-monotone negative control:** a finite boxcar $\rho(s) = h_{\mathrm{box}}\mathbf{1}_{[9m_\pi^2,\,10.0\,\mathrm{GeV}^2]}(s)$ (strictly below $M^2 = 17.64\,\mathrm{GeV}^2$) satisfies all matching conditions with $b = 0.141315 \ge 0$ and $h_{\mathrm{box}} = 0.285618 > 0$ yet has $\mathrm{Im}\,\alpha(M^2) = 0$, proving the non-decreasing hypothesis on $\rho$ is genuinely necessary.

*Conditional slope-capped width corollary:* Given non-decreasing $\rho$ AND an explicit upper bound $\mathrm{Re}\,\alpha'(M^2) \le \Lambda'$, Theorem 3.2(a) gives $\Gamma_{\mathrm{BW}} \ge h_{1,0}/(M\Lambda')$: e.g., at $\Lambda' = 0.25\,\mathrm{GeV}^{-2}$, $\Gamma_{\mathrm{BW}} \ge 0.2581\,\mathrm{GeV}$ ($3\pi$) / $0.9215\,\mathrm{GeV}$ ($\rho\omega$); at $\Lambda' = 1.00\,\mathrm{GeV}^{-2}$, `0.0645` / `0.2304 GeV`; at $\Lambda' = 5.00\,\mathrm{GeV}^{-2}$, `0.0129` / `0.0461 GeV`.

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

- **Zero-warning ISO C++17 (`cpp/crosscheck.cpp`):** Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`; matches Python/Arb/mpmath to machine precision (`T1=7.11e-15`, `T2=4.44e-16`, `T3=8.88e-16`, `T4_quad=1.20e-15`, `T5=3.19e-16`).
- **Dynamic literature audit (`data/audit_report.json`):** `12` `checked_by_calculation` (`7` flagged dynamically, zero hardcoded booleans), `17` `manual_reading_only`.
- **Figures (`figures/`):** `fig1_herglotz_continuation.png`, `fig2_perturbative_intercepts.png`, `fig3_sum_rules_lattice_audit.png`, `fig4_energy_scaling_dip.png`.
- **Adversarial tamper suite (`scripts/check_tamper.py`):** `36/36` math/code, guard, negative/null/truncation, and SHA-256 manifest tamper tests rejected.
