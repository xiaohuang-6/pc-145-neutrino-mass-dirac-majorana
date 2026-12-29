# PC-145: Certified Mathematical, EFT, and Phenomenological Analysis of Neutrino Mass Origin and Dirac vs. Majorana Nature

> **Scope notice (strictly honest partial result):** Problem `PC-145` (`PC-000145`) asks what particles or interactions generate light neutrino masses and whether neutrinos are Dirac or Majorana fermions. Neither question has been experimentally resolved as of December 2026. This document separates **proved algebraic/analytic theorems**, **certified 80-dps outward-rounded numerical bounds** (`python-flint 0.9.0` Arb/ACB, IEEE-754 float64 verified containment `mid - rad <= lo <= hi <= mid + rad`), **illustrative demonstrations** (explicitly Section 5.1's illustration of `arXiv:2610.28744v1`, not a loop-diagram proof or certified audit), **conditional model benchmarks** (e.g., $\kappa = 0.02$ washout, $g_A \simeq 1.27$, $\Lambda = 1\,\mathrm{TeV}$ naturalness bounds), and **verbatim primary-source empirical results**. We do **not** claim an experimental discovery of Majorana or Dirac nature, nor a resolution of the neutrino mass ordering from $\Delta\chi^2$ alone.

---

## 1. Theorem 1 — Weinberg Operator Uniqueness, Tree-Level Seesaw Classification, Exact Schur Decoupling, and Parameter Counting

Implemented in `scripts/prove_theorem_1.py` $\to$ `data/results_t1.json`.

### 1.1 Uniqueness and flavor symmetry of the dimension-5 Weinberg operator

Consider the Standard Model (SM) gauge group $SU(3)_c \times SU(2)_L \times U(1)_Y$ with left-handed Weyl fermions $Q(3,2,+\tfrac{1}{6})$, $u^c(\bar{3},1,-\tfrac{2}{3})$, $d^c(\bar{3},1,+\tfrac{1}{3})$, $L(1,2,-\tfrac{1}{2})$, $e^c(1,1,+1)$, and Higgs doublet $H(1,2,+\tfrac{1}{2})$ (with $\tilde{H} = i\sigma_2 H^*$). A Lorentz-invariant dimension-5 operator with no new fields must be of the form $\psi\psi\phi\phi$ (two chiral fermions forming a Lorentz scalar and two Higgs fields). Exhaustive enumeration over all color-singlet fermion pairs in `verify_weinberg_operator_algebra()` yields **uniquely** $(L, L)$ with $Y_{\rm pair} = -1$, paired with $HH$ (or $H^*H^*$), violating $B-L$ by $\Delta(B-L) = -2$.

Using the antisymmetric $SU(2)_L$ tensor $\epsilon = i\sigma_2$, SymPy verifies:
- Pauli completeness: $\sum_{a=1}^3 \sigma^a_{ij}\sigma^a_{kl} = 2\delta_{il}\delta_{kj} - \delta_{ij}\delta_{kl}$.
- The singlet Higgs contraction vanishes identically for a single commuting doublet: $H^\top \epsilon H \equiv 0$.
- Defining the flavor-symmetric bilinear $B_{\alpha i, \beta k} \equiv L_{\alpha i}^\top C L_{\beta k} = +L_{\beta k}^\top C L_{\alpha i}$ (one minus from Grassmann anticommutation, one minus from $C^\top = -C$), the operator
  $$\mathcal{O}_5^{\alpha\beta} = \epsilon_{ij}\epsilon_{kl}(L_{\alpha i}^\top C L_{\beta k}) H_j H_l$$
  satisfies $\mathcal{O}_5^{\alpha\beta} = \mathcal{O}_5^{\beta\alpha}$ identically, and both alternative contractions reduce to it:
  $$\mathcal{O}_3^{\alpha\beta} = \sum_s (L_\alpha^\top \epsilon\sigma_s H)(L_\beta^\top \epsilon\sigma_s H) = 1\cdot \mathcal{O}_5^{\alpha\beta}, \qquad \mathcal{O}_{\rm trip}^{\alpha\beta} = \sum_s (L_\alpha^\top \epsilon\sigma_s L_\beta)(H^\top \epsilon\sigma_s H) = -2\cdot \mathcal{O}_5^{\alpha\beta}.$$
- Setting $\langle H \rangle = (0, v/\sqrt{2})^\top$ yields $\mathcal{O}_5^{\alpha\beta} \to \tfrac{v^2}{2}\nu_{\alpha L}^\top C \nu_{\beta L}$, so in the convention $\mathcal{L}_5 = -\frac{c_{\alpha\beta}}{\Lambda}\mathcal{O}_5^{\alpha\beta} + \mathrm{h.c.}$ we obtain $m_\nu = \frac{c v^2}{\Lambda}$ (and $m_\nu = \frac{c v^2}{2\Lambda}$ in the $-\frac{c}{2\Lambda}\mathcal{O}_5$ convention).

### 1.2 Unique tree-level UV completions (Ma 1998 topology)

Opening the four-point vertex $LLHH$ at tree level yields exactly three minimal mediator representations:
1. **Type-I seesaw** ($L \times H$ fermion singlet): $N_R \sim (1, 1, 0)$, $m_\nu = -m_D M_R^{-1} m_D^\top$.
2. **Type-III seesaw** ($L \times H$ fermion triplet): $\Sigma \sim (1, 3, 0)$, $m_\nu = -m_\Sigma M_\Sigma^{-1} m_\Sigma^\top$.
3. **Type-II seesaw** ($L \times L$ scalar triplet, $H \times H$ symmetric): $\Delta \sim (1, 3, +1)$, $m_\nu = Y_\Delta \mu_\Delta v^2 / M_\Delta^2$.

### 1.3 Exact seesaw diagonalization, dimension-6 decoupling, and Casas–Ibarra rank theorem

For the $1+1$ block $\mathcal{M} = \begin{pmatrix} 0 & t m_D \\ t m_D & M \end{pmatrix}$ with $m_D, M > 0$, exact eigenvalues $\lambda_\pm = \frac{1}{2}\bigl(M \pm \sqrt{M^2 + 4 t^2 m_D^2}\bigr)$ satisfy:
$$\lambda_- = -\frac{t^2 m_D^2}{M} + \frac{t^4 m_D^4}{M^3} - \frac{2 t^6 m_D^6}{M^5} + \mathcal{O}(t^8),$$
$$|\lambda_-| = \lambda_+ \tan^2\theta, \qquad \sin^2\theta = \frac{t^2 m_D^2}{M^2} - \frac{3 t^4 m_D^4}{M^4} + \frac{10 t^6 m_D^6}{M^6} + \mathcal{O}(t^8),$$
$$\eta \equiv 1 - \cos\theta = \frac{t^2 m_D^2}{2 M^2} - \frac{11 t^4 m_D^4}{8 M^4} + \frac{69 t^6 m_D^6}{16 M^6} + \mathcal{O}(t^8).$$
This proves the exact algebraic decoupling between the Weinberg mass operator ($m_\nu \propto M^{-1}$) and the dimension-6 non-unitarity operator ($\eta \propto M^{-2}$).

In the low-scale extensions, exact Schur complements verified in SymPy give:
- **Inverse seesaw** $\begin{pmatrix} 0 & m_D & 0 \\ m_D & 0 & M_{RS} \\ 0 & M_{RS} & \mu \end{pmatrix}$: $m_\nu = \frac{m_D^2 \mu}{M_{RS}^2}$, with heavy pseudo-Dirac mass splitting $|\lambda_+|-|\lambda_-| = \mu$ identically.
- **Linear seesaw** $\begin{pmatrix} 0 & m_D & \lambda \\ m_D & 0 & M_{RS} \\ \lambda & M_{RS} & 0 \end{pmatrix}$: $m_\nu = -\frac{2 m_D \lambda}{M_{RS}}$.

For generic complex orthogonal $R$ ($R^\top R = I$), SymPy verifies the **Casas–Ibarra** identity $m_D = i U \sqrt{\hat{m}_\nu} R \sqrt{\hat{M}_R} \implies -m_D M_R^{-1} m_D^\top = U \hat{m}_\nu U^\top$. For the minimal $n_R = 2$ seesaw ($m_D \in \mathbb{C}^{3\times 2}$), $\det(m_\nu) \equiv 0$ and $\operatorname{rank}(m_\nu) = 2$, enforcing one exactly massless neutrino.

### 1.4 Exact flavor-orbit parameter counts (verified via Jacobian ranks)

For $n_g$ generations in the charged-lepton mass basis:
- **Effective Dirac:** $n_g^2 - n_g + 1$ real parameters ($n_g=3 \Rightarrow 7 = 3\text{ masses} + 3\text{ angles} + 1\text{ Dirac phase}$; stabilizer $\dim = 1$ verified by exact SymPy Jacobian rank over $\mathbb{Q}$).
- **Effective Majorana:** $n_g^2$ real parameters ($n_g=3 \Rightarrow 9 = 3\text{ masses} + 3\text{ angles} + 1\text{ Dirac} + 2\text{ Majorana phases}$; stabilizer $\dim = 0$ verified).
- **Type-I seesaw $(3, n_R)$:** $6 n_R + n_R(n_R+1) - 3 - n_R^2 = 7 n_R - 3$ real parameters, giving $4, 11, 18$ for $n_R = 1, 2, 3$ (matching Casas–Ibarra sums $2+2+3+1+1+2 = 11$ for $n_R=2$ and $3+3+3+1+2+6 = 18$ for $n_R=3$).

### 1.5 Certified 80-dps scale map (PDG $G_F$, NuFIT 7.0 `ATM-tables` $1\sigma$ NO)

With $G_F = 1.1663787(6)\times 10^{-5}\,\mathrm{GeV}^{-2}$, $v = 246.220\,\mathrm{GeV}$, $v_{\rm EW} = v/\sqrt{2} = 174.104\,\mathrm{GeV}$, $\Delta m^2_{21} \in [7.381, 7.521]\times 10^{-5}\,\mathrm{eV}^2$, $\Delta m^2_{31} \in [2.492, 2.520]\times 10^{-3}\,\mathrm{eV}^2$:
- Minimum NO masses ($m_1 = 0$): $m_2 \in [8.591, 8.672]\,\mathrm{meV}$, $m_3 \in [49.920, 50.200]\,\mathrm{meV}$.
- Pure Dirac Yukawas ($y_\nu = \sqrt{2} m_\nu / v$): $y_{\nu,2} = 4.958\times 10^{-14}$, $y_{\nu,3} = 2.875\times 10^{-13}$ (so $y_e / y_{\nu,3} = 1.021\times 10^7$ and $y_t / y_{\nu,3} = 3.448\times 10^{12}$).
- Weinberg cutoff for $m_3$ ($c=1$): $\Lambda_W = 1.211\times 10^{15}\,\mathrm{GeV}$ (or $6.055\times 10^{14}\,\mathrm{GeV}$ in the $-\frac{c}{2\Lambda}\mathcal{O}_5$ convention); radiative suppressions $(16\pi^2)^{-\ell}$ lower the cutoff to $7.669\times 10^{12}\,\mathrm{GeV}$ (1-loop), $4.856\times 10^{10}\,\mathrm{GeV}$ (2-loop), and $3.075\times 10^8\,\mathrm{GeV}$ (3-loop).
- Planck-suppressed Weinberg benchmark: $v^2 / M_{\rm Pl} = 2.489\times 10^{-5}\,\mathrm{eV}$ ($m_3 / (v^2/M_{\rm Pl}) = 2011$; in 4D species-scale language $\Lambda_W = M_{\rm Pl}/\sqrt{N_s}$ requires $N_s = 4.044\times 10^6$, cf. Seo `arXiv:2501.02682v2`).
- Canonical Type-I seesaw benchmarks ($M_R = y_\nu^2 v^2 / (2 m_3)$, $\theta^2 = m_3/M_R$): $y_\nu = 1 \to M_R = 6.055\times 10^{14}\,\mathrm{GeV}$ ($\theta^2 = 8.27\times 10^{-26}$); $y_\nu = 10^{-3} \to 6.055\times 10^8\,\mathrm{GeV}$ ($8.27\times 10^{-20}$); $y_\nu = 10^{-6} \to 605.5\,\mathrm{GeV}$ ($8.27\times 10^{-14}$).

---

## 2. Theorem 2 — Symmetry-Protected Dirac vs. Majorana Dichotomy, Confusion Theorem, Dipole Moments, and $U(1)_{B-L}$ Anomalies

Implemented in `scripts/prove_theorem_2.py` $\to$ `data/results_t2.json`.

### 2.1 Exact 4×4 chiral Weyl-basis bilinear identities

For Grassmann Majorana fields $\psi_i^c = C\bar{\psi}_i^\top = \psi_i$ ($C = i\gamma^2\gamma^0$, $C^\top = -C$), we have $\psi_i^\top K \psi_j = -\psi_j^\top K^\top \psi_i$ with $K = C^{-1}\Gamma$. Hence a Dirac-space symmetric matrix ($K^\top = +K$) is **flavor-antisymmetric** and **vanishes identically** for $i = j$. Explicit 4×4 SymPy evaluation proves:
- **Allowed for $i=j$ ($K^\top = -K$):** scalar $\mathbf{1}$, pseudoscalar $\gamma_5$, and axial-vector $\gamma^\mu\gamma_5$ (hence the **anapole moment** survives).
- **Identically zero for $i=j$ ($K^\top = +K$):** vector $\gamma^\mu$ (charge), tensor $\sigma^{\mu\nu}$ (magnetic dipole), and axial-tensor $\sigma^{\mu\nu}\gamma_5$ (electric dipole). Transition dipoles ($i\ne j$) remain allowed and antisymmetric in $(i,j)$.

### 2.2 Exact Dirac–Majorana confusion theorem and $\mathrm{C}\nu\mathrm{B}$ factor of 2

Exact 4×4 Weyl-basis spin-summed traces for $Z(q) \to \nu(p_1)\bar{\nu}(p_2)$ ($x \equiv m_\nu^2 / M_Z^2$) yield:
$$S_D / E^2 = 8(1 - x), \qquad S_M^{\rm eff} / E^2 = 8(1 - 4x), \qquad \frac{\Gamma(Z\to\nu_M\nu_M)}{\Gamma(Z\to\nu_D\bar{\nu}_D)} = \frac{1 - 4x}{1 - x} = 1 - 3x - 3x^2 + \mathcal{O}(x^3).$$
At $m_3 = 50.06\,\mathrm{meV}$ and $M_Z = 91.188\,\mathrm{GeV}$, the relative width shift is $3(m_3/M_Z)^2 = 9.041\times 10^{-25}$.

For relativistic charged-current production/detection, the wrong-helicity probability is $P_{\rm wrong} = \frac{1-\beta}{2} = \frac{m_\nu^2}{4 E^2} + \frac{m_\nu^4}{16 E^4} + \mathcal{O}(m_\nu^6/E^6)$:
- $1\,\mathrm{eV}$: $6.265\times 10^{-4}$; $1\,\mathrm{MeV}$: $6.265\times 10^{-16}$; $1\,\mathrm{GeV}$: $6.265\times 10^{-22}$; $M_Z$: $7.534\times 10^{-26}$; $1\,\mathrm{TeV}$: $6.265\times 10^{-28}$; $1\,\mathrm{PeV}$: $6.265\times 10^{-34}$.

Conversely, for non-relativistic relic cosmic neutrino background ($\mathrm{C}\nu\mathrm{B}$) capture with equal thermally decoupled populations $n(\nu_{h=-}) = n(\bar{\nu}_{h=+}) = n_0$ (and $n(\nu_R)=0$ in the Dirac case), the ratio is
$$\frac{\Gamma_M}{\Gamma_D} = \frac{1}{\tfrac{1}{2}(1+\beta)} = \frac{2}{1+\beta} \;\longrightarrow\; \begin{cases} 2 & (\beta \to 0,\text{ non-relativistic}), \\ 1 & (\beta \to 1,\text{ ultra-relativistic}). \end{cases}$$

### 2.3 Electroweak neutrino magnetic moment and Bell et al. naturalness bounds

The 1-loop SM Fujikawa–Shrock Dirac neutrino magnetic moment is
$$\frac{\mu_\nu^D}{\mu_B} = \frac{3 G_F m_e m_\nu}{4\sqrt{2}\pi^2} = 3.20263\times 10^{-19}\left(\frac{m_\nu}{1\,\mathrm{eV}}\right),$$
giving $1.603\times 10^{-20}\,\mu_B$ at $m_3 = 50.06\,\mathrm{meV}$ and $1.441\times 10^{-19}\,\mu_B$ at the KATRIN 2025 limit $m_\nu = 0.45\,\mathrm{eV}$.

For physics above the electroweak scale $\Lambda$, Bell et al. (`arXiv:hep-ph/0504134v4`, *Phys. Rev. Lett.* 95, 151802 (2005)) derive the one-loop quadratic-divergence Dirac naturalness relation (Eq. (3)):
$$\delta m_\nu \sim \frac{\alpha}{32\pi}\frac{\Lambda^2}{m_e}\frac{\mu_\nu}{\mu_B} \;\Longrightarrow\; \frac{\mu_\nu^D}{\mu_B} \sim \frac{32\pi}{\alpha}\frac{m_e\,\delta m_\nu}{\Lambda^2}.$$
At $\Lambda = 1\,\mathrm{TeV}$, this yields **`3.524e-16 mu_B`** for $\delta m_\nu = m_3^{\rm NO,min}$ (`50.06 meV`) and **`7.040e-15 mu_B`** for $\delta m_\nu = 1\,\mathrm{eV}$ (matching the paper's $|\mu_\nu| \lesssim 10^{-14}\,\mu_B$ bound; `hep-ph/0606248v2` Eq. (5) uses $\alpha/(16\pi)$, giving half these values: `1.762e-16` at $m_3$ and `3.520e-15` at $1\,\mathrm{eV}$). From the dimension-6 RG-mixing formula (`hep-ph/0504134v4` Eqs. (4)–(5), evaluated with $\sin^2\theta_W = 0.23122(4)$ at $\Lambda = 1\,\mathrm{TeV}$), one obtains `2.060e-15 mu_B` at $m_3$ (`4.116e-14 mu_B` at $1\,\mathrm{eV}$) for $r = C_-/C_+ = 1$ and `1.107e-14 mu_B` at $1\,\mathrm{eV}$ for $r = 0$. (This replaces an earlier un-derived dimensional formula missing a factor of 4 relative to Eq. (3).)

For **Majorana** neutrinos, Bell et al. (`arXiv:hep-ph/0606248v2`, *Phys. Lett. B* 642, 377 (2006)) show the opposite direction from naive expectation: because the transition magnetic moment $[\mu_\nu]_{\alpha\beta}$ is flavor-antisymmetric whereas the mass matrix $[m_\nu]_{\alpha\beta}$ is flavor-symmetric, **the charged-lepton Yukawa suppression applies to the moment's radiative contribution to the mass** $\delta m_\nu / \mu_\nu$ (entering via $R_{\alpha\beta} = |m_\tau^2/(m_\alpha^2 - m_\beta^2)|$, with $R_{\tau e} = 1.000000$, $R_{\tau\mu} = 1.003548$, and $R_{\mu e} = 282.84 \simeq 283$). Consequently, the naturalness upper bound on Majorana transition magnetic moments is **weaker** than in the Dirac case (not further suppressed). Evaluating Table 1 of `hep-ph/0606248v2` at $\Lambda = 1\,\mathrm{TeV}$, $[m_\nu]_{\alpha\beta} = 1\,\mathrm{eV}$ ($\ln(\Lambda^2/M_W^2) = 5.0422$): 1-loop 7D $O_W^-$ gives $\le 1.983\times 10^{-11}\,\mu_B\,R_{\alpha\beta}$; 2-loop 5D $O_W^-$ gives $\le 1\times 10^{-9}\,\mu_B\,R_{\alpha\beta}$; 2-loop 7D $O_B$ gives $\le 1.983\times 10^{-8}\,\mu_B\,R_{\alpha\beta}$; and the most general bound Eq. (23) (2-loop 5D $O_B$) gives $\le 4\times 10^{-9}\,\mu_B\,R_{\alpha\beta}$ (`4.000e-9 mu_B` for $\tau e$, `1.131e-6 mu_B` for $\mu e$; or `2.002e-10` and `5.664e-8 mu_B` at $m_3$) — **`5.682e5×`** weaker ($\tau e$) and **`1.607e8×`** weaker ($\mu e$) than the Dirac Eq. (3) estimate at the same $(\delta m_\nu, \Lambda)$.

### 2.4 Gauged $U(1)_{B-L}$ anomaly cancellation

Exact rational sums over all six gauge and gravitational anomalies ($[SU(3)_c]^2 X$, $[SU(2)_L]^2 X$, $[U(1)_Y]^2 X$, $[U(1)_Y] X^2$, $X^3$, $[\mathrm{grav}]^2 X$) prove:
- SM alone ($n_R=0$): $X^3 = -3$, $[\mathrm{grav}]^2 X = -3$ (anomalous; mixed anomalies vanish).
- Minimal $n_R = 2$ seesaw with $Q_{B-L}(\nu_R) = -1$: $X^3 = [\mathrm{grav}]^2 X = -1$ (still anomalous!).
- Standard $n_R = 3$ with $Q_{B-L}(\nu_R) = -1$: **all 6 anomalies vanish identically** (unique equal-charge solution via $n_R q = 3, n_R q^3 = 3 \implies n_R=3, q=1$ for $\nu_R^c$).
- Exotic chiral solution $Q_{B-L}(\nu_R) = (-4, -4, +5)$ ($\nu_R^c$: $+4, +4, -5$): **all 6 anomalies vanish identically** ($4+4-5=3$, $4^3+4^3-5^3=3$).

---

## 3. Theorem 3 — Quantitative Schechter–Valle Black-Box Theorem, NuFIT 7.0 $m_{\beta\beta}$ Polygon, Blind-Spot Impossibility, and Multi-Isotope Audit

Implemented in `scripts/prove_theorem_3.py` $\to$ `data/results_t3.json`.

### 3.1 Quantitative Schechter–Valle audit (`arXiv:1105.0901` v1 vs. v3)

By the Schechter–Valle black-box theorem, any local Lorentz-invariant operator inducing $dd \to uue^-e^-$ closes with two $W$-boson loops into a 4-loop Majorana mass term $\overline{\nu_e^c}\nu_e$, establishing the qualitative implication "$0\nu\beta\beta$ observed $\implies$ neutrinos are Majorana" (barring exact all-orders cancellation). However, the radiative mass is far too small to account for oscillation masses:
- Naive 4-loop suppression factor: $(16\pi^2)^4 = 6.218\times 10^8$; $G_F^2 (100\,\mathrm{MeV})^5 / (16\pi^2)^4 = 2.188\times 10^{-15}\,\mathrm{eV}$.
- **Revision catch:** Duerr, Lindner, and Merle (`arXiv:1105.0901v3`, 04 Jul 2016, Eq. (78) and footnote 1) explicitly corrected a Mathematica typo in the published JHEP 2011 (`v1`) value $\delta m_\nu = 9.4\times 10^{-25}\,\mathrm{eV}$ down to $\delta m_\nu = 5\times 10^{-28}\,\mathrm{eV}$ — a reduction factor of $5.319\times 10^{-4}$ ($\sim 1880\times$), leaving a gap of **$10^{25.23}$** below the NuFIT 7.0 $3\sigma$ solar mass floor $\sqrt{\Delta m^2_{21}} = 8.51\,\mathrm{meV}$.

### 3.2 Certified NuFIT 7.0 (December 2026) $m_{\beta\beta}$ bounds and NO cancellation funnel

For $a_i = |U_{ei}|^2 m_i \ge 0$ with free Majorana phases, the exact triangle-inequality envelope is $m_{\beta\beta}^{\max} = a_1+a_2+a_3$ and $m_{\beta\beta}^{\min} = \max\bigl(0,\, 2\max_i a_i - (a_1+a_2+a_3)\bigr)$. Using verbatim **NuFIT 7.0 (`v70.tbl-parameters.pdf`)** parameters (note: `arXiv:2612.27390` explicitly highlights the **fragility** of the IO $\Delta\chi^2 = 14.2$ value under SK I–VI updates and ORCA tension; we do **not** convert $\Delta\chi^2$ into a naive Gaussian sigma claim):

| Dataset | $\Delta\chi^2_{\rm IO-NO}$ | NO ($m_1=0$) bf / $3\sigma$ [meV] | NO funnel $[m_1^{\rm lo}, m_1^{\rm hi}]$ bf / $3\sigma$ [meV] | IO ($m_3=0$) bf / $3\sigma$ [meV] | $\sum m_\nu$ min NO / IO (bf) [meV] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **ATM-tables** | $14.2$ | $[1.4435,\,3.6832]$ / $[1.1755,\,3.9536]$ | $[2.2445,\,6.3286]$ / $[1.7618,\,7.2061]$ | $[18.7283,\,48.4171]$ / $[16.7420,\,48.9900]$ | $58.691$ / $99.351$ |
| **ATM-IC23** | $5.0$ | $[1.4413,\,3.6876]$ / $[1.1727,\,3.9591]$ | $[2.2414,\,6.3391]$ / $[1.7578,\,7.2224]$ | $[18.8107,\,48.6234]$ / $[16.8404,\,49.1755]$ | $58.772$ / $99.773$ |

Note that both NO ($3\sigma$ lower bound $58.13\,\mathrm{meV}$) and IO ($3\sigma$ lower bound $97.91\,\mathrm{meV}$) remain compatible with DESI DR2 $w_0w_a\mathrm{CDM}$ ($\sum m_\nu < 0.163\,\mathrm{eV}$, 95%), while IO lies above the DESI DR2 $\Lambda\mathrm{CDM}$ bound ($< 0.0642\,\mathrm{eV}$, 95%).

### 3.3 Exact $0\nu\beta\beta$ blind-spot impossibility theorem

From $m_\nu = U\operatorname{diag}(m_1, m_2, m_3) U^\top$ and unitarity of $U$ (verified symbolically in 2×2 and numerically to $4.94\times 10^{-16}$ in 3×3 C++17):
$$\sum_{\alpha,\beta}|m_{\alpha\beta}|^2 = \sum_i m_i^2, \qquad |m_{ee}|^2 + |m_{e\mu}|^2 + |m_{e\tau}|^2 = \sum_i |U_{ei}|^2 m_i^2,$$
$$|m_{\mu\mu}|^2 + 2|m_{\mu\tau}|^2 + |m_{\tau\tau}|^2 = \sum_i (1 - 2|U_{ei}|^2) m_i^2 + |m_{ee}|^2.$$
Thus, even at exact cancellation $m_{ee} = 0$ (e.g., at the midpoint $m_1 = 4.2865\,\mathrm{meV}$ of the NuFIT 7.0 `ATM-tables` NO funnel):
- Electron-row norm $= 9.8264\,\mathrm{meV} \implies \max(|m_{e\mu}|, |m_{e\tau}|) \ge 6.9483\,\mathrm{meV}$.
- $(\mu,\tau)$-block norm $= 49.4216\,\mathrm{meV} \implies \max(|m_{\mu\mu}|, |m_{\mu\tau}|, |m_{\tau\tau}|) \ge 24.7108\,\mathrm{meV}$.
- Frobenius lower bound: $\max_{(\alpha,\beta)\ne (e,e)}|m_{\alpha\beta}| \ge 18.1508\,\mathrm{meV}$.

### 3.4 KamLAND-Zen Table 2, LEGEND-200, and multi-isotope ratio audit

Using $(T_{1/2}^{0\nu})^{-1} = G_{0\nu} g_A^4 |M^{0\nu}|^2 (m_{\beta\beta}/m_e)^2$:
- **KamLAND-Zen (`arXiv:2406.11438v2`, PRL 135, 262501 (2025)):** $T_{1/2}^{0\nu} > 3.8\times 10^{26}\,\mathrm{yr}$ (90% C.L.), $G_{0\nu}(^{136}\mathrm{Xe}) = 14.54\times 10^{-15}\,\mathrm{yr}^{-1}$, $g_A \simeq 1.27$ gives $M^{0\nu}\langle m_{\beta\beta}\rangle = 134.78\,\mathrm{meV}$, reproducing all 16 Table 2 phenomenological entries ($M^{0\nu} \in [1.11, 4.77]$, $28.4\text{–}122\,\mathrm{meV}$) within max relative deviation **$0.675\%$**; the Table 2 median product ($135.43\,\mathrm{meV}$) implies effective $g_A = 1.26697$.
- **LEGEND-200 (`arXiv:2505.10440v4`, 61.0 kg yr):** $T_{1/2}^{0\nu} > 1.9\times 10^{26}\,\mathrm{yr}$ (90% C.L., sensitivity $2.8\times 10^{26}\,\mathrm{yr}$), $M^{0\nu} \in [2.35, 6.34]$ with Kotila–Iachello $G_{0\nu}(^{76}\mathrm{Ge}) = 2.363\times 10^{-15}\,\mathrm{yr}^{-1}$ and $g_A = 1.27$ yields $[74.58,\,201.20]\,\mathrm{meV}$ (matching published $75\text{–}200\,\mathrm{meV}$). Importantly, secondary summaries frequently omit LEGEND-200's *ab-initio* + short-range + Bayesian uncertainty limit of **$m_{\beta\beta} < 320\,\mathrm{meV}$**.
- **Light-exchange half-life ratio:** Exact monotone endpoints yield $R(^{136}\mathrm{Xe}/^{76}\mathrm{Ge}) \in [0.03945,\,5.3019]$ (a 134× span purely from phenomenological NME spread), precluding model-independent discrimination from half-life ratios alone until *ab-initio* NME uncertainties contract.

---

## 4. Theorem 4 — Thermal Leptogenesis, Sphaleron Linear Algebra, Davidson–Ibarra Proof, and Certified `acb.integral` Bounds

Implemented in `scripts/prove_theorem_4.py` $\to$ `data/results_t4.json`.

### 4.1 Exact sphaleron $B/(B-L)$ linear systems: SM vs. 2HDM vs. MSSM

Solving the exact chemical-potential equilibrium system (up/down/lepton Yukawas, EW sphaleron $3\mu_Q + \mu_L = 0$, hypercharge neutrality) over $\mathbb{Q}$ in SymPy yields:
$$\frac{B}{B-L} = \frac{8 N_g + 4 n_H}{22 N_g + 13 n_H} = \begin{cases} 28/79 \approx 0.35443 & \text{SM }(N_g=3,\,n_H=1), \\ 8/23 \approx 0.34783 & \text{non-SUSY 2HDM }(N_g=3,\,n_H=2). \end{cases}$$
**Exact MSSM subtlety caught:** In the symmetric-phase MSSM with 1 pair $(H_u, H_d)$, every chiral superfield carries equal statistical weight $1_{\rm Weyl} + 2_{\rm scalar} = 3$. With equilibrated gauginos ($\mu_{\tilde{g}} = 0$) and $\mu$-term ($\mu_{H_u} + \mu_{H_d} = 0$), the factor of $3$ cancels uniformly from $Y = 0$, yielding **$28/79$** rather than the widely quoted 2HDM value **$8/23$** (`hep-ph/0202239` Eq. (8)) — a $1.9\%$ shift.

### 4.2 SM vs. MSSM loop functions and elementary Davidson–Ibarra proof

In terms of $u = x^{-1} = M_1^2 / M_j^2 \to 0^+$, SymPy verifies:
$$f_{\rm SM}(x) = \sqrt{x}\left[\frac{1}{1-x}+1-(1+x)\ln\frac{1+x}{x}\right] = \frac{1}{\sqrt{u}}\left(-\frac{3}{2}u - \frac{5}{6}u^2 - \frac{13}{12}u^3 + \mathcal{O}(u^4)\right),$$
$$f_{\rm MSSM}(x) = \sqrt{x}\left[\frac{2}{1-x}-\ln\frac{1+x}{x}\right] = \frac{1}{\sqrt{u}}\left(-3u - \frac{3}{2}u^2 - \frac{7}{3}u^3 + \mathcal{O}(u^4)\right),$$
confirming the exact factor-of-2 ratio between MSSM ($|\varepsilon_1| \le \frac{3 M_1(m_3-m_1)}{8\pi\langle H_u^0\rangle^2}$) and SM ($|\varepsilon_1| \le \frac{3 M_1(m_3-m_1)}{16\pi v_{\rm EW}^2} = \frac{3 M_1(m_3-m_1)}{8\pi v^2}$).

Using Casas–Ibarra orthogonality $\sum_j R_{1j}^2 = 1$ with $R_{1j} = a_j + i b_j$ ($\sum_j a_j b_j = 0$) and the strictly increasing function $g(m) = m - m_1 m_3 / m$ ($g'(m) = 1 + m_1 m_3/m^2 > 0$, $g(m_1)=-(m_3-m_1)$, $g(m_3)=+(m_3-m_1)$):
$$\left|\frac{\sum_j m_j^2 \operatorname{Im}(R_{1j}^2)}{\sum_j m_j |R_{1j}|^2}\right| = \left|\frac{\sum_j (m_j^2 - m_1 m_3)(2 a_j b_j)}{\sum_j m_j(a_j^2 + b_j^2)}\right| \le m_3 - m_1.$$
This holds for **all** $0 < m_1 \le m_2 \le m_3$ (including quasi-degenerate spectra), and SymPy confirms tightness on $R_{11}=\cos(\tfrac{\pi}{4}+iy_r), R_{13}=\sin(\tfrac{\pi}{4}+iy_r)$ as $y_r \to \infty$.

### 4.3 Certified `flint.acb.integral` (`analytic=True`) results and $M_1$ bounds

All 10 integrals in `results_t4.json` pass `analytic=True` and `imag_encloses_zero=True` at 80-dps working precision with rigorous analytic tails:
- $I_{\rm FD} = \int_0^\infty \frac{x^2}{e^x+1}\,dx = \frac{3}{2}\zeta(3) = 1.8030853547\dots$ (overlapping exact value with relative error upper bound $1.005\times 10^{-48}$; C++17 GL check agrees to $10^{-12}$).
- Equilibrium abundances: $Y_N^{\rm eq}(0) = \frac{135\zeta(3)}{4\pi^4 g_*} = 3.9015\times 10^{-3}$ (SM, $g_*=106.75$) and $1.8207\times 10^{-3}$ (MSSM, $g_*=228.75$).
- Equilibrium neutrino mass: $m_* = \frac{16\pi^{5/2}\sqrt{g_*}v_{\rm EW}^2}{3\sqrt{5}M_{\rm Pl}^{\rm full}} = 1.0703\,\mathrm{meV}$.
- Modified Bessel functions $K_1(z), K_2(z)$ at $z=1,2,5$ rigorously match the branch-cut square-root phase-space integral $\int_1^\infty u^2\sqrt{u^2-1}\,e^{-zu}\,du = \frac{K_1(z)}{z} + \frac{3K_2(z)}{z^2}$ (via $u=1+s^2$ forwarding `analytic=analytic` into `.sqrt(analytic=analytic)`).
- **SM thermal lower bounds** ($Y_B \in [8.6, 8.8]\times 10^{-11}$, $c_{\rm sph}=28/79$, hierarchical $M_1\ll M_{2,3}$, unflavored, $\kappa=1$): $M_1 \ge 6.383\times 10^8\,\mathrm{GeV}$ at $m_1 = 0$ ($\sum m_\nu = 58.7\,\mathrm{meV}$; illustrative $\kappa=0.02$ gives $3.192\times 10^{10}\,\mathrm{GeV}$), rising to $7.785\times 10^8\,\mathrm{GeV}$ at $m_1 = 10\,\mathrm{meV}$ ($\sum = 74.3\,\mathrm{meV}$) and $2.701\times 10^9\,\mathrm{GeV}$ at $m_1 = 0.1\,\mathrm{eV}$ ($\sum = 312.2\,\mathrm{meV}$). With sneutrinos, MSSM ($\kappa=1$, $C=8/23$ benchmark) yields $M_1 \ge 3.485\times 10^8\,\mathrm{GeV}$, matching `hep-ph/0202239` ($>10^8\,\mathrm{GeV}$). Note that **Dirac leptogenesis (neutrinogenesis)** can also generate the BAU without violating $L$, so baryogenesis alone does not logically force Majorana nature.

---

## 5. Theorem 5 — Illustration of `arXiv:2610.28744v1` (Superseding Retracted `arXiv:2606.17132v3`) and Proved HNL Decay Angular Asymmetry

Implemented in `scripts/prove_theorem_5.py` $\to$ `data/results_t5.json`.

### 5.1 Retraction note on `arXiv:2606.17132v3` and illustration of the `arXiv:2610.28744v1` argument (not a proof or certified audit)

PC-145's problem card cites `arXiv:2606.17132` (*Are neutrinos Majorana? Fixed-target and high-energy astrophysical searches decide*, Barenboim, Bustamante, Liu, v1: 15 Jun 2026). Direct reading of the live version **`arXiv:2606.17132v3` (10 Nov 2026)** reveals a *Notice to readers (November 2026)* stating that *"the signature it proposed for the Majorana nature of neutrinos does not arise"* and *"even with the correct $\delta m$, the proposed signature does not exist,"* redirecting to **`arXiv:2610.28744v1` (20 Oct 2026)** (*The renormalization-group running of neutrino mixing is undetectable*).

**Honest scope note:** Unlike Theorems 1–4 and Section 5.2 below, **Section 5.1 is an illustration of the argument in `arXiv:2610.28744v1` Sec. IV.2/IV.5, not a first-principles 1-loop Feynman-diagram proof or a certified audit.** The SymPy check in `illustrate_onshell_mixing_cancellation()` assumes the compensating self-energy logarithm structure $\delta\theta_{\rm self}(\mu; p^2=m_i^2) = -\beta_\theta\ln(\mu/M) + F_{\rm os}$ (rather than deriving it from explicit SM/HNL loop diagrams), illustrating that adding it to $\theta_{\overline{\rm MS}}(\mu) = \theta_0 + \beta_\theta\ln(\mu/M)$ yields $\partial_\mu\theta_{\rm phys} = \partial_Q\theta_{\rm phys} = 0$, whereas setting $\mu = Q$ and dropping $\delta\theta_{\rm self}$ produces the term $\beta_\theta\ln(Q/m_1)$.

Similarly, the 80-dps `flint.acb.integral` (`analytic=True`) evaluation of $B_0^{\rm fin}(p^2; M_N^2, M_h^2, \mu) = -\int_0^1 \ln(\Delta/\mu^2)\,dx$ with $M_h = 125.2\,\mathrm{GeV}$, $M_N = 10\,\mathrm{GeV}$, $m_\nu = 5\times 10^{-11}\,\mathrm{GeV}$ verifies the **logarithm-shift identity** $B_0^{\rm fin}(p^2,\mu) - \ln(\mu^2/M_h^2) = B_0^{\rm fin}(p^2,M_h)$ and the $\mathcal{O}(m_\nu^2/M_h^2)$ insensitivity between $p^2 = m_\nu^2$ and $p^2 = 0$:
- $\mu = 125.2\,\mathrm{GeV}$: $B_0^{\rm fin} = 0.9675464414$, $-\ln(\mu^2/M_h^2) = 0$, sum $= 0.9675464414$.
- $\mu = 1\,\mathrm{TeV}$: $B_0^{\rm fin} = 5.1232320820$, $-\ln(\mu^2/M_h^2) = -4.1556856406$, sum $= 0.9675464414$.
- $\mu = 1\,\mathrm{PeV}$: $B_0^{\rm fin} = 18.9387426400$, $-\ln(\mu^2/M_h^2) = -17.9711961986$, sum $= 0.9675464414$.
- Maximum numerical drift across 4 orders of magnitude in $\mu$: **$1.549\times 10^{-51}$** (closed form at $p^2=0$: $0.967546441413031$; $|B_0(m_\nu^2) - B_0(0)| \le 7.604\times 10^{-26}$).

### 5.2 Exact HNL rest-frame decay angular asymmetry (Dirac vs. Majorana)

For a polarized HNL $N(p,s)$ decaying via massless $V-A$ two-body mode $N \to \pi^+ \ell^-$ (or $\bar{N} \to \pi^- \ell^+$), 4×4 Weyl-basis Dirac traces (with explicit spin-projector verification on rest-frame $u_\uparrow$ and $v_\uparrow = C\bar{u}_\uparrow^\top$) yield:
$$\frac{1}{\Gamma_0}\frac{d\Gamma(N\to\pi^+\ell^-)}{d\cos\theta} = \frac{1}{2}(1 - P\cos\theta), \qquad \frac{1}{\Gamma_0}\frac{d\Gamma(\bar{N}\to\pi^-\ell^+)}{d\cos\theta} = \frac{1}{2}(1 + P\cos\theta).$$
Thus a Dirac HNL carries $\alpha_D = -1$ ($A_{\rm FB}^D = -P/2$) and $\bar{N}$ carries $\alpha_D = +1$, whereas a self-conjugate Majorana HNL summed over charge-conjugate (or self-conjugate neutral-current, e.g. $\pi^0\nu$) final states yields $\alpha_M = 0$ and $A_{\rm FB}^M = 0$ identically. (In three-body SMNEFT decays at FASER/FASER2, `arXiv:2508.00170` extends this asymmetry to spatial distributions $X(e^+), X(e^-), X(e^+-e^-)$ with operator-dependent $|\alpha_D|$ and 74–100% forward meson flux systematics.)

---

## 6. Honest Limitations & Open Problem Status

1. **Unresolved core physics:** Neither the UV mechanism generating neutrino masses nor the Dirac/Majorana nature is established. Closing the remaining space requires ton-scale $0\nu\beta\beta$ experiments (nEXO, LEGEND-1000, CUPID, KamLAND2-Zen), tighter *ab-initio* nuclear matrix elements (including short-range contact operators), direct kinematic mass measurements (KATRIN final sensitivity $<0.3\,\mathrm{eV}$, Project 8), resolved cosmological systematics ($\Lambda\mathrm{CDM}$ vs. $w_0w_a\mathrm{CDM}$), and/or HNL/cLFV/collider searches.
2. **NuFIT 7.0 mass ordering:** $\Delta\chi^2_{\rm IO-NO}$ ranges from $2.1$ (no atm) to $5.0$ (ATM-IC23) to $14.2$ (ATM-tables), and `arXiv:2612.27390` explicitly warns of SK I–VI updates ($\sim -2$ units) and ORCA tensions. JUNO `arXiv:2609.37895v2` (207.2d, 8,294 IBD) alone + LBL gives one-sided $\ge 2.1\sigma$ (Bayes factor $10.18$).
3. **Model-dependent benchmarks and illustrations:** $\kappa = 0.02$ in Theorem 4, $\Lambda = 1\,\mathrm{TeV}$ Bell et al. naturalness bounds in Section 2.3, unflavored hierarchical leptogenesis, and Section 5.1's illustration of the on-shell cancellation argument in `arXiv:2610.28744v1` (not a 1-loop Feynman-diagram proof or certified audit) are explicitly separated from unconditional proved theorems.
