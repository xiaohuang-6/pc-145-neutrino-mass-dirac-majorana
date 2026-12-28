# PC-145: Origin of Neutrino Mass and Dirac or Majorana Nature

**Status:** Honest **partial result** on open problem [`PC-145`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-145) (`PC-000145`, *Origin of neutrino mass and Dirac or Majorana nature*). Neither the microscopic origin of neutrino masses nor the Dirac versus Majorana character of light neutrinos has been experimentally established as of December 2026.

## Summary of Certified Results

This repository provides five machine-checked mathematical, effective-field-theory, and phenomenological analyses (`SymPy 1.14.0`, 80-dps outward-rounded `python-flint 0.9.0` Arb/ACB enclosures with `analytic` flag forwarding), an independent zero-warning ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), a dynamic primary-source audit of 17 references (zero hardcoded verdict booleans), and a 28-test adversarial tamper suite:

| Module | Script / Output | Key Certified Results |
| :--- | :--- | :--- |
| **Theorem 1** | `scripts/prove_theorem_1.py` / `data/results_t1.json` | Uniqueness & flavor symmetry of dim-5 Weinberg operator $\mathcal{O}_5$ ($\mathcal{O}_3/\mathcal{O}_1 = 1$, $\mathcal{O}_{\rm trip}/\mathcal{O}_1 = -2$, $\Delta(B-L)=-2$); unique Ma (1998) tree-level Type-I/II/III mediators; exact Schur complement & dim-6 non-unitarity decoupling ($\eta = \frac{m_D^2}{2M^2} - \frac{11 m_D^4}{8M^4} + \frac{69 m_D^6}{16M^6}$); Casas–Ibarra orthogonality; $n_R=2$ rank-2 theorem; Jacobian-verified parameter counts (`Dirac 3 = 7`, `Majorana 3 = 9`, `Type-I (3, n_R) = 4, 11, 18`); inverse/linear seesaw Schur complements; 80-dps scale map ($y_{\nu,3}^{\rm Dirac} = 2.875\times 10^{-13}$, $\Lambda_W^{(c=1)} = 1.211\times 10^{15}\,\mathrm{GeV}$, $v^2/M_{\rm Pl} = 2.489\times 10^{-5}\,\mathrm{eV}$). |
| **Theorem 2** | `scripts/prove_theorem_2.py` / `data/results_t2.json` | Exact 4×4 Weyl-basis Grassmann proof (Majorana diagonal vector charge, magnetic dipole, and electric dipole vanish identically; axial/anapole survives); exact $Z\to\nu\bar\nu$ width ratio $(1-4x)/(1-x) = 1 - 3x - 3x^2$ ($\Delta\Gamma/\Gamma = 9.041\times 10^{-25}$ at $m_3$); confusion-theorem helicity-flip scaling $P_{\rm wrong} = (m/E)^2/4 + \dots$; $\mathrm{C}\nu\mathrm{B}$ NR ratio $2/(1+\beta)\to 2$; Fujikawa–Shrock $\mu_\nu^D = 3.2026\times 10^{-19}\,(m_\nu/\mathrm{eV})\,\mu_B$; exact $U(1)_{B-L}$ anomaly cancellation (`SM = -3`, `n_R=2 = -1`, `std 3 = 0`, exotic `(-4,-4,+5) = 0`). |
| **Theorem 3** | `scripts/prove_theorem_3.py` / `data/results_t3.json` | Quantitative Schechter–Valle 4-loop audit exposing the `arXiv:1105.0901` v1/JHEP ($9.4\times 10^{-25}\,\mathrm{eV}$) typo vs v3 Eq. (78) ($5.0\times 10^{-28}\,\mathrm{eV}$, gap $10^{25.23}$ below $\sqrt{\Delta m^2_{21}}$); certified **NuFIT 7.0 (Dec 2026)** $m_{\beta\beta}$ polygon (`ATM-tables` and `ATM-IC23`); exact $0\nu\beta\beta$ blind-spot impossibility ($\|m_{\mu\tau}\|_F \ge 49.42\,\mathrm{meV}$ even at exact $m_{ee}=0$); 16-row KamLAND-Zen Table 2 check (implied $g_A = 1.267$, max dev $0.675\%$); LEGEND-200 check ($74.58\text{–}201.20\,\mathrm{meV}$ phenom vs $320\,\mathrm{meV}$ *ab-initio* Bayesian); $R({}^{136}\mathrm{Xe}/{}^{76}\mathrm{Ge}) \in [0.03945,\,5.3019]$ (134× NME spread). |
| **Theorem 4** | `scripts/prove_theorem_4.py` / `data/results_t4.json` | Exact chemical-potential linear algebra: SM $c_{\rm sph}=28/79$, non-SUSY 2HDM $8/23$, and exact symmetric-phase MSSM with 1 pair $(H_u,H_d)$ + equilibrated gauginos & $\mu$-term $= 28/79$ (noting the $1.9\%$ difference vs `hep-ph/0202239` Eq. (8)'s $8/23$); exact SM vs MSSM loop functions (leading factor 2); elementary proof of Davidson–Ibarra for all $m_1\le m_2\le m_3$ (attained at $x_r=\pi/4, y_r\to\infty$); `acb.integral` (`analytic=True`) certified $I_{\rm FD}$, $K_1, K_2$, branch-cut phase-space identity, $Y_N^{\rm eq}(\mathrm{SM})=3.9015\times 10^{-3}$, $m_*=1.0703\,\mathrm{meV}$, thermal $M_1 \ge 6.383\times 10^8\,\mathrm{GeV}$ (SM, $m_1=0, \kappa=1$) cross-referenced to DESI DR2. |
| **Theorem 5** | `scripts/prove_theorem_5.py` / `data/results_t5.json` | Direct audit of **PC-145-listed source `arXiv:2606.17132v3` (10 Nov 2026)**, which retracts v1's claimed Majorana signature and points to **`arXiv:2610.28744v1` (20 Oct 2026)**: exact SymPy proof of $\mu$- and $Q^2$-independence of on-shell mixing; 80-dps `acb.integral` Passarino–Veltman $B_0(p^2;M_N^2,M_h^2)$ invariance from $\mu=125.2\,\mathrm{GeV}$ to $1\,\mathrm{PeV}$ (`drift <= 1.55e-51` vs spurious dropped log `17.97`); exact 4×4 Weyl-basis HNL decay angular asymmetry ($\alpha_D = \pm 1, A_{\rm FB}^D = -P/2$ vs $\alpha_M = 0, A_{\rm FB}^M = 0$). |
| **Audit** | `scripts/audit_literature.py` / `data/audit_report.json` | 7 `checked_by_calculation` (all consistent within explicit tolerances) + 10 `manual_reading_only` primary sources. Zero hardcoded verdict booleans. |
| **Cross-check** | `scripts/crosscheck.cpp` | Independent zero-dependency ISO C++17 (cyclic Jacobi 6×6 eigensolver, 32-pt composite Gauss–Legendre quadrature, complex 3×3 PMNS matrix norms). |

## Verification

Run the complete deterministic verification suite (refuses `python3 -O` and `PYTHONOPTIMIZE` with exit code `2`):

```bash
./verify.sh
```

`verify.sh` verifies `manifest.json` SHA-256 digests, compiles and runs `scripts/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, checks every 80-dps Arb enclosure (`mid - rad <= lo <= hi <= mid + rad` in IEEE-754 float64), verifies `analytic=True` and `imag_encloses_zero=True` on every `flint.acb.integral` record, runs 28 adversarial tamper tests (all rejected), enforces `PYC_COUNT=0`, zero path leaks, and balanced Markdown math delimiters.

To regenerate all JSON outputs from scratch:

```bash
for s in prove_theorem_1.py prove_theorem_2.py prove_theorem_3.py prove_theorem_4.py prove_theorem_5.py audit_literature.py; do
  python3 -B "scripts/$s"
done
python3 -B scripts/build_manifest.py
./verify.sh
```

## License

Text and data are licensed under CC BY 4.0. Code in `scripts/` and `verify.sh` is licensed under Apache-2.0. See [LICENSE](LICENSE).
