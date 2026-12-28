# PC-145 Work Log

- **Collision check:** Queried `OpenRSI-Foundation/physics-commons` via GitHub Search API for `"PC-145" label:type:solution` (5 false hits on substring `145` / issue `#145`, zero exact PC-145 solutions) and `"PC-000145" label:type:solution` (0 hits). Also checked `"neutrino mass" "Majorana" label:type:solution` to avoid duplicating `PC-154` / `PC-3383` / `PC-222`.
- **Primary-source retrieval (outside git repo):** Downloaded and read live HTML5 / PDF full texts for:
  - Problem-listed sources: `arXiv:2211.08641v2`, `arXiv:hep-ph/9910357v3`, `arXiv:2606.17132v3` (10 Nov 2026 — **retracted signature**, redirects to `arXiv:2610.28744`), and verified HTTP 200 header for the 35.8 MB 2024 NSAC LRP PDF.
  - Superseding & 2025–2026 sources: `arXiv:2610.28744v1`, **NuFIT 7.0** (`arXiv:2612.27390v1`, `v70.tbl-parameters.pdf`, `v70.tbl-mixing.pdf`, `v70.release-notes.pdf`), **JUNO** (`arXiv:2609.37895v2`), **PDG 2026** (`rpp2026-rev-neutrino-mixing.pdf`), **KamLAND-Zen** (`arXiv:2406.11438v2`, PRL 135, 262501 (2025)), **LEGEND-200** (`arXiv:2505.10440v4`), **KATRIN** (`arXiv:2406.13516v1`, Science 388, 180 (2025)), **DESI DR2** (`arXiv:2503.14744v3`), **Duerr–Lindner–Merle** (`arXiv:1105.0901v3`), **Davidson–Ibarra** (`arXiv:hep-ph/0202239v2`), **Seo** (`arXiv:2501.02682v2`), **FASER/SMNEFT** (`arXiv:2508.00170v1`), and **Antusch–Centelles Chuliá** (`arXiv:2512.16862v1`).
- **Caught primary-source nuances & bugs fixed before final pass:**
  1. `arXiv:2606.17132v3` retracts v1's claimed high-energy Majorana signature and redirects to `arXiv:2610.28744v1` (audited directly in Theorem 5).
  2. `arXiv:1105.0901v3` Eq. (78) footnote corrects the published JHEP 2011 (`v1`) typo $9.4\times 10^{-25}\,\mathrm{eV}$ down to $5\times 10^{-28}\,\mathrm{eV}$ ($\sim 1880\times$ smaller).
  3. `arXiv:2505.10440v4` reports $m_{\beta\beta} < 320\,\mathrm{meV}$ from the *ab-initio* + short-range + Bayesian calculation in addition to the $75\text{–}200\,\mathrm{meV}$ phenomenological range.
  4. `arXiv:2406.11438v2` Table 2 (16 rows) implies effective $g_A = 1.26697$ vs. rounded text $g_A \simeq 1.27$ (max rel dev $0.675\%$).
  5. Exact chemical-potential linear algebra in Theorem 4 proved that symmetric-phase MSSM with 1 pair $(H_u, H_d)$, equal chiral-superfield weight $3$, equilibrated gauginos, and equilibrated $\mu$-term gives $c_{\rm sph} = 28/79$, whereas $8/23$ (`hep-ph/0202239` Eq. (8)) is the non-SUSY 2HDM ($n_H=2$) value ($1.9\%$ shift).
  6. Fixed script bugs caught during Slurm execution: `M` positivity assumption and `eta_ser` comment (`-11/8` not `-7/8`) in `prove_theorem_1.py`; `flint.arb(mid, rad)` replacing non-existent `.add_error(...)` across T1–T4; `sp.zeros(4)` start value in `slash()`, `8*(1-x)` normalization, `u_r` series symbol, `b_vel` substitution, and exotic $B-L$ sign `[-4, -4, 5]` in `prove_theorem_2.py`; `abs(...)` and monotone endpoint bounds (fixing naive interval squaring wrapping around 0) in `prove_theorem_3.py`; `-13/12, -7/3` loop-series coefficients and raw 80-dps ball retention for `I_FD` / `K_1` / `K_2` / `ps` in `prove_theorem_4.py`; `sp.zeros(4, 1)` column vector check, `abs(...)`, and raw 80-dps ball retention for `B_0` $\mu$-cancellation in `prove_theorem_5.py`.
- **Compute runs (Slurm):**
  - `64087120` (PDF text extraction): cancelled after discovering native arXiv HTML5 full texts (`HTTP 200`).
  - `64087457` (packed onto `64088167`): stopped in T1 (`M` positivity).
  - `64088338`: T1 passed, stopped in T2 (`slash()` sum start).
  - `64088679`: T1–T2 passed, stopped in T3 (`.abs()`).
  - `64088819`: T1–T2 passed, stopped in T3 (interval squaring wrapping around 0).
  - `64088887`: T1–T4 passed, stopped in T5 (float64 cast before `mu`-cancellation diff).
  - `64089039`: T1–T5, audit (`7/7 + 10`), and `DOUBLE_RUN_BYTE_IDENTICAL=TRUE` all passed; `check_all.py` caught float64 cast in T4 `I_FD_rel_err_upper` (`1.021e-16` vs `< 1e-40`).
  - `64089201`: **ALL GATES PASSED** (`T1`–`T5`, `AUDIT 7/7 + 10`, `DOUBLE_RUN_BYTE_IDENTICAL=TRUE`, `202` outward-rounded 80-dps Arb boxes, `13` `acb.integral` `analytic=True` logs with `I_FD` rel err `1.005e-48` and `B_0` $\mu$-cancellation drift `1.549e-51`, `cpp17_crosscheck=PASSED`, `28/28` tamper tests rejected, `PYC_COUNT=0`, `LEAK_HITS=0`, `RC_PYTHONOPTIMIZE_1=2`, `RC_PYTHON_O=2`).
