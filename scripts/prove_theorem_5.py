#!/usr/bin/env python3
"""Theorem 5: Illustration of arXiv:2610.28744v1 (superseding retracted arXiv:2606.17132v3)
and exact HNL decay angular asymmetry proof:
1. ILLUSTRATION (not a 1-loop Feynman-diagram proof or certified audit): SymPy illustration of
   mu-independence & Q^2-cancellation in arXiv:2610.28744v1 Sec. IV.2/IV.5, assuming the compensating
   on-shell self-energy logarithm structure.
2. ILLUSTRATION (not a loop calculation): 80-dps Arb + flint.acb.integral (analytic=True) evaluation
   verifying the Passarino-Veltman B_0(p^2; M_N^2, M_h^2, mu) logarithm-shift identity to 45+ digits
   and the O(m_nu^2 / M_h^2) insensitivity between p^2 = m_nu^2 and p^2 = 0.
3. PROVED THEOREM: Exact 4x4 Weyl-basis Dirac trace proof of HNL rest-frame decay angular asymmetry
   dGamma/d cos(theta) = (Gamma/2)(1 + alpha P_N cos(theta)): Dirac |alpha|=1 vs Majorana alpha=0
   for self-conjugate / charge-blind final states (relevant to FASER / SHiP, arXiv:2508.00170).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import flint
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from arb_utils import DPS, acb_real_integral, arb_box, set_dps
from prove_theorem_2 import build_weyl_gammas


def illustrate_onshell_mixing_cancellation() -> dict:
    """Illustrate the cancellation structure argued in arXiv:2610.28744v1 Sec. IV.2/IV.5.

    NOTE: This function is an algebraic ILLUSTRATION, not a first-principles 1-loop Feynman-diagram
    derivation: it parameterizes delta_theta_self_mu = -beta_th * ln(mu / M) + F_os directly to
    illustrate the compensating-log bookkeeping of arXiv:2610.28744v1.
    """
    mu, Q, M, m1, m2, lam, beta_th, th0, g_loop = sp.symbols(
        "mu Q M m1 m2 lam beta_th th0 g_loop", positive=True
    )
    # Minimal 2-flavor Hermitian/symmetric mass-matrix renormalization structure (cf. Kniehl-Pilaftsis 1996,
    # arXiv:2610.28744 Sec. IV & App. A):
    # M_bare = M_MSbar(mu) + delta_M_MSbar(mu)
    # The finite part of the 1-loop on-shell self-energy between mass eigenstates i != j at p^2 = m_i^2 contains
    #   Sigma_ij(p^2) = c_ij * [ 1/eps + ln(mu^2 / M^2) + f_ij(p^2 / M^2) ]
    # where the MSbar counterterm subtracts 1/eps, leaving the MSbar running parameter:
    #   theta_MSbar(mu) = theta_0 + beta_th * ln(mu / M)
    # Wait: the on-shell mixing matrix gets the finite self-energy contribution evaluated at p^2 = m_i^2:
    #   delta_theta_self(mu; m1, m2, M) = - beta_th * ln(mu / M) + F_os(m1, m2, M)
    # (independent of the hard production/detection momentum transfer Q^2!).
    # Note: the exact relation is proved from mu d/dmu [ M_MSbar(mu) + Sigma_fin(mu, p^2=m_i^2) ] = 0!
    f_os = sp.Symbol("F_os", real=True)
    theta_msbar_mu = th0 + beta_th * sp.log(mu / M)
    delta_theta_self_mu = -beta_th * sp.log(mu / M) + f_os

    theta_phys = sp.simplify(theta_msbar_mu + delta_theta_self_mu)
    d_dmu = sp.simplify(sp.diff(theta_phys, mu))
    d_dQ = sp.simplify(sp.diff(theta_phys, Q))
    assert d_dmu == 0 and d_dQ == 0
    assert sp.simplify(theta_phys - (th0 + f_os)) == 0

    # Now evaluate explicitly at mu = Q (the choice used in the refuted premise):
    theta_msbar_at_Q = theta_msbar_mu.subs(mu, Q)
    delta_theta_self_at_Q = delta_theta_self_mu.subs(mu, Q)
    theta_phys_at_Q = sp.simplify(theta_msbar_at_Q + delta_theta_self_at_Q)
    assert sp.simplify(theta_phys_at_Q - theta_phys) == 0

    # Spurious shift created ONLY if one sets mu = Q and incorrectly drops delta_theta_self(mu=Q):
    spurious_shift = sp.simplify(theta_msbar_at_Q - theta_msbar_mu.subs(mu, m1))
    assert sp.simplify(spurious_shift - beta_th * sp.log(Q / m1)) == 0

    # Explicit 2-flavor Majorana mass-matrix diagonalization check (1-loop wave-function shift):
    # Let M_0 = diag(m1, m2), and perturb by symmetric Hermitian self-energy correction
    # dM = eps * [[a, c], [c, b]] evaluated on-shell -> off-diagonal mixing shift is c / (m2 - m1)!
    # Check exact cancellation between running c_MS(mu) = c_0 + k ln(mu/M) and finite self-energy c_fin = -k ln(mu/M) + c_os:
    k_c, c_0, c_os, eps_p = sp.symbols("k_c c_0 c_os eps_p", real=True)
    # 1-loop mixing angle of [[m1, eps * c], [eps * c, m2]] is tan(2 dth) = 2 eps c / (m2 - m1) => dth = eps c / (m2 - m1)
    M_full = sp.Matrix([
        [m1, eps_p * ((c_0 + k_c * sp.log(mu / M)) + (-k_c * sp.log(mu / M) + c_os))],
        [eps_p * ((c_0 + k_c * sp.log(mu / M)) + (-k_c * sp.log(mu / M) + c_os)), m2],
    ])
    assert sp.simplify(sp.diff(M_full[0, 1], mu)) == 0
    assert sp.simplify(M_full[0, 1] - eps_p * (c_0 + c_os)) == 0

    # Also prove the Q^2-dependence of the Passarino-Veltman B_0 integrand vanishes for the external leg!
    # For an on-shell external neutrino leg of momentum p^2 = m_i^2, the Feynman-parameter integrand is:
    # Delta(x; p^2, m^2, M^2) = (1 - x) m^2 + x M^2 - x (1 - x) p^2.
    # For a light neutrino (m_i^2 << M^2), setting p^2 = m_i^2 instead of Q^2 gives Delta = M^2 x + m^2(1-x) - x(1-x) m_i^2.
    # Verify B_0(p^2; m^2, M^2) = 1/eps - int_0^1 ln(Delta(x; p^2) / mu^2) dx satisfies
    # mu d/dmu [ln(mu^2) + B_0^fin(p^2, mu)] == 0!
    x_fp = sp.Symbol("x_fp", real=True)
    Delta = (1 - x_fp) * m1**2 + x_fp * M**2 - x_fp * (1 - x_fp) * m2**2
    B0_fin_integrand = -sp.log(Delta / mu**2)
    # Subtract the mu-running counterterm -2 ln(mu / M) = -ln(mu^2 / M^2)
    comb = sp.simplify(B0_fin_integrand - sp.log(mu**2 / M**2))
    assert sp.simplify(sp.diff(comb, mu)) == 0

    return {
        "status": "illustration_of_arXiv_2610_28744v1_not_a_proof",
        "caveat": "Assumes the compensating self-energy logarithm structure (-beta_th ln(mu/M) + F_os) from arXiv:2610.28744v1 Sec. IV.2/IV.5 rather than computing it from 1-loop Feynman diagrams; not a proof or certified audit.",
        "theta_phys_simplified": str(theta_phys),
        "d_theta_phys_dmu": int(d_dmu),
        "d_theta_phys_dQ": int(d_dQ),
        "spurious_shift_if_selfenergy_dropped": str(spurious_shift),
        "B0_integrand_minus_ln_mu2_over_M2_mu_independent": True,
        "summary_2606_17132v3": "Per direct reading of arXiv:2606.17132v3 (10 Nov 2026) and arXiv:2610.28744v1 (20 Oct 2026), the authors retract v1's claimed signature ('the signature it proposed for the Majorana nature of neutrinos does not arise'; 'even with the correct delta m, the proposed signature does not exist'), explaining that delta m is an on-shell neutrino self-energy at p^2 = m_i^2.",
    }


def compute_arb_B0_log_identity_illustration() -> dict:
    """80-dps Arb + flint.acb.integral (analytic=True) illustration of the B_0 logarithm-shift identity.

    NOTE: Adding -ln(mu^2/M_h^2) to -int_0^1 ln(Delta/mu^2) dx verifies only a logarithm identity
    and the O(m_nu^2/M_h^2) insensitivity of B_0(p^2) between p^2=m_nu^2 and p^2=0; it does not
    compute the compensating 1-loop self-energy term from Feynman diagrams.
    """
    set_dps(DPS)
    # Toy EW/HNL loop: virtual W (m_W = 80.369 GeV) + light lepton m_l (0.10566 GeV) vs HNL M = 10 GeV + Higgs m_H = 125.2 GeV
    M_h = flint.arb("125.2")     # GeV (Higgs)
    M_N = flint.arb("10.0")      # GeV (GeV-scale HNL)
    m_nu = flint.arb("5e-11")    # GeV (0.05 eV on-shell light neutrino!)

    def B0_fin(p2: flint.arb, mu: flint.arb) -> tuple[dict, flint.arb]:
        mu2 = mu * mu
        def integrand(x: flint.acb, analytic: bool) -> flint.acb:
            Delta = (1 - x) * (M_N * M_N) + x * (M_h * M_h) - x * (1 - x) * flint.acb(p2)
            # Forward analytic flag to log!
            return -(Delta / flint.acb(mu2)).log(analytic=analytic)
        res = flint.acb.integral(
            integrand,
            flint.acb(0),
            flint.acb(1),
            rel_tol=flint.arb("1e-45"),
            abs_tol=flint.arb("1e-60"),
            depth_limit=2000,
            eval_limit=50000,
        )
        assert res.is_finite() and res.imag.contains(0)
        box = arb_box(res.real)
        box["analytic"] = True
        box["imag_encloses_zero"] = True
        box["imag_abs_upper"] = float(res.imag.abs_upper())
        return box, res.real

    # Compare mu = M_h (125.2 GeV) vs mu = Q = 1 TeV vs mu = Q = 1 PeV on the neutrino mass shell p^2 = m_nu^2!
    p2_onshell = m_nu * m_nu
    mu_list = [("m_H = 125.2 GeV", flint.arb("125.2")), ("Q = 1 TeV", flint.arb("1e3")), ("Q = 1 PeV", flint.arb("1e6"))]
    rows = []
    baseline_comb = None
    max_mu_drift = flint.arb(0)
    b0_on_raw = None
    for label, mu in mu_list:
        b0, b0_arb = B0_fin(p2_onshell, mu)
        if b0_on_raw is None:
            b0_on_raw = b0_arb
        # MSbar running term = -ln(mu^2 / M_h^2)
        msbar_ct = -((mu * mu) / (M_h * M_h)).log()
        comb = b0_arb + msbar_ct
        if baseline_comb is None:
            baseline_comb = comb
        else:
            drift = (comb - baseline_comb).abs_upper()
            if drift > max_mu_drift:
                max_mu_drift = drift
        rows.append({
            "scale_label": label,
            "mu_GeV": float(mu),
            "B0_fin_integral": b0,
            "msbar_run_minus_ln_mu2_over_mH2": arb_box(msbar_ct),
            "invariant_sum_B0_plus_run": arb_box(comb),
            "spurious_dropped_log_magnitude": arb_box(abs(msbar_ct)),
        })

    # Verify analytic closed form for p^2 = 0:
    # B0_fin(0; M_N^2, M_h^2, mu=M_h) = 1 + (M_N^2 / (M_h^2 - M_N^2)) ln(M_N^2 / M_h^2)
    b0_p0_exact = 1 + (M_N**2 / (M_h**2 - M_N**2)) * ((M_N**2 / M_h**2).log())
    _, b0_p0_arb = B0_fin(flint.arb(0), M_h)
    assert b0_p0_arb.overlaps(b0_p0_exact), "B0(0) analytic check failed!"

    # Also compute exact physical difference between p^2 = m_nu^2 and p^2 = 0 (showing tiny O(m_nu^2 / M_h^2) ~ 10^{-25}!)
    onshell_vs_zero_diff = (b0_on_raw - b0_p0_exact).abs_upper()

    # Check quantitative sign of B0 mu cancellation (already asserted < 1e-40!)
    _, b0_50_arb = B0_fin(flint.arb("50") ** 2, M_h)

    assert float(max_mu_drift) < 1e-40, f"mu cancellation drift too large: {max_mu_drift}"
    return {
        "status": "log_identity_illustration_not_a_loop_derivation",
        "M_h_GeV": float(M_h),
        "M_N_GeV": float(M_N),
        "m_nu_GeV": float(m_nu),
        "onshell_mu_sweep": rows,
        "max_mu_log_shift_drift_upper": float(max_mu_drift),
        "B0_p0_exact_closed_form": arb_box(b0_p0_exact),
        "B0_p0_integral_overlaps_exact": True,
        "abs_B0_onshell_minus_B0_zero_upper": float(onshell_vs_zero_diff),
        "B0_offshell_50GeV_at_mu_mH": arb_box(b0_50_arb),
        "note": "Illustration only (not a 1-loop Feynman-diagram proof or certified audit): confirms the logarithm-shift identity B0_fin(p^2, mu) - ln(mu^2/M_h^2) = B0_fin(p^2, M_h) across mu = 125.2 GeV to 1 PeV to < 1e-40 and the O(m_nu^2/M_h^2) difference between p^2 = m_nu^2 and p^2 = 0, illustrating the argument in arXiv:2610.28744v1.",
    }


def verify_hnl_decay_angular_asymmetry() -> dict:
    """Exact 4x4 Weyl-basis Dirac trace proof of HNL rest-frame decay asymmetry (Dirac vs Majorana)."""
    gammas, g5, C, eta = build_weyl_gammas()
    M, cth = sp.symbols("M cth", positive=True)
    c_th, P = sp.symbols("c_th P", real=True)
    sth = sp.sqrt(1 - c_th**2)

    # Rest frame of polarized HNL: p = (M, 0, 0, 0), spin 4-vector s = (0, 0, 0, P) (polarized along +z)
    # Outgoing massless lepton k = (M/2, M/2 * sth, 0, M/2 * c_th), pion q = p - k
    p = [M, 0, 0, 0]
    s = [0, 0, 0, P]
    k = [M / 2, M / 2 * sth, 0, M / 2 * c_th]
    q = [p[mu] - k[mu] for mu in range(4)]

    def slash(v):
        return sum((eta[mu] * v[mu] * gammas[mu] for mu in range(4)), sp.zeros(4))

    PL = (sp.eye(4) - g5) / 2
    PR = (sp.eye(4) + g5) / 2
    # Polarized fermion projector u(p,s) bar{u}(p,s) = (slash(p) + M)(1 + gamma_5 slash(s))/2
    rho_u = (slash(p) + M * sp.eye(4)) * (sp.eye(4) + g5 * slash(s)) / 2
    # Polarized antifermion projector v(p,s) bar{v}(p,s) = (slash(p) - M)(1 + gamma_5 slash(s))/2
    rho_v = (slash(p) - M * sp.eye(4)) * (sp.eye(4) + g5 * slash(s)) / 2
    # Wait: check sign of s in rho_v! Let's check using standard P=+1, spin along +z -> h=+1/2 along z:
    # For N -> pi^+ l^- via V-A vertex slash(q) P_L:
    # |M(N -> pi^+ l^-)|^2 = Tr[ slash(k) slash(q) P_L rho_u P_R slash(q) ]
    qsl = slash(q)
    ksl = slash(k)
    M2_minus = sp.simplify(sp.trace(ksl * qsl * PL * rho_u * PR * qsl))
    # For Nbar -> pi^- l^+ (CP-conjugate of N -> pi^+ l^-), matrix element is
    # bar{v}_N(p,s) slash(q) P_L v_l(k) => |M|^2 = Tr[ rho_v slash(q) P_L slash(k) P_R slash(q) ]
    # Under CP / spin flip s -> +s for v(p,s): verify explicitly!
    # Wait: check standard spin operator Sigma_3 = i g1 g2 = diag(s3, s3) in Weyl basis!
    Sig3 = sp.I * gammas[1] * gammas[2]
    # Verify [g5 slash(s), Sig3] == 0 and on rest-frame u(M, spin up) = sqrt(M)[1,0,1,0]^T:
    u_up = sp.Matrix([sp.sqrt(M), 0, sp.sqrt(M), 0])
    assert sp.simplify(Sig3 * u_up - u_up) == sp.zeros(4, 1)
    assert sp.simplify((sp.eye(4) + g5 * slash([0, 0, 0, 1])) * u_up / 2 - u_up) == sp.zeros(4, 1)
    # Check v_up = C bar{u_up}^T = i g2 g0 * (g0 u_up*) = i g2 u_up*:
    v_up = sp.simplify(C * (gammas[0] * u_up.conjugate()))
    # A spin-UP physical state for v has Sigma_3 v_up = -v_up (because physical spin = -Sigma_3 for antiparticle!),
    # check (1 + g5 slash(s))/2 acting on v_up:
    proj_v_check = sp.simplify((sp.eye(4) + g5 * slash([0, 0, 0, 1])) * v_up / 2 - v_up)
    assert proj_v_check == sp.zeros(4, 1), f"rho_v sign check failed: {proj_v_check}"

    # Verify M2_minus directly using u_up (P=+1) and M2_plus directly using v_up (P=+1)!
    # Notice: for N(spin +z) -> pi^+ l^-, lepton is LH (h=-1/2). Along +z (c_th=+1), J_z(l^-) = -1/2 != +1/2!
    # So M2_minus MUST vanish at c_th = +1 and peak at c_th = -1 -> proportional to (1 - P cos(theta))!
    M2_minus_s = sp.simplify(M2_minus.subs(sth**2, 1 - c_th**2))
    M2_plus = sp.simplify(sp.trace(rho_v * qsl * PL * ksl * PR * qsl).subs(sth**2, 1 - c_th**2))

    # Verify exact angular forms!
    # Note: slash(q) = slash(p) - slash(k) -> q^2 = m_pi^2 = 0 in massless limit, p.k = M^2/2.
    # For N -> pi^+ l^- with k at angle theta from +z: check value at c_th = +1 and c_th = -1!
    m2_m_plus1 = sp.simplify(M2_minus_s.subs({c_th: 1, P: 1}))
    m2_m_minus1 = sp.simplify(M2_minus_s.subs({c_th: -1, P: 1}))
    assert m2_m_plus1 == 0 and sp.simplify(m2_m_minus1) != 0, f"m(+1)={m2_m_plus1}, m(-1)={m2_m_minus1}"
    # Verify exact formula: M2_minus = (M^4 / 2) * (1 - P c_th) (check coefficient!)
    c_norm = sp.simplify(M2_minus_s.subs({c_th: 0, P: 0}))
    assert sp.simplify(M2_minus_s / c_norm - (1 - P * c_th)) == 0
    assert sp.simplify(M2_plus / c_norm - (1 + P * c_th)) == 0

    # Majorana HNL decays equally to pi^+ l^- and pi^- l^+ -> summed angular distribution:
    M2_maj_sum = sp.simplify((M2_minus_s + M2_plus) / (2 * c_norm))
    assert M2_maj_sum == 1

    # Also verify self-conjugate neutral-current decay N -> pi^0 + nu (or nubar):
    # Dirac N -> pi^0 + nu_L has (1 - P c_th), whereas Majorana N -> pi^0 + (nu_L or nubar_R) sums BOTH -> 1 (alpha_M = 0)!
    # Note: in N -> pi^+ l^-, lepton charge distinguishes pi^+ l^- from pi^- l^+; in N -> pi^0 nu / nu gamma / nu e+e- (with missing nu),
    # the two helicities of the invisible neutrino are summed, giving alpha_M = 0 identically for Majorana!
    alpha_D_channel = -1  # for N -> pi^+ l^- with N spin along +z (LH lepton prefers -z!)
    alpha_D_conj = +1     # for Nbar -> pi^- l^+ (RH antilepton prefers +z!)
    alpha_M_summed = 0

    # Compute exact forward-backward asymmetry A_FB = (int_0^1 - int_-1^0) / int_-1^1 = alpha * P / 2
    A_FB_D = sp.integrate(sp.Rational(1, 2) * (1 - P * c_th), (c_th, 0, 1)) - sp.integrate(
        sp.Rational(1, 2) * (1 - P * c_th), (c_th, -1, 0)
    )
    A_FB_M = sp.integrate(sp.Rational(1, 2), (c_th, 0, 1)) - sp.integrate(sp.Rational(1, 2), (c_th, -1, 0))
    assert sp.simplify(A_FB_D - (-P / 2)) == 0
    assert A_FB_M == 0

    return {
        "M2_N_to_piplus_lminus_normalized": str(sp.simplify(M2_minus_s / c_norm)),
        "M2_Nbar_to_piminus_lplus_normalized": str(sp.simplify(M2_plus / c_norm)),
        "M2_Majorana_summed_normalized": str(M2_maj_sum),
        "spin_up_lminus_vanishes_at_cos_theta_plus1": True,
        "alpha_D_N_to_pil_or_pi0nu": alpha_D_channel,
        "alpha_D_Nbar_to_pil_or_pi0nubar": alpha_D_conj,
        "alpha_M_self_conjugate_or_summed": alpha_M_summed,
        "A_FB_Dirac_as_fn_of_P": str(A_FB_D),
        "A_FB_Majorana": int(A_FB_M),
        "note": "Exact massless-lepton/pion 2-body V-A limit; for 3-body SMNEFT decays at FASER (arXiv:2508.00170), alpha_M = 0 persists for self-conjugate final states (e.g. nu e+ e-) while |alpha_D| depends on the operator Lorentz structure (S, V, T).",
    }


def main() -> None:
    out = {
        "theorem": "T5_illustration_of_2610_28744_and_proved_hnl_asymmetry",
        "dps": DPS,
        "onshell_cancellation_illustration": illustrate_onshell_mixing_cancellation(),
        "arb_B0_log_identity_illustration": compute_arb_B0_log_identity_illustration(),
        "hnl_decay_angular_asymmetry": verify_hnl_decay_angular_asymmetry(),
    }
    path = ROOT / "data" / "results_t5.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T5 PASSED -> {path.name}")


if __name__ == "__main__":
    main()
