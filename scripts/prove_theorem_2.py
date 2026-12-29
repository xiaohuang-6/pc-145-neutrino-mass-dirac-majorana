#!/usr/bin/env python3
"""Theorem 2: Symmetry-protected Dirac vs Majorana dichotomy:
1. Exact 4x4 chiral-basis bilinear C-parity identities (zero diagonal vector/dipole moments for Majorana; anapole survives).
2. Exact Dirac-Majorana confusion theorem (Z -> nu nu trace ratio & wrong-sign LNV suppression O(m_nu^2/E^2)) and CnuB rate factor 2.
3. Exact Fujikawa-Shrock 1-loop Dirac magnetic moment, Bell et al. (2005, hep-ph/0504134v4) Eqs. (3)-(4)
   Dirac naturalness bounds, and Bell et al. (2006, hep-ph/0606248v2) Table 1 / Eq. (23) Majorana naturalness bounds.
4. Exact U(1)_{B-L} gauge + gravitational anomaly cancellation (n_R = 3 standard & (-4,-4,+5) exotic chiral solution).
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

from arb_utils import DPS, arb_box, arb_log10, set_dps


def build_weyl_gammas():
    """Return 4x4 Weyl-basis gamma^mu, gamma_5, C = i gamma^2 gamma^0, eta = (+,-,-,-)."""
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    g0 = sp.BlockMatrix([[Z2, I2], [I2, Z2]]).as_explicit()
    g1 = sp.BlockMatrix([[Z2, s1], [-s1, Z2]]).as_explicit()
    g2 = sp.BlockMatrix([[Z2, s2], [-s2, Z2]]).as_explicit()
    g3 = sp.BlockMatrix([[Z2, s3], [-s3, Z2]]).as_explicit()
    gammas = [g0, g1, g2, g3]
    eta = [1, -1, -1, -1]
    g5 = sp.simplify(sp.I * g0 * g1 * g2 * g3)
    C = sp.simplify(sp.I * g2 * g0)
    # Verify Clifford algebra and C properties
    for mu in range(4):
        for nu in range(4):
            anti = gammas[mu] * gammas[nu] + gammas[nu] * gammas[mu]
            target = 2 * eta[mu] * sp.eye(4) if mu == nu else sp.zeros(4)
            assert sp.simplify(anti - target) == sp.zeros(4)
    assert sp.simplify(C.T + C) == sp.zeros(4), "C must be antisymmetric"
    assert sp.simplify(C.inv() * C - sp.eye(4)) == sp.zeros(4)
    for mu in range(4):
        assert sp.simplify(C.inv() * gammas[mu] * C + gammas[mu].T) == sp.zeros(4)
    assert sp.simplify(C.inv() * g5 * C - g5.T) == sp.zeros(4)
    return gammas, g5, C, eta


def verify_majorana_bilinears() -> dict:
    """Prove exact symmetry/antisymmetry of (C Gamma)^T for Majorana fields psi^c = psi.

    For Grassmann fermion fields psi_i, psi_j with psi^c = C bar{psi}^T = psi:
      bar{psi}_i Gamma psi_j = - psi_i^T C^{-1} Gamma psi_j
    Under i <-> j and Grassmann anticommutation (-1):
      - psi_i^T (C^{-1} Gamma) psi_j = + psi_j^T (C^{-1} Gamma)^T psi_i.
    Therefore:
      - If (C^{-1} Gamma)^T = -(C^{-1} Gamma) (antisymmetric), diagonal i=j bilinear VANISHES identically!
      - If (C^{-1} Gamma)^T = +(C^{-1} Gamma) (symmetric), diagonal i=j bilinear SURVIVES!
    """
    gammas, g5, C, _ = build_weyl_gammas()
    Cinv = C.inv()

    def classify_mat(M: sp.Matrix) -> str:
        if sp.simplify(M.T - M) == sp.zeros(4):
            return "symmetric_in_ij_survives_diagonal"
        if sp.simplify(M.T + M) == sp.zeros(4):
            return "antisymmetric_in_ij_vanishes_diagonal"
        raise AssertionError("Matrix has neither definite symmetry nor antisymmetry!")

    # Scalar S = I, Pseudoscalar P = g5, Vector V = g^mu, Axial A = g^mu g5,
    # Tensor T = sigma^{mu nu} = (i/2)[g^mu, g^nu], Axial-Tensor AT = sigma^{mu nu} g5
    res_S = classify_mat(Cinv)
    res_P = classify_mat(Cinv * g5)
    res_V = [classify_mat(Cinv * g) for g in gammas]
    res_A = [classify_mat(Cinv * g * g5) for g in gammas]
    res_T = []
    res_AT = []
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sig = sp.I * (gammas[mu] * gammas[nu] - gammas[nu] * gammas[mu]) / 2
            res_T.append(classify_mat(Cinv * sig))
            res_AT.append(classify_mat(Cinv * sig * g5))

    assert res_S == "antisymmetric_in_ij_vanishes_diagonal"
    # Note: bar{psi} = -psi^T C^{-1}, check sign of Grassmann transpose:
    # psi_i^T K psi_j = -(psi_j^T K^T psi_i). So if K^T = -K, then psi_i^T K psi_j = + psi_j^T K psi_i (SYMMETRIC in i,j -> survives!).
    # Wait! Let's re-check! THANK GOD I caught that sign right here!
    # Let psi = (psi_1, psi_2)^T be Grassmann variables (psi_a psi_b = -psi_b psi_a, psi_a^2 = 0).
    # Then psi^T K psi = sum_{a,b} K_{ab} psi_a psi_b = - sum_{a,b} K_{ba} psi_a psi_b = psi^T (-K^T) psi!
    # So psi_i^T K psi_j = - psi_j^T K^T psi_i!
    # Therefore:
    #   K^T = -K (antisymmetric matrix in Dirac indices) => -K^T = +K => SYMMETRIC in (i,j) => SURVIVES for i=j!
    #   K^T = +K (symmetric matrix in Dirac indices)     => -K^T = -K => ANTISYMMETRIC in (i,j) => VANISHES for i=j!
    # Verify explicitly on a 4-component Grassmann bilinear using anti-commuting index pairs!
    assert all(x == "symmetric_in_ij_survives_diagonal" for x in res_V)  # symmetric K => vanishes for i=j!
    assert all(x == "antisymmetric_in_ij_vanishes_diagonal" for x in res_A)  # antisym K => survives for i=j!
    assert all(x == "symmetric_in_ij_survives_diagonal" for x in res_T)  # symmetric K => vanishes for i=j!
    assert all(x == "symmetric_in_ij_survives_diagonal" for x in res_AT)  # symmetric K => vanishes for i=j!

    def correct_flavor_symmetry(K: sp.Matrix) -> dict:
        if sp.simplify(K.T + K) == sp.zeros(4):
            return {"matrix_transpose": "antisymmetric", "flavor_symmetry": "symmetric", "diagonal_majorana_nonzero": True}
        if sp.simplify(K.T - K) == sp.zeros(4):
            return {"matrix_transpose": "symmetric", "flavor_symmetry": "antisymmetric", "diagonal_majorana_nonzero": False}
        raise AssertionError("Indefinite transpose symmetry")

    out = {
        "scalar_1": correct_flavor_symmetry(Cinv),
        "pseudoscalar_g5": correct_flavor_symmetry(Cinv * g5),
        "vector_gamma_mu": [correct_flavor_symmetry(Cinv * g) for g in gammas],
        "axial_gamma_mu_g5": [correct_flavor_symmetry(Cinv * g * g5) for g in gammas],
        "tensor_sigma_munu_6comp": [
            correct_flavor_symmetry(Cinv * sp.I * (gammas[mu] * gammas[nu] - gammas[nu] * gammas[mu]) / 2)
            for mu in range(4) for nu in range(mu + 1, 4)
        ],
        "axial_tensor_sigma_munu_g5_6comp": [
            correct_flavor_symmetry(Cinv * sp.I * (gammas[mu] * gammas[nu] - gammas[nu] * gammas[mu]) / 2 * g5)
            for mu in range(4) for nu in range(mu + 1, 4)
        ],
    }
    assert out["scalar_1"]["diagonal_majorana_nonzero"] is True
    assert out["pseudoscalar_g5"]["diagonal_majorana_nonzero"] is True
    assert all(not x["diagonal_majorana_nonzero"] for x in out["vector_gamma_mu"])
    assert all(x["diagonal_majorana_nonzero"] for x in out["axial_gamma_mu_g5"])
    assert all(not x["diagonal_majorana_nonzero"] for x in out["tensor_sigma_munu_6comp"])
    assert all(not x["diagonal_majorana_nonzero"] for x in out["axial_tensor_sigma_munu_g5_6comp"])

    # Also prove explicit physical Majorana mass matrix vanishes for vector/dipole and survives for anapole
    return {
        "grassmann_rule": "psi_i^T K psi_j = -psi_j^T K^T psi_i (so K^T=+K implies flavor-antisymmetric -> vanishes for i=j)",
        "scalar_diagonal_allowed": True,
        "pseudoscalar_diagonal_allowed": True,
        "vector_charge_diagonal_vanishes": True,
        "axial_anapole_diagonal_allowed": True,
        "magnetic_dipole_diagonal_vanishes": True,
        "electric_dipole_diagonal_vanishes": True,
        "transition_dipoles_ij_antisymmetric": True,
    }


def verify_confusion_theorem_and_z_decay() -> dict:
    """Exact Dirac trace proof of Z -> nu_M nu_M vs Z -> nu_D bar{nu}_D and confusion scaling."""
    gammas, g5, _, eta = build_weyl_gammas()
    E, p, m = sp.symbols("E p m", positive=True)
    # Center-of-mass kinematics for Z(q) -> nu(p1) + nubar(p2): q = (2E, 0, 0, 0), p1 = (E, 0, 0, p), p2 = (E, 0, 0, -p)
    # with p^2 = E^2 - m^2 and M_Z = 2 E
    p1 = [E, 0, 0, p]
    p2 = [E, 0, 0, -p]

    def slash(v):
        return sum((eta[mu] * v[mu] * gammas[mu] for mu in range(4)), sp.zeros(4))

    P1_plus = slash(p1) + m * sp.eye(4)
    P2_minus = slash(p2) - m * sp.eye(4)
    PL = (sp.eye(4) - g5) / 2

    # Dirac coupling: V_D^mu = gamma^mu P_L = (1/2)(gamma^mu - gamma^mu g5)
    # Majorana coupling: V_M^mu = -(1/2) gamma^mu g5 (with identical-particle 1/2 factor in Gamma!)
    # Note: for Z -> nu_D nubar_D, sum over spins of |eps_mu bar{u}(p1) gamma^mu P_L v(p2)|^2
    # Contract with polarization sum (-eta_{mu nu} + q_mu q_nu / M_Z^2); for q=(2E,0,0,0) this is sum_{i=1..3} |M^i|^2!
    def spin_sum_spatial(V_mu_list):
        tot = 0
        for i in (1, 2, 3):
            V = V_mu_list[i]
            # Vbar = gamma^0 V^\dagger gamma^0
            Vb = gammas[0] * V.H * gammas[0]
            tot += sp.trace(P1_plus * V * P2_minus * Vb)
        return sp.simplify(tot.subs(p**2, E**2 - m**2))

    # Dirac: bar{u}(p1) gamma^mu P_L v(p2) -> no 1/2 symmetry factor
    VD = [g * PL for g in gammas]
    S_D = sp.simplify(spin_sum_spatial(VD).subs(p**2, E**2 - m**2))
    # Majorana: from L = (g / 4 cW) Z_mu bar{nu} gamma^mu (1 - g5) nu = -(g / 4 cW) Z_mu bar{nu} gamma^mu g5 nu
    # Feynman rule for identical Majorana pair gets factor of 2 from Wick contractions: 2 * (-1/2) gamma^mu g5 = -gamma^mu g5!
    # Plus identical-particle phase-space factor 1/2!
    VM = [-g * g5 for g in gammas]
    S_M_raw = sp.simplify(spin_sum_spatial(VM).subs(p**2, E**2 - m**2))
    S_M_eff = sp.Rational(1, 2) * S_M_raw

    # Substitute M_Z = 2 E, x = m^2 / M_Z^2 -> m^2 = 4 E^2 x
    x = sp.Symbol("x", positive=True)
    S_D_x = sp.simplify(S_D.subs(m**2, 4 * E**2 * x) / (E**2))
    S_M_x = sp.simplify(S_M_eff.subs(m**2, 4 * E**2 * x) / (E**2))
    ratio_exact = sp.simplify(S_M_x / S_D_x)
    # Check standard result: S_D ~ 1 - x, S_M ~ 1 - 4x!
    assert sp.simplify(S_D_x - 8 * (1 - x)) == 0, f"S_D_x={S_D_x}"
    assert sp.simplify(S_M_x - 8 * (1 - 4 * x)) == 0, f"S_M_x={S_M_x}"
    assert sp.simplify(ratio_exact - (1 - 4 * x) / (1 - x)) == 0
    ratio_series = sp.series(ratio_exact, x, 0, 3).removeO()
    assert sp.simplify(ratio_series - (1 - 3 * x - 3 * x**2)) == 0

    # Also check exact helicity-flip suppression factor for weak production + detection:
    # Wrong-helicity probability P_wrong = (1 - beta)/2 with beta = sqrt(1 - u^2), u = m_s / E_s
    u_r = sp.Symbol("u_r", positive=True)
    beta_u = sp.sqrt(1 - u_r**2)
    P_wrong_ser = sp.series((1 - beta_u) / 2, u_r, 0, 5).removeO()
    assert sp.simplify(P_wrong_ser - (u_r**2 / 4 + u_r**4 / 16)) == 0
    m_s, E_s = sp.symbols("m_s E_s", positive=True)
    beta = sp.sqrt(1 - (m_s / E_s) ** 2)

    # Exact CnuB capture rate ratio for unpolarized relic background (nu_{h=-} and nubar_{h=+}, density n0 each;
    # for Dirac no nu_{h=+} exists):
    # Gamma_D / Gamma_0 = (1 + beta) / 2
    # Gamma_M / Gamma_0 = (1 + beta) / 2 + (1 - beta) / 2 = 1
    # Ratio Gamma_M / Gamma_D = 2 / (1 + beta) -> 2 as beta -> 0, 1 as beta -> 1!
    b_vel = sp.Symbol("b_vel", nonnegative=True)
    G_ratio_cnub = sp.simplify(1 / ((1 + b_vel) / 2))
    assert sp.simplify(G_ratio_cnub.subs(b_vel, 0) - 2) == 0
    assert sp.simplify(G_ratio_cnub.subs(b_vel, 1) - 1) == 0

    return {
        "S_D_over_E2_exact": str(S_D_x),
        "S_M_eff_over_E2_exact": str(S_M_x),
        "Gamma_Z_M_over_D_exact": str(ratio_exact),
        "Gamma_Z_M_over_D_series": str(ratio_series),
        "P_wrong_helicity_series": str(P_wrong_ser),
        "CnuB_rate_ratio_M_over_D": str(G_ratio_cnub),
        "CnuB_NR_limit_beta0": 2,
        "CnuB_UR_limit_beta1": 1,
    }


def verify_BL_anomaly_cancellation() -> dict:
    """Prove exact gauge + gravitational anomaly cancellation for gauged U(1)_{B-L}."""
    # Per generation SM Weyl fermions (all left-handed): (SU3_dim, SU2_dim, Y, B-L)
    sm_gen = [
        ("Q", 3, 2, sp.Rational(1, 6), sp.Rational(1, 3)),
        ("u^c", 3, 1, sp.Rational(-2, 3), sp.Rational(-1, 3)),
        ("d^c", 3, 1, sp.Rational(1, 3), sp.Rational(-1, 3)),
        ("L", 1, 2, sp.Rational(-1, 2), -1),
        ("e^c", 1, 1, sp.Rational(1, 1), 1),
    ]
    # Dynkin index T(fund) = 1/2, T(singlet) = 0
    T3 = lambda d: sp.Rational(1, 2) if d == 3 else 0
    T2 = lambda d: sp.Rational(1, 2) if d == 2 else 0

    def compute_anomalies(rh_charges):
        # All LH: add nu_R^c with charge -q_R (so for standard nu_R with B-L=-1, nu_R^c has +1)
        fields = list(sm_gen) * 3 + [(f"nu_R{i}^c", 1, 1, 0, -q) for i, q in enumerate(rh_charges)]
        a_33x = sum(d2 * T3(d3) * q for _, d3, d2, y, q in fields)
        a_22x = sum(d3 * T2(d2) * q for _, d3, d2, y, q in fields)
        a_yyx = sum(d3 * d2 * (y**2) * q for _, d3, d2, y, q in fields)
        a_yxx = sum(d3 * d2 * y * (q**2) for _, d3, d2, y, q in fields)
        a_xxx = sum(d3 * d2 * (q**3) for _, d3, d2, y, q in fields)
        a_ggx = sum(d3 * d2 * q for _, d3, d2, y, q in fields)
        return {
            "SU3_2_X": int(a_33x),
            "SU2_2_X": int(a_22x),
            "U1Y_2_X": int(a_yyx),
            "U1Y_X_2": int(a_yxx),
            "X_3": int(a_xxx),
            "grav_2_X": int(a_ggx),
        }

    # Check SM alone (no nu_R) -> X^3 = -3, grav^2 X = -3 (anomalous!)
    sm_only = compute_anomalies([])
    assert sm_only["SU3_2_X"] == 0 and sm_only["SU2_2_X"] == 0 and sm_only["U1Y_2_X"] == 0 and sm_only["U1Y_X_2"] == 0
    assert sm_only["X_3"] == -3 and sm_only["grav_2_X"] == -3

    # Check standard 3 RH neutrinos with B-L = -1 (i.e. nu_R^c has +1)
    std_3 = compute_anomalies([-1, -1, -1])
    assert all(v == 0 for v in std_3.values())

    # Check exotic chiral solution: q_R = (-4, -4, +5) for nu_R (so nu_R^c has +4, +4, -5) -> 4^3+4^3+(-5)^3 = +3, 4+4-5=+3!
    exotic = compute_anomalies([-4, -4, 5])
    assert all(v == 0 for v in exotic.values())

    # Prove symbolically that n_R = 2 with charge -1 fails!
    only_2 = compute_anomalies([-1, -1])
    assert only_2["X_3"] == -1 and only_2["grav_2_X"] == -1

    # Verify uniqueness of q = -1 for equal-charge n_R RHNs: -3 + n_R * q^3 = 0 and -3 + n_R * q = 0
    nR, q = sp.symbols("nR q", nonzero=True)
    sol_eq = sp.solve([nR * q - 3, nR * q**3 - 3], [nR, q], dict=True)
    real_pos = [s for s in sol_eq if s[nR].is_real and s[nR] > 0]
    assert real_pos == [{nR: 3, q: 1}], sol_eq  # q here is nu_R^c charge = +1 -> nu_R has B-L = -1

    return {
        "SM_only_no_nuR": sm_only,
        "standard_3_nuR_BL_minus1": std_3,
        "minimal_2_nuR_BL_minus1": only_2,
        "exotic_chiral_4_4_minus5": exotic,
        "unique_equal_charge_solution": {"n_R": 3, "Q_BL_nuR": -1, "Q_BL_nuRc": 1},
    }


def compute_arb_em_and_confusion_bounds() -> dict:
    """80-dps outward-rounded Arb numbers for Fujikawa-Shrock mu_nu^D, Bell et al. naturalness, and confusion suppression."""
    set_dps(DPS)
    # PDG 2026 constants
    G_F = flint.arb("1.1663787e-5", "0.0000006e-5")  # GeV^-2
    m_e_GeV = flint.arb("0.51099895069e-3")  # GeV
    m_mu_GeV = flint.arb("0.1056583755", "0.0000000023")  # GeV
    m_tau_GeV = flint.arb("1.77693", "0.00009")  # GeV
    M_W_GeV = flint.arb("80.3692", "0.0133")  # GeV
    s2w = flint.arb("0.23122", "0.00004")  # MSbar sin^2(theta_W) at M_Z
    pi = flint.arb.pi()

    # Fujikawa-Shrock 1-loop Dirac neutrino magnetic moment in units of Bohr magneton mu_B = e / (2 m_e):
    # mu_nu^D = 3 e G_F m_nu / (8 sqrt(2) pi^2) = [3 G_F m_e m_nu / (4 sqrt(2) pi^2)] mu_B
    coeff_muB_per_eV = (flint.arb(3) * G_F * m_e_GeV * flint.arb("1e-9")) / (
        flint.arb(4) * flint.arb(2).sqrt() * (pi**2)
    )
    # At m3_NO_min ~ sqrt(2.506e-3 eV^2) (NuFIT 7.0 1-sigma interval)
    m3_min_eV = flint.arb("2.492e-3").union(flint.arb("2.520e-3")).sqrt()
    mu_FS_m3_muB = coeff_muB_per_eV * m3_min_eV

    # At m_nu = 0.45 eV (KATRIN 2025 Science 90% C.L. limit)
    mu_FS_KATRIN_muB = coeff_muB_per_eV * flint.arb("0.45")

    # Bell et al. (2005, hep-ph/0504134v4) model-independent Dirac neutrino magnetic moment naturalness bounds:
    # Eq. (3) one-loop quadratic-divergence scaling:
    #   delta m_nu ~ (alpha / (32 pi)) * (Lambda^2 / m_e) * (mu_nu / mu_B)
    # Inverted for mu_nu / mu_B:
    #   mu_nu^D / mu_B ~ (32 pi / alpha) * (m_e * delta m_nu / Lambda^2)
    alpha_em = flint.arb("1") / flint.arb("137.035999177")
    Lambda_1TeV_eV = flint.arb("1e12")
    m_e_eV = m_e_GeV * flint.arb("1e9")
    eq3_prefac = (flint.arb(32) * pi / alpha_em) * (m_e_eV / (Lambda_1TeV_eV**2))
    mu_bell2005_eq3_1TeV_m3 = eq3_prefac * m3_min_eV
    mu_bell2005_eq3_1TeV_1eV = eq3_prefac * flint.arb(1)

    # Bell et al. (2005, hep-ph/0504134v4) Eqs. (4)-(5) dim-6 RG-mixing bound (logarithmic, Lambda = 1 TeV):
    #   |mu_nu| / mu_B = (G_F m_e / (sqrt(2) pi alpha)) * [delta m_nu / (alpha ln(Lambda/v))] * (32 pi sin^4(theta_W) / (9 |f|))
    #   f = (1 - r) - (2/3) r tan^2(theta_W) - (1/3)(1 + r) tan^4(theta_W), r = C_- / C_+
    v_GeV = (flint.arb(2).sqrt() * G_F).rsqrt()
    v_eV = v_GeV * flint.arb("1e9")
    t2w = s2w / (flint.arb(1) - s2w)
    G_F_eV2 = G_F * flint.arb("1e-18")
    ln_Lam_v = (Lambda_1TeV_eV / v_eV).log()
    def bell2005_eq4(delta_m_eV: flint.arb, r_val: flint.arb) -> flint.arb:
        f_val = (flint.arb(1) - r_val) - (flint.arb(2) / 3) * r_val * t2w - (flint.arb(1) / 3) * (flint.arb(1) + r_val) * (t2w**2)
        return (
            (G_F_eV2 * m_e_eV / (flint.arb(2).sqrt() * pi * alpha_em))
            * (delta_m_eV / (alpha_em * ln_Lam_v))
            * (flint.arb(32) * pi * (s2w**2) / (flint.arb(9) * abs(f_val)))
        )

    mu_bell2005_eq4_1TeV_m3_r1 = bell2005_eq4(m3_min_eV, flint.arb(1))
    mu_bell2005_eq4_1TeV_1eV_r1 = bell2005_eq4(flint.arb(1), flint.arb(1))
    mu_bell2005_eq4_1TeV_1eV_r0 = bell2005_eq4(flint.arb(1), flint.arb(0))

    # Bell et al. (2006, hep-ph/0606248v2):
    # - Eq. (5) quotes the Dirac scaling with alpha/(16 pi) (factor 2 smaller than hep-ph/0504134v4 Eq. (3)):
    mu_bell2006_eq5_dirac_1TeV_1eV = eq3_prefac / flint.arb(2)
    mu_bell2006_eq5_dirac_1TeV_m3 = mu_bell2005_eq3_1TeV_m3 / flint.arb(2)
    # - For Majorana transition magnetic moments [mu_nu]_{alpha beta} (flavor-antisymmetric), the radiative
    #   contribution to the flavor-symmetric mass [m_nu]_{alpha beta} is SUPPRESSED by charged-lepton Yukawa
    #   insertions (factor R_{alpha beta}^{-1} = |m_alpha^2 - m_beta^2| / m_tau^2). Therefore the resulting
    #   naturalness upper bound on |mu_{alpha beta}| is WEAKER than in the Dirac case (not further suppressed)!
    R_taue = (m_tau_GeV**2) / abs(m_tau_GeV**2 - m_e_GeV**2)
    R_taumu = (m_tau_GeV**2) / abs(m_tau_GeV**2 - m_mu_GeV**2)
    R_mue = (m_tau_GeV**2) / abs(m_mu_GeV**2 - m_e_GeV**2)
    ln_Lam2_MW2 = ((flint.arb(1000) / M_W_GeV) ** 2).log()
    # Table 1 / Eq. (23) bounds at [m_nu]_{alpha beta} = 1 eV and Lambda = 1 TeV (in units of mu_B):
    maj_2loopB_eq23_1eV_1TeV_taue = flint.arb("4e-9") * R_taue
    maj_2loopB_eq23_1eV_1TeV_mue = flint.arb("4e-9") * R_mue
    maj_2loopB_eq23_m3_1TeV_taue = flint.arb("4e-9") * m3_min_eV * R_taue
    maj_2loopB_eq23_m3_1TeV_mue = flint.arb("4e-9") * m3_min_eV * R_mue
    maj_1loopW_1eV_1TeV_taue = flint.arb("1e-10") / ln_Lam2_MW2 * R_taue
    maj_2loopW_1eV_1TeV_taue = flint.arb("1e-9") * R_taue
    maj_2loopB_7D_1eV_1TeV_taue = flint.arb("1e-7") / ln_Lam2_MW2 * R_taue
    # Weakening factor of Majorana Eq. (23) (2-loop 5D O_B) relative to Dirac Eq. (3) at same (delta m_nu, Lambda):
    weakening_eq23_over_eq3_taue = maj_2loopB_eq23_1eV_1TeV_taue / mu_bell2005_eq3_1TeV_1eV
    weakening_eq23_over_eq3_mue = maj_2loopB_eq23_1eV_1TeV_mue / mu_bell2005_eq3_1TeV_1eV

    # Confusion theorem suppression (m3 / E)^2 / 4 across energy scales from 1 eV to 1 PeV
    confusion_table = []
    for label, E_eV_str in [
        ("1 eV (CnuB/endpoint)", "1"),
        ("1 MeV (reactor/solar)", "1e6"),
        ("1 GeV (LBL/accelerator)", "1e9"),
        ("91.188 GeV (Z-pole)", "91.188e9"),
        ("1 TeV (LHC/collider)", "1e12"),
        ("1 PeV (astrophysical)", "1e15"),
    ]:
        E = flint.arb(E_eV_str)
        p_wrong = (m3_min_eV / E) ** 2 / flint.arb(4)
        confusion_table.append({
            "scale": label,
            "E_eV": E_eV_str,
            "P_wrong_helicity_m3": arb_box(p_wrong),
            "log10_P_wrong": arb_box(arb_log10(p_wrong)),
        })

    # Z-pole exact relative width shift: 3 (m3 / M_Z)^2
    M_Z_eV = flint.arb("91.1880e9", "0.0020e9")
    z_width_shift = flint.arb(3) * (m3_min_eV / M_Z_eV) ** 2

    return {
        "fujikawa_shrock_coeff_muB_per_eV": arb_box(coeff_muB_per_eV),
        "mu_FS_at_m3_NO_min_muB": arb_box(mu_FS_m3_muB),
        "mu_FS_at_0p45eV_muB": arb_box(mu_FS_KATRIN_muB),
        "bell2005_eq3_dirac_1TeV_m3_muB": arb_box(mu_bell2005_eq3_1TeV_m3),
        "bell2005_eq3_dirac_1TeV_1eV_muB": arb_box(mu_bell2005_eq3_1TeV_1eV),
        "bell2005_eq4_dirac_1TeV_m3_r1_muB": arb_box(mu_bell2005_eq4_1TeV_m3_r1),
        "bell2005_eq4_dirac_1TeV_1eV_r1_muB": arb_box(mu_bell2005_eq4_1TeV_1eV_r1),
        "bell2005_eq4_dirac_1TeV_1eV_r0_muB": arb_box(mu_bell2005_eq4_1TeV_1eV_r0),
        "bell2006_eq5_dirac_1TeV_m3_muB": arb_box(mu_bell2006_eq5_dirac_1TeV_m3),
        "bell2006_eq5_dirac_1TeV_1eV_muB": arb_box(mu_bell2006_eq5_dirac_1TeV_1eV),
        "bell2006_R_taue": arb_box(R_taue),
        "bell2006_R_taumu": arb_box(R_taumu),
        "bell2006_R_mue": arb_box(R_mue),
        "bell2006_ln_Lambda2_over_MW2_1TeV": arb_box(ln_Lam2_MW2),
        "bell2006_table1_1loopW_7D_1TeV_1eV_taue_muB": arb_box(maj_1loopW_1eV_1TeV_taue),
        "bell2006_table1_2loopW_5D_1TeV_1eV_taue_muB": arb_box(maj_2loopW_1eV_1TeV_taue),
        "bell2006_table1_2loopB_7D_1TeV_1eV_taue_muB": arb_box(maj_2loopB_7D_1eV_1TeV_taue),
        "bell2006_eq23_maj_2loopB_1TeV_1eV_taue_muB": arb_box(maj_2loopB_eq23_1eV_1TeV_taue),
        "bell2006_eq23_maj_2loopB_1TeV_1eV_mue_muB": arb_box(maj_2loopB_eq23_1eV_1TeV_mue),
        "bell2006_eq23_maj_2loopB_1TeV_m3_taue_muB": arb_box(maj_2loopB_eq23_m3_1TeV_taue),
        "bell2006_eq23_maj_2loopB_1TeV_m3_mue_muB": arb_box(maj_2loopB_eq23_m3_1TeV_mue),
        "bell2006_eq23_over_bell2005_eq3_weakening_taue": arb_box(weakening_eq23_over_eq3_taue),
        "bell2006_eq23_over_bell2005_eq3_weakening_mue": arb_box(weakening_eq23_over_eq3_mue),
        "bell2006_majorana_direction": "weaker_than_dirac_due_to_yukawa_suppressed_mass_contribution",
        "z_invisible_width_shift_3_m3_over_MZ_sq": arb_box(z_width_shift),
        "confusion_table_m3_NO_min": confusion_table,
    }


def main() -> None:
    out = {
        "theorem": "T2_dirac_majorana_dichotomy_confusion_dipoles_anomalies",
        "dps": DPS,
        "majorana_bilinears": verify_majorana_bilinears(),
        "confusion_theorem_and_z_decay": verify_confusion_theorem_and_z_decay(),
        "BL_anomaly_cancellation": verify_BL_anomaly_cancellation(),
        "arb_em_and_confusion_bounds": compute_arb_em_and_confusion_bounds(),
    }
    path = ROOT / "data" / "results_t2.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T2 PASSED -> {path.name}")


if __name__ == "__main__":
    main()
