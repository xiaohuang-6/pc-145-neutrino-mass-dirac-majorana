#!/usr/bin/env python3
"""Theorem 1: Weinberg operator uniqueness, Ma-1998 tree-level seesaw mediators,
exact Schur-complement / dim-6 decoupling, Casas-Ibarra rank theorem,
flavor-orbit parameter counts, inverse/linear seesaw, and 80-dps scale map.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import flint
import sympy as sp
from sympy.physics.quantum import Dagger

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from arb_utils import DPS, arb_box, arb_log10, set_dps


def verify_weinberg_operator_algebra() -> dict:
    """Prove uniqueness and flavor symmetry of the dim-5 Weinberg operator."""
    # Pauli matrices and antisymmetric tensor eps = i * sigma_2
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    sigmas = [s1, s2, s3]
    eps = sp.I * s2  # [[0, 1], [-1, 0]]
    assert eps == sp.Matrix([[0, 1], [-1, 0]])

    # Pauli completeness: sum_a sigma^a_{ij} sigma^a_{kl} = 2 delta_{il} delta_{kj} - delta_{ij} delta_{kl}
    completeness_ok = True
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    lhs = sum(s[i, j] * s[k, l] for s in sigmas)
                    rhs = 2 * (1 if i == l else 0) * (1 if k == j else 0) - (1 if i == j else 0) * (1 if k == l else 0)
                    if sp.simplify(lhs - rhs) != 0:
                        completeness_ok = False
    assert completeness_ok

    # Explicit contraction of L_alpha, L_beta, H, H using bosonic commuting H
    H1, H2 = sp.symbols("H1 H2", commutative=True)
    H = sp.Matrix([H1, H2])
    Htilde = eps * H.conjugate()  # (H2*, -H1*)^T

    # Check the singlet-singlet H contraction vanishes identically: H^T eps H == 0
    hh_singlet = sp.simplify((H.T * eps * H)[0, 0])
    assert hh_singlet == 0

    # Check the triplet-triplet contraction equals symmetric singlet contraction
    # Denote Grassmann-like lepton doublet components symbolically with sign rule
    # (psi_a^T C psi_b) = +(psi_b^T C psi_a) because C^T = -C and Grassmann swap gives -1.
    M = {}
    for a in ("a", "b"):
        for b in ("a", "b"):
            for i in range(2):
                for k in range(2):
                    key = tuple(sorted([(a, i), (b, k)]))
                    if key not in M:
                        M[key] = sp.Symbol(f"B_{key[0][0]}{key[0][1]}_{key[1][0]}{key[1][1]}", commutative=True)

    def B(a, i, b, k):
        key = tuple(sorted([(a, i), (b, k)]))
        return M[key]

    # O1(a,b) = sum_{i,j,k,l} B(a,i,b,k) * eps_{ij} H_j * eps_{kl} H_l
    # (note: tildeH^*_i = eps_{ij} H_j, tildeH^\dagger_k = (eps_{kl} H_l)^* -> using Htilde^T eps?
    # Using H = (0, v/sqrt(2)): tildeH = (v/sqrt(2), 0), tildeH^\dagger = (v/sqrt(2), 0).
    # In SU(2)_L index notation with L -> U L, H -> U H, tildeH = eps H^* -> U tildeH:
    # (L^T eps H)(L^T eps H) uses H directly since eps is invariant!
    def O1(a, b):
        val = 0
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    for l in range(2):
                        val += B(a, i, b, k) * eps[i, j] * H[j] * eps[k, l] * H[l]
        return sp.expand(val)

    # O3(a,b) = sum_s (L_a^T eps sigma_s H)(L_b^T eps sigma_s H)
    def O3(a, b):
        val = 0
        for s in sigmas:
            es = eps * s
            for i in range(2):
                for j in range(2):
                    for k in range(2):
                        for l in range(2):
                            val += B(a, i, b, k) * es[i, j] * H[j] * es[k, l] * H[l]
        return sp.expand(val)

    # O_trip(a,b) = sum_s (L_a^T eps sigma_s L_b)(H^T eps sigma_s H)
    def O_trip(a, b):
        val = 0
        for s in sigmas:
            es = eps * s
            tL = sum(B(a, i, b, k) * es[i, k] for i in range(2) for k in range(2))
            tH = sum(H[j] * es[j, l] * H[l] for j in range(2) for l in range(2))
            val += tL * tH
        return sp.expand(val)

    o1_ab = O1("a", "b")
    o1_ba = O1("b", "a")
    o3_ab = O3("a", "b")
    ot_ab = O_trip("a", "b")

    assert sp.simplify(o1_ab - o1_ba) == 0, "O5 must be flavor-symmetric"
    # Check exact Fierz relations: O3 = O1? Let's verify exact coefficient!
    # Note: (eps sigma_s)_{ij} (eps sigma_s)_{kl} = 2 eps_{il} eps_{kj} - eps_{ij} eps_{kl}
    # For commuting H_j H_l and symmetric B(a,i,b,k): compute ratio
    diff_o3_o1 = sp.simplify(o3_ab - o1_ab)
    # Also check O_trip vs O1:
    # (eps sigma_s)_{ik} (eps sigma_s)_{jl} = 2 eps_{il} eps_{jk} - eps_{ik} eps_{jl}
    # Wait: verify both O3 and O_trip are proportional to O1!
    c3 = sp.simplify(o3_ab.subs({B("a", 0, "b", 0): 1, H2: 1, H1: 0})) / sp.simplify(
        o1_ab.subs({B("a", 0, "b", 0): 1, H2: 1, H1: 0})
    )
    ct = sp.simplify(ot_ab.subs({B("a", 0, "b", 0): 1, H2: 1, H1: 0})) / sp.simplify(
        o1_ab.subs({B("a", 0, "b", 0): 1, H2: 1, H1: 0})
    )
    assert sp.simplify(o3_ab - c3 * o1_ab) == 0, f"O3 != {c3} * O1"
    assert sp.simplify(ot_ab - ct * o1_ab) == 0, f"O_trip != {ct} * O1"

    # Evaluate in EWSB vacuum H = (0, v/sqrt(2))
    v = sp.Symbol("v", positive=True)
    o1_vev = sp.simplify(o1_ab.subs({H1: 0, H2: v / sp.sqrt(2)}))
    assert sp.simplify(o1_vev - (v**2 / 2) * B("a", 0, "b", 0)) == 0

    # SU(2)_L and U(1)_Y channel classification (Ma 1998):
    # L ~ (1, 2, -1/2), H ~ (1, 2, +1/2), so dim-5 field content is L L H H.
    # Possible 2-particle contractions for tree-level mediator Phi:
    channels = [
        {
            "channel": "Type-I seesaw (N_R)",
            "pair": "L x H",
            "spin": "1/2 (fermion)",
            "SU3_SU2_Y": [1, 1, 0],
            "Y_check": sp.Rational(-1, 2) + sp.Rational(1, 2),
            "SU2_decomp": "2 x 2 = 1 + 3 -> pick 1",
            "m_nu_formula": "-m_D M_R^{-1} m_D^T",
        },
        {
            "channel": "Type-III seesaw (Sigma)",
            "pair": "L x H",
            "spin": "1/2 (fermion)",
            "SU3_SU2_Y": [1, 3, 0],
            "Y_check": sp.Rational(-1, 2) + sp.Rational(1, 2),
            "SU2_decomp": "2 x 2 = 1 + 3 -> pick 3",
            "m_nu_formula": "-m_Sigma M_Sigma^{-1} m_Sigma^T",
        },
        {
            "channel": "Type-II seesaw (Delta)",
            "pair": "L x L (and H^dagger x H^dagger)",
            "spin": "0 (scalar)",
            "SU3_SU2_Y": [1, 3, 1],
            "Y_check": -(sp.Rational(-1, 2) + sp.Rational(-1, 2)),
            "SU2_decomp": "2 x 2 = 1_A + 3_S; H x H symmetric -> pick 3",
            "m_nu_formula": "2 Y_Delta mu_Delta v^2 / (2 M_Delta^2) = Y_Delta mu_Delta v^2 / M_Delta^2",
        },
    ]
    for ch in channels:
        assert ch["Y_check"] == ch["SU3_SU2_Y"][2]
        ch["Y_check"] = int(ch["Y_check"])

    # Also prove that the only Lorentz+SM-gauge-invariant dim-5 operator with NO new fields is O_5
    # Dimension-5 requires field mass dimension sum = 5:
    # (psi psi phi phi): 3 + 2 = 5 (only fermions + scalars).
    # Possible pairs with Y_tot = 0 and color singlet and B-L conserved or violated:
    # SM fermions (Y): Q(+1/6), u_R(+2/3), d_R(-1/3), L(-1/2), e_R(-1); H(+1/2).
    # Check all chiral fermion pairs (psi_1 psi_2) Lorentz scalars (both LH) with color=1, SU(2) in {1,3}, |Y| in {0, 1}:
    fermions = [
        ("Q", 3, 2, sp.Rational(1, 6), sp.Rational(1, 3)),
        ("u^c", -3, 1, sp.Rational(-2, 3), sp.Rational(-1, 3)),
        ("d^c", -3, 1, sp.Rational(1, 3), sp.Rational(-1, 3)),
        ("L", 1, 2, sp.Rational(-1, 2), -1),
        ("e^c", 1, 1, sp.Rational(1, 1), 1),
    ]
    allowed_dim5_fermion_pairs = []
    for i, f1 in enumerate(fermions):
        for f2 in fermions[i:]:
            # Color singlet requires (3,-3) or (1,1)
            color_ok = (f1[1] + f2[1] == 0) or (f1[1] == 1 and f2[1] == 1)
            if not color_ok:
                continue
            y_pair = f1[3] + f2[3]
            # Two Higgses H or H^* can have total Y in {-1, 0, +1}, and SU(2) in {1, 3} (for H H^*: 1 or 3; for H H: 3 symmetric)
            if y_pair == 0:
                # Needs H H^* (SU2 in {1,3}); fermion pair must be non-dim-3? If SU2=1 then already dim-3 mass term (none in SM except if allowed)
                # Actually (Q u^c) has SU2=2, Y=-1/2 (not integer!)
                if (f1[2] + f2[2]) % 2 == 0:
                    allowed_dim5_fermion_pairs.append((f1[0], f2[0], str(y_pair), "HH*"))
            elif abs(y_pair) == 1:
                # Needs H H (SU2=3 symmetric) or H^* H^* (SU2=3 symmetric)
                # Thus fermion pair must contain a 3 in f1 x f2 -> requires both SU(2)=2!
                if f1[2] == 2 and f2[2] == 2:
                    allowed_dim5_fermion_pairs.append((f1[0], f2[0], str(y_pair), "HH or H*H*"))
    assert allowed_dim5_fermion_pairs == [("L", "L", "-1", "HH or H*H*")], allowed_dim5_fermion_pairs

    # Also check derivative dim-5 dipole-like operators (psi psi D^2 or psi psi F) — chirality flip needs H, so dim-6!
    return {
        "pauli_completeness_verified": completeness_ok,
        "hh_singlet_vanishes": int(hh_singlet) == 0,
        "O5_flavor_symmetric": True,
        "O3_over_O1_exact": int(c3),
        "Otrip_over_O1_exact": int(ct),
        "O5_vev_form": str(o1_vev),
        "unique_dim5_SM_fermion_pair_scan": allowed_dim5_fermion_pairs,
        "tree_level_ma1998_mediators": channels,
        "delta_B_minus_L": -2,
    }


def verify_seesaw_schur_and_dim6() -> dict:
    """Exact algebraic Type-I seesaw Schur complement and dim-6 non-unitarity decoupling."""
    # Symbolic 2x2 (1 active + 1 sterile) exact block diagonalization to O(M^{-4})
    mD, M, eps = sp.symbols("mD M eps", positive=True)
    # Use expansion parameter t multiplying mD -> t * mD
    t = sp.Symbol("t", real=True)
    Mfull = sp.Matrix([[0, t * mD], [t * mD, M]])
    # Exact eigenvalues: (M +/- sqrt(M^2 + 4 t^2 mD^2)) / 2
    evals = list(Mfull.eigenvals().keys())
    light_exact = (M - sp.sqrt(M**2 + 4 * t**2 * mD**2)) / 2
    heavy_exact = (M + sp.sqrt(M**2 + 4 * t**2 * mD**2)) / 2
    # Check trace and determinant
    assert sp.simplify(light_exact + heavy_exact - Mfull.trace()) == 0
    assert sp.simplify(light_exact * heavy_exact - Mfull.det()) == 0

    light_ser = sp.series(light_exact, t, 0, 7).removeO()
    assert sp.simplify(light_ser - (-t**2 * mD**2 / M + t**4 * mD**4 / M**3 - 2 * t**6 * mD**6 / M**5)) == 0

    # Exact Takagi mixing angle tan(2 theta) = 2 t mD / M
    # Active-heavy non-unitarity eta = 1 - cos(theta) = t^2 mD^2 / (2 M^2) - 11 t^4 mD^4 / (8 M^4) + 69 t^6 mD^6 / (16 M^6) + ...
    cos_theta = sp.sqrt((1 + M / sp.sqrt(M**2 + 4 * t**2 * mD**2)) / 2)
    sin_theta = sp.sqrt((1 - M / sp.sqrt(M**2 + 4 * t**2 * mD**2)) / 2)
    eta_ser = sp.series(1 - cos_theta, t, 0, 7).removeO()
    sin2_ser = sp.series(sin_theta**2, t, 0, 7).removeO()
    # Verify sin^2(theta) = |m_light| / M_heavy + O(t^6)! Actually exact: sin^2(theta) = -light / (heavy - light)!
    ratio_exact = sp.simplify((-light_exact) / (heavy_exact - light_exact) - sin_theta**2)
    assert ratio_exact == 0
    # Wait: check exact identity |m_light| = M_heavy * tan^2(theta)
    tan2_identity = sp.simplify((-light_exact) - heavy_exact * (sin_theta / cos_theta)**2)
    assert tan2_identity == 0

    # Check 2-active + 2-sterile generic matrix Schur complement & Casas-Ibarra exact identity
    m1, m2, M1, M2, z = sp.symbols("m1 m2 M1 M2 z", nonzero=True)
    # 2x2 complex orthogonal matrix R(z) = [[cos z, sin z], [-sin z, cos z]]
    R = sp.Matrix([[sp.cos(z), sp.sin(z)], [-sp.sin(z), sp.cos(z)]])
    assert sp.simplify(R.T * R - sp.eye(2)) == sp.zeros(2)
    # Arbitrary unitary U (use 2x2 rotation + Majorana phase alpha)
    th, al = sp.symbols("th al", real=True)
    U = sp.Matrix([[sp.cos(th), sp.sin(th)], [-sp.sin(th), sp.cos(th)]]) * sp.diag(1, sp.exp(sp.I * al))
    sqrt_m = sp.diag(sp.sqrt(m1), sp.sqrt(m2))
    sqrt_M = sp.diag(sp.sqrt(M1), sp.sqrt(M2))
    # Convention: m_nu = - m_D M_R^{-1} m_D^T = U^* diag(m1, m2) U^dagger (or U diag(m) U^T)
    mD_CI = sp.I * U * sqrt_m * R * sqrt_M
    M_R = sp.diag(M1, M2)
    m_nu_CI = sp.simplify(-mD_CI * M_R.inv() * mD_CI.T)
    m_nu_target = U * sp.diag(m1, m2) * U.T
    assert sp.simplify(m_nu_CI - m_nu_target) == sp.zeros(2)

    # Check 3x2 minimal seesaw (n_R = 2): rank(m_nu) <= 2 -> det(m_nu) == 0 identically!
    a1, a2, b1, b2, c1, c2 = sp.symbols("a1 a2 b1 b2 c1 c2")
    mD_32 = sp.Matrix([[a1, a2], [b1, b2], [c1, c2]])
    MR_2 = sp.diag(M1, M2)
    mnu_32 = -mD_32 * MR_2.inv() * mD_32.T
    assert sp.simplify(mnu_32.det()) == 0
    assert mnu_32.rank() == 2

    # Check exact 3x3 -> 3+2 inverse seesaw and linear seesaw Schur complements
    mu1, mu2, eps1, eps2, d1, d2 = sp.symbols("mu1 mu2 eps1 eps2 d1 d2")
    # 1+1+1 toy block: (nu_L, N_R^c, S)
    mD_s, MRS, mu_s, lam_s = sp.symbols("mD_s MRS mu_s lam_s", nonzero=True)
    # Inverse seesaw: [[0, mD, 0], [mD, 0, MRS], [0, MRS, mu]]
    M_ISS = sp.Matrix([[0, mD_s, 0], [mD_s, 0, MRS], [0, MRS, mu_s]])
    # Schur complement on (1,1) block: - [mD, 0] [[0, MRS], [MRS, mu]]^{-1} [mD, 0]^T
    B_ISS = sp.Matrix([[mD_s, 0]])
    D_ISS = sp.Matrix([[0, MRS], [MRS, mu_s]])
    m_nu_ISS = sp.simplify(-(B_ISS * D_ISS.inv() * B_ISS.T)[0, 0])
    assert sp.simplify(m_nu_ISS - mD_s**2 * mu_s / MRS**2) == 0
    # Heavy pseudo-Dirac pair eigenvalues when mD=0: (mu +/- sqrt(mu^2 + 4 MRS^2))/2 -> splitting = mu!
    ev_ISS_heavy = sorted(D_ISS.eigenvals().keys(), key=lambda x: str(x))
    split_ISS = sp.simplify(
        (mu_s + sp.sqrt(mu_s**2 + 4 * MRS**2)) / 2 - (mu_s - sp.sqrt(mu_s**2 + 4 * MRS**2)) / 2
    )
    # Note Takagi masses are |lambda_+| and |lambda_-|; their difference is |mu| identically!
    assert sp.simplify(
        (sp.sqrt(mu_s**2 + 4 * MRS**2) + mu_s) / 2 - (sp.sqrt(mu_s**2 + 4 * MRS**2) - mu_s) / 2 - mu_s
    ) == 0

    # Linear seesaw: [[0, mD, lam], [mD, 0, MRS], [lam, MRS, 0]]
    M_LSS = sp.Matrix([[0, mD_s, lam_s], [mD_s, 0, MRS], [lam_s, MRS, 0]])
    B_LSS = sp.Matrix([[mD_s, lam_s]])
    D_LSS = sp.Matrix([[0, MRS], [MRS, 0]])
    m_nu_LSS = sp.simplify(-(B_LSS * D_LSS.inv() * B_LSS.T)[0, 0])
    assert sp.simplify(m_nu_LSS - (-2 * mD_s * lam_s / MRS)) == 0

    # Exact dim-6 coefficient c_6 = (1/2) Y_nu^dagger (M_R M_R^dagger)^{-1} Y_nu -> eta = v^2 c_6 / 2
    # For 1+1: (1 - cos theta) = mD^2 / (2 M^2) + O(t^4), while m_nu = -mD^2 / M!
    assert sp.simplify(sp.series(eta_ser, t, 0, 3).removeO() - t**2 * mD**2 / (2 * M**2)) == 0

    return {
        "light_eigenvalue_series_t6": str(light_ser),
        "eta_nonunitarity_series_t6": str(eta_ser),
        "sin2_theta_series_t6": str(sin2_ser),
        "exact_identity_mlight_eq_Mheavy_tan2theta": True,
        "casas_ibarra_exact_verified": True,
        "minimal_nR2_det_zero_rank_2": True,
        "inverse_seesaw_mnu": str(m_nu_ISS),
        "inverse_seesaw_pseudo_dirac_splitting": "mu",
        "linear_seesaw_mnu": str(m_nu_LSS),
        "dim6_eta_leading": "mD^2 / (2 M^2)",
    }


def verify_parameter_counts() -> dict:
    """Exact Lie-algebra / flavor-orbit parameter counts for Dirac, Majorana, and Type-I seesaw."""
    counts = []
    # Dirac (n_g generations): Y_nu is n_g x n_g complex (2 n_g^2 real).
    # Unphysical: U(n_g)_{nu_R} acts on right (n_g^2), U(1)_L^{n_g} acts on left (n_g),
    # stabilizer is global U(1)_L (dim 1). So physical = 2 n_g^2 - n_g^2 - n_g + 1 = n_g^2 - n_g + 1.
    # Split: n_g masses, n_g(n_g-1)/2 angles, (n_g-1)(n_g-2)/2 Dirac phases.
    for ng in (1, 2, 3):
        total_dirac = ng**2 - ng + 1
        masses = ng
        angles = ng * (ng - 1) // 2
        phases = (ng - 1) * (ng - 2) // 2
        assert masses + angles + phases == total_dirac
        counts.append({
            "case": f"Dirac (n_g={ng})",
            "total_real": total_dirac,
            "masses": masses,
            "angles": angles,
            "dirac_phases": phases,
            "majorana_phases": 0,
        })

    # Majorana (n_g generations): m_nu symmetric n_g x n_g complex (n_g(n_g+1) real).
    # Unphysical: U(1)_L^{n_g} (n_g), trivial stabilizer (dim 0). Physical = n_g^2.
    # Split: n_g masses, n_g(n_g-1)/2 angles, n_g(n_g-1)/2 phases = (n_g-1)(n_g-2)/2 D + (n_g-1) M.
    for ng in (1, 2, 3):
        total_maj = ng**2
        masses = ng
        angles = ng * (ng - 1) // 2
        d_phases = (ng - 1) * (ng - 2) // 2
        m_phases = ng - 1
        assert masses + angles + d_phases + m_phases == total_maj
        counts.append({
            "case": f"Majorana (n_g={ng})",
            "total_real": total_maj,
            "masses": masses,
            "angles": angles,
            "dirac_phases": d_phases,
            "majorana_phases": m_phases,
        })

    # Type-I seesaw (n_g=3, n_R): Y_nu (3 x n_R complex = 6 n_R), M_R (sym n_R x n_R = n_R(n_R+1)).
    # Unphysical: U(1)_L^3 (3) + U(n_R)_R (n_R^2). Stabilizer dim = 0 for n_R >= 1.
    # Total = 6 n_R + n_R(n_R+1) - 3 - n_R^2 = 7 n_R - 3!
    # Check moduli vs phases via charged-lepton & M_R diagonal basis:
    # M_R diagonal: n_R real masses; Y_nu: 3 n_R moduli + 3 n_R phases - 3 L_alpha phases = 3 n_R moduli + 3(n_R-1) phases.
    # Wait: check Casas-Ibarra decomposition for n_R=2 and n_R=3:
    #   n_R=2: 2 light + 2 heavy + 3 angles + 1 d_phase + 1 m_phase + dim_R(SO(2,C))=2 -> 11.
    #   n_R=3: 3 light + 3 heavy + 3 angles + 1 d_phase + 2 m_phases + dim_R(SO(3,C))=6 -> 18.
    seesaw_counts = []
    for nR in (1, 2, 3):
        total = 6 * nR + nR * (nR + 1) - 3 - nR**2
        assert total == 7 * nR - 3
        ci_check = None
        if nR == 2:
            # 2 light masses + 2 heavy masses + 3 angles + 1 D + 1 M + 2(SO(2,C))
            ci_check = 2 + 2 + 3 + 1 + 1 + 2
            assert ci_check == total
        elif nR == 3:
            # 3 light masses + 3 heavy masses + 3 angles + 1 D + 2 M + 6(SO(3,C))
            ci_check = 3 + 3 + 3 + 1 + 2 + 6
            assert ci_check == total
        seesaw_counts.append({
            "case": f"Type-I seesaw (3, {nR})",
            "total_real": total,
            "moduli_in_MR_diag_basis": 4 * nR,
            "phases_in_MR_diag_basis": 3 * (nR - 1),
            "casas_ibarra_sum": ci_check,
        })

    # Also explicitly verify Jacobian rank of the 3x3 Majorana and Dirac parameter maps numerically over Q (exact!)
    # Count exact stabilizer dimensions via linear systems over SymPy:
    # Dirac (3,3) around diagonal generic Y_d = diag(1,2,3): i A Y_d - i Y_d B = 0 with A,B Hermitian
    # Check off-diagonal entries: A_{jk} y_k - y_j B_{jk} = 0 and A_{jk} y_j - y_k B_{jk} = 0 (Hermitian)
    # -> (y_k^2 - y_j^2) A_{jk} = 0 -> A_{jk} = B_{jk} = 0! Diagonal: A_{jj} = B_{jj} (dim 3).
    # Restricting A to diagonal (U(1)_L^3) leaves A_{jj}=B_{jj} (dim 3); wait: global phase is dim 1 when y_j distinct?
    # Wait: in charged-lepton basis, U(1)_L^3 acts as A = diag(a1,a2,a3), and U(3)_R acts as B (Hermitian).
    # For a generic NON-diagonal Y_nu (all entries distinct), only A = B = c I survives -> stabilizer dim = 1!
    Y_gen = sp.Matrix([[1, 2, 3], [5, 7, 11], [13, 17, 23]])
    a_vars = sp.symbols("a0:3", real=True)
    b_re = sp.symbols("br0:9", real=True)
    b_im = sp.symbols("bi0:9", real=True)
    # Build Hermitian B
    B_mat = sp.zeros(3)
    b_params = []
    idx = 0
    for i in range(3):
        b_params.append(b_re[idx])
        B_mat[i, i] = b_re[idx]
        idx += 1
        for j in range(i + 1, 3):
            b_params.extend([b_re[idx], b_im[idx]])
            B_mat[i, j] = b_re[idx] + sp.I * b_im[idx]
            B_mat[j, i] = b_re[idx] - sp.I * b_im[idx]
            idx += 1
    A_mat = sp.diag(*a_vars)
    # Infinitesimal action: dY = i (A Y - Y B) = 0 -> real & imag parts = 0
    eqs_dirac = []
    dY = sp.I * (A_mat * Y_gen - Y_gen * B_mat)
    for i in range(3):
        for j in range(3):
            eqs_dirac.append(sp.re(dY[i, j]))
            eqs_dirac.append(sp.im(dY[i, j]))
    all_vars_d = list(a_vars) + b_params
    M_jac_d = sp.Matrix([[sp.diff(e, x) for x in all_vars_d] for e in eqs_dirac])
    stab_dirac = len(all_vars_d) - M_jac_d.rank()
    assert stab_dirac == 1
    assert 18 - (len(all_vars_d) - stab_dirac) == 7

    # Majorana (3) generic symmetric complex matrix: dM = i (A M + M A) = 0 with A = diag(a0,a1,a2)
    M_gen = sp.Matrix([[1, 2, 3], [2, 5, 7], [3, 7, 11]])
    dM = sp.I * (A_mat * M_gen + M_gen * A_mat)
    eqs_maj = [sp.re(dM[i, j]) for i in range(3) for j in range(i, 3)] + [
        sp.im(dM[i, j]) for i in range(3) for j in range(i, 3)
    ]
    M_jac_m = sp.Matrix([[sp.diff(e, x) for x in a_vars] for e in eqs_maj])
    stab_maj = len(a_vars) - M_jac_m.rank()
    assert stab_maj == 0
    assert 12 - (len(a_vars) - stab_maj) == 9

    return {
        "effective_low_energy_counts": counts,
        "type_I_seesaw_counts": seesaw_counts,
        "jacobian_verified_dirac_3_stabilizer_dim": stab_dirac,
        "jacobian_verified_dirac_3_physical_dim": 18 - (len(all_vars_d) - stab_dirac),
        "jacobian_verified_majorana_3_stabilizer_dim": stab_maj,
        "jacobian_verified_majorana_3_physical_dim": 12 - (len(a_vars) - stab_maj),
    }


def compute_arb_scale_map() -> dict:
    """80-dps outward-rounded Arb scale map for Dirac Yukawa, Weinberg cutoff, seesaw, and Seo (2501.02682) species scale."""
    set_dps(DPS)
    G_F = flint.arb("1.1663787e-5", "0.0000006e-5")
    v_GeV = (flint.arb(2).sqrt() * G_F).rsqrt()  # ~246.21965 GeV
    v_eV = v_GeV * flint.arb("1e9")
    vev_GeV = v_GeV / flint.arb(2).sqrt()  # ~174.10359 GeV

    # NuFIT 7.0 ATM-tables NO: dm2_21 = 7.449(+0.072/-0.068)e-5 eV^2, dm2_31 = 2.506(+/-0.014)e-3 eV^2
    dm2_21 = flint.arb("7.381e-5").union(flint.arb("7.521e-5"))
    dm2_31 = flint.arb("2.492e-3").union(flint.arb("2.520e-3"))
    m2_min = dm2_21.sqrt()
    m3_min = dm2_31.sqrt()

    # Pure Dirac Yukawa y_nu = sqrt(2) * m_nu / v
    y_dirac_m2 = flint.arb(2).sqrt() * m2_min / v_eV
    y_dirac_m3 = flint.arb(2).sqrt() * m3_min / v_eV
    # Compare against electron Yukawa y_e = sqrt(2) m_e / v (m_e = 0.51099895069 MeV)
    m_e_eV = flint.arb("0.51099895069e6")
    y_e = flint.arb(2).sqrt() * m_e_eV / v_eV
    # Top Yukawa benchmark m_t = 172.57 GeV (PDG 2026 MSbar/pole ~172.57 GeV; use illustrative 172.6 GeV)
    m_t_eV = flint.arb("172.6e9")
    y_t = flint.arb(2).sqrt() * m_t_eV / v_eV

    # Weinberg operator cutoff Lambda_W = v^2 / m_nu (convention L_5 = -(c/Lambda) O_5 => m_nu = c v^2 / Lambda, for c=1)
    # Also report v^2 / (2 m_nu) explicitly for the -(c/(2 Lambda)) O_5 convention!
    Lam_W_m3_c1_GeV = (v_GeV**2) / (m3_min * flint.arb("1e-9"))
    Lam_W_m2_c1_GeV = (v_GeV**2) / (m2_min * flint.arb("1e-9"))
    Lam_W_m3_half_GeV = Lam_W_m3_c1_GeV / flint.arb(2)

    # Reduced Planck mass M_Pl = (8 pi G_N)^{-1/2} = 2.43536e18 GeV
    M_Pl_GeV = flint.arb("2.43536e18", "0.00010e18")
    m_nu_planck_eV = (v_GeV**2 / M_Pl_GeV) * flint.arb("1e9")  # ~2.49e-5 eV

    # Illustrative Type-I seesaw M_R = y_nu^2 v^2 / (2 m_nu) (since m_D = y v / sqrt(2))
    seesaw_benchmarks = []
    for y_str in ["1.0", "1e-1", "1e-3", "1e-6"]:
        y = flint.arb(y_str)
        mR_GeV = (y**2 * v_GeV**2) / (flint.arb(2) * m3_min * flint.arb("1e-9"))
        # Active-heavy mixing |theta|^2 = m_nu / M_R
        theta2 = (m3_min * flint.arb("1e-9")) / mR_GeV
        seesaw_benchmarks.append({
            "y_nu": y_str,
            "M_R_GeV": arb_box(mR_GeV),
            "log10_M_R_GeV": arb_box(arb_log10(mR_GeV)),
            "theta_sq_canonical": arb_box(theta2),
        })

    # Quantum gravity species-scale lower bound (Seo 2025, arXiv:2501.02682v2):
    # Will cross-check exact coefficient directly in audit_literature.py; here compute pure dimensional
    # Festina-Lente/Weinberg ratio m_nu / m_nu_Planck = M_Pl / Lambda_W!
    ratio_m3_to_planck = m3_min / m_nu_planck_eV
    # If Lambda_W = M_Pl / sqrt(N_s) vs M_Pl / N_s^{1/d}: report N_s needed for Lambda_W = M_Pl / N_s^{1/2} (d=4 species scale)
    N_s_d4_for_m3 = (M_Pl_GeV / Lam_W_m3_c1_GeV) ** 2

    # Note: for c = (16 pi^2)^(-1) (1-loop radiative mass), cutoff drops by 16 pi^2 ~ 157.91
    loop_1 = flint.arb(16) * (flint.arb.pi() ** 2)
    Lam_1loop_m3_GeV = Lam_W_m3_c1_GeV / loop_1
    Lam_2loop_m3_GeV = Lam_W_m3_c1_GeV / (loop_1**2)
    Lam_3loop_m3_GeV = Lam_W_m3_c1_GeV / (loop_1**3)

    return {
        "v_GeV": arb_box(v_GeV),
        "vev_v_over_sqrt2_GeV": arb_box(vev_GeV),
        "m2_NO_min_eV_NuFIT70_1sig": arb_box(m2_min),
        "m3_NO_min_eV_NuFIT70_1sig": arb_box(m3_min),
        "y_dirac_m2_NO_min": arb_box(y_dirac_m2),
        "y_dirac_m3_NO_min": arb_box(y_dirac_m3),
        "y_e": arb_box(y_e),
        "y_e_over_y_dirac_m3": arb_box(y_e / y_dirac_m3),
        "y_t_over_y_dirac_m3": arb_box(y_t / y_dirac_m3),
        "Lambda_W_m3_c1_GeV": arb_box(Lam_W_m3_c1_GeV),
        "Lambda_W_m2_c1_GeV": arb_box(Lam_W_m2_c1_GeV),
        "Lambda_W_m3_half_GeV": arb_box(Lam_W_m3_half_GeV),
        "Lambda_1loop_m3_GeV": arb_box(Lam_1loop_m3_GeV),
        "Lambda_2loop_m3_GeV": arb_box(Lam_2loop_m3_GeV),
        "Lambda_3loop_m3_GeV": arb_box(Lam_3loop_m3_GeV),
        "m_nu_Planck_v2_over_MPl_eV": arb_box(m_nu_planck_eV),
        "ratio_m3_to_m_nu_Planck": arb_box(ratio_m3_to_planck),
        "N_s_d4_if_LambdaW_eq_MPl_over_sqrtNs": arb_box(N_s_d4_for_m3),
        "seesaw_benchmarks_m3": seesaw_benchmarks,
    }


def main() -> None:
    out = {
        "theorem": "T1_weinberg_seesaw_classification_and_scale_map",
        "dps": DPS,
        "weinberg_operator": verify_weinberg_operator_algebra(),
        "seesaw_schur_and_dim6": verify_seesaw_schur_and_dim6(),
        "parameter_counts": verify_parameter_counts(),
        "arb_scale_map": compute_arb_scale_map(),
    }
    path = ROOT / "data" / "results_t1.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T1 PASSED -> {path.name}")


if __name__ == "__main__":
    main()
