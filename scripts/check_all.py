#!/usr/bin/env python3
"""Master verification suite and 28-test adversarial tamper suite for PC-145.

Refuses python3 -O / PYTHONOPTIMIZE with exit code 2.
Verifies:
  1. SHA-256 manifest.json of all tracked files (exact file set & hashes).
  2. Outward-rounded 80-dps Arb enclosures (mid - rad <= lo <= hi <= mid + rad in float64).
  3. Every flint.acb.integral record carries analytic=True and imag_encloses_zero=True.
  4. Zero-dependency ISO C++17 crosscheck.cpp compiled with -O2 -Wall -Wextra -Werror
     and cross-checked numerically against results_t1..t5.json.
  5. Exact algebraic/physics assertions across T1-T5 and primary-source audit (zero hardcoded verdicts).
  6. 28 adversarial tamper tests (all must be rejected).
  7. Markdown math hygiene, zero local-path/username leaks, and PYC_COUNT=0.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

# Immediate refusal of optimized Python mode (exit code 2).
if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") != "":
    print("ERROR: python3 -O / PYTHONOPTIMIZE is refused (assertions must be active).", file=sys.stderr)
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_EXCLUDE = {"manifest.json", "scripts/crosscheck_bin"}
REQUIRED_DATA = [
    "results_t1.json",
    "results_t2.json",
    "results_t3.json",
    "results_t4.json",
    "results_t5.json",
    "audit_report.json",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest(root: Path, manifest: dict[str, Any] | None = None) -> None:
    if manifest is None:
        manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    files = manifest["files"]
    assert manifest["file_count"] == len(files), "manifest file_count mismatch"

    # Determine actual file set (git ls-files if repo, else walk)
    try:
        out = subprocess.check_output(
            ["git", "ls-files"], cwd=root, text=True, stderr=subprocess.DEVNULL
        )
        actual = sorted(
            line.strip()
            for line in out.splitlines()
            if line.strip() and line.strip() not in MANIFEST_EXCLUDE and (root / line.strip()).is_file()
        )
    except (subprocess.SubprocessError, FileNotFoundError):
        actual = []
    if not actual:
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = sorted(d for d in dirnames if d not in {".git", "__pycache__", "work"})
            for fn in sorted(filenames):
                if fn.endswith((".pyc", ".pyo", ".o")):
                    continue
                rel = (Path(dirpath) / fn).relative_to(root).as_posix()
                if rel not in MANIFEST_EXCLUDE:
                    actual.append(rel)
        actual.sort()

    expected = sorted(files.keys())
    assert actual == expected, f"Manifest file set mismatch: only_actual={set(actual)-set(expected)}, only_expected={set(expected)-set(actual)}"
    for rel, meta in files.items():
        p = root / rel
        assert p.is_file(), f"Missing manifest file: {rel}"
        assert p.stat().st_size == meta["bytes"], f"Size mismatch: {rel}"
        assert sha256_file(p) == meta["sha256"], f"SHA-256 mismatch: {rel}"


def walk_check_enclosures_and_integrals(obj: Any, path: str = "$") -> tuple[int, int]:
    """Recursively validate all Arb enclosure dicts and acb.integral records."""
    n_boxes = 0
    n_ints = 0
    if isinstance(obj, dict):
        if {"mid", "rad", "lo", "hi", "dps"}.issubset(obj.keys()):
            mid = obj["mid"]
            rad = obj["rad"]
            lo = obj["lo"]
            hi = obj["hi"]
            dps = obj["dps"]
            for k, v in (("mid", mid), ("rad", rad), ("lo", lo), ("hi", hi)):
                assert isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v), f"{path}.{k} not finite float"
            assert isinstance(dps, int) and dps >= 80, f"{path}.dps < 80: {dps}"
            assert rad >= 0.0, f"{path}.rad < 0"
            assert lo <= hi, f"{path}: lo > hi ({lo} > {hi})"
            assert (mid - rad) <= lo <= hi <= (mid + rad), (
                f"{path}: broken outward containment mid={mid}, rad={rad}, lo={lo}, hi={hi}"
            )
            n_boxes += 1
        if "analytic" in obj or "imag_encloses_zero" in obj:
            assert obj.get("analytic") is True, f"{path}: acb.integral analytic != True"
            assert obj.get("imag_encloses_zero") is True, f"{path}: acb.integral imag_encloses_zero != True"
            n_ints += 1
        for k, v in obj.items():
            b, i = walk_check_enclosures_and_integrals(v, f"{path}.{k}")
            n_boxes += b
            n_ints += i
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            b, i = walk_check_enclosures_and_integrals(item, f"{path}[{idx}]")
            n_boxes += b
            n_ints += i
    return n_boxes, n_ints


def validate_all_data(bundle: dict[str, dict[str, Any]], cpp: dict[str, float]) -> dict[str, int]:
    t1 = bundle["results_t1.json"]
    t2 = bundle["results_t2.json"]
    t3 = bundle["results_t3.json"]
    t4 = bundle["results_t4.json"]
    t5 = bundle["results_t5.json"]
    audit = bundle["audit_report.json"]

    total_boxes = 0
    total_ints = 0
    for name, data in bundle.items():
        b, i = walk_check_enclosures_and_integrals(data, name)
        total_boxes += b
        total_ints += i
    assert total_boxes >= 120, f"Expected >= 120 certified Arb boxes, got {total_boxes}"
    assert total_ints >= 12, f"Expected >= 12 analytic acb.integral logs, got {total_ints}"

    # T1 checks
    wo = t1["weinberg_operator"]
    assert wo["pauli_completeness_verified"] is True
    assert wo["hh_singlet_vanishes"] is True
    assert wo["O5_flavor_symmetric"] is True
    assert wo["delta_B_minus_L"] == -2
    assert wo["unique_dim5_SM_fermion_pair_scan"] == [["L", "L", "-1", "HH or H*H*"]]
    assert len(wo["tree_level_ma1998_mediators"]) == 3
    ss = t1["seesaw_schur_and_dim6"]
    assert ss["exact_identity_mlight_eq_Mheavy_tan2theta"] is True
    assert ss["casas_ibarra_exact_verified"] is True
    assert ss["minimal_nR2_det_zero_rank_2"] is True
    pc = t1["parameter_counts"]
    assert pc["jacobian_verified_dirac_3_physical_dim"] == 7
    assert pc["jacobian_verified_majorana_3_physical_dim"] == 9
    assert [x["total_real"] for x in pc["type_I_seesaw_counts"]] == [4, 11, 18]

    # T2 checks
    mb = t2["majorana_bilinears"]
    assert mb["vector_charge_diagonal_vanishes"] is True
    assert mb["magnetic_dipole_diagonal_vanishes"] is True
    assert mb["electric_dipole_diagonal_vanishes"] is True
    assert mb["axial_anapole_diagonal_allowed"] is True
    em = t2["arb_em_and_confusion_bounds"]
    assert 3.0e-16 < em["bell2005_eq3_dirac_1TeV_m3_muB"]["mid"] < 4.0e-16
    assert 280.0 < em["bell2006_R_mue"]["mid"] < 285.0
    assert em["bell2006_eq23_over_bell2005_eq3_weakening_taue"]["mid"] > 1e5
    assert em["bell2006_majorana_direction"] == "weaker_than_dirac_due_to_yukawa_suppressed_mass_contribution"
    cf = t2["confusion_theorem_and_z_decay"]
    assert cf["CnuB_NR_limit_beta0"] == 2
    assert cf["CnuB_UR_limit_beta1"] == 1
    an = t2["BL_anomaly_cancellation"]
    assert an["SM_only_no_nuR"]["X_3"] == -3 and an["SM_only_no_nuR"]["grav_2_X"] == -3
    assert all(v == 0 for v in an["standard_3_nuR_BL_minus1"].values())
    assert all(v == 0 for v in an["exotic_chiral_4_4_minus5"].values())
    assert an["minimal_2_nuR_BL_minus1"]["X_3"] == -1

    # T3 checks
    sv = t3["schechter_valle_4loop"]
    assert sv["log10_gap_sqrt_dm21_over_DLM_v3"]["mid"] > 25.0
    assert sv["ratio_v3_over_v1"]["mid"] < 1e-3
    assert t3["blind_spot_algebra"]["sympy_2x2_exact_verified"] is True
    mi = t3["multi_isotope_0vbb"]
    assert len(mi["KLZ_Table2_16_rows"]) == 16
    assert mi["KLZ_Table2_max_rel_dev_at_gA1p27"] < 0.015
    assert 70.0 < mi["LEGEND200_mbb_range_calc_gA1p27_meV"][0]["mid"] < 80.0
    assert 190.0 < mi["LEGEND200_mbb_range_calc_gA1p27_meV"][1]["mid"] < 210.0

    # T4 checks
    sp_c = t4["sphaleron_conversion"]
    assert sp_c["c_sph_SM_Ng3_nH1"] == "28/79"
    assert sp_c["c_sph_2HDM_Ng3_nH2"] == "8/23"
    assert sp_c["c_sph_MSSM_exact_equilibrated_gaugino_and_mu"] == "28/79"
    di = t4["loop_functions_and_davidson_ibarra"]
    assert di["MSSM_over_SM_leading_ratio"] == 2
    ci = t4["certified_integrals_and_bounds"]
    assert ci["I_FD_rel_err_upper"] < 1e-40
    for row in ci["bessel_and_phase_space_table"]:
        assert row["phase_space_matches_K1_over_z_plus_3K2_over_z2"] is True

    # T5 checks (Part 1 explicitly tagged as illustration, NOT proof/audit; Part 2 proved theorem)
    os_c = t5["onshell_cancellation_illustration"]
    assert os_c["status"] == "illustration_of_arXiv_2610_28744v1_not_a_proof"
    assert os_c["d_theta_phys_dmu"] == 0
    assert os_c["d_theta_phys_dQ"] == 0
    b0 = t5["arb_B0_log_identity_illustration"]
    assert b0["status"] == "log_identity_illustration_not_a_loop_derivation"
    assert b0["max_mu_log_shift_drift_upper"] < 1e-40
    assert b0["B0_p0_integral_overlaps_exact"] is True
    hnl = t5["hnl_decay_angular_asymmetry"]
    assert hnl["alpha_M_self_conjugate_or_summed"] == 0
    assert hnl["alpha_D_N_to_pil_or_pi0nu"] == -1
    assert hnl["spin_up_lminus_vanishes_at_cos_theta_plus1"] is True

    # Audit checks
    srcs = audit["sources"]
    n_calc = 0
    n_man = 0
    for s in srcs:
        mode = s["verification_mode"]
        if mode == "checked_by_calculation":
            n_calc += 1
            assert s["computed_value"] is not None, f"Missing computed_value for {s['id']}"
            assert s["consistent_within_tolerance"] is True, f"Audit failed for {s['id']}"
        elif mode == "manual_reading_only":
            n_man += 1
            assert s["computed_value"] is None
        else:
            raise AssertionError(f"Unknown verification_mode: {mode}")
    assert n_calc == audit["counts"]["checked_by_calculation"]
    assert n_man == audit["counts"]["manual_reading_only"]
    assert n_calc >= 7
    assert n_man >= 12

    # Cross-check against zero-dependency ISO C++17 outputs
    def close(a: float, b: float, rtol: float = 1e-6, label: str = "") -> None:
        denom = max(abs(a), abs(b), 1e-300)
        assert abs(a - b) / denom <= rtol, f"C++ cross-check mismatch [{label}]: py={a} cpp={b}"

    close(t1["arb_scale_map"]["v_GeV"]["mid"], cpp["v_GeV"], 1e-6, "v_GeV")
    close(t1["arb_scale_map"]["y_dirac_m3_NO_min"]["mid"], cpp["y_dirac_m3"], 1e-2, "y_dirac_m3")
    close(t1["arb_scale_map"]["Lambda_W_m3_c1_GeV"]["mid"], cpp["lambda_w_m3_c1_GeV"], 1e-2, "Lambda_W_m3")
    assert cpp["seesaw_2x2_rel_err"] < 1e-7
    assert cpp["seesaw_3x3_max_rel_err"] < 1e-5
    close(t2["arb_em_and_confusion_bounds"]["fujikawa_shrock_coeff_muB_per_eV"]["mid"], cpp["fujikawa_shrock_muB_per_eV"], 1e-6, "mu_FS")
    close(t2["arb_em_and_confusion_bounds"]["z_invisible_width_shift_3_m3_over_MZ_sq"]["mid"], cpp["z_width_shift_3_m3_over_MZ_sq"], 1e-2, "z_shift")
    nf = t3["nufit70_mbb_and_blind_spot"]["ATM_tables"]
    close(nf["NO_funnel_bf_m1_lo_meV"]["mid"], cpp["no_funnel_bf_m1_lo_meV"], 1e-8, "no_funnel_lo")
    close(nf["NO_funnel_bf_m1_hi_meV"]["mid"], cpp["no_funnel_bf_m1_hi_meV"], 1e-8, "no_funnel_hi")
    close(nf["IO_m3_0_bf_mbb_min_meV"]["mid"], cpp["io_m3_0_bf_mbb_min_meV"], 1e-8, "io_mbb_min")
    close(nf["blind_spot_at_funnel_mid_bf"]["row_e_norm_meV"]["mid"], cpp["blind_spot_row_e_norm_meV"], 1e-8, "row_e_norm")
    close(nf["blind_spot_at_funnel_mid_bf"]["mutau_block_norm_meV"]["mid"], cpp["blind_spot_mutau_norm_meV"], 1e-8, "mutau_norm")
    assert cpp["blind_spot_mee_exact_zero_meV"] < 1e-12
    assert cpp["blind_spot_identity_max_rel_err"] < 1e-13
    close(ci["I_FD_exact_3_2_zeta3"]["mid"], cpp["i_fd_gl"], 1e-12, "I_FD")
    close(ci["Y_N_eq_SM_g106p75"]["mid"], cpp["y_eq_SM"], 1e-12, "Y_eq_SM")
    close(ci["m_star_SM_eV"]["mid"], cpp["m_star_SM_eV"], 1e-5, "m_star_SM")
    close(ci["bessel_and_phase_space_table"][0]["K1"]["mid"], cpp["k1_z1_gl"], 1e-11, "K1(1)")
    close(ci["bessel_and_phase_space_table"][0]["K2"]["mid"], cpp["k2_z1_gl"], 1e-11, "K2(1)")
    close(ci["M1_bounds_SM_NO_NuFIT70"][0]["M1_min_thermal_kappa1_GeV"]["mid"], cpp["m1_min_thermal_kappa1_SM_GeV"], 2e-2, "M1_min_SM")
    close(b0["B0_p0_exact_closed_form"]["mid"], cpp["b0_p0_analytic"], 1e-12, "B0_p0")
    assert cpp["b0_p0_gl_abs_err"] < 1e-10

    return {"arb_boxes": total_boxes, "acb_integrals": total_ints, "audit_calc": n_calc, "audit_manual": n_man}


def compile_and_run_cpp() -> dict[str, float]:
    src = ROOT / "scripts" / "crosscheck.cpp"
    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td) / "crosscheck_bin"
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(bin_path)],
            check=True,
        )
        out = subprocess.check_output([str(bin_path)], text=True)
    return json.loads(out)


def check_hygiene() -> dict[str, int]:
    # 1. Zero .pyc / __pycache__ anywhere in repo
    pyc_count = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        if ".git" in Path(dirpath).parts:
            continue
        if "__pycache__" in dirnames:
            pyc_count += 1
        for fn in filenames:
            if fn.endswith((".pyc", ".pyo")):
                pyc_count += 1
    assert pyc_count == 0, f"PYC_COUNT={pyc_count} != 0"

    # 2. Zero local-path / username leaks across tracked text files
    leak_pats = [
        re.compile(r"/pscratch/"),
        re.compile(r"/global/homes/"),
        re.compile(r"/global/cfs/"),
        re.compile(r"login0\d"),
    ]
    leak_hits = 0
    for p in list(ROOT.glob("*.md")) + list((ROOT / "data").glob("*.json")) + list((ROOT / "trace").glob("*.jsonl")):
        txt = p.read_text(encoding="utf-8")
        for pat in leak_pats:
            if pat.search(txt):
                leak_hits += 1
    assert leak_hits == 0, f"LEAK_HITS={leak_hits} != 0"

    # 3. Markdown math hygiene on README.md, proof.md, log.md (when present)
    md_checked = 0
    for fn in ("README.md", "proof.md", "log.md"):
        p = ROOT / fn
        if not p.is_file():
            continue
        md_checked += 1
        txt = p.read_text(encoding="utf-8")
        # No '> ```math' blockquotes
        assert "> ```math" not in txt, f"{fn} contains forbidden '> ```math'"
        # Balanced $$ outside code fences
        in_fence = False
        dd = 0
        sd = 0
        for line in txt.splitlines():
            if line.strip().startswith("```"):
                in_fence = not in_fence
                continue
            if in_fence:
                continue
            # Strip inline code
            clean = re.sub(r"`[^`]*`", "", line)
            c_dd = clean.count("$$")
            dd += c_dd
            clean = clean.replace("$$", "")
            # Ignore escaped \$
            clean = clean.replace("\\$", "")
            sd += clean.count("$")
        assert dd % 2 == 0, f"{fn}: unbalanced $$ ({dd})"
        assert sd % 2 == 0, f"{fn}: unbalanced $ ({sd})"
    return {"pyc_count": pyc_count, "leak_hits": leak_hits, "md_checked": md_checked}


def run_tamper_suite(bundle: dict[str, dict[str, Any]], cpp: dict[str, float]) -> int:
    """Execute 28 adversarial tamper tests; every single one MUST fail."""
    cases: list[tuple[str, Any]] = []

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except Exception:
            return
        raise AssertionError(f"TAMPER TEST NOT REJECTED: {name}")

    def mutate_data(mutator):
        b = copy.deepcopy(bundle)
        c = copy.deepcopy(cpp)
        mutator(b, c)
        validate_all_data(b, c)

    # Manifest tamper tests (3)
    def tamper_manifest_hash():
        m = copy.deepcopy(json.loads((ROOT / "manifest.json").read_text(encoding="utf-8")))
        k = next(iter(m["files"]))
        h = m["files"][k]["sha256"]
        m["files"][k]["sha256"] = ("0" if h[0] != "0" else "1") + h[1:]
        verify_manifest(ROOT, m)

    def tamper_manifest_missing():
        m = copy.deepcopy(json.loads((ROOT / "manifest.json").read_text(encoding="utf-8")))
        k = next(iter(m["files"]))
        del m["files"][k]
        m["file_count"] -= 1
        verify_manifest(ROOT, m)

    def tamper_manifest_extra():
        m = copy.deepcopy(json.loads((ROOT / "manifest.json").read_text(encoding="utf-8")))
        m["files"]["ghost_file.txt"] = {"bytes": 1, "sha256": "0" * 64}
        m["file_count"] += 1
        verify_manifest(ROOT, m)

    cases.extend([
        ("manifest_sha256_flip", tamper_manifest_hash),
        ("manifest_missing_entry", tamper_manifest_missing),
        ("manifest_extra_entry", tamper_manifest_extra),
    ])

    # Arb enclosure & acb.integral tamper tests (8)
    cases.extend([
        ("arb_lo_gt_hi", lambda: mutate_data(lambda b, c: b["results_t1.json"]["arb_scale_map"]["v_GeV"].update({"lo": 999.0}))),
        ("arb_broken_containment", lambda: mutate_data(lambda b, c: b["results_t1.json"]["arb_scale_map"]["v_GeV"].update({"rad": 0.0, "lo": b["results_t1.json"]["arb_scale_map"]["v_GeV"]["mid"] - 1.0}))),
        ("arb_nan_mid", lambda: mutate_data(lambda b, c: b["results_t1.json"]["arb_scale_map"]["v_GeV"].update({"mid": float("nan")}))),
        ("arb_low_dps", lambda: mutate_data(lambda b, c: b["results_t1.json"]["arb_scale_map"]["v_GeV"].update({"dps": 40}))),
        ("arb_negative_rad", lambda: mutate_data(lambda b, c: b["results_t1.json"]["arb_scale_map"]["v_GeV"].update({"rad": -1e-10}))),
        ("acb_analytic_false", lambda: mutate_data(lambda b, c: b["results_t4.json"]["certified_integrals_and_bounds"]["I_FD_integral"].update({"analytic": False}))),
        ("acb_imag_not_zero", lambda: mutate_data(lambda b, c: b["results_t5.json"]["arb_B0_log_identity_illustration"]["onshell_mu_sweep"][0]["B0_fin_integral"].update({"imag_encloses_zero": False}))),
        ("acb_analytic_missing", lambda: mutate_data(lambda b, c: b["results_t4.json"]["certified_integrals_and_bounds"]["bessel_and_phase_space_table"][0]["K1_core_integral"].pop("analytic"))),
    ])

    # Theorem physics invariant tamper tests (13)
    cases.extend([
        ("t1_O5_symmetry_false", lambda: mutate_data(lambda b, c: b["results_t1.json"]["weinberg_operator"].update({"O5_flavor_symmetric": False}))),
        ("t1_delta_BL_wrong", lambda: mutate_data(lambda b, c: b["results_t1.json"]["weinberg_operator"].update({"delta_B_minus_L": 0}))),
        ("t1_nR2_det_nonzero", lambda: mutate_data(lambda b, c: b["results_t1.json"]["seesaw_schur_and_dim6"].update({"minimal_nR2_det_zero_rank_2": False}))),
        ("t1_majorana_param_count", lambda: mutate_data(lambda b, c: b["results_t1.json"]["parameter_counts"].update({"jacobian_verified_majorana_3_physical_dim": 7}))),
        ("t2_vector_charge_nonzero", lambda: mutate_data(lambda b, c: b["results_t2.json"]["majorana_bilinears"].update({"vector_charge_diagonal_vanishes": False}))),
        ("t2_cnub_ratio_wrong", lambda: mutate_data(lambda b, c: b["results_t2.json"]["confusion_theorem_and_z_decay"].update({"CnuB_NR_limit_beta0": 1}))),
        ("t2_anomaly_std3_nonzero", lambda: mutate_data(lambda b, c: b["results_t2.json"]["BL_anomaly_cancellation"]["standard_3_nuR_BL_minus1"].update({"X_3": -1}))),
        ("t3_klz_dev_inflated", lambda: mutate_data(lambda b, c: b["results_t3.json"]["multi_isotope_0vbb"].update({"KLZ_Table2_max_rel_dev_at_gA1p27": 0.25}))),
        ("t4_sphaleron_sm_wrong", lambda: mutate_data(lambda b, c: b["results_t4.json"]["sphaleron_conversion"].update({"c_sph_SM_Ng3_nH1": "8/23"}))),
        ("t4_mssm_sm_ratio_wrong", lambda: mutate_data(lambda b, c: b["results_t4.json"]["loop_functions_and_davidson_ibarra"].update({"MSSM_over_SM_leading_ratio": 1}))),
        ("t5_dtheta_dmu_nonzero", lambda: mutate_data(lambda b, c: b["results_t5.json"]["onshell_cancellation_illustration"].update({"d_theta_phys_dmu": 1}))),
        ("t5_b0_mu_drift_large", lambda: mutate_data(lambda b, c: b["results_t5.json"]["arb_B0_log_identity_illustration"].update({"max_mu_log_shift_drift_upper": 1e-10}))),
        ("t5_hnl_alphaM_nonzero", lambda: mutate_data(lambda b, c: b["results_t5.json"]["hnl_decay_angular_asymmetry"].update({"alpha_M_self_conjugate_or_summed": 1}))),
    ])

    # Audit & C++ cross-check tamper tests (4)
    cases.extend([
        ("audit_inconsistent_calc", lambda: mutate_data(lambda b, c: b["audit_report.json"]["sources"][0].update({"consistent_within_tolerance": False}))),
        ("audit_calc_missing_value", lambda: mutate_data(lambda b, c: b["audit_report.json"]["sources"][0].update({"computed_value": None}))),
        ("cpp_v_gev_mismatch", lambda: mutate_data(lambda b, c: c.update({"v_GeV": 100.0}))),
        ("cpp_blind_spot_leak", lambda: mutate_data(lambda b, c: c.update({"blind_spot_mee_exact_zero_meV": 1.0}))),
    ])

    assert len(cases) == 28, f"Expected 28 tamper tests, got {len(cases)}"
    for name, fn in cases:
        expect_fail(name, fn)
    return len(cases)


def main() -> None:
    verify_manifest(ROOT)
    bundle = {fn: json.loads((ROOT / "data" / fn).read_text(encoding="utf-8")) for fn in REQUIRED_DATA}
    cpp = compile_and_run_cpp()
    stats = validate_all_data(bundle, cpp)
    n_tamper = run_tamper_suite(bundle, cpp)
    hygiene = check_hygiene()
    print(
        json.dumps(
            {
                "status": "ALL_GATES_PASSED",
                "manifest": "VERIFIED",
                "arb_boxes_verified": stats["arb_boxes"],
                "acb_integrals_analytic_true": stats["acb_integrals"],
                "audit_checked_by_calculation": stats["audit_calc"],
                "audit_manual_reading_only": stats["audit_manual"],
                "cpp17_crosscheck": "PASSED",
                "tamper_tests_rejected": n_tamper,
                "hygiene": hygiene,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
