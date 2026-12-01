from __future__ import annotations

import argparse
import cmath
from collections import Counter, defaultdict, deque
import csv
from dataclasses import dataclass, field
from fractions import Fraction
import hashlib
import io
from itertools import combinations, permutations, product
import json
import math
from pathlib import Path
import random
import re
import sys
from typing import Any, Callable, Iterable, Mapping, Optional, Sequence

"""Exhaustive zero-dependency self-test harness (Suites 1-74) passing identically under python3 -O."""

from ._core import (
    PRCTInputError,
    PRCTResourceLimit,
    PRCT_CROSS_FIELD_GLOSSARY,
    PRCT_DISAMBIGUATIONS,
    PRCT_FOUR_FACES,
    VISUAL_SPATIAL_QEC_OPERATORS,
    _EXACT_RATIONAL_RE,
    _cf_to_poly_pair_q,
    _cyclotomic_poly_int,
    _det_q,
    _eval_poly_q,
    _factor_int,
    _factor_int_exact,
    _floor_q,
    _infer_scalar_value,
    _int_nth_root_exact,
    _is_prime_exact,
    _json_safe,
    _lcm_ints,
    _load_json_or_inline,
    _mat_eye_q,
    _mat_transpose_q,
    _mult_order,
    _parse_kv_pins,
    _parse_num_list,
    _poly_divmod_int,
    _poly_eval_exact,
    _poly_mul_x,
    _rational_roots_of_monic_q,
    _sturm_sign_changes_exact,
    ascii_prct_signature,
    bareiss_det,
    cyclotomic_poly_z,
    exact_int,
    exact_rational,
    lookup_glossary,
    mat_inv_q,
    mat_mul_q,
    normalize_cell_status,
    permissive_rational,
    phi_m_profile,
    poly_divmod_q,
    poly_monic_gcd_q,
    poly_trim_q,
    popcount,
    positive_int,
    require,
    rref_fraction,
    typed_reading_key,
)
from .discrete import (
    Arena4096BitRouter,
    Automaton256Sitter,
    BASIN_NAMES_16,
    CANON_DIMS_7,
    CANON_SYN_TO_Q7,
    CODEWORDS8,
    CODEWORDS8_SET,
    CODEWORDS_16_LIST,
    CODEWORD_TO_BASIN,
    EGYPTIAN_R7_UNIT_FRACTIONS,
    EIGHT_INFRANEGATIVES,
    FIVE_APPOSED_COUNTERCORRELARY_PAIRS,
    FOUR_ZEROS_TAXONOMY,
    H9_MATRIX_4X9,
    KERNEL_32,
    KERNEL_32_INDEX,
    PRCT_10_LAYER_PARITY_ATLAS,
    Q7_DIMS,
    Q7_TO_CANON_SYN,
    RelationalEpochLearner,
    RoleTriad,
    SHARED_733_CORE,
    V13_MASKS,
    WORKSPACE_MASKS,
    _GOLAY_B_ROWS,
    _cyclic_743_from_gen,
    _diff_m7,
    _extend_844_parity7,
    _golay_b_mul,
    _h_inf_rankfree,
    _parse_linear_aha_side,
    _poly_shift_apply7,
    _rhind_2_over_odd_n_split,
    _rot7,
    _split_top_level_signed_terms,
    advance_pinned_code_844,
    affine_4096_sieve_and_crucis,
    allway_fano_profile_8bit,
    appose_remainders_and_not_transmutation,
    audit_dynamic_horizon_binary_carry_and_coupled_tower,
    b256_decode,
    b256_encode,
    base_as_h_in_tophat,
    base_b_fair_game_and_run_matrix,
    chiral_contact_word,
    collatz_shortcut_ledger,
    compare_odd_displacement_vs_even_placement,
    coset_leader_r,
    diamorph_horizon_hinge,
    dissolve_collatz_operators,
    duquenne_guigues_12bit_closure,
    egyptian_aha_inline,
    egyptian_binary_doubling,
    egyptian_unit_decompose,
    encode_c9_horizon_word,
    enumerate_s7_f2_vs_q_dichotomy,
    epoch_inverse_844_decode,
    epoch_inverse_844_encode,
    epoch_inverse_844_random_access,
    ext844_syndrome4,
    extend_hamming8_at,
    fano_30_extension_closure_172_and_64,
    golay24_decode,
    golay24_encode,
    h8_syndrome,
    h9_syndrome_4bit,
    hamming7_canon_syn,
    hamming8_all_punctures_audit,
    hamming_syndrome_r,
    higgs_yukawa_css_intertwiner_check,
    integer_hamming_carry_cocycle,
    intersect_carry_intervals,
    jp_total_variation_jitter,
    klein4_vcrn_sheets,
    linear_operator_zipper,
    m_reachability_10class_pairing_cocycle,
    macwilliams_844_ternary_coset_4096,
    mod24_fano_prime_and_one_null_audit,
    mod_not_field,
    nearest_basin16,
    nibble_borrow_4096_cocycle,
    nonlinear_operator_zipper,
    nonlinear_placed_triangle,
    puncture_hamming8_at,
    purify_galois_closure_with_horizon_decimation,
    rational_hamming_r_split,
    recompose_byte_aperture,
    rm33_anf_mobius,
    run_4096_architecture_audit,
    rx_eac_n,
    rx_lens8,
    rx_read7_popcount_loopfree,
    schreier_cocycle_r,
    schreier_multihop_zipper,
    seked_carry_coboundary_and_crt72_code,
    seked_rwy_three_modulus_reciprocity,
    sierpinski_involution_7,
    split_byte_aperture,
    split_integer_lossless,
    ternary_tetracode_423_decompose,
    theorem_4096_I_linear_sections_and_schur_q_sec,
    turyn_triadic_golay_4096,
    u62_lift_defect_and_class_number,
    universal_offset_block_10ops,
    verify_arena_4096_and_triadic_bijection,
    verify_modular_null_to_output_lift,
)
from .tables import (
    PreparedScene,
    _antichain,
    _bit_rows_positive_horn_closure,
    _minimal_transversals,
    analyze_arbitrary_residuals,
    audit_and_repair_views,
    audit_pipeline_chart_transport,
    audit_scope_continuation,
    complete_homogeneous_h_q,
    conditional_count_audit_rows,
    confluent_divided_difference_table,
    de_boor_poly_divided_difference,
    decompose_empirical_laws,
    equivalence_kernel_pairs,
    exact_difference_routing,
    invert_rational_poles_cauchy_jacobi,
    linear_code_cocircuit_nkot_census,
    load_any_dataset,
    make_cleave_pair,
    minimal_forbidden_partials_nkots,
    positive_vs_polarized_horn_closure,
    reciprocal_surface_match,
    schur_covariance_split,
    sn_zero_sum_pressure,
    wrap_lossy_cleave,
)
from .geometry import (
    RECIPROCAL_DET_D_6,
    RECIPROCAL_INV_B_6,
    RECIPROCAL_READER_6,
    _stoer_wagner_component_min_cut,
    affine_1d_matrix_q,
    analyze_flat_view_stretch,
    analyze_timing_and_jitter_differentials,
    audit_continuous_lag_and_chiral_jitter,
    audit_cyclic_tomography_mask,
    audit_floor_quotient_blind_trichotomy_eq74,
    audit_spectral_seam_thiele_discriminant,
    audit_strict_nonsymmetry_and_aoe,
    base_shear_circulation_and_divisor_inverse,
    cayley_so3_inverse_gibbs,
    cayley_so3_rational,
    check_three_landmark_blind_ring,
    collatz_complement_and_equipoise_check,
    collatz_visual_spatial_scene,
    compute_cauchy_binet_hankel,
    compute_moving_anchor_weight_kernel,
    compute_neighbor_gap_equipoise,
    decompose_jitter_vs_drift_and_carry,
    dirichlet_greens_carry_kernel,
    functional_carry_solve,
    hodge_helmholtz_graph_solve,
    homogeneous_power_aha,
    invert_2jet_curved_chart_and_contacts,
    invert_base_shear_eq75,
    jacobi_bond_flux_sexton,
    moments_to_jacobi_chain,
    multilinear_boolean_cube_polarization,
    nonabelian_graph_holonomy,
    noncommutative_operator_cube,
    observe_8lane_integer_ticks,
    projective_mobius_aha,
    purify_direct_contacts_and_non_curvature,
    quotient_interval_reconstruct,
    reciprocal_142857_deconvolve,
    reconstruct_pair_field_triangle_free,
    retime_8lane_untime_window,
    section_cocycle,
    sectioned_mod_return,
    sparse_cographic_fault_decode,
    spectral_sturm_pade_thiele_bridge,
    stabilize_delayed_feedback_not_flush,
    stationary_lyapunov_mutual_availability,
    suffix_sum_signed_return,
    thiele_rational_aha,
    trace_unfrozen_modulus_family,
    translate8_bits,
    translated_block_quotient_sums,
    tropical_minplus_crease_roots,
    upper_cut_interval_return,
    verify_continuous_seam_and_hankel_substance_relation,
    verify_nine_harmonic_perspective_laws,
    verify_shear_zero_gamma_bridge,
    visual_spatial_qec_scene,
)
from .closure import (
    audit_anti_topography_principle,
    audit_composed_ambiguity_birth,
    calibration_not_not_and_period_six_bridge,
    check_topography_necessity,
    chiral_associahedron_pentagon,
    cyclotomic_shunts_and_blind_modes,
    moving_pin_covariant_five_family_and_falsifiers,
    not_nt_galois_self_closure_audit,
    overlapping_real_h_window_calibration,
    permutation_null_falsifier,
    propagate_nonlinear_fixpoint,
    reciprocal_andnot_twill_and_boundary_schur,
    run_gut13_mismeaning_translator,
    type_free_bilinear_trace_calibration,
    verify_six_domain_witnesses,
)
from .silicon import (
    BoundedContextEngine,
    ExactDotF40,
    GF16ZeroByteECC,
    GapNotSpaceCodec,
    M61,
    MersenneTessLocalizer,
    Wind13Codec,
    _WIND13_EXACT_RATIOS,
    _bf16_to_exact_fraction,
    _fraction_to_bf16_high_byte,
    audit_carrier_bias,
    run_one_maximum_potential_showcase,
)
from .one import (
    CarrierKind,
    ObservationPacket,
    PRCTCarrier,
    PRCTSwissMultitool,
    PRCTWhole,
    PRCT_MULTITOOL_ASPECTS,
    Persistence,
    _auto_detect_cowork_mode,
    _rows_are_binary01,
    analyze,
    cowork_auto_pipeline,
    reveal_from_nots_and_nts,
    showcase,
)

def run_self_test() -> dict[str, Any]:
    """Execute 74 independent exact Z/Q mathematical verification suites.

    Uses `require()` rather than `assert` so verification executes identically under `python -O`.
    """
    checks_passed = 0
    suites: list[dict[str, Any]] = []

    def require(cond: bool, msg: str) -> None:
        nonlocal checks_passed
        if not cond:
            raise AssertionError(msg)
        checks_passed += 1

    def run_suite(name: str, fn: Callable[[], None]) -> None:
        before = checks_passed
        fn()
        suites.append({"suite": name, "checks": checks_passed - before, "status": "PASS"})

    # 01. ASCII & Type safety
    def s01() -> None:
        sig = ascii_prct_signature()
        require(sig["complement_str"] == "/-<+", "ASCII PRCT complement mismatch")
        require(typed_reading_key(True) != typed_reading_key(1), "bool/int collided")
        require(typed_reading_key(False) != typed_reading_key(0), "bool/zero collided")
        require(typed_reading_key(("null", "NA")) != typed_reading_key("NA"), "null/str collided")
        try:
            exact_rational(True)
            require(False, "exact_rational must reject bool")
        except PRCTInputError:
            checks_passed_tmp = True
            require(checks_passed_tmp, "caught bool")
        try:
            rref_fraction([[1, 2], [3]])
            require(False, "ragged RREF must raise")
        except PRCTInputError:
            require(True, "caught ragged matrix")

    run_suite("01_ascii_type_safety_guards", s01)

    # 02. Exact RREF + Bareiss determinant
    def s02() -> None:
        A = [[2, 1, -1], [-3, -1, 2], [-2, 1, 2]]
        b = [8, -11, -3]
        sol = rref_fraction(A, b)
        require(sol["status"] == "unique", "RREF 3x3 should be unique")
        require(sol["particular"] == (Fraction(2), Fraction(3), Fraction(-1)), "RREF 3x3 wrong solution")
        require(bareiss_det([[2, 1, -1], [-3, -1, 2], [-2, 1, 2]]) == -1, "Bareiss det mismatch")
        inc = rref_fraction([[1, 1], [1, 1]], [1, 2])
        require(inc["status"] == "incompatible", "Expected incompatible")
        cert = inc["incompatibility_certificate"]
        require(cert == (Fraction(-1), Fraction(1)) or cert == (Fraction(1), Fraction(-1)), "Bad left null")

    run_suite("02_exact_rref_and_bareiss", s02)

    # 03. RoleTriad & Linear/Nonlinear Operator Zipper
    def s03() -> None:
        rt = RoleTriad(5, 12)
        require(rt.R == 7 and rt.flip().R == -7 and rt.flip().flip() == rt, "RoleTriad involution")
        S1 = [[Fraction(1), Fraction(2)], [Fraction(0), Fraction(1)]]
        D1 = [[Fraction(2), Fraction(1)], [Fraction(-1), Fraction(3)]]
        S2 = [[Fraction(1), Fraction(-1)], [Fraction(1), Fraction(2)]]
        D2 = [[Fraction(3), Fraction(0)], [Fraction(2), Fraction(1)]]
        zres = linear_operator_zipper([S1, S2], [D1, D2], [4, -7])
        require(zres["exact_match"], "Linear zipper mismatch")
        nres = nonlinear_operator_zipper(lambda t: t * t, lambda t: t * t + t, lambda x: x, lambda x: x + 1, 5)
        require(nres["exact_match"] and nres["nonlinear_discrepancy"] != 0, "Nonlinear zipper failed")

    run_suite("03_triad_and_zippers", s03)

    # 04. Nonlinear Placed Triangle Curvature Defect
    def s04() -> None:
        tri = nonlinear_placed_triangle(2, 5, 30, lambda x: x * x, lambda y: y * y + 1, lambda x: x ** 4 + 2)
        require(tri["defect"] == tri["direct_curvature"], "Nonlinear triangle defect identity failed")
        require(tri["defect"] == (2 * 2) ** 2 + 1 - (2 ** 4 + 2), "Wrong direct curvature")

    run_suite("04_nonlinear_placed_triangle", s04)

    # 05. Schreier Multi-Hop [2^r-1, 2^r-1-r, 3] Zipper (r=3 exhaustive + r=4)
    def s05() -> None:
        for r in (3, 4):
            n_syn = 1 << r
            if r == 3:
                for a, b, c in product(range(n_syn), repeat=3):
                    lhs = schreier_cocycle_r(a, b, r) ^ coset_leader_r(a ^ b, r) ^ coset_leader_r(c, r) ^ coset_leader_r(a ^ b ^ c, r)
                    rhs = schreier_cocycle_r(b, c, r) ^ coset_leader_r(a, r) ^ coset_leader_r(b ^ c, r) ^ coset_leader_r(a ^ b ^ c, r)
                    require(lhs == rhs, "Schreier 2-cocycle associativity failed")
            rng = random.Random(20261118 + r)
            for _ in range(30):
                n_bits = (1 << r) - 1
                hops = [rng.randrange(1 << n_bits) for _ in range(8)]
                zres = schreier_multihop_zipper(hops, r)
                require(zres["exact_match"] and zres["cocycle_syndrome"] == 0, "Multi-hop zipper failed")

    run_suite("05_schreier_multihop_zipper", s05)

    # 06. Integer Hamming Carry 2-Cocycle & Sierpinski Involution (PRCT.13-14b)
    def s06() -> None:
        for s in range(8):
            for t in range(8):
                ic = integer_hamming_carry_cocycle(s, t)
                require(ic["H_times_kappa_Z"] == (0, 0, 0) and ic["mod2_equals_schreier"], "PRCT.13 kappa_Z")
        z_wt = [Fraction(1, 4), Fraction(1, 4), Fraction(0), Fraction(1, 4), Fraction(0), Fraction(0), Fraction(1, 4)]
        si = sierpinski_involution_7(z_wt)
        require(si["complement_identity_holds"] and si["H_delta_identity_holds"], "PRCT.14a-b Sierpinski")
        require(si["H_z"] == (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)) and si["I_z"] != tuple(z_wt), "witness z != I(z)")

    run_suite("06_prct13_prct14_sierpinski", s06)

    # 07. Universal Rational Hamming Gram Inverse (r=2,3,4)
    def s07() -> None:
        for r in (2, 3, 4):
            n = (1 << r) - 1
            vec = [Fraction(i * 3 - 2, i + 1) for i in range(n)]
            sp = rational_hamming_r_split(vec, r)
            require(sp["orthogonal_split_exact"], f"Rational split failed at r={r}")
            # Verify idempotence P^2 z == P z
            sp2 = rational_hamming_r_split(sp["Pz_kernel"], r)
            require(sp2["Pz_kernel"] == sp["Pz_kernel"], "Projector not idempotent")

    run_suite("07_universal_gram_inverse_r2_3_4", s07)

    # 08. S_7 30/172/840 Dichotomy & PG(3,2) Rulings
    def s08() -> None:
        dich = enumerate_s7_f2_vs_q_dichotomy()
        require(dich["f2_kernels"] == 30, "Expected 30 F2 kernels")
        require(dich["q_projectors"] == 840, "Expected 840 Q projectors")
        require(dich["f2_intersection_subspaces"] == 172, "Expected 172 subspaces")
        require(dich["subspace_dim_histogram"] == {1: 1, 2: 35, 3: 105, 4: 30, 7: 1}, "Wrong dim histogram")
        require(dich["pairwise_kernel_even_contacts"] == {"disjoint_even_1": 120, "point_even_2": 210, "line_even_4": 105}, "Wrong PG(3,2) contacts")

    run_suite("08_s7_30_172_840_pg32", s08)

    # 09. Extended [8,4,4] Punctures, Pinned Advancement & Loop-Free GF(8) Popcount
    def s09() -> None:
        for w8 in range(256):
            p, m = h8_syndrome(w8)
            for pin in range(8):
                w7 = puncture_hamming8_at(w8, pin)
                if p == 0:
                    require(extend_hamming8_at(w7, pin) == w8, "Even word extend/puncture failed")
                syn7 = hamming7_canon_syn(w7)
                # Punctured syndrome equals moment ^ (pin if parity else 0)
                require(syn7 == (m ^ (pin if p else 0)), "Puncture syndrome identity failed")
        for pin in (0, 3, 7):
            adv = advance_pinned_code_844(pin, 0x55, 0x2D)
            require(adv["in_rm13"], "Pinned [8,4,4] correction must lie in RM(1,3)")
        for w in range(128):
            lf = rx_read7_popcount_loopfree(w)
            require(lf["popcount_formula"] == popcount(w), f"Loop-free GF(8) popcount failed at {w}")

    run_suite("09_844_punctures_and_gf8_popcount", s09)

    # 10. Higgs-Yukawa Symplectic [7,4,3]/[8,4,4] Pin Intertwiner
    def s10() -> None:
        hy = higgs_yukawa_css_intertwiner_check()
        require(hy["dim_D"] == 8 and hy["dim_D1"] == 8 and hy["gram_scale"] == 8.0, "CSS sizes")
        require(hy["cc7_intertwines_higgs"] and hy["cc7_sq_equals_minus_I"], "CC7 quaternionic check failed")
        require(hy["naive_844_breaks_to_plus_I"] and hy["pin_localized_844_restores_minus_I_for_all_8_pins"], "Pin [8,4,4] repair failed")

    run_suite("10_higgs_yukawa_css_pin_intertwiner", s10)

    # 11. 256-Mode Automaton, Klein-4 VCRN, RM(3,3), rx_lens8 & Byte Aperture
    def s11() -> None:
        seen_ap = set()
        for b in range(256):
            rm = rm33_anf_mobius(b)
            require(rm["involution_exact"], "RM(3,3) Mobius involution failed")
            k4 = klein4_vcrn_sheets(b)
            require(k4["not_cancel_at_r"] == 1 and k4["v_c_commute"], "Klein-4 Q128 cancellation failed")
            dec = b256_decode(b)
            require(b256_encode(dec["sheet_bit"], dec["basin4"], dec["syn3"]) == b, "B256 encode/decode")
            bank, s, ki = split_byte_aperture(b)
            seen_ap.add((bank, s, ki))
            require(recompose_byte_aperture(bank, s, ki) == b, "Byte aperture recompose failed")
        require(len(seen_ap) == 256, "Byte aperture must biject onto 256 triples")
        lens = rx_lens8(0xCA, 0x37, 0x51)
        require(lens["xor_sum_equals_whole"] and lens["un_is_codeword8"], "rx_lens8 failed")
        aut = Automaton256Sitter()
        r1 = aut.step("PUSH", b"sensor_alpha")
        r2 = aut.step("POP", b"sensor_beta")
        require(r1["kappa_in_kerH"] and r2["kappa_in_kerH"], "Automaton kappa must lie in ker H")
        cc = chiral_contact_word(0x5A, 0xC3)
        require(cc["integer_diff"] == cc["exact_diff"], "Chiral contact identity failed")

    run_suite("11_automaton_256_klein4_aperture", s11)

    # 12. Scene-Free Non-XOR PreparedScene, Mobius `mixed` & Cardinal Balance
    def s12() -> None:
        # Check 3-row non-XOR disagreement support counterexample
        non_xor_rows = [("a", 0, 0), ("b", 1, 0), ("c", 0, 1)]
        sc = PreparedScene(non_xor_rows, ("id", "x", "y"))
        rel = sc.scene_prct_relation(0, ("x", "y"))
        require(rel["xor_closed"] is False, "3-row asymmetric supports must NOT be XOR closed")
        require(rel["mobius_identity_exact"], "Descending poset Mobius identity failed")
        require(rel["cardinals"]["U_unresolved"] + rel["cardinals"]["N_excluded"] == rel["cardinals"]["M_total"], "Cardinals failed")
        # Duplicate row occurrence preservation!
        dup_rows = [[1, "A"], [1, "A"], [2, "B"], [2, "B"], [2, "B"]]
        sc_dup = PreparedScene(dup_rows, ("p", "q"))
        ma = sc_dup.mutual_availability_audit(["p"], ["q"])
        require(ma["mutually_available"] and ma["occurrence_fibers_preserved"], "Duplicate fibers must be preserved")

    run_suite("12_scene_free_non_xor_and_occurrences", s12)

    # 13. 6-State Negative Spectrum, L1c Target-Without-Source & Minimal Probes + Bellman
    def s13() -> None:
        # Construct clinical/sensor dataset where `id` is ADDRESS, nulls exist, and one query pins L1c!
        rows = [
            ["ID_1", 1, 0, None, "SAFE", "S1"],
            ["ID_2", 1, 0, 0,    "SAFE", "S2"],  # Same target SAFE despite different NA & source S1!=S2 (L1c!)
            ["ID_3", 0, 1, 1,    "RISK", "S3"],
            ["ID_4", 0, 0, 1,    "RISK", "S4"],
            ["ID_5", 1, 1, 1,    "ALERT", "S5"],
        ]
        sc = PreparedScene(rows, ("patient_id", "biomarker_a", "biomarker_b", "biomarker_c", "risk", "source_state"))
        roles = sc.classify_columns()
        require(roles["patient_id"]["role"] == "ADDRESS" and roles["biomarker_a"]["role"] == "READER", "Auto role failed")
        require(roles["biomarker_c"]["has_nulls"] and roles["biomarker_c"]["null_rows"] == 1, "Null tracking failed")
        q_l1c = sc.query_implicative({"biomarker_a": 1, "biomarker_b": 0}, target_col="risk")
        require(q_l1c["ARE_count"] == 2 and q_l1c["NT_ambiguity"] == 1, "Expect 2 surviving rows (NT=1)")
        require(q_l1c["target_status"]["l1c_target_without_source"] is True, "Failed L1c target-without-source")
        q_void = sc.query_implicative({"biomarker_a": 1, "biomarker_b": 0, "risk": "ALERT"})
        require(q_void["VOID"] and len(q_void["minimal_void_conflicts"]) >= 1, "Failed VOID minimal conflict")
        plan = sc.plan_target_probes("risk")
        require(plan["status"] == "complete" and plan["independent_verification_ok"], "Minimal probe planner failed")
        # Compare Bellman adaptive <= static
        adapt_rows = [[0, 0, 0, 0], [0, 0, 1, 1], [1, 0, 0, 2], [1, 1, 0, 3]]
        sc_ad = PreparedScene(adapt_rows, ("a", "b", "c", "t"))
        pl_ad = sc_ad.plan_target_probes("t")
        require(pl_ad["minimum_static_readings"] == 3 and pl_ad["minimum_worst_case_adaptive_readings"] == 2, "R35 static=3 adaptive=2 check failed")

    run_suite("13_negative_spectrum_l1c_and_bellman", s13)

    # 14. Reciprocal Surface Kernel Theorem & Continuation Defect
    def s14() -> None:
        # Exhaustive check across all ordered pairs of functions {0,1,2}^n -> {0,1,2} up to n=4
        n_ok = 0
        for n in range(1, 5):
            funcs = list(product(range(3), repeat=n))
            for f in funcs[:27]:  # full space for n<=3; 27-slice for n=4
                for g in funcs[:27]:
                    res = reciprocal_surface_match(f, g)
                    if res["kernels_equal"]:
                        bij = dict(res["induced_bijection"])
                        require(len(set(bij.values())) == len(bij), "Induced map must be injective")
                    n_ok += 1
        require(n_ok == 9 + 81 + 729 + 729, "Reciprocal checks count")
        # Continuation defect witness: matching snapshots with noncommuting transitions
        res_tr = reciprocal_surface_match(
            ("0", "1"), ("a", "b"),
            transitions_f=((0, 1), (1, 0)),
            transitions_g=(("a", "a"), ("b", "b")),
        )
        require(res_tr["kernels_equal"] and res_tr["continuation_defect"]["commutes"] is False, "Expected continuation defect")
        res_tr_ret = reciprocal_surface_match(
            ("0", "1"), ("a", "b"),
            transitions_f=((0, 1), (1, 0)),
            transitions_g=(("a", "b"), ("b", "a")),
        )
        require(res_tr_ret["continuation_defect"]["commutes"] is True, "Returned continuation should commute")

    run_suite("14_reciprocal_kernel_and_continuation", s14)

    # 15. R35 Minimal Forbidden Partials (nKots)
    def s15() -> None:
        # 4-bit even-parity relation (8 rows of 16) + custom forbidden clause
        even_rows = [[a, b, c, a ^ b ^ c] for a, b, c in product((0, 1), repeat=3)]
        nk = minimal_forbidden_partials_nkots(even_rows, col_names=("a", "b", "c", "d"))
        require(nk["attained_cardinality"] == 8 and nk["excluded_cardinality"] == 8, "8 even rows")
        require(nk["nkot_count"] == 8 and nk["support_reconstruction_exact"], "8 odd 4-tuples are minimal nKots")
        # Pair-forbidden witness (no {c0=1, c1=1})
        rows3 = [[0, 0, 0], [0, 1, 1], [1, 0, 1]]
        nk2 = minimal_forbidden_partials_nkots(rows3, col_names=("x", "y", "xor"))
        require(any(set(d.items()) == {("x", 1), ("y", 1)} for d in nk2["nkots"]) and nk2["support_reconstruction_exact"], "Expected {x:1,y:1} nKot")

    run_suite("15_r35_minimal_forbidden_nkots", s15)

    # 16. R34/R35 Joint View Audit, Irredundant Repair & Conditional Count Audit
    def s16() -> None:
        parity_rows = [[a, b, c] for a, b, c in product((0, 1), repeat=3) if (a ^ b ^ c) == 0]
        rep = audit_and_repair_views(parity_rows, ("a", "b", "c"), {"AB": ["a", "b"], "AC": ["a", "c"], "BC": ["b", "c"]})
        require(rep["status"] == "repaired" and rep["least_sufficient_added_projection_arity"] == 3, "Parity repair failed")
        require(rep["spurious_count"] == 4 and rep["repair_verified"], "Parity spurious count should be 4")
        blocked = audit_and_repair_views(parity_rows, ("a", "b", "c"), {"AB": ["a", "b"], "BC": ["b", "c"]}, max_arity=2)
        require(blocked["status"] == "blocked_by_scope_limit", "max_arity=2 must block parity repair")
        # Support factorizes while integer counts do NOT factorize (`way` vs independent)
        w_rows = [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]]
        cca = conditional_count_audit_rows(w_rows, ("x", "y", "h"), ["x"], ["y"], ["h"])
        cca_marg = conditional_count_audit_rows([r[:2] for r in w_rows], ("x", "y"), ["x"], ["y"])
        require(cca["support_factorizes"] and cca_marg["support_factorizes"] and not cca_marg["counts_factorize"], "Count audit failed")

    run_suite("16_view_join_repair_and_count_audit", s16)

    # 17. S_n Pressure, Arbitrary Residuals, Praat Weights & Ensemble Form-Diff
    def s17() -> None:
        res = analyze_arbitrary_residuals(
            [10, 12, 15, 9, 11, 14, 13, 16, 10, 22],
            ensemble_rows=[
                [10, 12, 15, 9, 11, 14, 13, 16, 10, 22],
                [12, 12, 13, 11, 11, 12, 13, 14, 12, 20],
            ],
        )
        require(res["sn_pressure"]["pressure_sum_is_zero"] and res["sn_pressure"]["pin_reconstruction_exact"], "S_n pressure failed")
        require(res["differences"]["comparison_cocycle_closed"], "Difference triangles failed")
        require(res["sliding_743_count"] == 4, "Expected 4 sliding 7-windows on length-10")
        require(res["ensemble_form_diff"]["outlines_zero_sum"], "Ensemble outlines must sum to 0 per coordinate")
        # Largest magnitude entry gets highest Praat weight!
        require(res["praat_outlier_weights"][-1] > res["praat_outlier_weights"][0], "Praat weight failed to upweight outlier")

    run_suite("17_sn_pressure_and_arbitrary_residuals", s17)

    # 18. Injective Raw Holonomy Cleave Wrapper + Rational Schur Covariance Split
    def s18() -> None:
        vals = [Fraction(-7, 3), Fraction(0), Fraction(11, 5), Fraction(19, 4), Fraction(2, 7)]
        for mode in ("quantize", "round", "truncate", "rebin"):
            fa, lb = make_cleave_pair(mode, Fraction(1, 3))
            wrapped = wrap_lossy_cleave(vals, fa, lb)
            require(wrapped["zero_loss_exact"], f"Cleave wrapper {mode} lost information")
        sch = schur_covariance_split(
            [2, -1, 3],
            [[4, 1, 0], [1, 3, 1], [0, 1, 2]],
            [[1, 1, 0], [0, 0, 1]],
        )
        require(sch["schur_exact"] and sch["chi2_hidden_retained"] > 0, "Schur covariance split failed")

    run_suite("18_injective_cleave_and_schur_split", s18)

    # 19. Rational Discrete Hodge-Helmholtz Graph Tomography & Fault Localization
    def s19() -> None:
        # 4-vertex diamond with single corrupted chord edge (2->3) carrying +5 error!
        phi_true = (Fraction(0), Fraction(3), Fraction(7), Fraction(10))
        edges_clean = [(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 3), (1, 2, 4)]
        hh_clean = hodge_helmholtz_graph_solve(4, edges_clean)
        require(hh_clean["exact_conservative"] and hh_clean["hodge_orthogonality_exact"], "Clean graph must have 0 curl")
        require(hh_clean["potential_phi"] == phi_true, "Exact potential recovery failed")
        edges_corrupt = [(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 8), (1, 2, 4)]
        hh_bad = hodge_helmholtz_graph_solve(4, edges_corrupt)
        require(hh_bad["hodge_orthogonality_exact"] and not hh_bad["exact_conservative"], "Corrupted graph curl")
        require(len(hh_bad["nonzero_cycles"]) >= 1, "Fundamental chord cycle failed to detect corruption")

    run_suite("19_discrete_hodge_helmholtz_graph", s19)

    # 20. R35 Functional Carry Return
    def s20() -> None:
        fc_u = functional_carry_solve([1, 2, 0], [2, 2, 2], [1, 1, 1])
        require(fc_u["status"] == "unique" and fc_u["determinant"] == Fraction(7), "Expected det=7 on 3-cycle")
        # det == 0 cycle with nonzero defect -> incompatible + left null cert
        fc_bad = functional_carry_solve([1, 0], [1, 1], [1, 1])
        require(fc_bad["status"] == "incompatible" and fc_bad["determinant"] == 0, "Expected det=0 incompatible")
        # Same cycle with balanced defect -> affine fiber
        fc_aff = functional_carry_solve([1, 0], [1, 1], [2, -2])
        require(fc_aff["status"] == "affine_fiber" and len(fc_aff["kernel"]) == 1, "Expected 1D affine fiber")

    run_suite("20_functional_carry_return", s20)

    # 21. Cyclotomic Suffix-Sum, Sectioned Modular Cocycle & Integer Carry Winding
    def s21() -> None:
        f_orig = (3, -1, 5, 0, 2, -4, 7)
        m = len(f_orig)
        turn = [sum(phi_m_profile(j, m)[h] * f_orig[h] for h in range(m)) for j in range(1, m + 1)]
        ret = suffix_sum_signed_return(turn, [(19, sum(phi_m_profile(19, m)[h] * f_orig[h] for h in range(m)))])
        require(ret["turn_verified"] and ret["consistent"] and ret["field"] == tuple(Fraction(x) for x in f_orig), "Suffix sum inverse")
        # Section cocycle associativity mod 12 with base m=3
        for a, b, c in product(range(3), repeat=3):
            lhs = section_cocycle(12, 3, a, b) + section_cocycle(12, 3, (a + b) % 3, c)
            rhs = section_cocycle(12, 3, b, c) + section_cocycle(12, 3, a, (b + c) % 3)
            require(lhs % 12 == rhs % 12, "Section cocycle associativity failed")
        # Orbit winding invariant under section coboundary t(r)
        t_shift = (0, 2, -1, 3, 0, -2, 1)
        m_w, d_w = 7, 3
        rho = 0
        total_carry = 0
        for _ in range(m_w // math.gcd(m_w, d_w)):
            next_rho = (rho + d_w) % m_w
            c_t = (rho + d_w) // m_w + t_shift[rho] - t_shift[next_rho]
            total_carry += c_t
            rho = next_rho
        require(total_carry == d_w // math.gcd(m_w, d_w), "Section-shift orbit winding failed")

    run_suite("21_suffix_sum_section_cocycle_winding", s21)

    # 22. Multi-Rate Quotient Interval Intersection & Upper-Cut Fibers
    def s22() -> None:
        true_u = 73
        constraints = [(m, h, (true_u + h) // m) for m in (7, 10, 11) for h in range(m)]
        # Drop h=3 in m=7 and drop most rows to verify interval pinning + omitted-cell recovery
        subset = [c for c in constraints if not (c[0] == 7 and c[1] == 3)]
        qr = quotient_interval_reconstruct(subset, total_u=true_u, omitted_width_m=7)
        require(qr["feasible"] and qr["singleton_u"] == 73, "Multi-modulus interval failed to pin 73")
        require(qr["forced_omitted_cell"] == {"omitted_h": 3, "forced_value": (73 + 3) // 7}, "Omitted cell failed")
        uc = upper_cut_interval_return([[0, 1], [2, -1], [-2, 3]])
        require(uc["status"] == "unique_residual" and uc["lower"] == Fraction(1), "Upper-cut unique residual")

    run_suite("22_quotient_interval_and_upper_cut", s22)

    # 23. Cyclic Mask, Base-Shear Unit-Disk Full Rank, Divisor Joint Inverse & Reciprocal 142857
    def s23() -> None:
        # Invertible vs blind cyclic masks
        inv_audit = audit_cyclic_tomography_mask([1, 4, 2, 8, 5, 7])
        require(not inv_audit["invertible"] and inv_audit["rank"] == 4 and set(inv_audit["blind_cyclotomic_orders"]) == {3}, "142857 should miss cyclotomic order 3 (even DFT modes [2,4])")
        # Reciprocal 280/d restores rank 6 and decodes exact 6-vector division-free!
        rec_audit = audit_cyclic_tomography_mask(RECIPROCAL_READER_6)
        require(rec_audit["invertible"] and rec_audit["rank"] == 6, "Reciprocal reader must restore full rank 6")
        x6 = (3, -5, 11, 2, 0, 7)
        y6 = tuple(sum(RECIPROCAL_READER_6[k] * x6[(j - k) % 6] for k in range(6)) for j in range(6))
        require(reciprocal_142857_deconvolve(y6) == tuple(Fraction(v) for v in x6), "142857 reciprocal deconvolution failed")
        # Coprime unit-disk convexity
        for m, b in ((5, 2), (7, 10), (11, 6)):
            bs = base_shear_circulation_and_divisor_inverse(m, b)
            require(bs["strictly_invertible"], f"Coprime ({m},{b}) failed unit disk convexity")
        # Proper divisor constructive joint inverse for (m=12, b=3, ell=4)
        w12 = [Fraction(i * 2 - 5, 3) for i in range(12)]
        g_row = [(3 * x) // 12 for x in range(12)]
        f_circ = [sum((g_row[(x + t) % 12] * w12[x] for x in range(12)), Fraction(0)) for t in range(12)]
        class_s = [sum((w12[j + r * 4] for r in range(3)), Fraction(0)) for j in range(4)]
        rec_bs = base_shear_circulation_and_divisor_inverse(12, 3, f_circ, class_s)
        require(rec_bs["rank_formula_exact"] and rec_bs["recovered_weights"] == tuple(w12), "b|m joint inverse failed")

    run_suite("23_base_shear_and_142857_deconv", s23)

    # 24. Collatz Complement Derivation & 2x3 Equipoise Determinant Identity
    def s24() -> None:
        for x0 in (7, 27, 97, -15):
            for L in (4, 8):
                cr = collatz_complement_and_equipoise_check(x0, L)
                require(
                    cr["block_equation_ok"]
                    and cr["complement_carry_Z_minus_C_equals_W_minus_M"]
                    and cr["equipoise_determinant_identity"],
                    f"Collatz PRCT identity failed for x0={x0}, L={L}",
                )

    run_suite("24_collatz_complement_and_equipoise", s24)

    # 25. Stationary Lyapunov Mutual Availability
    def s25() -> None:
        # Choose symmetric positive definite C and nonsymmetric S = A * C
        C = [[Fraction(3), Fraction(1)], [Fraction(1), Fraction(2)]]
        A_true = [[Fraction(-2), Fraction(1)], [Fraction(-1), Fraction(-3)]]
        S = mat_mul_q(A_true, C)
        ly = stationary_lyapunov_mutual_availability(C, S)
        require(ly["lyapunov_exact"] and ly["A"] == A_true, "Lyapunov recovery failed")

    run_suite("25_stationary_lyapunov_mutual_avail", s25)

    # 26. Chiral Associahedron Pentagon + 20-Shuffle Non-Commutativity Falsifier
    def s26() -> None:
        mid = lambda a, b: (a + b) / Fraction(2)
        pent = chiral_associahedron_pentagon(mid, Fraction(1), Fraction(4), Fraction(10), Fraction(25))
        require((not pent["associative_3"]) and pent["pentagon_closed"], "Midpoint pentagon failed")
        stream = [Fraction(1), Fraction(4), Fraction(10), Fraction(25), Fraction(3)]
        noncomm_fold = lambda xs: __import__("functools").reduce(mid, xs)
        sym_sum = lambda xs: sum(xs)
        f_nc = permutation_null_falsifier(stream, noncomm_fold, n_shuffles=20)
        f_sm = permutation_null_falsifier(stream, sym_sum, n_shuffles=20)
        require(f_nc["order_sensitive"] and (not f_sm["order_sensitive"]), "20-shuffle falsifier failed")

    run_suite("26_associahedron_and_20_shuffles", s26)

    # 27. Six Domain Hypothesis Witnesses & GUT-13 + Normalized Shunts
    def s27() -> None:
        dom = verify_six_domain_witnesses()
        require(dom["matches_expected_1_0_2_1_10_3"], "Six domain witnesses w1..w6 failed")
        gut = run_gut13_mismeaning_translator()
        require(all(gut.values()), "GUT-13 pathway cleave checks failed")

    run_suite("27_domain_witnesses_and_gut13", s27)

    # 28. Scope Extension Continuation Guard (K -> K')
    def s28() -> None:
        # Even parity vs odd parity nonclosure witness
        even_set = {0b000, 0b011, 0b101, 0b110}
        odd_set = {0b001, 0b010, 0b100, 0b111}
        flips = [(w, w ^ 1) for w in even_set]
        self_guard = audit_scope_continuation(even_set, even_set, flips)
        cross_guard = audit_scope_continuation(even_set, odd_set, flips)
        require((not self_guard["closed"]) and self_guard["nonclosure_count"] == 4, "Expected 4 escape witnesses")
        require(cross_guard["closed"] and cross_guard["nonclosure_count"] == 0, "Expected 0 escape into odd set")

    run_suite("28_scope_continuation_k_guard", s28)

    # 29. End-to-End Scene-Free Byte Stream Ingestion
    def s29() -> None:
        raw = b"PRCT_SCENE_FREE_STREAM_2026"
        sc_b = PreparedScene.from_any(raw, fmt="bytes")
        require(sc_b.n_rows == len(raw) and "sheet" in sc_b.cols and "basin4" in sc_b.cols, "Byte ingestion")
        # Query sheet=0 and check mutual availability of 'byte' -> ('bank', 'syn', 'ker_idx')
        ma = sc_b.mutual_availability_audit(["byte"], ["bank", "syn", "ker_idx"])
        require(ma["mutually_available"], "byte and (bank,syn,ker_idx) must be mutually available")

    run_suite("29_scene_free_byte_stream_exaptation", s29)

    # 30. Four-Face Catalog & Symbol Disambiguation Integrity
    def s30() -> None:
        require(len(PRCT_FOUR_FACES) == 4, "Expected 4 self-reproducing Faces")
        require(len(PRCT_DISAMBIGUATIONS["R"]["entries"]) == 10, "Expected 10 meanings of R")
        require(len(PRCT_DISAMBIGUATIONS["epoch"]["entries"]) == 4, "Expected 4 meanings of epoch")
        all_face_blades = sum(len(f["blades"]) for f in PRCT_FOUR_FACES.values())
        require(all_face_blades == 21, "All 21 blades must partition cleanly across the 4 Faces")

    run_suite("30_four_face_catalog_and_disambiguation_integrity", s30)

    # 31. Theorem 4096-I: 16^3 Linear H-Sections & Maschke-Schur Uniqueness of q_sec
    def s31() -> None:
        t1 = theorem_4096_I_linear_sections_and_schur_q_sec()
        require(t1["total_linear_sections"] == 4096, "Expected 16^3 = 4096 linear H-sections")
        require(t1["equivariant_count"] == 1, "Equivariance must collapse 4096 -> 1 unique q_sec")
        require(t1["maschke_schur_ideal_split"] and t1["a_fixed_point_free"], "Maschke-Schur E=S(+)Q split failed")
        require(t1["q_sec_table"] == (0x00, 0x72, 0x65, 0x17, 0x4B, 0x39, 0x2E, 0x5C) and t1["q_subspace_equals_ann_q"], "q_sec table mismatch")
        require(t1["e_min_fano_pair_defects"] == 21 and t1["e_min_fano_lines"] == 7, "e_min Fano defects != 21")
        require(t1["shared_733_core_match"] and t1["ten_bit_syn13_leader"] == 4096, "SHARED_733_CORE or syn13=4096 mismatch")

    run_suite("31_theorem_4096_I_schur_q_sec", s31)

    # 32. 4096-Byte Bit-Selective Inode Router & 16^3 Triadic Bijection
    def s32() -> None:
        ar = verify_arena_4096_and_triadic_bijection()
        require(ar["triadic_unique_states"] == 4096 and ar["arena_unique_byte_addrs"] == 4096, "4096 triadic bijection failed")
        require(ar["common_mode_cancelled"] == 256, "Expected 256 common-mode kernel cancellations")
        require(ar["eq_zero_bit_touches"] == 16 and ar["off_single_bit_touches"] == 112, "Bit-selective write discipline failed")
        require(ar["peer_bits_preserved"], "Peer bits must remain untouched on slot'(slot, src, aft)")
        require(ar["level1_cast_cancel_ok"] and ar["level1_bilinear_cross_chord_exact"], "Level-1 push-suction cancel failed")

    run_suite("32_arena_4096_router_and_triad", s32)

    # 33. Theorem 4096-III: MacWilliams K=(-8)^4=4096 & 4,096 Nibble Borrow 2-Cocycle
    def s33() -> None:
        mw = macwilliams_844_ternary_coset_4096()
        require(mw["cosets_count"] == 16 and mw["incidences_16x256"] == 4096, "Expected 16 x 256 = 4096 incidences")
        require(mw["macwilliams_K"] == 4096 and mw["exact_closed_form"], "MacWilliams K=4096 ternary coset sum failed")
        nb = nibble_borrow_4096_cocycle((1, 4, 5))
        require(nb["total_triples"] == 4096 and nb["borrow_identity_exact"] and nb["disjoint_hinge_union_exact"], "Nibble borrow 2-cocycle failed")
        require(nb["zero_cocycle_triples"] == 1296 and nb["nonzero_cocycle_triples"] == 2800, "Expected 1296 + 2800 = 4096")
        require(nb["reversal_symmetric_count"] == 4096 and nb["hinge_nonsymmetric_count"] == 4080, "Reversal / hinge count mismatch")
        require(nb["sample"] is not None and nb["sample"]["R_abc"] == 1, "Sample (1,4,5) borrow residual must be 1")

    run_suite("33_macwilliams_844_and_nibble_4096", s33)

    # 34. Theorem 4096-IV/V: Affine 512x8=4096, Core-ASCII 64x64, 3-Lens Crucis & lcm(3,4,6)=12
    def s34() -> None:
        af = affine_4096_sieve_and_crucis()
        require(af["gl32_order"] == 168 and af["agl32_invertible"] == 1344 and af["affine_singular_count"] == 2752, "AGL(3,2) count mismatch")
        require(af["core64_pairs"] == 4096 and af["core64_diag_and_mirror"] == (64, 64), "Core-64 pair counts wrong")
        require(af["crucis_total"] == 4096 and af["crucis_idempotent"] == 784 and af["crucis_staggered"] == 3312, "Experimentum Crucis count wrong")
        require(af["period_lock_lcm_3_4_6"] == 12 and af["petrie_die_ok"], "Period lock lcm=12 or Petrie equator failed")

    run_suite("34_affine_4096_sieve_and_crucis", s34)

    # 35. Theorem 4096-II: 2^12 = 4,096 Formal Concept Closures & Duquenne-Guigues Basis
    def s35() -> None:
        dg = duquenne_guigues_12bit_closure({
            "CONCEPT_4096": 0xF7B,
            "GENERAL_CONT": 0xD7F,
            "STRICT_REF": 0xF7F,
            "ALT_A": 0xA2B,
            "ALT_B": 0x55B,
        })
        require(dg["total_subsets"] == 4096 and dg["duquenne_guigues_forward_complete"], "Duquenne-Guigues 4096 basis incomplete")
        require(dg["half_cube_2048_split_verified"] and dg["absent_attribute_bits"] == [7], "Expected 2048+2048 split at bit 7")
        require(dg["closed_formal_concepts"] >= 5 and dg["duquenne_guigues_basis_size"] >= 1, "Expected nontrivial closed concepts")

    run_suite("35_duquenne_guigues_4096_lattice", s35)

    # 36. Chiral Turyn (FOR, AFT, UN) Glue & Self-Dual Extended Golay [24,12,8] 4096 Phase Space
    def s36() -> None:
        tg = turyn_triadic_golay_4096()
        require(tg["e1_size"] == 16 and tg["e2_size"] == 16 and tg["turyn_unique_codewords"] == 4096, "Turyn 16^3=4096 construction failed")
        require(tg["weight_enumerator"] == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}, "Extended Golay weight enumerator mismatch")
        require(tg["betwixt_xor_inversion_exact"] and tg["self_dual_B_involutive"], "Turyn Betwixt XOR or self-dual B^2=I failed")
        require(tg["correctable_wt_le_3_cosets"] == 2325 and tg["weight_4_sextet_seams"] == 1771 and tg["total_syndrome_cosets"] == 4096, "Golay coset split mismatch")
        # Exhaustively verify ALL 2,325 error cosets of weight 0..3 around nontrivial message 0xA5B:
        cw0 = golay24_encode(0xA5B)
        decoded_ok = 0
        for wt in (0, 1, 2, 3):
            for comb in combinations(range(24), wt):
                err = 0
                for bit_i in comb:
                    err |= 1 << bit_i
                dec = golay24_decode(cw0 ^ err)
                require(dec["codeword"] == cw0 and dec["msg12"] == 0xA5B and not dec["sextet_seam"], f"Golay wt={wt} decode failed")
                decoded_ok += 1
        require(decoded_ok == 2325, "Expected 2325 weight<=3 Golay error checks")
        # Verify 200 weight-4 sextet seams are explicitly flagged without mis-correction:
        sextets_checked = 0
        for comb in combinations(range(24), 4):
            err = (1 << comb[0]) | (1 << comb[1]) | (1 << comb[2]) | (1 << comb[3])
            dec = golay24_decode(cw0 ^ err)
            require(dec["sextet_seam"] is True and dec["weight"] == 4 and dec["codeword"] is None, "Weight-4 must flag sextet_seam")
            sextets_checked += 1
            if sextets_checked >= 200:
                break
        require(sextets_checked == 200, "Expected 200 weight-4 sextet seam checks")

    run_suite("36_turyn_golay_24_12_8_phase_space", s36)

    # 37. Float-Free Cyclotomic Q[z] GCD, Eq. (74-75) Blind-Tread Shear & Eq. (76-77) Pair-Field Reducer
    def s37() -> None:
        # Float-free Q[z] cyclotomic division on blind and invertible masks
        inv_a = audit_cyclic_tomography_mask([1, 4, 2, 8, 5, 7])
        require(inv_a["blind_cyclotomic_orders"] == [3] and inv_a["rank"] == 4, "Float-free 142857 missed order 3")
        require(audit_cyclic_tomography_mask([1, 1, 0, 0])["blind_cyclotomic_orders"] == [2], "Period-4 [1,1,0,0] blind order [2]")
        require(audit_cyclic_tomography_mask([1, 0, 1, 0])["blind_cyclotomic_orders"] == [4], "Period-4 [1,0,1,0] blind order [4]")
        # Eq. (74) monic blind-factor trichotomy across all 66 (m, b) pairs in Q[z]
        checked_eq74 = 0
        for mm in (4, 6, 8, 9, 10, 12):
            for bb in (-3, -1, 0, 1, 2, 3, 4, 5, 6, 8, 12):
                tr = audit_floor_quotient_blind_trichotomy_eq74(mm, bb)
                require(tr["trichotomy_exact"], f"Eq 74 trichotomy failed at ({mm},{bb})")
                checked_eq74 += 1
        require(checked_eq74 == 66, "Expected 66 Eq. 74 trichotomy pairs")
        # Concrete blind-tread collision {0,2,2} vs {1,2,3} at (m=4, b=2, t=0) unblinded at b'=6
        c1, c2 = (1, 0, 2, 0), (0, 1, 1, 1)
        y_coll_1 = translated_block_quotient_sums(4, 2, 0, c1)
        y_coll_2 = translated_block_quotient_sums(4, 2, 0, c2)
        require(y_coll_1 == y_coll_2 == (2, 2, 1, 1), "Expected blind-tread collision (2,2,1,1)")
        yp_1 = translated_block_quotient_sums(4, 6, 0, c1)
        yp_2 = translated_block_quotient_sums(4, 6, 0, c2)
        inv1 = invert_base_shear_eq75(4, 2, 1, 0, y_coll_1, yp_1)
        inv2 = invert_base_shear_eq75(4, 2, 1, 0, y_coll_2, yp_2)
        require(inv1["forward_compatible"] and tuple(int(v) for v in inv1["recovered_counts"]) == c1, "Eq 75 unblind c1")
        require(inv2["forward_compatible"] and tuple(int(v) for v in inv2["recovered_counts"]) == c2, "Eq 75 unblind c2")
        # Forward compatibility catches common-mode corruption y + delta, y' + delta
        bad_inv = invert_base_shear_eq75(4, 2, 1, 0, (3, 2, 1, 1), (7, 9, 3, 6))
        require(bad_inv["common_mode_corruption_detected"] and not bad_inv["forward_compatible"], "Common-mode trap missed")
        # Exhaustive shear sweep across all blind regimes
        rng = random.Random(20261121)
        for mm, bb in ((4, 0), (4, 1), (4, 2), (6, 2), (6, 3), (8, 4), (9, 3), (12, 4), (7, -2)):
            for t_blk in (-2, 0, 1, 3):
                for h_sh in (-2, 1):
                    ct = tuple(rng.randint(0, 6) for _ in range(mm))
                    y0 = translated_block_quotient_sums(mm, bb, t_blk, ct)
                    yh = translated_block_quotient_sums(mm, bb + mm * h_sh, t_blk, ct)
                    rec = invert_base_shear_eq75(mm, bb, h_sh, t_blk, y0, yh)
                    require(rec["forward_compatible"] and tuple(int(x) for x in rec["recovered_counts"]) == ct, "Shear regime failed")
        # Matrix-free pair-field triangle reduction (Eqs. 76-77): ALL 1,024 at r=3 and 64 at r=4
        rec_r3 = 0
        for dm in range(128):
            if popcount(dm) & 1:
                continue
            sd = 0
            for s in range(1, 8):
                if (dm >> (s - 1)) & 1:
                    sd ^= s
            for cm in range(128):
                sc = 0
                for s in range(1, 8):
                    if (cm >> (s - 1)) & 1:
                        sc ^= s
                if sd == sc:
                    pf = reconstruct_pair_field_triangle_free(3, dm, cm)
                    require(pf["compatible"] and pf["exact_DC_match"], f"Pair-field r=3 failed at ({dm},{cm})")
                    rec_r3 += 1
        require(rec_r3 == 1024, "Expected all 1,024 compatible (d,c) pairs at r=3")
        incomp = reconstruct_pair_field_triangle_free(3, 1, 0)
        require(not incomp["compatible"], "Incompatible parity must be rejected")
        for trial in range(64):
            f_rand = (1 << (trial % 210)) ^ (1 << ((trial * 17 + 5) % 210)) ^ (1 << ((trial * 53 + 11) % 210))
            dm4, cm4 = 0, 0
            pairs4 = [(u, v) for u in range(1, 16) for v in range(1, 16) if u != v]
            for ip, (u, v) in enumerate(pairs4):
                if (f_rand >> ip) & 1:
                    dm4 ^= (1 << (u - 1)) ^ (1 << (v - 1))
                    cm4 ^= 1 << ((u ^ v) - 1)
            pf4 = reconstruct_pair_field_triangle_free(4, dm4, cm4)
            require(pf4["compatible"] and pf4["exact_DC_match"] and pf4["joint_rank"] == 25, "Pair-field r=4 failed")

    run_suite("37_float_free_eq74_eq75_pair_field", s37)

    # 38. Centered Dirichlet Green's Kernel T(s), C^2=(s/2)T, 3:1 Split & Universal Unit Trace
    def s38() -> None:
        all_alpha = set()
        for s_val in range(2, 13):
            gk = dirichlet_greens_carry_kernel(s_val)
            require(gk["C_times_CT_equals_sK"] and gk["two_C2_equals_sT"], f"Dirichlet kernel C identity failed at s={s_val}")
            require(gk["frobenius_3_to_1_split"], f"3:1 Frobenius split failed at s={s_val}")
            require(gk["active_inverse_exact"] and gk["universal_unit_trace"] == Fraction(1), f"Unit trace failed at s={s_val}")
            require(gk["determinant_formula_exact"], f"det(T_+) failed at s={s_val}")
            if s_val == 2:
                require(gk["scaled_inverse_alphabet"] == [4], "Expected [[4]] at s=2")
            else:
                all_alpha.update(gk["scaled_inverse_alphabet"])
        require(all_alpha == {-1, 0, 1, 2, 3}, "Scaled inverse alphabet for s>=3 must equal {-1,0,1,2,3}")

    run_suite("38_dirichlet_greens_carry_unit_trace", s38)

    # 39. Theorem 17: Cographic Cut-Distance Fault Decoder & L1c Subnetwork Immunity
    def s39() -> None:
        # 1. Diamond (lambda=2) with +5 fault on (2,3): L2 smears (0,3,7,10) to (0,29/8,51/8,25/2),
        #    while cographic decoder finds exact 2-hypothesis fiber and L1c proves phi_1=3, phi_2=7 immune!
        diamond = [(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 8), (1, 2, 4)]
        dec_d = sparse_cographic_fault_decode(4, diamond, max_faults=2)
        require(dec_d["cut_distance_lambda"] == 2 and dec_d["status"] == "cut_coset_tied_l1c_partial_immunity", "Diamond cut distance")
        require(dec_d["l2_smeared_potential_phi"] == (Fraction(0), Fraction(29, 8), Fraction(51, 8), Fraction(25, 2)), "Expected L2 smear")
        immune_map = {item["vertex"]: item["phi"] for item in dec_d["l1c_immune_vertices"]}
        require(immune_map[1] == Fraction(3) and immune_map[2] == Fraction(7), "Vertices 1,2 must be exact L1c immune")
        require(any(len(sc) == 1 for sc in dec_d["recommended_calibration_probe"]), "Need 1-edge calibration probe on diamond")

        # 2. K_4 (lambda=3): uniquely recovers every single-edge arbitrary rational fault (0 smearing)
        k4_phi = (Fraction(0), Fraction(5, 2), Fraction(-3, 4), Fraction(7))
        k4_base = [(u, v, k4_phi[v] - k4_phi[u]) for u, v in combinations(range(4), 2)]
        for bad_idx in range(len(k4_base)):
            corrupt = [(u, v, w + (Fraction(19, 5) if i == bad_idx else 0)) for i, (u, v, w) in enumerate(k4_base)]
            dec_k4 = sparse_cographic_fault_decode(4, corrupt, max_faults=2)
            require(dec_k4["cut_distance_lambda"] == 3 and dec_k4["within_unique_radius"], "K4 lambda=3 check")
            require(dec_k4["status"] == "unique_fault_recovered" and dec_k4["hypotheses"][0]["potential_phi"] == k4_phi, f"K4 failed on edge {bad_idx}")

        # 3. K_6 (15 edges, lambda=5): uniquely recovers TWO simultaneous arbitrary faults!
        k6_phi = tuple(Fraction(k * 3, k + 1) for k in range(6))  # gauge-pinned phi[0] = 0
        k6_base = [(u, v, k6_phi[v] - k6_phi[u]) for u, v in combinations(range(6), 2)]
        for e_a, e_b in ((0, 14), (2, 11), (5, 9)):
            corrupt6 = [
                (u, v, w + (Fraction(13, 3) if i == e_a else (Fraction(-7, 2) if i == e_b else 0)))
                for i, (u, v, w) in enumerate(k6_base)
            ]
            dec_k6 = sparse_cographic_fault_decode(6, corrupt6, max_faults=2)
            require(dec_k6["cut_distance_lambda"] == 5 and dec_k6["unique_fault_correction_radius"] == 2, "K6 cut distance lambda=5")
            require(dec_k6["within_unique_radius"] and dec_k6["status"] == "unique_fault_recovered", "K6 2-fault unique radius")
            require(dec_k6["hypotheses"][0]["potential_phi"] == k6_phi, "K6 exact zero-smearing potential failed")

    run_suite("39_cographic_cut_fault_and_l1c_immunity", s39)

    # 40. Theorem 18: Cocircuit-nKot-Horn Deficiency, 0-Hallucination Polarization & Empirical Law Tri-Decomposer
    def s40() -> None:
        # [7,4,3] parity checks from dual simplex (0x0F, 0x33, 0x55 -> wait: canon dual masks 0b1010101=0x55? No, dual of [7,4,3] WORKSPACE_MASKS)
        # Canonical parity check rows for WORKSPACE_MASKS [7,4,3]: positions 0..6 indexed by (1..7)
        h7_rows = [0b1010101, 0b1100110, 0b1111000]
        c7 = linear_code_cocircuit_nkot_census(h7_rows, 7)
        require(c7["code_size"] == 16 and c7["dual_cocircuit_count"] == 7, "[7,4,3] dual has 7 cocircuits")
        require(c7["formula_exact"] and c7["actual_nkot_count"] == 56, "Expected 7*8 = 56 cocircuit nKots on [7,4,3]")
        require(c7["horn_comparison"]["positive_horn_hallucination_count"] == 28, "Expected 44 - 16 = 28 Horn hallucinations on [7,4,3]")
        require(c7["horn_comparison"]["polarized_exact_zero_hallucination"], "Polarization must give 0 hallucinations on [7,4,3]")

        # Extended [8,4,4] (all-ones parity + extended Fano dual -> 14 weight-4 cocircuits -> 112 nKots, 36 Horn hallucinations)
        h8_rows = [0xFF] + h7_rows  # bit 7 is overall parity check 0x80? Actually overall parity + bits 0..6 XOR!
        # Let's extend via actual CODEWORDS8 parity checks: columns j in 0..7 satisfy bit k of (j^0) and overall 1
        h8_cols = [
            sum((((j) >> b) & 1) << j for j in range(8)) for b in range(3)
        ] + [0xFF]
        c8 = linear_code_cocircuit_nkot_census(h8_cols, 8)
        require(c8["code_size"] == 16 and c8["dual_cocircuit_count"] == 14, "[8,4,4] dual has 14 weight-4 cocircuits")
        require(c8["formula_exact"] and c8["actual_nkot_count"] == 112, "Expected 14*8 = 112 nKots on [8,4,4]")
        require(c8["horn_comparison"]["positive_horn_hallucination_count"] == 36, "Expected 52 - 16 = 36 Horn hallucinations on [8,4,4]")
        require(c8["horn_comparison"]["polarized_exact_zero_hallucination"], "Polarization must give 0 hallucinations on [8,4,4]")

        # Empirical Law Tri-Decomposer on 5-variable table with Horn + F_2 conservation + Asymmetric exclusion
        mixed_rows = [
            (x0, x1, x2, x3, x4)
            for x0, x1, x2, x3, x4 in product((0, 1), repeat=5)
            if not (x0 == 1 and x1 == 1 and x2 == 0)  # Horn rule: x0 & x1 => x2
            and ((x2 ^ x3 ^ x4) == 0)                  # Hidden F_2 conservation: x2 ^ x3 ^ x4 == 0
            and not (x0 == 0 and x1 == 1 and x3 == 1)  # Asymmetric exclusion not collapsing (x2,x3,x4)
        ]
        laws = decompose_empirical_laws(mixed_rows, col_names=("x0", "x1", "x2", "x3", "x4"))
        require(laws["support_reconstruction_exact"] and laws["polarized_zero_hallucination"], "Law reconstruction exact")
        require(any(set(imp["premise"]) == {"x0", "x1"} and "x2" in imp["implies"] for imp in laws["positive_horn_implications"]), "Missed Horn rule")
        require(any(set(pl["columns"]) == {"x2", "x3", "x4"} and pl["conserved_parity_mod2"] == 0 for pl in laws["f2_affine_parity_laws"]), "Missed F_2 parity conservation")
        require(len(laws["asymmetric_irreducible_nkots"]) >= 2, "Missed asymmetric non-XOR nKots")

    run_suite("40_cocircuit_nkot_horn_law_decomposer", s40)

    # 41. Continuous Cleave Seam Bridge & R35 S3/S4/S5 Monotonicity + Berkson Collider Minor
    def s41() -> None:
        # Raw floats classify as ADDRESS -> plan_target_probes returns status="impossible"
        cont_rows = [
            [Fraction(11, 10), "A"],
            [Fraction(14, 10), "A"],
            [Fraction(22, 10), "A"],
            [Fraction(28, 10), "B"],
            [Fraction(33, 10), "B"],
        ]
        sc_raw = PreparedScene(cont_rows, ("reading", "state"))
        require(sc_raw.classify_columns()["reading"]["role"] == "ADDRESS", "Continuous unique values trigger ADDRESS")
        require(sc_raw.plan_target_probes("state")["status"] == "impossible", "Raw continuous scene hits ADDRESS blindspot")
        # Cowork with Hol_{(a,b)} cleave (step=1): bin [2, 3) collides 2.2 (A) vs 2.8 (B), resolved by *__res!
        lifted, cmeta = PreparedScene.from_continuous_cleave(cont_rows, ("reading", "state"), target_col="state", step=1)
        require(cmeta["zero_loss_all_columns"] and lifted.classify_columns()["reading__quot"]["role"] == "READER", "Cleave lifts to READER")
        seam = lifted.resolve_cleave_seam_collisions("state", cmeta)
        require(seam["seam_resolved_by_residual"], "Residual must resolve bin-2 seam collision")
        require(seam["seam_resolutions"][0]["resolutions"][0]["thresholds"][0]["midpoint_threshold"] == Fraction(5, 2), "Exact seam threshold 5/2")

        # R35 S1 vs S4 Berkson collider minor under restriction X + Y <= 1
        berk_rows = [
            [0, 0, "ok"],
            [0, 1, "edge"],
            [1, 0, "edge"],
            [1, 1, "high"],
        ]
        sc_berk = PreparedScene(berk_rows, ("X", "Y", "Z"))
        mon = sc_berk.audit_restriction_monotonicity(["X"], ["Y"], [0, 1, 2], rest_cols=("Z",), target_col="Z")
        require(mon["s1_target_monotone_preserved"] is True and mon["target_sufficient_after"] is True, "S1 target sufficiency must remain downward-monotone")
        # Marginally on (X, Y), full product factorizes while restricting to X + Y <= 1 breaks S4 with det H == -1
        sc_xy = PreparedScene([r[:2] for r in berk_rows], ("X", "Y"))
        mon_xy = sc_xy.audit_restriction_monotonicity(["X"], ["Y"], [0, 1, 2])
        require(mon_xy["before_count_audit"]["counts_factorize"] and not mon_xy["after_count_audit"]["counts_factorize"], "Filtering broke independence (S4)")
        require((not mon_xy["s4_rectangular_restriction"]) and mon_xy["collider_minor_witnesses"][0]["det2"] == -1, "Missing det=-1 Berkson collider minor")

        # R35 S3 vs S5 pipeline transport on Z_5^4 (full 625 states)
        dom4 = list(product(range(5), repeat=4))
        # S3 state merge destroys target
        s3 = audit_pipeline_chart_transport(dom4, lambda x: x[0], lambda x: (x[1], x[2], x[3]))
        require(s3["s3_permanent_target_obstruction"], "Dropping x0 must trigger S3 target obstruction")
        # S5 upper-triangular shear z_i = sum_{j>=i} x_j mod 5 shifts local coordinate probe width 1 -> 4, rescued by z_0 - z_1
        shear = lambda x: tuple(sum(x[i:]) % 5 for i in range(4))
        s5_coords = audit_pipeline_chart_transport(
            dom4, lambda x: x[0], shear,
            chart_probes=[lambda z, k=k: z[k] for k in range(4)],
        )
        s5_diff = audit_pipeline_chart_transport(
            dom4, lambda x: x[0], shear,
            chart_probes=[lambda z: (z[0] - z[1]) % 5, lambda z: z[0]],
        )
        require((not s5_coords["s3_permanent_target_obstruction"]) and s5_coords["s5_chart_probe_min_width"] >= 2, "Shear increases local probe width")
        require(s5_diff["s5_chart_probe_min_width"] == 1 and s5_diff["s5_minimal_probe_indices"] == (0,), "Full-turn difference restores width 1")

    run_suite("41_continuous_cleave_and_r35_s3_s4_s5", s41)

    # 42. Carl de Boor Coalescing Divided Differences & Confluent Cauchy-Jacobi Pole Inversion
    def s42() -> None:
        # 1. Exact division-free D_r P on completely coalesced nodes
        poly = (Fraction(2), Fraction(-3), Fraction(5), Fraction(1, 2))  # 2 - 3x + 5x^2 + (1/2)x^3
        x_coal = Fraction(3, 2)
        d3 = de_boor_poly_divided_difference(poly, [x_coal, x_coal, x_coal, x_coal])
        require(d3 == Fraction(1, 2), "3rd divided difference of cubic must equal leading coeff 1/2 even at coalesced nodes")
        # 2. Black-box rational R(x) = (3x^2 - 5x + 2) / ((x - 2)^2 * (x + 1/3))
        p_true = (Fraction(2), Fraction(-5), Fraction(3))
        # Q(x) = (x - 2)^2 * (x + 1/3) = (x^2 - 4x + 4)(x + 1/3) = 4/3 - 11/3 x - 11/3 x^2 + x^3? Let's expand:
        # 4*(1/3)=4/3; (4*1 - 4/3)=8/3 wait: (4 - 4x + x^2)(1/3 + x) = 4/3 + (4 - 4/3)x + (1/3 - 4)x^2 + x^3 = 4/3 + 8/3 x - 11/3 x^2 + x^3
        q_true = (Fraction(4, 3), Fraction(8, 3), Fraction(-11, 3), Fraction(1))
        # Distinct irregular nodes
        irr_nodes = [Fraction(-2), Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(1), Fraction(3)]
        irr_vals = [_eval_poly_q(p_true, x) / _eval_poly_q(q_true, x) for x in irr_nodes]
        inv_irr = invert_rational_poles_cauchy_jacobi(irr_nodes, irr_vals, 2, 3)
        require(inv_irr["status"] == "ok" and inv_irr["sample_reconstruction_exact"], "Irregular rational fit failed")
        require(inv_irr["recovered_Q_coeffs"] == q_true and inv_irr["recovered_P_coeffs"] == p_true, "P, Q mismatch")
        require(inv_irr["recovered_poles"] == [(Fraction(-1, 3), 1), (Fraction(2), 2)], "Poles multiplicity mismatch")
        # Coalesced Hermite jets via Taylor power series quotient around x=0 (mult 3), x=1 (mult 2), x=-1 (mult 1)
        def local_jets(x0: Fraction, k_cnt: int) -> list[Fraction]:
            ps = [de_boor_poly_divided_difference(p_true, [x0] * (k + 1)) for k in range(k_cnt)]
            qs = [de_boor_poly_divided_difference(q_true, [x0] * (k + 1)) for k in range(k_cnt)]
            out_j: list[Fraction] = []
            for k in range(k_cnt):
                rem = ps[k] - sum((out_j[j] * qs[k - j] for j in range(k)), Fraction(0))
                out_j.append(rem / qs[0])
            return out_j
        jets = {
            Fraction(0): local_jets(Fraction(0), 3),
            Fraction(1): local_jets(Fraction(1), 2),
            Fraction(-1): local_jets(Fraction(-1), 1),
        }
        inv_coal = invert_rational_poles_cauchy_jacobi(
            [Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(1), Fraction(-1)], jets, 2, 3
        )
        require(inv_coal["status"] == "ok" and inv_coal["recovered_Q_coeffs"] == q_true, "Confluent Hermite Q failed")
        # S3 state merge detection on conflicting duplicate nodes
        s3_tab = confluent_divided_difference_table([0, 0, 1], [5, 6, 7])
        require(s3_tab["status"] == "s3_state_merge_contradiction", "Conflicting duplicate x must flag S3")

    run_suite("42_de_boor_coalescing_cauchy_jacobi", s42)

    # 43. Theorem 19: 1.000x [8,4,4] EpochInverse Stream Journal & O(1) 2-Byte Random Access
    def s43() -> None:
        # Mix all 256 byte values plus repeated codeword bursts triggering null-pin closures S -> 0
        payload = bytes(range(256)) + bytes(CODEWORDS8[i % 16] for i in range(64)) + b"PRCT_COWORK_4096"
        enc = epoch_inverse_844_encode(payload, s0=0x3C)
        require(enc["size_ratio"] == Fraction(1, 1) and enc["encoded_bytes_len"] == len(payload), "Expected exact 1.000x stream length")
        require(enc["null_pin_closure_count"] >= 1, "Expected null-pin [8,4,4] closure reset")
        dec = epoch_inverse_844_decode(enc["encoded"], s0=0x3C)
        require(dec == payload, "Sequential EpochInverse decode mismatch")
        # Theorem 19: verify O(1) 2-byte random access at EVERY index t = 0..len(payload)-1
        ra_ok = all(
            epoch_inverse_844_random_access(enc["encoded"], t, s0=0x3C) == payload[t]
            for t in range(len(payload))
        )
        require(ra_ok, "O(1) 2-byte random-access inversion failed")

    run_suite("43_epoch_inverse_844_o1_random_access", s43)

    # 44. Unified End-to-End Coworking Auto-Orchestrator Across All 5 Modalities
    def s44() -> None:
        # 1. Table modality: continuous column colliding at step=1 -> Hol_{(a,b)} cleave -> seam split
        cw_tbl = cowork_auto_pipeline(
            [[Fraction(21, 10), 0], [Fraction(24, 10), 0], [Fraction(27, 10), 1], [Fraction(32, 10), 1]],
            col_names=("sensor_x", "label"), target_col="label", cleave_step=1,
        )
        require(cw_tbl["mode"] == "table" and cw_tbl["continuous_cleave"]["seam_resolution"]["seam_resolved_by_residual"], "Cowork table seam failed")
        # 2. Mesh modality: K_6 with 2 faults -> Hodge curl != 0 -> cographic unique recovery
        phi6 = tuple(Fraction(k * 2) for k in range(6))  # gauge-pinned phi[0] = 0
        edges6 = [(u, v, phi6[v] - phi6[u] + (11 if idx == 1 else (-5 if idx == 12 else 0))) for idx, (u, v) in enumerate(combinations(range(6), 2))]
        cw_mesh = cowork_auto_pipeline(edges6, max_faults=2)
        require(cw_mesh["mode"] == "mesh" and cw_mesh["cographic_fault_decode"]["hypotheses"][0]["potential_phi"] == phi6, "Cowork K6 mesh failed")
        # 3. Tomography modality: (m=4, b=2) blind tread -> Eq.74 repunit + Eq.75 unblinded shear recovery
        c_vec = (2, 0, 1, 3)
        y_m = translated_block_quotient_sums(4, 2, 0, c_vec)
        y_mh = translated_block_quotient_sums(4, 6, 0, c_vec)
        cw_tom = cowork_auto_pipeline(list(y_m), shear_m=4, shear_b=2, shear_h=1, t_block=0, y_sheared=y_mh)
        require(cw_tom["mode"] == "tomography" and not cw_tom["cyclic_tomography"]["invertible"], "Expected blind rank<m")
        require(tuple(int(v) for v in cw_tom["eq75_shear_inversion"]["recovered_counts"]) == c_vec, "Cowork Eq.75 shear failed")
        # 4. Residuals modality: Delta^3 != 0 -> auto-discovers rational pole R(x) = (x+1)/((x-2)(x-5)) from samples
        x_pts = [Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(3), Fraction(4), Fraction(6)]
        r_vals = [(x + 1) / ((x - 2) * (x - 5)) for x in x_pts]
        cw_res = cowork_auto_pipeline(r_vals, x_nodes=x_pts)
        require(cw_res["mode"] == "residuals" and "auto_discovered_rational_law" in cw_res, "Cowork auto rational cascade failed")
        require(cw_res["auto_discovered_rational_law"]["recovered_poles"] == [(Fraction(2), 1), (Fraction(5), 1)], "Cowork rational poles mismatch")
        # 5. Stream modality: Automaton256 -> Arena4096 -> EpochInverse 1.000x O(1) -> Golay anchor
        cw_str = cowork_auto_pipeline(b"PRCT_COWORK_CLOSED_LOOP_2026")
        require(cw_str["mode"] == "stream" and cw_str["epoch_inverse_844"]["o1_two_byte_random_access_exact"], "Cowork stream failed")

    run_suite("44_cowork_end_to_end_orchestrator", s44)

    # 45. (NOT, N'T, UN) Timing, Jitter, Carry Wander, NOT-Flush Stabilization & Glossary
    def s45() -> None:
        # 1. All 15 nonzero [8,4,4] codeword slips missed by syndrome-only, rescued 15/15 across 8 horizons
        nonzero_cws = [(sec_idx, cw) for sec_idx, cw in enumerate(CODEWORDS8) if cw != 0]
        require(len(nonzero_cws) == 15, "Expected 15 nonzero RM(1,3) codewords")
        for sec_idx, cw in nonzero_cws:
            for h in range(8):
                rw = retime_8lane_untime_window(
                    cw, 0, (1, 1, 1, 1, 0, 0, 0, 0), section=sec_idx, horizon=h
                )
                require(rw["syndrome_only_blind_to_slip"] and rw["syndrome_only_guess"] == 0, "Syndrome-only must be blind")
                require(rw["exact_rescue_when_section_matched"] is True, f"AFT^UN failed at sec={sec_idx}, h={h}")
                require(rw["nt_alias_count"] == 15 and rw["not_quiet_lanes_mask"] == (0xFF ^ cw), "NOT/N'T fiber mismatch")
        # Exhaustive 128-chart (16 sections x 8 horizons) for noisy slip 0x55 ^ 0x04 = 0x51
        for sec_idx in range(16):
            for h in range(8):
                rw2 = retime_8lane_untime_window(0x51, 0x00, (1, 0, 1, 0, 1, 0, 1, 0), section=sec_idx, horizon=h)
                require(
                    rw2["aft_xor_decoded_in_codewords"]
                    and rw2["un_in_codewords8"]
                    and rw2["for_aft_un_equals_whole"]
                    and rw2["returned_slip"] == 0x51
                    and rw2["exact_rescue_all_charts"],
                    f"128-chart exact closure failed at sec={sec_idx}, h={h}",
                )

        # 2. Continuous arrival jitter vs linear drift vs full-turn UN slips vs PC14 reorder
        tj = decompose_jitter_vs_drift_and_carry([0, 105, 196, 304, 397, 500], period=100, jitter_bound=5)
        require(tj["pc14_order_monotonic"] and tj["mean_drift_per_step"] == 0, "Zero-drift check failed")
        require(tj["ll19_within_2J_window"] is True and tj["ll19_max_abs_step_residual"] <= 10, "LL19 2J bound failed")
        require(len(tj["not_opposite_sign_flip_steps"]) >= 3 and tj["diagnosis"] == "pure_bounded_jitter_zero_drift", "Jitter classification")
        require(not tj["has_un_period_slip"] and tj["un_full_turn_slips"] == (0, 0, 0, 0, 0, 0), "Pure jitter must not trigger UN slip")

        t_un = decompose_jitter_vs_drift_and_carry([0, 100, 300, 400], period=100)
        require(t_un["has_un_period_slip"] and t_un["un_full_turn_slips"] == (0, 0, 1, 1), "UN full-turn slip failed")
        require(set(t_un["nt_wrapped_phases_mod_P"]) == {Fraction(0)}, "Modulo-P collision failed")

        t_pc14 = decompose_jitter_vs_drift_and_carry([0, 110, 95, 200], period=100)
        require(not t_pc14["pc14_order_monotonic"] and t_pc14["pc14_inversion_steps"] == (2,), "PC14 inversion detection")

        # 3. Work-count carry-phase wander Phi_m(d+e) == Phi_m(d) + R^d Phi_m(e)
        fixed_c = decompose_jitter_vs_drift_and_carry([0, 100, 200, 300], period=100, work_counts=[8, 16, 24, 32], carry_modulus=8)
        var_c = decompose_jitter_vs_drift_and_carry([0, 100, 200, 300], period=100, work_counts=[7, 10, 15, 22], carry_modulus=8)
        require(fixed_c["carry_phase_wander"]["twisted_cocycle_exact"] and fixed_c["carry_phase_wander"]["fixed_epoch_aligned"], "Fixed epoch alignment")
        require(var_c["carry_phase_wander"]["twisted_cocycle_exact"] and var_c["carry_phase_wander"]["nt_carry_wander_present"], "Variable carry wander")

        # 4. Delayed feedback tau=4, g=17/25: naive diverges, NOT-flush contracts monotonically
        fb = stabilize_delayed_feedback_not_flush(initial_error=540, steps=24, delay_tau=4)
        require(fb["naive_diverged_past_initial"] and fb["naive_peak_abs"] > 540, "Expected naive tau=4 divergence")
        require(fb["monotone_nonincreasing_abs"] and fb["zero_overshoot_sign_flips"], "NOT-flush monotonicity failed")
        require(fb["flushed_peak_abs"] == 540 and abs(fb["flushed_final_error"]) < Fraction(1, 2), "NOT-flush convergence failed")
        require(fb["initial_frobenius_complement"] == 53, "Sylvester Frobenius complement mismatch")

        # 5. Cross-field glossary (47 entries + verified symbol lookup) & cowork timing modality
        gl = lookup_glossary()
        require(gl["count"] == 47 and len(gl["entries"]) == 47, "Expected 47 glossary entries")
        globs = globals()
        for term_k, entry in gl["entries"].items():
            for fld in ("plain_english", "formula", "statistics_ml", "signal_control_timing", "databases_systems_coding", "physics_applied_math", "python_symbols"):
                require(bool(entry.get(fld)), f"Missing glossary field {fld} on {term_k}")
            for sym_raw in entry["python_symbols"].split(","):
                sym = sym_raw.strip()
                if "." in sym:
                    cls_n, attr_n = sym.split(".", 1)
                    require(cls_n in globs and hasattr(globs[cls_n], attr_n), f"Missing attribute symbol {sym} in glossary[{term_k}]")
                else:
                    require(sym in globs, f"Missing symbol {sym} in glossary[{term_k}]")
        require(lookup_glossary("UN")["matched"] == ["UN"], "Glossary lookup('UN') failed")

        cw_tm = cowork_auto_pipeline({
            "arrivals": [0, 105, 196, 304, 397, 500],
            "period": 100,
            "jitter_bound": 5,
            "affected8": 0x0F,
            "expected8": 0x00,
            "section": CODEWORDS8.index(0x0F),
            "horizon": 3,
            "delay_tau": 4,
            "include_lag_and_chiral": True,
        })
        require(cw_tm["mode"] == "timing", "Cowork timing auto-detect failed")
        require(cw_tm["timing_jitter"]["lane8_untime"]["exact_rescue_when_section_matched"] is True, "Cowork 8-lane rescue")
        require(cw_tm["timing_jitter"]["arrival_timing"]["mean_drift_per_step"] == 0, "Cowork LL19 timing")
        require(cw_tm["timing_jitter"]["delayed_feedback"]["monotone_nonincreasing_abs"], "Cowork NOT-flush")
        require(cw_tm["timing_jitter"]["lag_and_chiral_ring"]["dynamic_crossing_trap"]["unblinded_ratio_nu2_over_nu8"] == 4, "Cowork lag crossing")

    run_suite("45_not_nt_un_timing_and_jitter_differentials", s45)

    # 46. Integer-Tick AutoTimingWindow (255 Masks), Replay Guard, mod-10 NULL!=VOID & Continuous Lag/Chiral Ring
    def s46() -> None:
        exp0 = (100, 200, 300, 400, 500, 600, 700, 800)
        per0 = (24, 24, 24, 24, 48, 48, 48, 48)
        frozen_failed = 0
        syn_only_missed = 0
        untime_locked = 0
        for mask in range(1, 256):
            arr = tuple(exp0[i] + ((3 * i + 5) if ((mask >> i) & 1) else 0) for i in range(8))
            obs = observe_8lane_integer_ticks(arr, exp0, per0, section=mask % 16, horizon=mask % 8)
            if obs["frozen_nominal_failed"]:
                frozen_failed += 1
            if obs["law4_codeword_slip"] and obs["syndrome_only_missed"]:
                syn_only_missed += 1
            if obs["untime_exact_lock"]:
                untime_locked += 1
        require(frozen_failed == 255 and syn_only_missed == 15 and untime_locked == 255, "255-mask integer tick rescue failed")

        # Multi-epoch chained tracking + monotonic replay rejection + mod-10 NULL != VOID
        cur_exp = exp0
        for ep in range(6):
            mask = CODEWORDS8[(ep % 15) + 1] if (ep & 1) else ((0x13 << (ep % 4)) & 0xFF)
            arr = tuple(cur_exp[i] + ((-7 if (i & 1) else 11) if ((mask >> i) & 1) else 0) for i in range(8))
            step_obs = observe_8lane_integer_ticks(
                arr, cur_exp, per0, section=ep % 16, horizon=(ep * 3) % 8,
                epoch_id=ep + 1, last_epoch_id=ep,
                mod10_channels=(None, 0, 1, 2, 3, 6, 8, 9),
            )
            require(step_obs["untime_exact_lock"] and not step_obs["replay_rejected"], f"Chained epoch {ep} failed")
            m10 = step_obs["mod10_audit"]
            require(
                m10["null_count"] == 1
                and m10["void_count"] == 1
                and m10["null_distinct_from_void"]
                and m10["active_complement_sum_9_exact"],
                "mod10 NULL != VOID or complement failed",
            )
            cur_exp = step_obs["untime_next"]
        replay = observe_8lane_integer_ticks(cur_exp, cur_exp, per0, epoch_id=5, last_epoch_id=5)
        require(replay["replay_rejected"] is True, "Duplicate epoch_id replay must be rejected")

        # Continuous dynamic crossing (K_2 vs K_8), skew gyrator J, zero-jitter singular Schur,
        # scale-before-floor commutator, and chiral FOR^AFT <7,10> Frobenius NOT ring
        lc = audit_continuous_lag_and_chiral_jitter()
        dt = lc["dynamic_crossing_trap"]
        require(
            dt["static_schur_E2_equals_E8"]
            and dt["static_conditional_mean_match"]
            and dt["crossing_gap_abs"] < 1e-12
            and dt["log_derivative_rates"] == (Fraction(-2), Fraction(-8))
            and dt["unblinded_ratio_nu2_over_nu8"] == Fraction(4),
            "K_2 vs K_8 dynamic crossing unblinding failed",
        )
        require(lc["skew_gyrator_lag"]["skew_omega_recovered"], "Skew gyrator J recovery failed")
        jfs = lc["jitter_free_singular_schur"]
        require(
            jfs["tikhonov_jitter_added"] == 0
            and jfs["consistent_range_zero"]
            and jfs["inconsistent_rejected"]
            and jfs["exact_conditional_variance"] == Fraction(1),
            "Jitter-free singular Schur check failed",
        )
        require(lc["scale_floor_commutator"]["identity_exact_full_period"], "Scale-floor timing commutator failed")
        cr = lc["chiral_for_aft_ring"]
        require(
            cr["total_cost_conserved"]
            and cr["frobenius_53_ring_invariant_ok"]
            and cr["static_skew_ratio"] > Fraction(5, 2)
            and cr["chiral_skew_ratio"] < Fraction(23, 20)
            and cr["midi_6phase_shifts_triggered"] > 0,
            "Chiral FOR^AFT <7,10> ring scheduler failed",
        )

    run_suite("46_integer_tick_autotiming_lag_crossing_and_chiral_ring", s46)

    # 47. Inline Egyptian Aha (RMP 24–38, Two-Trial Secant), Rhind 2/n Odd Split, Sylvester & Horus Dyadic
    def s47() -> None:
        rmp24 = egyptian_aha_inline("x + 1/7*x = 19")
        require(rmp24["aha_solution"] == Fraction(133, 8) and rmp24["skm_closed_exact"], "RMP 24 failed")
        rmp26 = egyptian_aha_inline([1, Fraction(1, 4)], 15)
        require(rmp26["aha_solution"] == Fraction(12, 1) and rmp26["skm_closed_exact"], "RMP 26 failed")
        rmp31 = egyptian_aha_inline("aha + 2/3*aha + 1/2*aha + 1/7*aha = 33")
        require(rmp31["aha_solution"] == Fraction(1386, 97) and rmp31["skm_closed_exact"], "RMP 31 failed")
        aff_aha = egyptian_aha_inline("3/2*x - 5/4 = 10")
        require(aff_aha["aha_solution"] == Fraction(15, 2) and aff_aha["skm_closed_exact"], "Affine aha equation failed")
        sub_aha = egyptian_aha_inline("x - 1/4*x - 1/5*x = 11")
        require(sub_aha["aha_solution"] == Fraction(20, 1) and sub_aha["skm_closed_exact"], "Subtraction aha failed")
        sec = egyptian_aha_inline((4, 3), 10, second_trial=(10, 15))
        require(sec["aha_solution"] == Fraction(15, 2) and sec["residual_0_what_is_left"] == -7, "Two-trial secant failed")

        # Rhind 2/n odd factor split across all 50 odd n in 3..101
        for n_odd in range(3, 102, 2):
            rh = _rhind_2_over_odd_n_split(n_odd)
            d_a, d_b = rh["denominators"]
            require(d_a < d_b and rh["exact_identity"], f"Rhind 2/{n_odd} split failed")
        require(_rhind_2_over_odd_n_split(7)["denominators"] == (4, 28), "Rhind 2/7 canonical (4,28) failed")

        # R/7 canonical dictionary & Sylvester greedy strict numerator descent on 1 <= a < b <= 32
        for r_v, spec_r7 in EGYPTIAN_R7_UNIT_FRACTIONS.items():
            s_r7 = sum((Fraction(1, d) for d in spec_r7["denominators"]), Fraction(0))
            require(s_r7 == Fraction(r_v, 7), f"R/7 table mismatch at {r_v}")
        for b_den in range(2, 33):
            for a_num in range(1, b_den):
                dec_s = egyptian_unit_decompose(Fraction(a_num, b_den), direction="apposed")
                require(dec_s["skm_unity_exact"], "skm unity failed")
                odd_s = dec_s["odd_displacement_first"]
                even_s = dec_s["even_placement_first"]
                require(odd_s["exact_roundtrip"] and odd_s["strictly_decreasing_numerators"], f"Sylvester failed at {a_num}/{b_den}")
                require(even_s["exact_partition"] and even_s["classic_wedjat_6part_unity"], f"Horus partition failed at {a_num}/{b_den}")
        one_sev = egyptian_unit_decompose(Fraction(1, 7), direction="even")
        require(one_sev["even_placement_first"]["binary_repeating_period"] == 3, "1/7 binary period should be 3")

    run_suite("47_egyptian_aha_rhind_horus_and_skm", s47)

    # 48. Odd Displacement-First vs. Even Placement-First & 10-Op Universal Offset Block + Helly-2
    def s48() -> None:
        comp = compare_odd_displacement_vs_even_placement(mask8=0x35, m_odd=7, m_even=8, d_step=3, int_sample=13)
        cen = comp["fano_allway_census"]
        require(
            cen["total_cells_256x7"] == 1792
            and cen["odd_subsets_nonzero_all7"] == 128
            and cen["even_rank4_cosets_432"] == 14
            and cen["even_rank4_tetrahedra_441"] == 56
            and cen["sample_complement_crossings_match"]
            and cen["sample_complement_delta_negated"],
            "All-way Fano odd vs even census failed",
        )
        ct = comp["code_tower_and_layer_atlas"]
        require(
            ct["h9_syndrome_zero"]
            and ct["gf8_midy_unvisited_alpha2"] == 4
            and ct["gf8_half_diffs"] == (4, 4, 4)
            and ct["farey_mediant_cut_word_10_7"] == (1, 1, 2, 1, 2, 1, 2),
            "Code tower / GF(8) / Farey check failed",
        )
        for r_b in (0, 1):
            for d4 in range(16):
                require(h9_syndrome_4bit(encode_c9_horizon_word(r_b, d4)) == 0, f"H9 word failed at ({r_b},{d4})")

        for m_v in range(2, 12):
            for d_v in range(-12, 13):
                blk = universal_offset_block_10ops(m_v, d_v, b=6 if m_v == 11 else 2, carry_e=(d_v % m_v) + 1)
                require(
                    blk["op1_hermite_sum_equals_d"]
                    and blk["op1_winding_exact"]
                    and blk["op2_carry_sum_equals_e_mod_m"]
                    and blk["op3_is_permutation"]
                    and blk["op8_closed_form_matches"]
                    and blk["op9_kernel_pair"]["collides_with_d_plus_1"]
                    and blk["op9_kernel_pair"]["collides_with_d_minus_1"]
                    and blk["op10_apposition_exact"]
                    and blk["op10_two_phase_strip_inverse_exact"],
                    f"Universal offset block failed at m={m_v}, d={d_v}",
                )
                if m_v % 2 == 1:
                    require(blk["unbiased_single_offset"] == (m_v - 1) // 2, "Odd unbiased offset mismatch")
                else:
                    require(blk["unbiased_single_offset"] is None and blk["even_betwixt_center_pair"] is not None, "Even offset center mismatch")

        # Helly-2 <= 2-card interval certificate & odd (3x+1)//2 == x - ((~x)//2)
        h2 = intersect_carry_intervals([(7, 0, 3), (8, 2, 2), (11, 5, 2), (13, 1, 1)])
        require(h2["is_nonempty"] and h2["helly2_certified"] and 21 in range(h2["L_max"], h2["U_min"] + 1), "Helly-2 carry interval failed")
        for x_odd in range(-51, 52, 2):
            require(((3 * x_odd + 1) // 2) == (x_odd - ((~x_odd) // 2)), f"Odd ~x derivation failed at {x_odd}")

    run_suite("48_odd_displacement_even_placement_and_universal_block", s48)

    # 49. Apposed Remainders ("What's Left" vs "Gone -> NOT"), D59, Slice Lifecycle & 12-Blade Swiss Multitool
    def s49() -> None:
        for m_k in (2, 5, 7, 8, 9, 10, 11, 16):
            for d_k in (1, m_k // 2, m_k - 1):
                for h_k in (0, m_k - 1):
                    for x_k in (-5, 0, 7, 10):
                        ap = appose_remainders_and_not_transmutation(x_k, m_k, d_k, h_k)
                        ra = ap["remainder_vs_gone_apposition"]
                        require(
                            ra["V_plus_V_app_equals_whole_x"]
                            and ra["r_plus_r_app_equals_m_minus_1"]
                            and ra["apposed_floor_sum_zero_identity"],
                            f"Apposition identity failed at m={m_k}, d={d_k}, h={h_k}, x={x_k}",
                        )
        ap0 = appose_remainders_and_not_transmutation(23, 7, 3, 2, slice_s=4)
        require(
            ap0["remainder_vs_gone_apposition"]["plateaus_7_10_floor_vs_ceil"]["union_142857_gaps"] == (0, 3, 6, 9),
            "(7,10) plateau union failed",
        )
        require(all(st["conservation_U_plus_E_eq_4"] and st["precipitation_exact"] for st in ap0["alias_to_not_precipitation"]), "Precipitation Delta E = -Delta U failed")

        # Non-commuting Not vs n't +2 stepping across widths w in (4, 7, 8)
        for wb in (4, 7, 8):
            mod_w = 1 << wb
            mask_w = mod_w - 1
            for xv in range(0, min(64, mod_w)):
                nt_not = (mod_w - (mask_w - xv)) & mask_w
                not_nt = mask_w - ((mod_w - xv) & mask_w)
                require(((nt_not - not_nt) & mask_w) == 2, f"Not vs n't +2 failed at w={wb}, x={xv}")

        # Exhaustive D59 6-bit (64 x 64 = 4,096) asymmetric bitwise drain & slice sum B(s)
        for xb in range(64):
            for wb_mask in range(64):
                stay = xb & (~wb_mask & 0x3F)
                exited = wb_mask & (~xb & 0x3F)
                require((xb - wb_mask) == (stay - exited) == ((xb ^ wb_mask) - 2 * exited), "D59 drain failed")
        for s_k in range(1, 7):
            sl = appose_remainders_and_not_transmutation(slice_s=s_k)["slice_lifecycle_and_coannihilation"]
            require(sl["B_s_formula_matches"] and sl["slice_sum_B_s"] == s_k * (1 << (s_k - 1)), f"Slice sum B({s_k}) failed")

        # 21-Blade PRCTSwissMultitool (aspects, all 21 open_blade calls, converge, differential chain & cowork 'aha')
        aspects = PRCTSwissMultitool.aspects()
        require(len(aspects) == 21 and "21 FOLD-OUT BLADES" in PRCTSwissMultitool.format_aspects_text(), "Expected 21 multitool blades")
        for asp in aspects:
            res_b = PRCTSwissMultitool.open_blade(asp["blade"])
            require(res_b["blade"] == asp["blade"] and res_b["detail"] is not None, f"open_blade({asp['blade']}) failed")
        ch = PRCTSwissMultitool.chain("x + 1/7*x = 19", blades=("aha", "appose", "directionality"))
        require(ch["blades_executed"] == ("aha", "appose", "directionality") and ch["residual_empowered_handoffs"] == 2, "Multitool chain failed")
        cw_aha = cowork_auto_pipeline("x + 1/7*x = 19")
        require(cw_aha["mode"] == "aha" and cw_aha["egyptian_aha"]["aha_solution"] == Fraction(133, 8), "Cowork auto-detect aha failed")

    run_suite("49_apposed_remainders_not_transmutation_and_swiss_multitool", s49)

    # 50. Projective Mobius Aha (3-Trial Cross-Ratio), Pivoted Thiele CF & Homogeneous Power Aha
    def s50() -> None:
        # 1. Homographic Mobius inversion y = (3x+2)/(2x-5): pole at 5/2, asymptote y_inf = 3/2
        mb = projective_mobius_aha((0, Fraction(-2, 5)), (1, Fraction(-5, 3)), (3, 11), Fraction(25, 4))
        require(
            mb["status"] == "EXACT_FINITE_ROOT"
            and mb["aha_solution"] == Fraction(7, 2)
            and mb["hidden_pole_x"] == Fraction(5, 2)
            and mb["saturation_asymptote_y"] == Fraction(3, 2)
            and not mb["is_affine_linear"]
            and mb["skm_closed_exact"]
            and mb["linearity_bias_error"] != 0,
            "Projective Mobius cross-ratio inversion failed",
        )
        # Inline string homographic & 3-trial form via egyptian_aha_inline
        mb_str = egyptian_aha_inline("(3*x + 2)/(2*x - 5) = 25/4")
        mb_3t = egyptian_aha_inline((0, Fraction(-2, 5)), Fraction(25, 4), second_trial=(1, Fraction(-5, 3)), third_trial=(3, 11))
        require(mb_str["aha_solution"] == Fraction(7, 2) and mb_3t["aha_solution"] == Fraction(7, 2), "Inline Mobius dispatch failed")
        # Saturation asymptote target y_inf = 3/2 -> projective 1/0
        mb_sat = projective_mobius_aha((0, Fraction(-2, 5)), (1, Fraction(-5, 3)), (3, 11), Fraction(3, 2))
        require(mb_sat["status"] == "SATURATION_ASYMPTOTE_AT_INFINITY" and mb_sat["projective_solution"] == "1/0", "Saturation infinity failed")
        # Degenerate affine special case y = 4x - 7 -> pole 1/0, zero bias
        mb_aff = projective_mobius_aha((0, -7), (2, 1), (5, 13), 9)
        require(mb_aff["is_affine_linear"] and mb_aff["projective_pole"] == "1/0" and mb_aff["aha_solution"] == 4 and mb_aff["linearity_bias_error"] == 0, "Affine limit of Mobius failed")

        # 2. Pivoted Thiele rational Aha (including equal-y intermediate pole & non-staircase fallback)
        pts_22 = [(x, Fraction(x * x + 3 * x - 2, 2 * x * x - x + 5)) for x in range(-2, 5)]
        th22 = thiele_rational_aha(pts_22, eval_at=Fraction(-7, 2))
        require(
            th22["degree_pq"] == (2, 2)
            and th22["all_points_verified"]
            and th22["eval_result"]["value"] == Fraction(Fraction(49, 4) - Fraction(21, 2) - 2, Fraction(49, 2) + Fraction(7, 2) + 5),
            "Degree (2,2) Thiele rational reconstruction failed",
        )
        pts_eq = [(x, Fraction(x * x - 1, x + 3)) for x in (-1, 1, 0, 2, 4)]
        th_eq = thiele_rational_aha(pts_eq, target=0, eval_at=-3)
        require(
            th_eq["all_points_verified"]
            and th_eq["eval_result"]["is_pole"]
            and th_eq["eval_result"]["projective_value"] == "1/0"
            and th_eq["rational_poles"] == ((Fraction(-3), 1),)
            and {r for r, _ in th_eq["target_preimages"]["roots"]} == {Fraction(-1), Fraction(1)},
            "Equal-y Thiele pole/root extraction failed",
        )
        # Even non-staircase 1/(x^2 + 1) triggers Cauchy-Jacobi clean recovery
        pts_gap = [(x, Fraction(1, x * x + 1)) for x in (-2, -1, 0, 1, 2)]
        th_gap = thiele_rational_aha(pts_gap, target=Fraction(1, 5))
        require(
            th_gap["degree_pq"] == (0, 2)
            and th_gap["all_points_verified"]
            and {r for r, _ in th_gap["target_preimages"]["roots"]} == {Fraction(-2), Fraction(2)},
            "Non-staircase rational fallback failed",
        )

        # 3. Homogeneous degree-d Power Aha (Berlin Papyrus 6619 & cubic & radical)
        bp = egyptian_aha_inline("x^2 + (3/4*x)^2 = 100")
        bp_w = egyptian_aha_inline("x^2 + 9/16*x^2 = 100")
        cb = egyptian_aha_inline("x^3 + (1/2*x)^3 = 72")
        rad = homogeneous_power_aha(2, [1, Fraction(1, 2)], 10)
        require(bp["x_trial_whole"] == 4 and bp["trial_parts"] == (4, 3) and bp["rational_roots"] == (8, -8) and bp["skm_closed_exact"], "Berlin 6619 failed")
        require(bp_w["positive_root"] == 8 and cb["rational_roots"] == (4,) and cb["skm_closed_exact"], "Power weighted/cubic aha failed")
        require(rad["status"] == "EXACT_ALGEBRAIC_RADICAL" and rad["scale_power_d"] == 2 and rad["x_trial_whole"] == 2, "Algebraic radical power classification failed")

    run_suite("50_projective_mobius_thiele_and_homogeneous_power_aha", s50)

    # 51. 2^k-1 Operator Cube ([7,4,3] Fano k=3), Boolean Polarization Xi_S, 2-Jet Curvature, EM9a & Curl
    def s51() -> None:
        a3 = [
            [[1, 2], [0, 1]],
            [[2, -1], [1, 0]],
            [[1, 0], [3, -1]],
        ]
        da3 = [
            [[0, 1], [-1, 2]],
            [[1, 1], [0, -2]],
            [[2, -1], [1, 1]],
        ]
        c3 = noncommutative_operator_cube(a3, da3)
        c4 = noncommutative_operator_cube(a3 + [[[1, 1], [0, 2]]], da3 + [[[0, -1], [1, 0]]])
        require(
            c3["exact_cube_identity_holds"]
            and c3["nonempty_term_count"] == 7
            and "fano_7_mask_labels" in c3
            and c3["linear_tangent_bias_error"] != [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]],
            "k=3 noncommutative operator cube failed",
        )
        require(c4["exact_cube_identity_holds"] and c4["nonempty_term_count"] == 15, "k=4 operator cube failed")

        # Boolean cube Mobius polarization: additive vs canceling pipe vs full k=3 multilinear
        lin_vals = [3 + 2 * (m & 1) - 5 * ((m >> 1) & 1) + 7 * ((m >> 2) & 1) for m in range(8)]
        p_lin = multilinear_boolean_cube_polarization(lin_vals)
        require(p_lin["mobius_roundtrip_exact"] and p_lin["is_purely_linear_additive"] and p_lin["max_active_interaction_degree"] == 1, "Linear cube polarization failed")
        pipe_vals = [5 * (m & 1) - 5 * ((m >> 1) & 1) for m in range(4)]
        p_pipe = multilinear_boolean_cube_polarization(pipe_vals)
        require(p_pipe["pipe_cancellation_ratio_linear"] == 0, "Pipe cancellation ratio failed")
        nl_vals = [1 + 2 * (m & 1) + ((m & 1) ^ ((m >> 1) & 1)) - 3 * (1 if m == 7 else 0) for m in range(8)]
        p_nl = multilinear_boolean_cube_polarization(nl_vals)
        require(p_nl["mobius_roundtrip_exact"] and p_nl["max_active_interaction_degree"] == 3 and not p_nl["is_purely_linear_additive"], "Nonlinear cube polarization failed")

        # 2-jet curved chart + EM9a coupled reader + two-plane lensing curl
        j2 = invert_2jet_curved_chart_and_contacts()
        require(
            j2["jet_2_curved_chart"]["matches_default_ground_truth"]
            and j2["jet_2_curved_chart"]["gl2_covector_invariance"]
            and j2["jet_2_curved_chart"]["connection_bias_error"] != (Fraction(0), Fraction(0)),
            "2-jet curved-chart inversion failed",
        )
        require(
            j2["em9a_coupled_reader"]["step_0_to_1_frozen_detector"] == 0
            and j2["em9a_coupled_reader"]["step_0_to_1_coupled_exact"] == 1
            and j2["em9a_coupled_reader"]["step_neg2_to_2_endpoint_net"] == 0
            and j2["em9a_coupled_reader"]["step_neg2_to_2_half_way_split"] == (Fraction(-4), Fraction(4)),
            "EM9a coupled-reader contact failed",
        )
        require(
            j2["two_plane_lensing_curl"]["nonzero_curl"]
            and j2["two_plane_lensing_curl"]["swap_negates_curl"]
            and j2["two_plane_lensing_curl"]["additive_drop_b_kills_curl"],
            "Two-plane lensing curl failed",
        )

    run_suite("51_multilinear_cube_2jet_curvature_em9a_and_lensing_curl", s51)

    # 52. Rooted-Forest Non-Abelian Holonomy, Cayley SO(3, Q), Aff(1, Q) & Single-Fault Decoder
    def s52() -> None:
        # 1. Exact rational Cayley SO(3, Q) roundtrips and orthogonality
        eye3 = _mat_eye_q(3)
        for u_vec in ((1, 0, 0), (0, 1, 0), (1, 2, -1), (-2, 1, 3)):
            r_m = cayley_so3_rational(*u_vec)
            require(mat_mul_q(_mat_transpose_q(r_m), r_m) == eye3 and _det_q(r_m) == 1, f"SO(3,Q) orthogonality failed for {u_vec}")
            require(cayley_so3_inverse_gibbs(r_m) == tuple(Fraction(v) for v in u_vec), f"Cayley Gibbs inverse failed for {u_vec}")

        # 2. Abelian-blind curvature on C_4 [Rx(90), Ry(90), Rx(-90), Ry(-90)]: Gibbs sum = 0 while H_c != I
        rx = cayley_so3_rational(1, 0, 0)
        ry = cayley_so3_rational(0, 1, 0)
        c4_edges = [
            (0, 1, rx),
            (1, 2, ry),
            (2, 3, _mat_transpose_q(rx)),
            (0, 3, ry),  # chord 0->3 has H_c = Ry^T (Rx^-1 Ry Rx) != I, while loop Gibbs u_x+u_y-u_x-u_y = 0!
        ]
        c4_hol = nonabelian_graph_holonomy(4, c4_edges, locate_single_fault=False)
        require(
            not c4_hol["is_globally_flat"]
            and c4_hol["abelian_blind_curvature_detected"]
            and c4_hol["chords"][0]["wilson_trace"] == 0,
            "C_4 abelian-blind SO(3,Q) curvature check failed",
        )

        # 3. Aff(1, Q) abelian-blind non-commuting scale+shift loop
        aff_edges = [
            (0, 1, affine_1d_matrix_q(2, 3)),
            (1, 2, affine_1d_matrix_q(3, -5)),
            (2, 3, affine_1d_matrix_q(Fraction(1, 2), -3)),
            (0, 3, affine_1d_matrix_q(3, -5)),  # raw shifts around 0->1->2->3<-0 are 3 - 5 - 3 - (-5) == 0, yet scale breaks commutation!
        ]
        aff_hol = nonabelian_graph_holonomy(4, aff_edges, locate_single_fault=False)
        require(not aff_hol["is_globally_flat"] and aff_hol["abelian_blind_curvature_detected"], "Aff(1,Q) holonomy check failed")

        # 4. Exhaustive single-fault decoding across ALL 6 edges (3 tree edges + 3 chords) of K_4 over SO(3,Q)
        frames4 = (
            eye3,
            cayley_so3_rational(1, 2, -1),
            cayley_so3_rational(-2, 1, 3),
            cayley_so3_rational(3, -1, 2),
        )
        edges_spec = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
        t_clean = [mat_mul_q(frames4[v], _mat_transpose_q(frames4[u])) for u, v in edges_spec]
        delta_secret = cayley_so3_rational(2, -3, 1)
        for f_idx in range(len(edges_spec)):
            edges_f = [(u, v, mat_mul_q(delta_secret, t_clean[i]) if i == f_idx else t_clean[i]) for i, (u, v) in enumerate(edges_spec)]
            dec = nonabelian_graph_holonomy(4, edges_f, locate_single_fault=True)
            diag = dec["single_fault_diagnosis"]
            require(
                diag["status"] == "UNIQUE_SINGLE_FAULT_RECOVERED"
                and diag["recovered_fault_edge"] == f_idx
                and diag["recovered_true_transport"] == t_clean[f_idx]
                and diag["recovered_left_fault_matrix_Delta"] == delta_secret
                and diag["verified_zero_holonomy_after_repair"],
                f"K_4 single-fault decoding failed at edge {f_idx}",
            )

    run_suite("52_nonabelian_gauge_holonomy_cayley_so3_and_fault_decode", s52)

    # 53. Unfrozen b^m-1 Family, 3:8 Non-Symmetry/AOE, Tropical Creases, Cyclic Fixpoint & Weightless Learner
    def s53() -> None:
        # 1. Unfrozen cyclotomic family b=2 (m=1..12) & b=10 (m=6) + <=3-fold excess reabsorption
        u2 = trace_unfrozen_modulus_family(2, 12)
        u10 = trace_unfrozen_modulus_family(10, 6)
        require(
            u2["field_ms"] == (2, 3, 5, 7)
            and u2["zsigmondy_reabsorption_ms"] == (6,)
            and u2["end_around_fold"]["matches_exact_mod"]
            and u2["end_around_fold"]["folds_used"] <= 3,
            "Unfrozen b=2 cyclotomic trace failed",
        )
        require(
            u10["levels"][5]["prime_periods_ord_p_b"] == {3: 1, 7: 6, 11: 2, 13: 6, 37: 3}
            and u10["end_around_fold"]["matches_exact_mod"]
            and u10["end_around_fold"]["folds_used"] <= 3,
            "Base-10 999999 subcycle trace failed",
        )

        # 2. Strict non-symmetry (3 vs 8 resolution) & Asymmetric Operator Equipoise (AOE)
        nsy = audit_strict_nonsymmetry_and_aoe(7, 10)
        require(
            nsy["nibble_offdiag_strictly_nonsymmetric"] == 240
            and nsy["resolution_asymmetry"]["forward_steps_to_singleton"] == 3
            and nsy["resolution_asymmetry"]["backward_steps_to_singleton"] == 8
            and nsy["codeword_bit_reverse_vs_complement_mismatches"] == 16
            and nsy["aoe_asymmetric_operator_equipoise"]["skew_internal_work_zero"]
            and nsy["aoe_asymmetric_operator_equipoise"]["unequal_opposed_faces"]
            and nsy["aoe_asymmetric_operator_equipoise"]["identical_response_W_minus_C"]
            and nsy["aoe_asymmetric_operator_equipoise"]["opposed_face_skew_tally_exact"],
            "Strict non-symmetry or AOE check failed",
        )

        # 3. Tropical (min,+) tie-alias crease roots (distinct + degenerate triple tie)
        tr1 = tropical_minplus_crease_roots([6, 2, 0, 1, 4])
        tr_tie = tropical_minplus_crease_roots([4, 2, 0, 3])
        require(
            tr1["crease_roots"] == (Fraction(-3), Fraction(-1), Fraction(2), Fraction(4))
            and tr1["strict_singleton_between_creases"],
            "Tropical crease roots [6,2,0,1,4] failed",
        )
        require(
            tr_tie["crease_roots"] == (Fraction(-3), Fraction(2))
            and tr_tie["root_details"][1]["root_x"] == Fraction(2)
            and tr_tie["root_details"][1]["tied_exponents"] == (0, 1, 2)
            and tr_tie["root_details"][1]["tropical_multiplicity"] == 2,
            "Tropical triple-tie multiplicity check failed",
        )

        # 4. Church-Rosser cyclic fixpoint convergence + Composed ambiguity birth B_{R o p}
        conv = PRCTSwissMultitool.converge()
        require(
            conv["singleton_resolved"]
            and conv["all_schedules_identical_fixpoint"]
            and conv["joint_size_after_pass1"] == 216
            and conv["round_joint_trace"] == (216, 27, 4, 1, 1)
            and conv["final_domains"] == {"x": (8,), "y": (15,), "z": (17,)},
            "Church-Rosser cyclic fixpoint convergence failed",
        )
        amb = audit_composed_ambiguity_birth()
        require(
            amb["subsets_checked"] == 256
            and amb["exact_law_holds_all_subsets"]
            and amb["pure_fiber_collision_birth_count"] == 12
            and (0, 1) in amb["sample_pure_birth_subsets"],
            "Composed ambiguity birth law failed",
        )

        # 5. Weightless [8,4,4] RelationalEpochLearner & full 6-postlinear blade chain
        sample_stream = b"ABRACADABRA_01234567_ABRACADABRA_01234567_" * 5
        rl = RelationalEpochLearner(k_scopes=4).learn_stream(sample_stream)
        require(
            rl["bytes_processed"] == len(sample_stream)
            and rl["online_bits_per_byte"] < rl["order0_entropy_bits_per_byte"]
            and rl["compression_gain_bits_per_byte"] > 0
            and rl["pin_resets"] >= 1
            and len(rl["last_provenance"]) >= 1,
            "Weightless RelationalEpochLearner failed to beat order-0 entropy",
        )
        ch_full = PRCTSwissMultitool.chain(
            "x^2 + (3/4*x)^2 = 100",
            blades=("aha", "appose", "jet", "nonabelian", "unfreeze", "relate"),
        )
        require(
            len(ch_full["steps"]) == 6 and ch_full["residual_empowered_handoffs"] == 5,
            "Full 6-blade post-linear multitool chain failed",
        )
        cw_pow = cowork_auto_pipeline("x^2 + (3/4*x)^2 = 100")
        require(cw_pow["mode"] == "aha" and cw_pow["egyptian_aha"]["positive_root"] == 8, "Cowork power-aha auto-detect failed")

    run_suite("53_unfrozen_modulus_tropical_creases_fixpoint_and_relational_learner", s53)

    # 54. Visual Signal & Spatial Error Correction (10 Operators) + Base-as-H-in-a-Tophat
    def s54() -> None:
        # 1. Base-as-H-in-a-Tophat across signed Z (pos, zero, neg) and bases (2, 3, 6, 10)
        for xv in (-37, -17, -5, -1, 0, 1, 5, 27, 42):
            for yv in (-13, 0, 19):
                bh = base_as_h_in_tophat(xv, yv, bases=(2, 3, 6, 10), width=6)
                require(
                    bh["all_epimorphisms_exact"]
                    and bh["all_carry_cocycles_exact"]
                    and bh["ut6_ut7_binary_H_inf"]["ut6_complement_invariant"]
                    and bh["ut6_ut7_binary_H_inf"]["ut7_defect_identity_exact"]
                    and bh["odd_anchor_complement_carry"]["equals_minus_2"]
                    and bh["odd_anchor_complement_carry"]["base6_odd_output_occlusion_exact"],
                    f"Base-as-H epimorphism/carry failed at ({xv}, {yv})",
                )

        # 2. General 4-Camera Projective Spatial QEC (all 10 operators + every single-eye fault c=0..3)
        for fault_c in range(4):
            vs = visual_spatial_qec_scene(single_eye_fault=(0, fault_c, Fraction(7, 5)))
            r0 = vs["out_in_and_multipointal_reconstructions"][0]
            r1 = vs["out_in_and_multipointal_reconstructions"][1]
            require(
                len(vs["operators_10"]) == 10
                and vs["spatial_code_d_min"] == 3
                and vs["all_points_recovered_exact"]
                and r0["multipointal_qec_status"] == "SINGLE_EYE_FAULT_REPAIRED_EXACT"
                and r0["repaired_camera"] == fault_c
                and r0["recovered_fault_delta_u"] == Fraction(7, 5)
                and r1["occlusion_rescued_by_multipointal"]
                and vs["diplopia_disambiguation"]["diplopia_eliminated"]
                and vs["divergence_witness"]["status"] == "DIVERGENT_VIRTUAL_DEPTH"
                and vs["accommodation_and_saccade"]["accommodation_focal_2x_exact"]
                and vs["accommodation_and_saccade"]["saccade_epipolar_syndrome_zero"]
                and vs["accommodation_and_saccade"]["saccade_depth_exact"],
                f"Visual-spatial QEC failed at fault_cam={fault_c}",
            )

        # 3. Full Signed Collatz Scene via 10 Visual-Spatial Operators + Out-In A_w Cofactor + Barycentric Cuts
        for x_test, ll_t, q_t, exp_reg in (
            (27, 8, 1, "DIVERGENT_REPELLING"),
            (27, 15, 1, "DIVERGENT_REPELLING"),
            (5, 3, 1, "CONVERGENT_ATTRACTING"),
            (-5, 3, 1, "DIVERGENT_REPELLING"),
            (-17, 11, 1, "DIVERGENT_REPELLING"),
            (5, 3, -1, "DIVERGENT_REPELLING"),
            (19, 5, 5, "CONVERGENT_ATTRACTING"),
        ):
            cv = collatz_visual_spatial_scene(x_test, steps_L=ll_t, q_shift=q_t)
            require(
                cv["block_equation_exact"]
                and cv["convergence_regime"] == exp_reg
                and cv["stereopsis_out_in_exact"]
                and cv["parallax_all_cuts_barycentric_exact"]
                and cv["perspective_dial_width_exact"]
                and cv["diplopia_delta_plus_plus_minus_equals_mu"],
                f"Collatz visual-spatial scene failed at x0={x_test}, L={ll_t}, q={q_t}",
            )
            if cv["saccade_10_to_01"] is not None:
                sc = cv["saccade_10_to_01"]
                require(
                    sc["carry_jump_exact"] and sc["residue_jump_exact"] and sc["v2_delta_u_equals_j"],
                    f"Collatz saccade check failed at x0={x_test}",
                )

        # 4. Blade 17 ('vision') & 47-entry glossary integration
        vb = PRCTSwissMultitool.open_blade("vision", 27)
        ch_v = PRCTSwissMultitool.chain("x + 1/7*x = 19", blades=("aha", "appose", "vision"))
        require(
            vb["blade"] == "vision"
            and vb["blade_no"] == 17
            and vb["kept_primary"]["all_3d_points_recovered_exact"]
            and vb["kept_primary"]["collatz_out_in_stereopsis_exact"]
            and len(ch_v["steps"]) == 3
            and lookup_glossary()["count"] == 47,
            "Blade 17 vision or 47-entry glossary integration failed",
        )

    run_suite("54_visual_spatial_qec_10ops_and_base_as_h_in_tophat", s54)

    # 55. Jacobi Bond-Flux Sexton, Sturm Three-Count Timing (K = z + g + t), Toeplitz & U62/C3C.7 Class Number
    def s55() -> None:
        # 1. Exact square-root-free Jacobi chain & sexton across multiple probes spanning K = 0..5
        #    (including exact Gauss-node zero a = 5/2 where q_1 == q_2 == q_3!)
        for probe_a, exp_K in (
            (Fraction(7, 2), 0),
            (Fraction(11, 4), 1),
            (Fraction(5, 2), 1),
            (Fraction(7, 4), 2),
            (Fraction(5, 4), 3),
            (Fraction(3, 4), 4),
            (Fraction(1, 4), 5),
        ):
            fx = jacobi_bond_flux_sexton(probe_a=probe_a)
            require(
                fx["K_atoms_above_a"] == exp_K
                and fx["trace_sum_rule_exact"]
                and fx["unit_weight_h0_tail_exact"]
                and fx["wronskian_exact"]
                and fx["site_population_exact"]
                and fx["all_hankel_towers_exact"]
                and fx["node_coincidence_q_exact"]
                and fx["reciprocal_flux_identity_exact"]
                and fx["reciprocal_closes_to_stieltjes_L"]
                and fx["total_reversals_equals_K"]
                and fx["three_count_timing_all_exact"]
                and fx["toeplitz_k_minus_K_odd"],
                f"Jacobi bond-flux sexton failed at probe_a={probe_a}",
            )
        # 2. U62 lift-defect character twist & C3C.7 square-class class-number formula across primes
        for pr, b_u in ((7, 10), (19, 10), (23, 10), (419, 10), (31, 2)):
            u62 = u62_lift_defect_and_class_number(p=pr, base=b_u)
            require(
                u62["u62_lift_defect_digits_exact"]
                and u62["character_twist_exact"]
                and u62["control_b_minus_1_fails"],
                f"U62 character twist failed at p={pr}, base={b_u}",
            )
            if pr % 4 == 3:
                c3c = u62["c3c_square_class"]
                require(
                    c3c is not None and c3c["c3c_formula_exact"] and c3c["vanishes_iff_7_mod_8"],
                    f"C3C.7 class-number formula failed at p={pr}",
                )
        u419 = u62_lift_defect_and_class_number(p=419, base=10)
        require(
            u419["c3c_square_class"]["z_square_class"] == 9
            and u419["c3c_square_class"]["class_number_h_neg_p"] == 9,
            "p=419 witness z = h(-419) = 9 failed",
        )

    run_suite("55_jacobi_bond_flux_sexton_sturm_timing_and_u62_class_number", s55)

    # 56. Egyptian Seked/Rwy (W,M,mu) Reciprocity, Base-b Fair-Game, Ternary [4,2,3] & Mod-24 Prime Aperture
    def s56() -> None:
        # 1. Classic (7,3) & Collatz (16,9), (32,9), (128,81) three-modulus reciprocity + Einstein/Bondi + Q_m surface
        for n_v, W_v, M_v in ((23, 7, 3), (105, 7, 3), (37, 16, 9), (91, 32, 9), (142, 128, 81)):
            sr = seked_rwy_three_modulus_reciprocity(n_v, W=W_v, M=M_v)
            require(
                sr["three_modulus_identities_exact"]
                and sr["classic_seked_rwy_einstein"]["beta_plus_is_17_23"]
                and sr["classic_seked_rwy_einstein"]["beta_minus_is_neg_11_19"]
                and sr["classic_seked_rwy_einstein"]["bondi_k_3_2_exact"]
                and sr["classic_seked_rwy_einstein"]["bondi_k_7_exact"]
                and sr["displaced_quotient_surface_exact"],
                f"Seked/Rwy three-modulus reciprocity failed at ({n_v},{W_v},{M_v})",
            )
        # 2. Exhaustive 81-vector check of Ternary [4,2,3] Perfect Hamming Tetracode (PG(1,3) over F_3)
        cw_count_3 = 0
        for trits in product((0, 1, 2), repeat=4):
            td = ternary_tetracode_423_decompose(trits)
            require(
                td["syndrome_of_c_is_zero"]
                and td["recomposed_exact"]
                and td["perfect_9_syndrome_bijection"]
                and td["all_4_single_trit_erasures_exact"],
                f"Ternary [4,2,3] tetracode failed on {trits}",
            )
            if td["syndrome_f3"] == (0, 0):
                cw_count_3 += 1
        require(cw_count_3 == 9, f"Expected 9 ternary [4,2,3] codewords, got {cw_count_3}")
        # 3. Universal Base-b Fair-Game (b=2,3,4,5) & exact B-run cyclic bidiagonal valley shift law
        for bv in (2, 3, 4, 5):
            fg = base_b_fair_game_and_run_matrix(n0=47, base=bv, steps=25, runs=[(2, 1), (1, 2), (1, 1)], q_shift=1, delta_d=-3)
            require(
                fg["fair_game_mean_equals_1"]
                and fg["first_power_balance_exact"]
                and fg["run_matrix"]["cyclic_matrix_exact"]
                and fg["run_matrix"]["all_valley_shift_law_exact"],
                f"Base-{bv} fair-game / run-matrix failed",
            )
        # 4. Mod-24 [8,4,4] prime syndrome conservation & Prime One-Null Aperture across (L, k) pairs
        for Lv, kv in ((4, 2), (5, 2), (7, 4), (10, 6), (12, 7), (16, 10)):
            m24 = mod24_fano_prime_and_one_null_audit(L=Lv, k=kv)
            require(
                m24["fano_orthogonality_exact"]
                and m24["odd_multiplicity_syndrome_conserved"]
                and m24["prime_one_null_aperture_exact"],
                f"Mod-24 Fano prime audit failed at (L={Lv}, k={kv})",
            )

    run_suite("56_seked_rwy_reciprocity_tetracode_423_fair_game_and_mod24", s56)

    # 57. 10-Class M-Reachability Pairing Cocycle, [8,4,4] All-8-Puncture Law, 172-Kernel Fano Closure & Overlapping Real-H
    def s57() -> None:
        m_cls = m_reachability_10class_pairing_cocycle()
        require(
            m_cls["even_image_size"] == 64
            and m_cls["S_size"] == 8
            and m_cls["Q_size"] == 8
            and m_cls["S_cap_Q_is_zero"]
            and m_cls["total_reachability_classes"] == 10
            and m_cls["mixed_nonsymmetric_classes"] == 7
            and m_cls["directed_comparisons_count"] == 42
            and m_cls["all_42_comparisons_closed"]
            and m_cls["directed_triangles_count"] == 210
            and m_cls["all_210_triangles_closed"]
            and m_cls["all_component_xor_marginals_zero"],
            "10-class M-reachability pairing cocycle check failed",
        )
        punc = hamming8_all_punctures_audit()
        require(
            punc["total_checks"] == 2048 and punc["all_2048_puncture_identities_exact"],
            "[8,4,4] all-8-puncture syndrome law failed",
        )
        ext = fano_30_extension_closure_172_and_64()
        require(
            ext["distinct_fano_systems"] == 30
            and ext["closure_kernel_count"] == 172
            and ext["kernel_dimension_histogram"] == {1: 1, 2: 35, 3: 105, 4: 30, 7: 1}
            and ext["max_intersection_depth"] == 2
            and ext["common_mode_words"] == (0, 127)
            and not ext["zero_reflecting_under_30_linear_H"]
            and ext["transition_count"] == 5160
            and ext["rank_gain_histogram"] == {0: 480, 1: 2310, 2: 2100, 3: 270}
            and ext["common_mode_discriminators_count"] == 64
            and ext["discriminator_support_histogram"] == {1: 7, 3: 35, 5: 21, 7: 1},
            "30-Fano 172-kernel extension closure check failed",
        )
        ov = overlapping_real_h_window_calibration([Fraction(3, 2), -1, 4, 0, Fraction(7, 3), -2, 5, 1, -3, Fraction(11, 4)])
        require(
            ov["window_count"] == 4
            and ov["rank_P_trace"] == 4
            and ov["rank_Q_trace"] == 3
            and ov["all_windows_return_exact"]
            and ov["all_7_pins_v18_exact"]
            and ov["substance_relation_orthogonal_exact"]
            and ov["global_overlap_return_exact"],
            "Overlapping real-H 7-window V18 pressure return failed",
        )

    run_suite("57_m_reachability_10class_punctures_172_fano_and_overlapping_real_h", s57)

    # 58. NOT-NOT Double-Annihilator, Cyclotomic Shunts & Blind Modes, Hardware Eq/Im/Miss, Twill/EM18 & 10 Falsifiers
    def s58() -> None:
        # 1. NOT-NOT double annihilator & Period-6 B_7 generator across bases b = 4, 10, 16
        for bv in (4, 10, 16):
            nn = calibration_not_not_and_period_six_bridge(base=bv)
            require(
                nn["ker_A_dim"] == 1
                and nn["first_not_equals_row_A"]
                and nn["second_not_returns_ker_A"]
                and nn["period_six_identities_exact"]
                and nn["b7_integral_left_inverse_exact"]
                and nn["b7_mod2_image_equals_ker_H"],
                f"NOT-NOT / Period-6 B_7 bridge failed at base={bv}",
            )
        # 2. Cyclotomic divided-difference shunts (N_d vs R_d) & Edition-21 blind-mode sieve
        for mv in (6, 10, 12):
            sh = cyclotomic_shunts_and_blind_modes(m=mv, base=10, seq=[1, 2] * (mv // 2))
            require(
                sh["raw_mask_equals_omega_ge_2"]
                and not sh["blind_mode_sieve"]["uniquely_invertible"],
                f"Cyclotomic shunt/blind-mode check failed at m={mv}",
            )
        sh6 = cyclotomic_shunts_and_blind_modes(m=6, base=10, seq=[1, 0, 0, 0, 0, 0])
        require(
            sh6["m6_shunt_closure"]["N6_is_X"]
            and sh6["m6_shunt_closure"]["P6_plus_1_equals_b_plus_1_sq"]
            and sh6["m6_shunt_closure"]["at_b10_24_and_120"]
            and sh6["blind_mode_sieve"]["uniquely_invertible"],
            "m=6 cyclotomic shunt closure or impulse invertibility failed",
        )
        # 3. Type-free bilinear hardware Eq/Im/Miss calibration
        hw = type_free_bilinear_trace_calibration()
        require(
            hw["form_count"] == 4
            and len(hw["collapsed_equivalence_classes"]) == 3
            and len(hw["strict_containment_calibrations"]) >= 3,
            "Type-free bilinear hardware calibration failed",
        )
        # 4. Reciprocal ANDNOT twill & EM18i/j static-vs-dynamic / irreducible 3-way Schur boundary
        tw = reciprocal_andnot_twill_and_boundary_schur()
        require(
            len(tw["reciprocal_2cycles"]) == 2
            and len(tw["directed_3cycles"]) == 1
            and tw["em18i_static_tie_dynamic_split"]["exact"]
            and tw["em18j_irreducible_3way_nkot"]["exact"],
            "Reciprocal ANDNOT twill or EM18i/j Schur check failed",
        )
        # 5. Moving-pin gauge, epoch drift, covariant frame, 5-family partition, & 10 PRCT falsifiers
        mp = moving_pin_covariant_five_family_and_falsifiers()
        require(
            mp["moving_pin_gauge_return_exact"]
            and mp["epoch_drift_law_exact"]
            and mp["covariant_moving_frame_exact"]
            and mp["raw_cleave_return_exact"]
            and mp["crystal_anneal_reversible_exact"]
            and mp["five_family_mutual_residual_exact"]
            and mp["all_10_falsifiers_pass"],
            "Moving-pin / covariant-frame / 5-family / 10-falsifier audit failed",
        )
        # 6. Blades 18-21 integration
        for bname, bno in (("flux", 18), ("seked", 19), ("extension", 20), ("calibrate", 21)):
            ob = PRCTSwissMultitool.open_blade(bname)
            require(ob["blade"] == bname and ob["blade_no"] == bno and ob["detail"] is not None, f"Blade {bname} failed")

    run_suite("58_not_not_shunts_blind_modes_hardware_twill_and_10_falsifiers", s58)

    # 59. Upgraded Core Engines, Original Collaborator AHA!s (Theorems 34-36) & Zero-Silo PRCTCarrier Synthesis
    def s59() -> None:
        # 1. PreparedScene upgrades: NOT-NOT exact rational conservation laws & reciprocal ANDNOT twill audit
        sc_nn = PreparedScene(
            rows=[
                (1, 2, 3, 1, 0),
                (2, 5, 7, 0, 1),
                (3, 1, 4, 1, 0),
                (4, 3, 7, 0, 0),
            ],
            col_names=("x", "y", "sum_xy", "flag_a", "flag_b"),
        )
        nn_tbl = sc_nn.not_not_calibration_audit(cols=("x", "y", "sum_xy"))
        tw_tbl = sc_nn.andnot_twill_and_boundary_audit()
        require(
            nn_tbl["applicable"]
            and nn_tbl["conservation_law_dim"] == 1
            and nn_tbl["first_not_equals_row_A"]
            and nn_tbl["second_not_returns_ker_A"]
            and tw_tbl["reciprocal_twill_count"] == 1
            and tw_tbl["reciprocal_twills"][0]["pair"] == ("flag_a", "flag_b"),
            "PreparedScene NOT-NOT or ANDNOT twill upgrade failed",
        )

        # 2. analyze_arbitrary_residuals upgrades: overlapping real-H + blind modes + moving-pin + Sturm sexton
        ar_up = analyze_arbitrary_residuals([1, -2, 3, 1, -2, 3, 1, -2])
        require(
            ar_up["overlapping_real_h"] is not None
            and ar_up["overlapping_real_h"]["global_overlap_return_exact"]
            and ar_up["cyclotomic_blind_modes"] is not None
            and ar_up["moving_pin_gauge_exact"] is True
            and ar_up["spectral_sturm_sexton"] is not None
            and ar_up["spectral_sturm_sexton"]["wronskian_exact"]
            and ar_up["spectral_sturm_sexton"]["three_count_timing_all_exact"],
            "analyze_arbitrary_residuals upgrade fields failed",
        )

        # 3. hodge_helmholtz_graph_solve upgrade: moving-pin invariance + live w5 clock-bias metric guard!
        #    Triangle with clock biases giving [11, -9, 2]: exact curl == 0 (11 + (-9) - 2 == 0) YET
        #    physical bounds [1, 1, 2] are violated because |11| > 1 and |-9| > 1!
        hh_w5 = hodge_helmholtz_graph_solve(
            3,
            [(0, 1, 11), (1, 2, -9), (0, 2, 2)],
            edge_bounds=[1, 1, 2],
        )
        require(
            hh_w5["exact_conservative"] is True
            and hh_w5["moving_pin_gauge_invariant"] is True
            and hh_w5["cycle_consistent_but_metric_impossible"] is True
            and len(hh_w5["physical_bound_violations"]) == 2,
            "Hodge-Helmholtz w5 clock-bias metric guard failed",
        )

        # 4. Theorem 34: spectral_sturm_pade_thiele_bridge exact Jacobi == Thiele & squared pole recovery
        for vec_sp, exp_poles in (
            ([1, -2, 3, 1, -2, 3, 1], (Fraction(9), Fraction(4), Fraction(1))),
            ([Fraction(1, 2), Fraction(-3, 2), Fraction(5, 2), Fraction(-1, 2)], (Fraction(25, 4), Fraction(9, 4), Fraction(1, 4))),
            ([4, -4, 4], (Fraction(16),)),
        ):
            br = spectral_sturm_pade_thiele_bridge(vec_sp)
            require(
                br["applicable"]
                and br["bridge_all_exact"]
                and br["jacobi_equals_thiele_at_holdout"]
                and br["thiele_poles_recover_squared_atoms_exact"]
                and br["recovered_thiele_poles"] == exp_poles,
                f"Theorem 34 spectral_sturm_pade_thiele_bridge failed on {vec_sp}",
            )

        # 5. Theorem 35: Seked/Rwy carry coboundary across all 3 signs {-1, 0, +1} + CRT(8,9)=72 mixed-radix perfect code
        seen_rel_carries: set[int] = set()
        for xv, yv, Wv, Mv in (
            (5, 5, 7, 3),    # r_7: 5+5>=7 (kW=1), r_3: 2+2>=3 (kM=1) -> 0
            (2, 2, 7, 3),    # r_7: 2+2<7 (kW=0), r_3: 2+2>=3 (kM=1) -> +1
            (6, 3, 7, 3),    # r_7: 6+3>=7 (kW=1), r_3: 0+0<3 (kM=0) -> -1
            (23, 19, 7, 3),
            (37, 29, 16, 9),
        ):
            sc35 = seked_carry_coboundary_and_crt72_code(
                x=xv, y=yv, W=Wv, M=Mv, word7=0x07, trits4=(1, 1, 2, 0), bit_fault=xv % 7, trit_fault=(yv % 4, 1 + (xv % 2))
            )
            require(
                sc35["all_exact"]
                and sc35["seked_carry_coboundary"]["coboundary_identity_exact"]
                and sc35["seked_carry_coboundary"]["matches_base_as_h_carry_cocycle"]
                and sc35["crt72_mixed_radix_perfect_code"]["crt_72_bijection_exact"]
                and sc35["crt72_mixed_radix_perfect_code"]["simultaneous_dual_plane_recovery_exact"],
                f"Theorem 35 Seked coboundary / CRT72 failed at ({xv},{yv},{Wv},{Mv})",
            )
            seen_rel_carries.add(sc35["seked_carry_coboundary"]["relative_carry_kappa_M_minus_W"])
        require(seen_rel_carries == {-1, 0, 1}, f"Expected all three relative carry values {{-1,0,+1}}, got {seen_rel_carries}")

        # 6. Upgraded cowork_auto_pipeline across new & enriched modes
        cw_res = cowork_auto_pipeline([1, -2, 3, 1, -2, 3, 1])
        cw_sek = cowork_auto_pipeline({"n": 23, "W": 7, "M": 3, "trits": (1, 2, 0, 1)})
        cw_flx = cowork_auto_pipeline({"atoms": [(Fraction(3), Fraction(9)), (Fraction(1), Fraction(1))], "probe_a": Fraction(2)})
        cw_cal = cowork_auto_pipeline({"A_matrix": [[1, 1, -1]]})
        cw_vis = cowork_auto_pipeline({"collatz_x": 27, "fault_cam": 1})
        cw_trp = cowork_auto_pipeline({"tropical_coeffs": [6, 2, 0, 1, 4]})
        cw_str = cowork_auto_pipeline(b"PRCT_ZERO_SILO_UPGRADE")
        require(
            cw_res["mode"] == "residuals" and cw_res["spectral_sturm_pade_thiele"]["bridge_all_exact"]
            and cw_sek["mode"] == "seked" and cw_sek["seked_carry_coboundary_crt72"]["all_exact"]
            and cw_flx["mode"] == "flux" and cw_flx["jacobi_bond_flux_sexton"]["wronskian_exact"]
            and cw_cal["mode"] == "calibrate" and cw_cal["not_not_calibration"]["second_not_returns_ker_A"]
            and cw_vis["mode"] == "vision" and cw_vis["visual_spatial_qec"]["all_points_recovered_exact"]
            and cw_trp["mode"] == "tropical" and len(cw_trp["tropical_creases"]["crease_roots"]) >= 1
            and cw_str["mode"] == "stream" and cw_str["final_state_8_punctures_exact"],
            "Upgraded cowork_auto_pipeline modes failed",
        )

        # 7. Theorem 36: Zero-silo PRCTCarrier + chain across non-adjacent blades + PRCTSwissMultitool.synthesize
        ch_ns = PRCTSwissMultitool.chain(
            [(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 8), (1, 2, 4)],
            blades=("mesh", "series", "flux", "calibrate"),
        )
        require(
            ch_ns["blades_executed"] == ("mesh", "series", "flux", "calibrate")
            and len(ch_ns["carrier_summary"]["lineage"]) == 4
            and ch_ns["carrier_summary"]["residual_count"] >= 5,
            "Zero-silo PRCTCarrier chain (mesh->series->flux->calibrate) failed",
        )
        for syn_payload, exp_arch in (
            ("x + 1/7*x = 19", "equation_or_scalar"),
            ([1, -2, 3, 1, -2, 3, 1], "residual_vector_long"),
            ({"edges": [(0, 1, 11), (1, 2, -9), (0, 2, 2)], "edge_bounds": [1, 1, 2]}, "graph_mesh"),
            ([{"a": 0, "b": 0, "c": 0}, {"a": 0, "b": 1, "c": 1}, {"a": 1, "b": 0, "c": 1}], "relational_table"),
            ({"arrivals": [0, 105, 196, 304, 397, 500], "period": 100, "jitter_bound": 5}, "timing_stream"),
            (b"PRCT_ZERO_SILO_SYNTHESIS_STREAM", "byte_stream"),
        ):
            sy = PRCTSwissMultitool.synthesize(syn_payload)
            require(
                sy["detected_archetype"] == exp_arch
                and sy["cross_blade_certificates"]["all_blades_ran_on_shared_carrier"]
                and sy["cross_blade_certificates"]["zero_silo_handoffs"] >= 2,
                f"PRCTSwissMultitool.synthesize failed for archetype {exp_arch}",
            )
            if exp_arch == "graph_mesh":
                require(sy["cross_blade_certificates"]["w5_cycle_consistent_but_metric_impossible"] is True, "Synthesize missed w5 guard")
            if exp_arch == "residual_vector_long":
                require(sy["cross_blade_certificates"]["spectral_sturm_thiele_bridge_exact"] is True, "Synthesize missed Sturm-Thiele bridge")
            if exp_arch == "equation_or_scalar":
                require(sy["cross_blade_certificates"]["seked_coboundary_and_crt72_exact"] is True, "Synthesize missed Seked+CRT72 bridge")

    run_suite("59_upgraded_core_engines_collaborator_ahas_and_zero_silo_carrier", s59)

    # 60. The Self-Revealing Non-Dual Whole: Theorem 37 (n't, NOT) Galois Closure & Fixpoint Unfolding
    def s60() -> None:
        # 1. Theorem 37: ONE (n't, NOT) adjunction unifies 4 Rest closures & 3 Motion commutators
        ga = not_nt_galois_self_closure_audit()
        require(
            ga["galois_rest_realizations_all_exact"]
            and ga["non_dual_motion_commutators_all_exact"]
            and ga["rest_and_motion_unified_exact"]
            and ga["rest_galois_closures"]["blind_ideal_intersection_after_shear"] == ()
            and ga["motion_non_dual_commutators"]["attained_relative_carry_signs"] == (-1, 0, 1),
            "Theorem 37 (n't, NOT) Galois Rest/Motion unification audit failed",
        )

        # 2. Self-revealing fixpoint unfolding on equation -> spawns multi-modulus Seked coboundary + CRT72 + +2
        r_eq = reveal_from_nots_and_nts("x + 1/7*x = 19")
        require(
            r_eq["fixpoint_reached"]
            and r_eq["rounds_executed"] == 2
            and r_eq["rest_closure_ledger"]["aha_skm_closed_exact"]
            and r_eq["rest_closure_ledger"]["seked_coboundary_and_crt72_exact"]
            and r_eq["motion_commutator_ledger"]["aha_solution"] == Fraction(133, 8)
            and r_eq["motion_commutator_ledger"]["bitwise_nt_NOT_commutator_plus2"],
            "Self-unfolding on equation failed",
        )

        # 3. Self-revealing fixpoint unfolding on periodic blind vector [1, 2, 1, 2, 1, 2]:
        #    MUST automatically discover blind orders (3, 6) AND lift into cyclotomic_blind_ideal discriminator!
        r_bl = reveal_from_nots_and_nts([1, 2, 1, 2, 1, 2])
        require(
            r_bl["fixpoint_reached"]
            and r_bl["rounds_executed"] == 2
            and r_bl["rest_closure_ledger"]["sturm_jacobi_equals_thiele_exact"]
            and r_bl["motion_commutator_ledger"]["recovered_squared_spectral_poles"] == (Fraction(4), Fraction(1))
            and r_bl["motion_commutator_ledger"]["cyclotomic_blind_orders"] == (3, 6)
            and len(r_bl["irreducible_nts_with_discriminators"]) == 1
            and r_bl["irreducible_nts_with_discriminators"][0]["kind"] == "cyclotomic_blind_ideal",
            "Self-unfolding blind vector automatic lift failed",
        )

        # 4. Self-revealing fixpoint unfolding on faulted graph -> lifts curl into spectral poles!
        r_gf = reveal_from_nots_and_nts([(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 8), (1, 2, 4)])
        require(
            r_gf["fixpoint_reached"]
            and r_gf["rounds_executed"] == 2
            and not r_gf["rest_closure_ledger"]["hodge_exact_conservative"]
            and r_gf["rest_closure_ledger"]["sturm_jacobi_equals_thiele_exact"]
            and r_gf["motion_commutator_ledger"]["cographic_fault_hypotheses"] >= 1,
            "Self-unfolding faulted graph curl->spectral lift failed",
        )

        # 5. Self-revealing fixpoint unfolding on w5 clock-bias graph -> proves irreducible-to-Kirchhoff UN!
        r_w5 = reveal_from_nots_and_nts({"edges": [(0, 1, 11), (1, 2, -9), (0, 2, 2)], "edge_bounds": [1, 1, 2]})
        require(
            r_w5["fixpoint_reached"]
            and r_w5["rest_closure_ledger"]["hodge_exact_conservative"] is True
            and r_w5["motion_commutator_ledger"]["w5_bound_violations"] == 2
            and len(r_w5["irreducible_nts_with_discriminators"]) == 1
            and r_w5["irreducible_nts_with_discriminators"][0]["kind"] == "kirchhoff_curl_zero_metric_un",
            "Self-unfolding w5 clock-bias irreducible UN check failed",
        )

        # 6. Self-revealing fixpoint unfolding on relational table -> NOT-NOT laws + twill + view-join lift!
        r_tb = reveal_from_nots_and_nts([
            {"a": 0, "b": 0, "c": 0},
            {"a": 0, "b": 1, "c": 1},
            {"a": 1, "b": 0, "c": 1},
        ])
        require(
            r_tb["fixpoint_reached"]
            and r_tb["rounds_executed"] == 2
            and r_tb["rest_closure_ledger"]["view_join_repaired_exact"]
            and r_tb["motion_commutator_ledger"]["spurious_phantom_joins_caught"] == 1,
            "Self-unfolding relational table -> partial view join lift failed",
        )

        # 7. Self-revealing fixpoint unfolding on timing stream & byte stream (+ PRCTSwissMultitool.reveal)
        #    Note the emergent 3-round discovery: zero-drift jitter (sum == 0) automatically exposes
        #    cyclotomic blind order d = 1 (Phi_1(z) = z - 1 divides P_r(z))!
        r_tm = PRCTSwissMultitool.reveal({"arrivals": [0, 105, 196, 304, 397, 500], "period": 100, "jitter_bound": 5})
        r_by = PRCTSwissMultitool.reveal(b"PRCT_SELF_REVEALING_WHOLE")
        require(
            r_tm["fixpoint_reached"]
            and r_tm["rounds_executed"] == 3
            and r_tm["rest_closure_ledger"]["sturm_jacobi_equals_thiele_exact"]
            and r_tm["motion_commutator_ledger"]["timing_mean_drift"] == 0
            and 1 in r_tm["motion_commutator_ledger"]["cyclotomic_blind_orders"]
            and r_by["fixpoint_reached"]
            and r_by["rest_closure_ledger"]["epoch_inverse_844_exact"]
            and r_by["rest_closure_ledger"]["final_state_all_8_punctures_exact"]
            and r_by["irreducible_nts_with_discriminators"][0]["kind"] == "fano_30_common_mode_un",
            "Self-unfolding timing or byte stream failed",
        )

    run_suite("60_self_revealing_whole_not_nt_galois_closure_and_fixpoint_unfolding", s60)

    # 61. Theorem 38A/38B: Non-Inline Curvature (Delta-Cancellation), Direct Contacts, Horizon Decimation & -0 != +0
    def s61() -> None:
        # 1. Theorem 38A: Flat Delta-Cancellation & Direct-Contact Factor-Port Purification
        dc = purify_direct_contacts_and_non_curvature(moduli=(5, 7, 10, 11))
        require(
            dc["all_exact"]
            and dc["flat_delta_cancellation"]["gamma_equals_kappa_diff_exact"]
            and dc["flat_delta_cancellation"]["standard_2cocycle_minus_kappa_uv_exact"]
            and dc["flat_delta_cancellation"]["unshifted_2cocycle_failing_twin_caught"]
            and dc["flat_delta_cancellation"]["phase_sum_zero_exact"]
            and dc["flat_delta_cancellation"]["values_in_minus1_0_plus1"]
            and dc["flat_delta_cancellation"]["inline_curvature_needed"] is False
            and dc["direct_vs_indirect_factor_contacts"]["raw_dyadic_indirect_cycles_found"] >= 1
            and dc["direct_vs_indirect_factor_contacts"]["purified_direct_composable_cycles"] == 0
            and dc["direct_vs_indirect_factor_contacts"]["indirect_loop_purified_to_zero"]
            and dc["integral_M_minus_D_equals_2P"]["binary_D2_equals_M2_coalias"]
            and dc["integral_M_minus_D_equals_2P"]["integral_M_minus_D_equals_2P_exact"]
            and dc["direct_operand_and_17_16_equipoise"]["four_corner_P_mu_exact"]
            and dc["direct_operand_and_17_16_equipoise"]["boolean_eta_even_odd_split"] == (8, 8)
            and dc["direct_operand_and_17_16_equipoise"]["equipoise_17_to_16_injective_49_exact"]
            and dc["direct_operand_and_17_16_equipoise"]["posrem_999999_section_exact"]
            and dc["direct_operand_and_17_16_equipoise"]["posrem_witnesses"][999999]["posrem_W"] == 999999
            and dc["direct_operand_and_17_16_equipoise"]["posrem_witnesses"][1285713]["posrem_W"] == 285714,
            "Theorem 38A non-inline curvature / direct-contact purification failed",
        )

        # 2. Theorem 38B: Purified Galois Closure, Horizon Bit Decimation (C_1 <-> C_3), -0 != +0 & Russell's Rainbow
        pg = purify_galois_closure_with_horizon_decimation()
        require(
            pg["all_exact"]
            and pg["horizon_bit_decimation"]["galois_frobenius_C1_fixes_code"]
            and pg["horizon_bit_decimation"]["nonresidue_C3_crosses_to_conjugate"]
            and pg["horizon_bit_decimation"]["conjugate_code_intersection"] == ("0x00", "0x7F")
            and pg["horizon_bit_decimation"]["intersection_is_plus0_and_minus0"]
            and pg["horizon_bit_decimation"]["p7_unique_wall_prime_escape"]
            and pg["horizon_bit_decimation"]["all_2048_diamorph_horizon_hinges_exact"]
            and pg["signed_zero_horizon_eac"]["plus_zero_0x00_fixed"]
            and pg["signed_zero_horizon_eac"]["minus_zero_0x7F_fixed"]
            and pg["signed_zero_horizon_eac"]["all_128_complements_sum_to_minus_zero"]
            and pg["signed_zero_horizon_eac"]["all_16384_pairs_exact_mod_127"]
            and pg["signed_zero_horizon_eac"]["plus_zero_distinct_from_minus_zero"]
            and pg["purified_closure_and_rainbow"]["g8_even_odd_full_proper_views_identical"]
            and pg["purified_closure_and_rainbow"]["g9_same_distinction_face_distinct_reader_graphs"]
            and pg["purified_closure_and_rainbow"]["g9_fiber_counts_g_vs_h"] == (2, 4)
            and pg["purified_closure_and_rainbow"]["positive_galois_hallucinations_743"] == 28
            and pg["purified_closure_and_rainbow"]["polarized_purified_hallucinations_743"] == 0
            and pg["unbounded_relation_scope_guard"]["embedded_10bit_syn13"] == 13
            and pg["unbounded_relation_scope_guard"]["ambient_single_bit_leader"] == 4096
            and pg["unbounded_relation_scope_guard"]["escapes_10bit_carrier_exact"]
            and pg["unbounded_relation_scope_guard"]["galois_and_hamming_are_scene_local_shadows"],
            "Theorem 38B purified Galois / horizon decimation / -0 != +0 / Russell's Rainbow failed",
        )

        # 3. Direct unit checks on rx_eac_n (8-bit +0 != -0) and diamorph_horizon_hinge (0xFF vs 0x00)
        require(
            rx_eac_n(0, 0, 8) == 0
            and rx_eac_n(0xFF, 0xFF, 8) == 0xFF
            and rx_eac_n(0xA5, 0x5A, 8) == 0xFF
            and diamorph_horizon_hinge(0xFF, 3)["q_bit"] == 1
            and diamorph_horizon_hinge(0xFF, 3)["deletion7"] == 0x7F
            and diamorph_horizon_hinge(0xFF, 3)["contraction7"] == 0x00
            and diamorph_horizon_hinge(0x00, 3)["q_bit"] == 0,
            "8-bit rx_eac_n or diamorph_horizon_hinge check failed",
        )

        # 4. PRCTWhole.unfold non-inline curvature gate (False on flat equation, True on curved/faulted graph)
        u_flat = PRCTWhole.unfold("x + 1/7*x = 19")
        u_curv = PRCTWhole.unfold([(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 8), (1, 2, 4)])
        require(
            u_flat["contact_and_non_curvature_gate"]["inline_curvature_bias_excised"] is True
            and u_flat["contact_and_non_curvature_gate"]["curvature_escalated_only_on_surviving_nonflat_defect"] is False
            and u_curv["contact_and_non_curvature_gate"]["curvature_escalated_only_on_surviving_nonflat_defect"] is True
            and u_flat["horizon_decimation_and_minus_zero"]["signed_zero_distinct_7bit"] is True
            and u_flat["unbounded_scene_scope"]["galois_hamming_role"] == "scene_local_shadow_of_unbounded_relation"
            and u_flat["unbounded_scene_scope"]["global_finite_width_imposed"] is False
            and u_flat["unbounded_scene_scope"]["russells_rainbow_reader_graphs_preserved"] is True,
            "PRCTWhole.unfold non-inline curvature / horizon / unbounded scope gate failed",
        )

    run_suite("61_direct_contact_non_curvature_purified_galois_horizon_decimation_and_minus_zero", s61)

    # 62. Theorem 39: Nine Harmonic Perspective Laws, Modular Null-to-Output Lift & Dynamic Horizon Binary Carry
    def s62() -> None:
        # 1. All 9 shared-human-perspective exact Z/Q geometric laws (each paired with a failing twin)
        nh = verify_nine_harmonic_perspective_laws()
        require(
            nh["all_exact"]
            and nh["c01_overlapping_gluing_and_loop_flip"]
            and nh["c02_flat_view_stretch_and_shape_size_tradeoff"]
            and nh["c03_three_complementary_s2_views"]
            and nh["c04_seam_shortcut_and_hidden_full_turns"]
            and nh["c05_corner_gap_balance_and_dual_swap"]
            and nh["c06_sightline_crossing_and_blind_ring"]
            and nh["c07_shifting_anchor_and_weight_history_kernel_dim"]["exact"]
            and nh["c07_shifting_anchor_and_weight_history_kernel_dim"]["kernel_dim"] == 4
            and nh["c08_zooming_out_majority_reversal"]["exact"]
            and nh["q160_route_agreement_and_discrepancy_vector"]["exact"],
            "Nine shared-human-perspective harmonic laws failed",
        )

        # 2. Static 8-seat / 28-contact / 56-section / 105-matching modular null-to-output lift (35 partitions)
        mn = verify_modular_null_to_output_lift()
        require(
            mn["all_exact"]
            and mn["counts"] == {"seats": 8, "contacts": 28, "sections": 56, "matchings": 105, "unordered_4_4_partitions": 35}
            and mn["ha1_ha2_ha3_exact"]
            and mn["all_35_qQ_in_ker_MT"]
            and mn["all_35_qQ_outside_R_A7Z_index_2"]
            and mn["failing_twin_even_lift_trivial"],
            "Modular null-to-output connecting lift failed",
        )

        # 3. Dynamic signed-zero swap, bound-free s2(3m)/s2(9m), recursive 3-adic lift, coupled tower & Safeguard #17
        dh = audit_dynamic_horizon_binary_carry_and_coupled_tower(max_m_carry=2000)
        require(
            dh["all_exact"]
            and dh["signed_zero_drain_swap"]["positive_horizon_a_prime_exact"]
            and dh["signed_zero_drain_swap"]["negative_horizon_e_concat_exact"]
            and dh["signed_zero_drain_swap"]["failing_twins_tripped"]
            and dh["binary_carry_bounds"]["step1_s2_3m_violations"] == 0
            and dh["binary_carry_bounds"]["step2_s2_9m_violations"] == 0
            and dh["binary_carry_bounds"]["sharp_peak_witnesses_exact"]
            and dh["recursive_3adic_and_coupled_tower"]["recursive_3adic_amplification_exact"]
            and dh["recursive_3adic_and_coupled_tower"]["bijective_integral_null_lift_exact"]
            and dh["recursive_3adic_and_coupled_tower"]["coupled_2S_3K_tower_exact"]
            and dh["safeguard_17_and_failing_twins"]["no_forced_midpoint_symmetrization_exact"]
            and dh["safeguard_17_and_failing_twins"]["mersenne63_scale_core_indivisible"]
            and dh["safeguard_17_and_failing_twins"]["pm2_carry_flip_100pct_exact"],
            "Dynamic horizon binary carry / coupled tower / Safeguard #17 failed",
        )

    run_suite("62_nine_harmonic_perspectives_modular_null_lift_and_dynamic_horizon_carry", s62)

    # 63. Clean-table & file-path reveal regression + Continuous Signed-Zero Seam, Neighbor-Gap Equipoise & Hankel Law
    def s63() -> None:
        import tempfile

        # 1. Clean-table witness (6 columns, 11 rows, zero phantom joins) must NOT crash reveal_from_nots_and_nts
        clean_cols = ("c0", "c1", "c2", "c3", "c4", "c5")
        clean_rows = [(i, i % 3, i % 2, (i * 2) % 5, i + 10, i * i) for i in range(11)]
        rev_clean = reveal_from_nots_and_nts({"rows": clean_rows, "col_names": list(clean_cols)})
        require(
            rev_clean["fixpoint_reached"]
            and rev_clean["rest_closure_ledger"].get("view_join_repaired_exact") is True
            and rev_clean["motion_commutator_ledger"].get("spurious_phantom_joins_caught") == 0,
            "Clean lossless table failed in reveal_from_nots_and_nts",
        )

        # 2. Existing JSON and CSV file paths must be opened as tables, never hashed as filename text
        with tempfile.TemporaryDirectory() as td:
            p_json = Path(td) / "clean_table.json"
            p_json.write_text(
                json.dumps({"rows": [list(r) for r in clean_rows], "col_names": list(clean_cols)}),
                encoding="utf-8",
            )
            rev_file_json = reveal_from_nots_and_nts(str(p_json))
            require(
                rev_file_json["fixpoint_reached"]
                and rev_file_json["input_archetype"] != "text_or_symbol_stream"
                and rev_file_json["rest_closure_ledger"].get("view_join_repaired_exact") is True,
                "JSON file path was not opened by reveal_from_nots_and_nts",
            )
            p_csv = Path(td) / "clean_table.csv"
            p_csv.write_text(
                ",".join(clean_cols) + "\n" + "\n".join(",".join(str(x) for x in r) for r in clean_rows) + "\n",
                encoding="utf-8",
            )
            rev_file_csv = reveal_from_nots_and_nts(str(p_csv))
            require(
                rev_file_csv["fixpoint_reached"]
                and rev_file_csv["input_archetype"] != "text_or_symbol_stream"
                and rev_file_csv["rest_closure_ledger"].get("view_join_repaired_exact") is True,
                "CSV file path was not opened by reveal_from_nots_and_nts",
            )

        # 3. Exact Z/Q continuous signed-zero seam, neighbor-gap equipoise vs. rest, two blind towers, & Cauchy-Binet Hankel law
        cs = verify_continuous_seam_and_hankel_substance_relation()
        require(
            cs["all_exact"]
            and cs["two_blind_towers_and_source_positivity"]["exact"]
            and cs["neighbor_gap_equipoise"]["exact"]
            and cs["continuous_one_way_signed_zero_seam"]["exact"]
            and cs["cauchy_binet_substance_times_relation"]["real_positive_exact"]
            and cs["cauchy_binet_substance_times_relation"]["surplus_flip_exact"],
            "Continuous seam / neighbor-gap equipoise / Cauchy-Binet Hankel verification failed",
        )

    run_suite("63_reveal_clean_table_filepath_and_continuous_seam_hankel", s63)

    # 64. User-Parameterized Exact Z/Q Perspective Solvers (Stretch, Blind Ring, Moving Anchor, Equipoise, Hankel)
    def s64() -> None:
        # 1. Flat-view stretch tensor: isometry vs. conformal-only vs. equal-area-only
        st_iso = analyze_flat_view_stretch([[Fraction(3, 5), Fraction(-4, 5)], [Fraction(4, 5), Fraction(3, 5)]])
        st_conf = analyze_flat_view_stretch([[2, 0], [0, 2]])
        st_area = analyze_flat_view_stretch([[2, 0], [0, Fraction(1, 2)]])
        require(
            st_iso["is_isometry"] and st_iso["area_stretch_sq_det_M"] == 1
            and st_conf["is_conformal"] and not st_conf["is_isometry"] and st_conf["area_stretch_sq_det_M"] == 16
            and st_area["is_equal_area"] and not st_area["is_conformal"] and st_area["shape_discriminant_2d"] > 0,
            "analyze_flat_view_stretch classification or failing twins broke",
        )

        # 2. Three-landmark blind ring: on-ring (3,4) vs. off-ring (6,6) on radius-5 circle
        br_on = check_three_landmark_blind_ring([(5, 0), (0, 5), (-5, 0)], (3, 4))
        br_off = check_three_landmark_blind_ring([(5, 0), (0, 5), (-5, 0)], (6, 6))
        require(
            br_on["on_blind_ring"] and br_on["circumcenter"] == (0, 0) and br_on["radius_sq"] == 25
            and not br_off["on_blind_ring"] and br_off["circumcircle_det"] != 0,
            "check_three_landmark_blind_ring failed on-ring/off-ring separation",
        )

        # 3. Moving-anchor weight kernel: N=5 in 2D => generic dim = 2*5 - 2 - 4 = 4
        pos5 = [(0, 0), (1, 0), (0, 1), (2, 1), (1, 3)]
        vel5 = [(1, 0), (0, 1), (-1, 1), (2, -1), (0, -2)]
        mk = compute_moving_anchor_weight_kernel(pos5, vel5)
        require(
            mk["kernel_dim"] == 4 and mk["generic_formula_2N_minus_2_minus_2d"] == 4,
            "compute_moving_anchor_weight_kernel dimension mismatch",
        )

        # 4. Neighbor-gap equipoise on arbitrary rational roots (source-only == list form + exact closure margin 1 - e)
        eq = compute_neighbor_gap_equipoise([Fraction(-3), Fraction(-1), Fraction(0), Fraction(2), Fraction(5)])
        require(
            eq["all_source_only_identities_exact"]
            and eq["pair_count"] == 4
            and all(
                p["closure_margin_1_minus_e"] == Fraction(1) - p["equipoise_e_list"]
                and p["closes_under_frozen_rest"] == (p["equipoise_e_list"] < 1)
                for p in eq["pairs"]
            ),
            "compute_neighbor_gap_equipoise failed",
        )

        # 5. Cauchy-Binet Hankel on positive real atoms vs. off-axis conjugate surplus/flip
        hk_real = compute_cauchy_binet_hankel([1, Fraction(1, 2), Fraction(1, 3), Fraction(1, 5)])
        hk_neg = compute_cauchy_binet_hankel([1, Fraction(1, 2), Fraction(1, 3), Fraction(-1, 5)])
        hk_surplus = compute_cauchy_binet_hankel([0, 10], conj_pairs=[(5, 4, 1)], max_order=2)
        hk_flip = compute_cauchy_binet_hankel([0, 10], conj_pairs=[(5, 6, 1)], max_order=2)
        require(
            hk_real["all_even_positive"] and hk_real["all_odd_positive"] and hk_real["cauchy_binet_direct_sum_exact"]
            and hk_neg["all_even_positive"] and not hk_neg["all_odd_positive"]
            and hk_surplus["even_hankel_minors"][1] == 72 and hk_flip["even_hankel_minors"][1] == -88,
            "compute_cauchy_binet_hankel failed passing/failing separation",
        )

    run_suite("64_user_parameterized_perspective_geometry_equipoise_and_hankel", s64)

    # 65. Three Cross-Face Mathematical Discoveries (Thiele-Seam-Hankel Discriminant, Stretch+Curl Dual Split, Pointwise Shear Gamma=0 Bridge)
    def s65() -> None:
        # Discovery 1: Exact Q[u] Jacobi-Thiele-Equipoise-Cauchy-Binet seam discriminant disc_u = 16 c^2 g
        seam = audit_spectral_seam_thiele_discriminant(
            center_c=Fraction(3),
            g_values=(Fraction(2), Fraction(0), Fraction(-2)),
            extra_real_atoms=(Fraction(7), Fraction(11)),
        )
        require(
            seam["all_exact"]
            and seam["backward_heat_disc_slope_d_disc_dtau"] == 32 * 9
            and seam["scans"][0]["regime"] == "real_on_axis_plus0"
            and seam["scans"][0]["disc_u_recovered"] == 16 * 9 * 2
            and seam["scans"][0]["top_u_hankel_det"] > 0
            and seam["scans"][1]["regime"] == "seam_zero_degree_drop"
            and seam["scans"][1]["froissart_degree_drop_at_seam"] is True
            and seam["scans"][1]["top_u_hankel_det"] == 0
            and seam["scans"][2]["regime"] == "off_axis_conjugate_minus0"
            and seam["scans"][2]["disc_u_recovered"] == -16 * 9 * 2
            and seam["scans"][2]["top_u_hankel_det"] < 0
            and all(sc["hankel_equals_positive_square_times_disc"] and sc["failing_twin_wrong_center_breaks_disc"] for sc in seam["scans"]),
            "Discovery 1 (Thiele-Seam-Hankel discriminant bridge) failed",
        )

        # Discovery 2: Exact Q stretch + curl + signed orientation split tr(J)^2 + det(W) = tr(M) + 2 det(J)
        rot = analyze_flat_view_stretch([[Fraction(3, 5), Fraction(-4, 5)], [Fraction(4, 5), Fraction(3, 5)]])
        refl = analyze_flat_view_stretch([[Fraction(3, 5), Fraction(4, 5)], [Fraction(4, 5), Fraction(-3, 5)]])
        shear = analyze_flat_view_stretch([[2, 0], [0, Fraction(1, 2)]])
        ident = analyze_flat_view_stretch([[1, 0], [0, 1]])
        comb = analyze_flat_view_stretch([[2, 1], [0, 1]])
        require(
            rot["stretch_curl_regime"] == "pure_rotation_isometry"
            and rot["has_rotational_curl"] is True
            and rot["det_J"] == 1
            and rot["stretch_curl_identity_exact"] is True
            and rot["cauchy_riemann_defect_sq_2d"] == 0
            and refl["stretch_curl_regime"] == "orientation_reversing_isometry"
            and refl["has_rotational_curl"] is False
            and refl["det_J"] == -1
            and refl["stretch_curl_identity_exact"] is True
            and shear["stretch_curl_regime"] == "equal_area_no_curl"
            and shear["has_rotational_curl"] is False
            and shear["stretch_curl_identity_exact"] is True
            and shear["cauchy_riemann_defect_sq_2d"] > 0
            and ident["stretch_curl_regime"] == "identity_isometry"
            and comb["stretch_curl_regime"] == "combined_stretch_and_curl"
            and comb["stretch_curl_identity_exact"] is True,
            "Discovery 2 (exact Q stretch+curl+orientation split) failed",
        )

        # Discovery 3: Why periodic base-shear unblinding b' = b + mh is carry-free (pointwise Gamma_m == 0) + non-multiple failing twin
        sh6 = verify_shear_zero_gamma_bridge(m=6, b=2, h=1, non_multiple_delta=1)
        sh12 = verify_shear_zero_gamma_bridge(m=12, b=3, h=2, non_multiple_delta=5)
        require(
            sh6["all_exact"]
            and sh6["pointwise_gamma_zero_all_pairs"] is True
            and sh6["failing_twin_period_sum_still_zero"] is True
            and sh6["failing_twin_injects_carry_distortion"] is True
            and sh12["all_exact"]
            and sh12["pointwise_gamma_zero_all_pairs"] is True
            and sh12["failing_twin_nonzero_pointwise_gamma_count"] > 0,
            "Discovery 3 (pointwise Delta-Cancellation shear bridge) failed",
        )

    run_suite("65_three_cross_face_discoveries_thiele_seam_curl_stretch_and_shear_gamma", s65)

    # 66. Anti-Topography Gate: Negative Rendition + Dispersed Whole vs. Gratuitous Added Topography (with Genuine-Obstruction Failing Twin)
    def s66() -> None:
        at = audit_anti_topography_principle()
        require(
            at["all_exact"]
            and at["witness_table"]["verdict"] == "DISSUADE_ADDED_TOPOGRAPHY"
            and at["witness_table"]["added_topography_artifact"]["hallucinated_rows"] == 28
            and at["witness_network"]["verdict"] == "DISSUADE_ADDED_TOPOGRAPHY"
            and at["witness_network"]["added_topography_artifact"]["smears_healthy_nodes"] is True
            and at["witness_periodic_shear"]["verdict"] == "DISSUADE_ADDED_TOPOGRAPHY"
            and at["witness_roots"]["verdict"] == "DISSUADE_ADDED_TOPOGRAPHY"
            and at["witness_seam_degree_shed"]["degree_drops_at_seam_g0"] is True
            and at["failing_twin_genuine_obstruction"]["separates_gratuitous_from_genuine"] is True,
            "Anti-Topography Principle gate or genuine-obstruction failing twin failed",
        )

    run_suite("66_anti_topography_negative_rendition_and_dispersed_whole_gate", s66)

    # 67. Carrier-Bias Law (Ordered Magnitudes vs Parity) & Wind13 Exponent-Preserving Lattice
    def s67() -> None:
        bias = audit_carrier_bias()
        require(
            bias["all_exact"]
            and bias["recommended_carrier"] == CarrierKind.ORDERED
            and bias["forbidden_on_ordered"] == "hamming743_unweighted_snap"
            and bias["bit6_to_bit0_weight_ratio"] == 64
            and bias["cliff_jump_0x7F_to_0x80_hamming_bits"] == 8
            and bias["cliff_jump_0x3F7F_to_0x3F80_factor"] == Fraction(256, 255)
            and bias["wind13_beats_hamming_on_ordered"]
            and bias["parity_carrier_zero_syndrome_codewords"] == 16,
            "Carrier-Bias Gate (ordered vs parity) failed",
        )
        # Wind13 preserves exponent across 0x3F7F..0x3F80 seam without 2^128 cliff blow-up
        for w in (0x3F7F, 0x3F80, 0x3F95, 0x4049, 0xBF80, 0xC049):
            tok = Wind13Codec.encode_u16(w)
            rec_q = Wind13Codec.decode_to_fraction(tok)
            orig_q = _bf16_to_exact_fraction(w)
            rel_err = abs(rec_q - orig_q) / abs(orig_q)
            require(
                tok[1] == ((w >> 7) & 0xFF)
                and tok[0] == ((w >> 15) & 1)
                and rel_err <= Fraction(1, 16),
                f"Wind13 exponent/error invariant failed at {hex(w)}",
            )

    run_suite("67_llms_carrier_bias_and_wind13_lattice", s67)

    # 68. GapNotSpace Codec (Void-Gap Lossless Encoding + Non-Monotone Failing Twin)
    def s68() -> None:
        for seq in ((10, 11, 15, 22, 23), (0, 7, 42, 100), (999,), ()):
            pkt = GapNotSpaceCodec.encode(seq)
            rec = GapNotSpaceCodec.decode(pkt)
            require(rec == seq, f"GapNotSpace round-trip failed for {seq}")
            if seq:
                require(pkt["span"] == pkt["length"] + pkt["excluded_void_count"], "GapNotSpace span conservation failed")
        bad_caught = False
        try:
            GapNotSpaceCodec.encode((5, 5, 6))
        except PRCTInputError:
            bad_caught = True
        require(bad_caught, "Failing twin: non-strict monotone sequence must be rejected")

    run_suite("68_llms_gap_not_space_lossless_void_codec", s68)

    # 69. GF(16) RS(15,11): every single and every double nibble error corrected (exhaustive); beyond the radius
    def s69() -> None:
        msg = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
        cw = GF16ZeroByteECC.encode_11_into_15_nibbles(msg)
        require(GF16ZeroByteECC.syndromes(cw) == (0, 0, 0, 0), "RS(15,11) zero syndrome failed")
        singles = 0
        for i in range(15):
            for e in range(1, 16):
                cor = list(cw)
                cor[i] ^= e
                res1 = GF16ZeroByteECC.decode_15(cor)
                singles += res1["status"] == "CORRECTED_1" and list(res1["data"]) == msg
        require(singles == 225, f"RS single errors corrected {singles}/225")
        doubles = 0
        for i in range(15):
            for j in range(i + 1, 15):
                for e in range(1, 16):
                    for f in range(1, 16):
                        cor2 = list(cw)
                        cor2[i] ^= e
                        cor2[j] ^= f
                        res2 = GF16ZeroByteECC.decode_15(cor2)
                        doubles += res2["status"] == "CORRECTED_2" and list(res2["data"]) == msg
        require(doubles == 23625, f"RS double errors corrected {doubles}/23625")
        # Beyond the radius (distance 5): this triple error is flagged, and another one decodes to a different
        # codeword, which is what a code of distance 5 allows. Both are reported; neither is called correct.
        cor3 = list(cw)
        cor3[0] ^= 0x1
        cor3[4] ^= 0x2
        cor3[9] ^= 0x4
        res3 = GF16ZeroByteECC.decode_15(cor3)
        require(res3["status"] == "UNCORRECTABLE" and res3["data"] is None, "RS(15,11) triple error (0,4,9) not flagged")
        miscorrected = None
        for i in range(15):
            for e in range(1, 16):
                cand = list(cw)
                cand[0] ^= 0x1
                cand[4] ^= 0x2
                cand[i if i not in (0, 4) else 14] ^= e
                r = GF16ZeroByteECC.decode_15(cand)
                if r["status"] != "UNCORRECTABLE" and list(r["data"]) != msg:
                    miscorrected = (i, e)
                    break
            if miscorrected:
                break
        require(miscorrected is not None, "expected a triple error beyond the radius to decode to another codeword")

    run_suite("69_llms_gf16_zero_byte_rs15_11_ecc", s69)

    # 70. ExactDotF40 exact dot, Tail Trit & Certified Early Exit
    def s70() -> None:
        d1 = ExactDotF40.dot_exact([1, 2, 3], [Fraction(1, 2), Fraction(1, 3), Fraction(1, 4)], quantum=Fraction(1, 8))
        d1_rev = ExactDotF40.dot_exact([3, 2, 1], [Fraction(1, 4), Fraction(1, 3), Fraction(1, 2)], quantum=Fraction(1, 8))
        require(
            d1["exact"] == Fraction(23, 12)
            and d1["exact"] == d1_rev["exact"]
            and d1["tail_trit"] == 1
            and d1["approx_quantum"] + d1["tail_residual"] == d1["exact"],
            "ExactDotF40 carry-save / tail trit identity failed",
        )
        ee_pass = ExactDotF40.certified_early_exit([1, 1, 1, 1], [1, 1, 0, 0], threshold=5, prefix_len=2)
        ee_twin = ExactDotF40.certified_early_exit([1, 1, 10, 10], [1, 1, 1, 1], threshold=5, prefix_len=2)
        require(
            ee_pass["pruned"] is True
            and ee_pass["certificate_sound"] is True
            and ee_twin["pruned"] is False
            and ee_twin["certificate_sound"] is True,
            "ExactDotF40 early-exit certificate vs tight failing twin failed",
        )

    run_suite("70_llms_exact_dot_f40_tail_trit_and_early_exit", s70)

    # 71. M61 = 2^61 - 1 hash: associativity, and range bisection between a clean and a suspect copy
    def s71() -> None:
        a, b, c = b"FACE_I_", b"FACE_II_III_", b"FACE_IV_ONE"
        ha, hb, hc = (
            MersenneTessLocalizer.hash_bytes(a),
            MersenneTessLocalizer.hash_bytes(b),
            MersenneTessLocalizer.hash_bytes(c),
        )
        hab = MersenneTessLocalizer.combine(ha, hb, len(b))
        hbc = MersenneTessLocalizer.combine(hb, hc, len(c))
        left_assoc = MersenneTessLocalizer.combine(hab, hc, len(c))
        right_assoc = MersenneTessLocalizer.combine(ha, hbc, len(b) + len(c))
        full = a + b + c
        root_tree, _ = MersenneTessLocalizer.build_tree(full, leaf_size=4)
        require(
            left_assoc == right_assoc == MersenneTessLocalizer.hash_bytes(full) == root_tree,
            "M61 associative concatenation invariant failed",
        )
        bad = bytearray(full)
        bad[3] ^= 0x11
        bad[17] ^= 0x80
        loc = MersenneTessLocalizer.localize_tamper(full, bytes(bad))
        clean_loc = MersenneTessLocalizer.localize_tamper(full, full)
        require(
            loc["tamper_indices"] == (3, 17) and not loc["root_match"]
            and clean_loc["tamper_indices"] == () and clean_loc["root_match"],
            "M61 range-bisection localization failed",
        )

    run_suite("71_llms_mersenne_tess_m61_associative_localizer", s71)

    # 72. BoundedContextEngine: the four hand-chosen illustrations run (not a test on unseen data)
    def s72() -> None:
        bce = BoundedContextEngine.audit_end_to_end()
        require(
            bce["all_exact"]
            and bce["face1_ambient_contrast"]["raw_dot_hijacked_by_hub"]
            and bce["face1_ambient_contrast"]["recovers_needle"]
            and bce["face2_epoch_inverse"]["byte_overhead_ratio"] == Fraction(1, 1)
            and bce["face2_epoch_inverse"]["lossless_roundtrip"]
            and bce["face3_way_rope_chirality"]["chirality_separated"]
            and bce["face4_mean_shift_eviction"]["needle_preserved"],
            "BoundedContextEngine 4-Face unity check failed",
        )

    run_suite("72_llms_bounded_context_four_face_unity", s72)

    # 73. Zero-SymPy Collatz Operator Dissolution & mod NOT Field (m=2^k vs m=24)
    def s73() -> None:
        c24 = dissolve_collatz_operators(modulus=24)
        c16 = dissolve_collatz_operators(modulus=16)
        require(
            c24["all_exact"]
            and c24["zero_external_deps"]
            and c24["sympy_replaced"]
            and c24["d2_polynomial_diff_coeffs_x_q_1"] == [0, 2, -2]
            and c24["bitwise_xor_equals_mod_not"] is False
            and c16["all_exact"]
            and c16["bitwise_xor_equals_mod_not"] is True
            and c24["failing_twin_q3_breaks_commutativity"],
            "Zero-sympy Collatz operator dissolution or mod NOT check failed",
        )

    run_suite("73_zero_sympy_collatz_operator_dissolution_and_mod_not", s73)

    # 74. Unified THE ONE (ObservationPacket Double-Entry, analyze() & showcase())
    def s74() -> None:
        sc_res = showcase()
        require(sc_res["all_exact"], "THE ONE showcase() failed")
        # Test Persistence taxonomy & double-entry across key states
        p_closed = analyze({"gf16_nibbles": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]})
        cw = p_closed["details"]["codeword15"]
        bad1 = list(cw)
        bad1[4] ^= 0x7
        p_rep = analyze({"gf16_received": bad1})
        bad3 = list(cw)
        bad3[0] ^= 0x1
        bad3[5] ^= 0x2
        bad3[10] ^= 0x4
        p_inc = analyze({"gf16_received": bad3})
        p_disp = analyze({"b16_words": [0x3F7F, 0x3F80, 0x3F95]})
        p_bytes = analyze(b"THE_ONE_STREAM_PACKET")
        p_w5 = analyze({"edges": [(0, 1, 11), (1, 2, -9), (0, 2, 2)], "edge_bounds": [1, 1, 2]})
        require(
            p_closed["persistence"] == Persistence.CLOSED
            and p_closed["packet"]["double_entry_verified"]
            and p_rep["persistence"] == Persistence.REPAIRABLE
            and p_rep["packet"]["double_entry_verified"]
            and p_inc["persistence"] == Persistence.INCOMPATIBLE
            and p_disp["carrier_kind"] == CarrierKind.ORDERED
            and p_disp["packet"]["double_entry_verified"]
            and p_bytes["carrier_kind"] == CarrierKind.PARITY
            and p_bytes["packet"]["algebra_law"] == "xor"
            and p_bytes["packet"]["double_entry_verified"]
            and p_w5["persistence"] == Persistence.INCOMPATIBLE
            and p_w5["packet"]["double_entry_verified"],
            "THE ONE unified analyze() Persistence / CarrierKind / double-entry check failed",
        )

    run_suite("74_the_one_unified_analyze_packet_and_showcase", s74)

    return {
        "status": "ALL_PASS",
        "suite_count": len(suites),
        "total_checks": checks_passed,
        "suites": suites,
    }


__all__ = ['run_self_test']
