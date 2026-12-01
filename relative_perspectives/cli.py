"""Unified CLI entrypoint and formatters for relative-perspectives / prct."""
from __future__ import annotations

import argparse
import cmath
from collections import Counter, defaultdict, deque
from contextvars import ContextVar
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
from .verify import (
    run_self_test,
)

def _format_summary(cmd: Optional[str], data: Any) -> str:
    """Format a compact, human-readable terminal verdict for any CLI command (`--summary`)."""
    lines: list[str] = []
    if not isinstance(data, dict):
        return str(data)
    header = f"[Relative Perspectives :: {cmd or 'output'}]"
    lines.append(header)

    if cmd == "self-test":
        lines.append(f"  status       : {data.get('status')} ({data.get('suite_count')} suites, {data.get('total_checks')} checks)")
        return "\n".join(lines)

    if cmd == "synthesize-scene":
        roles = data.get("column_roles", {})
        role_map = {k: v.get("role") if isinstance(v, dict) else v for k, v in roles.items()} if isinstance(roles, dict) else roles
        lines.append(f"  table        : {data.get('rows')} rows x {len(data.get('columns', []))} cols {data.get('columns')}")
        lines.append(f"  column roles : {role_map}")
        tp = data.get("target_probe_plan")
        if isinstance(tp, dict):
            lines.append(
                f"  min probes   : {tp.get('minimal_scopes')} "
                f"(static={tp.get('minimum_static_readings')}, adaptive={tp.get('minimum_worst_case_adaptive_readings')})"
            )
        nsq = data.get("negative_spectrum_query")
        if isinstance(nsq, dict):
            ts = nsq.get("target_status") if isinstance(nsq.get("target_status"), dict) else {}
            lines.append(
                f"  slice query  : matched={nsq.get('ARE_count')} excluded={nsq.get('NOT_count')} "
                f"ties={nsq.get('NT_ambiguity')} | target_determined={ts.get('target_determined')} "
                f"attained={ts.get('attained_values')} gate={ts.get('gate_state')}"
            )
        mf = data.get("minimal_forbidden_combinations") or data.get("minimal_forbidden_nkots")
        if isinstance(mf, dict):
            cnt = mf.get("nkot_count", mf.get("minimal_forbidden_count", len(mf.get("nkots", []))))
            lines.append(f"  forbidden    : count={cnt} excluded_tuples={mf.get('excluded_cardinality')}")
        return "\n".join(lines)

    if cmd == "repair-views":
        lines.append(
            f"  status       : {data.get('status')} | actual_rows={data.get('actual_distinct_tuples')} | "
            f"joined_before_repair={data.get('joined_before_repair')}"
        )
        lines.append(
            f"  phantoms     : {data.get('spurious_count')} before -> {data.get('remaining_spurious_count')} after | "
            f"verified={data.get('repair_verified')}"
        )
        lines.append(f"  added views  : {data.get('added_views', [])}")
        return "\n".join(lines)

    if cmd == "holonomy-mesh":
        hh = data.get("hodge_helmholtz")
        if isinstance(hh, dict):
            pbv = hh.get("physical_bound_violations") or []
            lines.append(f"  potentials   : {hh.get('potential_phi')}")
            lines.append(
                f"  conservative : {hh.get('exact_conservative')} | r_curl={hh.get('r_curl')} | "
                f"nonzero_cycles={len(hh.get('nonzero_cycles') or [])}"
            )
            if pbv or hh.get("cycle_consistent_but_metric_impossible"):
                lines.append(
                    f"  edge bounds  : violations={len(pbv)} | "
                    f"cycle_consistent_but_metric_impossible={hh.get('cycle_consistent_but_metric_impossible')}"
                )
        fd = data.get("cographic_fault_decode")
        if isinstance(fd, dict):
            hyps = fd.get("hypotheses") or []
            top_h = hyps[0] if hyps else None
            imm = fd.get("l1c_immune_vertices") or []
            imm_compact = [(v["vertex"], v["phi"]) for v in imm if isinstance(v, dict)]
            lines.append(
                f"  fault decode : status={fd.get('status')} lambda={fd.get('cut_distance_lambda')} "
                f"min_weight={fd.get('minimum_fault_weight')} immune={imm_compact}"
            )
            if isinstance(top_h, dict):
                lines.append(
                    f"  top fault    : edges={top_h.get('fault_edges')} values={top_h.get('fault_values')} "
                    f"repaired_phi={top_h.get('potential_phi')}"
                )
        fc = data.get("functional_carry")
        if isinstance(fc, dict):
            lines.append(f"  carry solve  : {fc.get('status', 'ok')} sol={fc.get('solution', fc.get('x'))}")
        return "\n".join(lines)

    if cmd == "perspective":
        st = data.get("flat_view_stretch")
        if isinstance(st, dict):
            lines.append(
                f"  flat stretch : {st.get('classification')} | stretch+curl={st.get('stretch_curl_regime')} | "
                f"det(M)={st.get('area_stretch_sq_det_M')} | det(J)={st.get('det_J')} | curl={st.get('has_rotational_curl')}"
            )
            if "stretch_curl_identity_exact" in st:
                lines.append(
                    f"  2D Q-law     : tr(J)^2+det(W)==tr(M)+2det(J): {st.get('stretch_curl_identity_exact')} | "
                    f"Cauchy-Riemann defect={st.get('cauchy_riemann_defect_sq_2d')}"
                )
        br = data.get("three_landmark_blind_ring")
        if isinstance(br, dict):
            lines.append(f"  blind ring   : on_blind_ring={br.get('on_blind_ring')} det={br.get('circumcircle_det')} center={br.get('circumcenter')} r^2={br.get('radius_sq')}")
        mk = data.get("moving_anchor_weight_kernel")
        if isinstance(mk, dict):
            lines.append(f"  anchor kern  : N={mk.get('num_points_N')} d={mk.get('dimension_d')} kernel_dim={mk.get('kernel_dim')} (2N-2-2d={mk.get('generic_formula_2N_minus_2_minus_2d')})")
        eq = data.get("neighbor_gap_equipoise")
        if isinstance(eq, dict):
            pairs_s = [(p["pair"], p["equipoise_e_list"], p["toward_smaller_tau"]) for p in eq.get("pairs", [])]
            lines.append(f"  equipoise    : source_only_exact={eq.get('all_source_only_identities_exact')} | pairs={pairs_s}")
        hk = data.get("cauchy_binet_hankel")
        if isinstance(hk, dict):
            lines.append(f"  hankel       : even={hk.get('even_hankel_minors')} odd={hk.get('odd_shifted_hankel_minors')} cb_exact={hk.get('cauchy_binet_direct_sum_exact')}")
        sm = data.get("spectral_seam_thiele_discriminant")
        if isinstance(sm, dict):
            scans_s = [(s["g"], s["regime"], s["disc_u_recovered"], s["top_u_hankel_det"]) for s in sm.get("scans", [])]
            lines.append(f"  seam disc_u  : all_exact={sm.get('all_exact')} d(disc)/dtau={sm.get('backward_heat_disc_slope_d_disc_dtau')} | (g,regime,disc,detH)={scans_s}")
        sb = data.get("shear_zero_gamma_bridge")
        if isinstance(sb, dict):
            lines.append(
                f"  shear bridge : all_exact={sb.get('all_exact')} b'={sb.get('sheared_base_b_prime')} "
                f"pointwise_Gamma=0:{sb.get('pointwise_gamma_zero_all_pairs')} | "
                f"twin(delta={sb.get('failing_twin_delta')}): sum=0:{sb.get('failing_twin_period_sum_still_zero')} "
                f"nonzero_pts={sb.get('failing_twin_nonzero_pointwise_gamma_count')}"
            )
        at = data.get("anti_topography_gate")
        if isinstance(at, dict):
            ft = at.get("failing_twin_genuine_obstruction", {})
            lines.append(
                f"  anti-topo    : all_exact={at.get('all_exact')} | "
                f"dissuaded(table:+{at.get('witness_table', {}).get('added_topography_artifact', {}).get('hallucinated_rows')} hall, "
                f"net:L2_smear={at.get('witness_network', {}).get('added_topography_artifact', {}).get('smears_healthy_nodes')}, "
                f"shear:+{at.get('witness_periodic_shear', {}).get('added_topography_artifact', {}).get('nonzero_pointwise_carries')} carries, "
                f"seam_drop={at.get('witness_seam_degree_shed', {}).get('degree_drops_at_seam_g0')})"
            )
            lines.append(
                f"  twin gate    : identity={ft.get('identity_jacobian_verdict')} vs. "
                f"rotation={ft.get('pure_rotation_jacobian_verdict')} "
                f"(separates={ft.get('separates_gratuitous_from_genuine')})"
            )
        if len(lines) == 1:
            for k, v in data.items():
                lines.append(f"  {k}: all_exact={v.get('all_exact') if isinstance(v, dict) else v}")
        return "\n".join(lines)

    if cmd == "aha":
        lines.append(f"  mode         : {data.get('aha_mode', data.get('mode'))}")
        for key in (
            "aha_solution", "positive_root", "hidden_pole_x", "saturation_asymptote_y",
            "linearity_bias_error", "skm_closed_exact", "degree_pq", "rational_poles", "all_points_verified",
        ):
            if key in data and data[key] is not None:
                lines.append(f"  {key:<22s}: {data[key]}")
        return "\n".join(lines)

    if cmd == "timing-jitter":
        for key in ("arrival_jitter_and_drift", "lane8_untime_lock", "delayed_feedback_not_flush", "lag_and_chiral_audit"):
            sub_v = data.get(key)
            if isinstance(sub_v, dict):
                compact = {k: v for k, v in sub_v.items() if not isinstance(v, (dict, list)) or len(v) <= 6}
                lines.append(f"  {key}: {compact}")
        return "\n".join(lines)

    if cmd in ("cowork", "reveal"):
        if cmd == "cowork":
            lines.append(f"  mode         : {data.get('mode')}")
            lines.append(f"  handoffs     : {len(data.get('cowork_handoffs', []))} -> {data.get('cowork_handoffs')}")
            for k in data:
                if k not in ("mode", "cowork_handoffs"):
                    v = data[k]
                    if isinstance(v, dict):
                        brief = {sk: sv for sk, sv in v.items() if isinstance(sv, (bool, int, str)) and len(str(sv)) < 60}
                        lines.append(f"  {k}: {dict(list(brief.items())[:6])}")
            return "\n".join(lines)
        for k, v in data.items():
            if isinstance(v, dict):
                brief = {sk: sv for sk, sv in v.items() if isinstance(sv, (bool, int, str)) and len(str(sv)) < 60}
                lines.append(f"  {k}: {dict(list(brief.items())[:6])}")
        return "\n".join(lines)

    if cmd == "analyze":
        pkt = data.get("packet", {}) if isinstance(data.get("packet"), dict) else {}
        lines.append(f"  modality     : {data.get('modality')} | faces={data.get('faces_used')}")
        lines.append(f"  carrier/state: carrier={data.get('carrier_kind')} | persistence={data.get('persistence')}")
        lines.append(
            f"  packet       : WHOLE={pkt.get('whole')} | FOR={pkt.get('FOR_view')} | "
            f"AFT={pkt.get('AFT_lift')} | UN={pkt.get('UN_residual')} | "
            f"double_entry={pkt.get('double_entry_verified')}"
        )
        if pkt.get("minimal_discriminator"):
            lines.append(f"  discriminator: {pkt.get('minimal_discriminator')}")
        return "\n".join(lines)

    if cmd == "silicon":
        lines.append(f"  all_exact    : {data.get('all_exact')}")
        cb = data.get("carrier_bias", {}) if isinstance(data.get("carrier_bias"), dict) else {}
        if cb:
            lines.append(
                f"  carrier_bias : rec={cb.get('recommended_carrier')} | "
                f"hamming_err={cb.get('max_hamming_snap_rel_error')} vs wind13_err={cb.get('max_wind13_rel_error')}"
            )
        gf = data.get("gf16_zero_byte_ecc", {}) if isinstance(data.get("gf16_zero_byte_ecc"), dict) else {}
        if gf:
            lines.append(f"  gf16_ecc     : 2err_ok={gf.get('2_nibble_corrected')} | 3err_flagged={gf.get('3_nibble_uncorrectable_flagged')}")
        ts = data.get("mersenne_tess", {}) if isinstance(data.get("mersenne_tess"), dict) else {}
        if ts:
            lines.append(f"  mersenne_m61 : tamper_indices={ts.get('tamper_indices')}")
        bc = data.get("bounded_context_4face", {}) if isinstance(data.get("bounded_context_4face"), dict) else {}
        if bc:
            lines.append(f"  4face_bce    : all_exact={bc.get('all_exact')}")
        return "\n".join(lines)

    if cmd == "showcase":
        lines.append(f"  all_exact    : {data.get('all_exact')}")
        ua = data.get("unified_analyze_samples", {}) if isinstance(data.get("unified_analyze_samples"), dict) else {}
        for name_s, item_s in ua.items():
            if isinstance(item_s, dict):
                lines.append(
                    f"  {name_s:<21s}: carrier={item_s.get('carrier_kind'):<7s} "
                    f"state={item_s.get('persistence'):<12s} exact={item_s.get('double_entry_verified')}"
                )
        return "\n".join(lines)

    # Generic concise summary fallback for all remaining commands
    for k, v in data.items():
        if isinstance(v, dict):
            brief = {sk: sv for sk, sv in v.items() if isinstance(sv, (bool, int, str)) and len(str(sv)) < 60}
            lines.append(f"  {k}: {dict(list(brief.items())[:6]) if brief else list(v.keys())[:6]}")
        elif isinstance(v, list):
            lines.append(f"  {k}: list[{len(v)}] {v[:4]}")
        else:
            lines.append(f"  {k}: {v}")
    return "\n".join(lines)


_EMIT_MODE_CTX: ContextVar[tuple[bool, Optional[str]]] = ContextVar("_EMIT_MODE_CTX", default=(False, None))


def _emit(
    payload: Any,
    as_json: bool = True,
    *,
    summary: Optional[bool] = None,
    cmd: Optional[str] = None,
) -> None:
    """Print `payload` to stdout as indented JSON (default), compact `--summary`, or plain text."""
    ctx_sum, ctx_cmd = _EMIT_MODE_CTX.get()
    use_summary = ctx_sum if summary is None else summary
    use_cmd = ctx_cmd if cmd is None else cmd
    if use_summary:
        print(_format_summary(use_cmd, _json_safe(payload)))
    elif as_json:
        print(json.dumps(_json_safe(payload), indent=2))
    else:
        print(payload)


def build_parser() -> argparse.ArgumentParser:
    """Construct the standalone CLI `ArgumentParser` (`self-test` + unified `analyze`/`silicon`/`showcase` + 22 workflows)."""
    p = argparse.ArgumentParser(
        prog="prct",
        description="Relative Perspectives (PRCT): four exact Z/Q Faces with number-format engines, no external dependencies",
    )
    p.add_argument("--self-test", action="store_true", help="Run all 74 verification suites (each with a failing twin, except illustration suites 72 and 74)")
    p.add_argument("--json", action="store_true", help="Emit machine-readable JSON for --self-test")
    p.add_argument("--summary", action="store_true", help="Print a concise human-readable terminal verdict instead of full JSON")
    sub = p.add_subparsers(dest="cmd")

    s_st = sub.add_parser("self-test", help="Run all 74 verification suites (each with a failing twin, except illustration suites 72 and 74)")
    s_st.add_argument("--json", action="store_true")

    s_an = sub.add_parser("analyze", help="Unified ONE Push/Pop analyzer over any file, JSON, graph, table, equation, BF16, ECC, or Collatz")
    s_an.add_argument("input", nargs="?", default="collatz", help="File path, JSON literal, equation, numbers, or 'collatz'")
    s_an.add_argument("--carrier-hint", default=None, choices=["ORDERED", "PARITY", "MIXED"])
    s_an.add_argument("--modulus", type=int, default=None)
    s_an.add_argument("--json", action="store_true", default=True)

    s_si = sub.add_parser("silicon", help="Run the number-format, storage and bounded-context engines once, with the Carrier-Bias Gate")
    s_si.add_argument("--b16-bytes", default=None, help="Optional comma-separated high bytes (hex/int) for Carrier-Bias audit")
    s_si.add_argument("--json", action="store_true", default=True)

    s_sh = sub.add_parser("showcase", help="Run THE ONE end-to-end showcase across all 4 Faces, Silicon Engines, and Collatz dissolution")
    s_sh.add_argument("--json", action="store_true", default=True)

    s_gl = sub.add_parser("glossary", help="Cross-field vocabulary table across ML, Signal, Databases & Physics")
    s_gl.add_argument("query", nargs="?", default=None, help="Optional positional term/keyword to search")
    s_gl.add_argument("--term", default=None, help="Optional term or keyword flag (omit both to list all 47)")
    s_gl.add_argument("--text", action="store_true", help="Print plain-English multi-line breakdown instead of JSON")
    s_gl.add_argument("--json", action="store_true", default=True)

    s_cat = sub.add_parser("catalog", help="Inspect the Four-Face architecture map & symbol disambiguation tables")
    s_cat.add_argument("--face", "--frame", dest="face", choices=list(PRCT_FOUR_FACES.keys()), default=None)
    s_cat.add_argument("--disambiguate", choices=list(PRCT_DISAMBIGUATIONS.keys()) + ["all"], default="all")
    s_cat.add_argument("--json", action="store_true", default=True)

    s_syn = sub.add_parser("synthesize-scene", help="Analyze any CSV/TSV/JSON/bytes table: roles, minimal probes, forbidden tuples & certainty")
    s_syn.add_argument("input", help="File path, JSON literal, or '-' for stdin")
    s_syn.add_argument("--format", default="auto", choices=["auto", "csv", "tsv", "json", "jsonl", "lines", "bytes"])
    s_syn.add_argument("--target", default=None, help="Target column for probe planning & guarded target certainty")
    s_syn.add_argument("--known", default="", help="Comma-separated known columns")
    s_syn.add_argument("--pins", default="", help="Comma-separated COL=VAL conditioning assignments")
    s_syn.add_argument("--anchor", type=int, default=0, help="Anchor row index for disagreement poset")
    s_syn.add_argument("--nkots", action="store_true", help="Compute minimal forbidden partial assignments (small schemas)")
    s_syn.add_argument("--cleave-continuous", default=None, help="Quantum step P/Q to losslessly cleave continuous features")
    s_syn.add_argument("--decompose-laws", action="store_true", help="Factor binary table into Horn + F_2 parity + minimal forbidden rules")
    s_syn.add_argument("--json", action="store_true", default=True)

    s_res = sub.add_parser("analyze-residuals", help="Exact Z/Q residual centering, outlier weights, confluent jets, rational poles & Schur split")
    s_res.add_argument("numbers", help="Comma-separated numbers/fractions or file path")
    s_res.add_argument("--cov", default=None, help="Optional JSON covariance matrix path")
    s_res.add_argument("--summary-p", default=None, help="Optional JSON summary projection matrix P path")
    s_res.add_argument("--x-nodes", default=None, help="Optional irregular/coalescing x-node coordinates")
    s_res.add_argument("--rational-pq", default=None, help="Optional P,Q rational Cauchy-Jacobi degrees")
    s_res.add_argument("--json", action="store_true", default=True)

    s_wc = sub.add_parser("wrap-cleave", help="Wrap any lossy quantizer/truncator into lossless Hol_{(a,b)}")
    s_wc.add_argument("numbers", help="Comma-separated numbers/fractions or file path")
    s_wc.add_argument("--mode", default="quantize", choices=["quantize", "round", "truncate", "rebin"])
    s_wc.add_argument("--step", default="1/2", help="Step/quantum size as int or exact p/q")
    s_wc.add_argument("--json", action="store_true", default=True)

    s_hm = sub.add_parser("holonomy-mesh", help="Exact rational Hodge-Helmholtz, sparse cut fault decoding, edge-bound checks & carry cycles")
    s_hm.add_argument("--num-vertices", type=int, default=None)
    s_hm.add_argument("--edges", default=None, help="JSON list/file of [u, v, reading] edges")
    s_hm.add_argument("--edge-bounds", default=None, help="Optional comma-separated or JSON list of physical edge length/latency bounds L_e")
    s_hm.add_argument("--locate-faults", action="store_true", help="Run zero-smear sparse cographic cut-distance fault decoder")
    s_hm.add_argument("--max-faults", type=int, default=2)
    s_hm.add_argument("--tau", default=None, help="Comma-separated functional carry targets")
    s_hm.add_argument("--multipliers", default=None)
    s_hm.add_argument("--defects", default=None)
    s_hm.add_argument("--json", action="store_true", default=True)

    s_rm = sub.add_parser("reciprocal-match", help="Test Planetary Reciprocal Kernel Theorem ker(f)==ker(g)")
    s_rm.add_argument("left", help="CSV/JSON/comma-list for observer f")
    s_rm.add_argument("right", help="CSV/JSON/comma-list for observer g")
    s_rm.add_argument("--col-a", default=None)
    s_rm.add_argument("--col-b", default=None)
    s_rm.add_argument("--json", action="store_true", default=True)

    s_rv = sub.add_parser("repair-views", help="Detect spurious partial-view joins & compute irredundant repair")
    s_rv.add_argument("table", help="CSV/TSV/JSON table path")
    s_rv.add_argument("--views", required=True, help="JSON mapping or path {view_name: [cols...]}")
    s_rv.add_argument("--max-arity", type=int, default=None)
    s_rv.add_argument("--json", action="store_true", default=True)

    s_cs = sub.add_parser("cyclotomic-shear", help="Base-shear circulation, Eq.74-77, Dirichlet Green's & intervals")
    s_cs.add_argument("--m", type=int, required=True)
    s_cs.add_argument("--b", type=int, default=10)
    s_cs.add_argument("--f-circ", default=None, help="Optional comma-separated F_circ values")
    s_cs.add_argument("--class-totals", default=None, help="Optional comma-separated class totals S")
    s_cs.add_argument("--eq74", action="store_true", help="Audit Eq. 74 Q[z] blind-factor trichotomy at (m,b)")
    s_cs.add_argument("--y-obs", default=None, help="Observed base-b block quotient sums for Eq. 75 recovery")
    s_cs.add_argument("--y-sheared", default=None, help="Sheared base-(b+mh) block quotient sums for Eq. 75 recovery")
    s_cs.add_argument("--h-shear", type=int, default=1)
    s_cs.add_argument("--t-block", type=int, default=0)
    s_cs.add_argument("--greens-s", type=int, default=None, help="Optional side length s >= 2 for Dirichlet Green's kernel")
    s_cs.add_argument("--pair-field", default=None, help="Optional R:D_MASK:C_MASK for Eq. 76-77 triangle solver")
    s_cs.add_argument("--turn-y", default=None, help="Optional turn Y(1..m) for W_m=D_m^-1")
    s_cs.add_argument("--bounds", default=None, help="Optional m:h:c comma-separated floor bounds")
    s_cs.add_argument("--shear-bridge", action="store_true", help="Verify pointwise Delta-Cancellation Gamma_m == 0 bridge explaining carry-free base shear")
    s_cs.add_argument("--json", action="store_true", default=True)

    s_au = sub.add_parser("automaton-256", help="256-mode H-automaton, Klein-4, RM(3,3) & EpochInverse 1.000x codec")
    s_au.add_argument("--byte", type=lambda s: int(s, 0), default=None)
    s_au.add_argument("--text", default=None)
    s_au.add_argument("--epoch-codec", action="store_true", help="Encode/decode/random-access via [8,4,4] EpochInverse")
    s_au.add_argument("--hops", default=None, help="Comma-separated integers for Schreier zipper")
    s_au.add_argument("--r-hamming", type=int, default=3)
    s_au.add_argument("--json", action="store_true", default=True)

    s_4k = sub.add_parser("automaton-4096", help="4,096-state (2^12) phase space, inode router & Golay [24,12,8]")
    s_4k.add_argument("--audit-all", action="store_true", help="Run all on-disk 4096 theorem checks")
    s_4k.add_argument("--text", default=None, help="Fold UTF-8 text into 4096-byte bit-selective Arena4096BitRouter")
    s_4k.add_argument("--epoch-codec", action="store_true", help="Also run 1.000x EpochInverse O(1) random-access check")
    s_4k.add_argument("--golay-msg", type=lambda s: int(s, 0), default=None, help="12-bit state (0..4095) to encode/decode")
    s_4k.add_argument("--golay-corrupt", default="", help="Comma-separated bit indices (0..23) to corrupt")
    s_4k.add_argument("--nibble-triple", default=None, help="Comma-separated nibble triple a,b,c in 0..15")
    s_4k.add_argument("--json", action="store_true", default=True)

    sub.add_parser("audit-cleaves", help="Run 6 domain witnesses, GUT-13 cleaves & S_7 dichotomy audit")

    s_tj = sub.add_parser("timing-jitter", help="(NOT, N'T, UN) arrival jitter, 8-lane bit/tick slips, carry wander, lag crossing & NOT-flush stabilization")
    s_tj.add_argument("--ticks", default=None, help="Comma-separated arrival timestamps or file path")
    s_tj.add_argument("--period", default=None, help="Nominal clock period P (exact int/fraction; default infers mean dt)")
    s_tj.add_argument("--jitter-bound", default=None, help="Symmetric arrival jitter bound J (checks |r_k| <= 2*J)")
    s_tj.add_argument("--work-counts", default=None, help="Optional comma-separated integer work counts d_k for carry wander")
    s_tj.add_argument("--arrivals8", type=lambda s: int(s, 0), default=None, help="8-lane byte mask (e.g. 0x0F)")
    s_tj.add_argument("--expected8", type=lambda s: int(s, 0), default=0, help="Expected 8-lane byte mask (default 0)")
    s_tj.add_argument("--periods8", default=None, help="Comma-separated 8 lane periods/wrap counts (e.g. 1,1,1,1,0,0,0,0)")
    s_tj.add_argument("--arrivals8-ticks", default=None, help="Comma-separated 8 integer arrival ticks for AutoTimingWindow")
    s_tj.add_argument("--expected8-ticks", default=None, help="Comma-separated 8 expected integer ticks for AutoTimingWindow")
    s_tj.add_argument("--epoch-id", type=int, default=None, help="Current monotonic epoch ID for replay guard")
    s_tj.add_argument("--last-epoch-id", type=int, default=None, help="Previous epoch ID to guard against replay")
    s_tj.add_argument("--mod10", default=None, help="Optional comma-separated mod-10 lane values or 'None' to check NULL != VOID")
    s_tj.add_argument("--lag-and-chiral", action="store_true", help="Include continuous K_2/K_8 crossing, gyrator J, singular Schur & FOR^AFT ring audit")
    s_tj.add_argument("--section", type=int, default=0, help="[8,4,4] codeword section index 0..15")
    s_tj.add_argument("--horizon", type=int, default=0, help="[8,4,4] XOR horizon pin 0..7")
    s_tj.add_argument("--delay-tau", type=int, default=None, help="Optional delayed feedback lag tau >= 1 for NOT-flush control")
    s_tj.add_argument("--initial-error", default="540", help="Initial controller error for NOT-flush stability trace")
    s_tj.add_argument("--json", action="store_true", default=True)

    s_cw = sub.add_parser("cowork", help="Closed-loop auto-routing pipeline bridging all PRCT subsystems")
    s_cw.add_argument("input", help="File path, JSON/CSV literal, number list, text, equation, or '-' for stdin")
    s_cw.add_argument(
        "--mode",
        default="auto",
        choices=["auto", "aha", "table", "mesh", "tomography", "residuals", "timing", "stream", "flux", "seked", "calibrate", "vision", "tropical"],
    )
    s_cw.add_argument("--target", default=None, help="Optional target column for table mode")
    s_cw.add_argument("--cleave-step", default="1", help="Quantum step P/Q for continuous cleave")
    s_cw.add_argument("--max-faults", type=int, default=2, help="Max simultaneous edge faults for mesh decoder")
    s_cw.add_argument("--m", type=int, default=None, help="Period m for tomography mode")
    s_cw.add_argument("--b", type=int, default=None, help="Base b for tomography mode")
    s_cw.add_argument("--h-shear", type=int, default=1)
    s_cw.add_argument("--t-block", type=int, default=0)
    s_cw.add_argument("--y-sheared", default=None, help="Comma-separated sheared observations for Eq. 75")
    s_cw.add_argument("--x-nodes", default=None, help="Comma-separated node coordinates for residual rational fit")
    s_cw.add_argument("--rational-pq", default=None, help="Optional P,Q degrees for rational fit")
    s_cw.add_argument("--period", default=None, help="Optional period P for timing mode")
    s_cw.add_argument("--jitter-bound", default=None, help="Optional jitter bound J for timing mode")
    s_cw.add_argument("--json", action="store_true", default=True)

    s_mt = sub.add_parser("multitool", help="Inspect, converge, chain, or zero-silo synthesize across all 21 PRCT Swiss-Army blades (alias: swiss)")
    s_mt.add_argument("input", nargs="?", default=None, help="Optional payload (equation, fraction, list, JSON, or file)")
    s_mt.add_argument("--aspects", action="store_true", help="List all 21 multitool blades and what residuals each empowers")
    s_mt.add_argument("--converge", action="store_true", help="Run Church-Rosser cyclic Knaster-Tarski constraint convergence")
    s_mt.add_argument("--synthesize", action="store_true", help="Auto-orchestrate orthogonal blades via shared PRCTCarrier with live certificates")
    s_mt.add_argument("--reveal", action="store_true", help="Self-unfold payload from its own NOTs and n'ts to a Rest/Motion fixpoint")
    s_mt.add_argument("--blade", default=None, help="Single blade name/number (block, aha, appose, ..., vision, flux, seked, extension, calibrate)")
    s_mt.add_argument("--blades", default="aha,appose,directionality", help="Comma-separated blade chain when running pipeline")
    s_mt.add_argument("--direction", default="apposed", choices=["apposed", "odd", "even", "odd_displacement_first", "even_placement_first"])
    s_mt.add_argument("--m", type=int, default=7)
    s_mt.add_argument("--d", type=int, default=3)
    s_mt.add_argument("--b", type=int, default=2)
    s_mt.add_argument("--target", default=None)
    s_mt.add_argument("--text", action="store_true", help="Print readable plain-English blade manual instead of JSON")
    s_mt.add_argument("--json", action="store_true", default=True)

    s_aha = sub.add_parser("aha", help="Inline Egyptian heap, projective Mobius 3-trial, Thiele rational, & power solver")
    s_aha.add_argument("expr", nargs="?", default="x + 1/7*x = 19", help="Equation, homographic '(3*x+2)/(2*x-5)=25/4', power 'x^2+(3/4*x)^2=100', or 'x0,y0'")
    s_aha.add_argument("--target", default=None, help="Optional explicit target value")
    s_aha.add_argument("--trial", default=None, help="Optional explicit trial_whole (or eval_at with --thiele)")
    s_aha.add_argument("--trial2", default=None, help="Optional second trial 'x1,y1' for secant or Mobius cross-ratio")
    s_aha.add_argument("--trial3", default=None, help="Optional third trial 'x2,y2' activating 3-trial projective Mobius cross-ratio")
    s_aha.add_argument("--thiele", default=None, help="Optional 'x0:y0,x1:y1,...' or JSON pairs for pivoted Thiele rational P(x)/Q(x)")
    s_aha.add_argument("--direction", default="apposed", choices=["apposed", "odd", "even", "odd_displacement_first", "even_placement_first"])
    s_aha.add_argument("--horus-bits", type=int, default=6)
    s_aha.add_argument("--json", action="store_true", default=True)

    s_app = sub.add_parser("appose", help="Apposed remainders (what's left vs. gone -> NOT) & odd/even directionality compare")
    s_app.add_argument("--x", type=int, default=23, help="Whole quantity x")
    s_app.add_argument("--m", type=int, default=7, help="Modulus m")
    s_app.add_argument("--d", type=int, default=3, help="Step multiplier d")
    s_app.add_argument("--h", type=int, default=2, help="Offset phase h")
    s_app.add_argument("--bits", type=int, default=8, help="Bit width for Not-vs-n't +2 commutator & D59")
    s_app.add_argument("--probe", type=lambda s: int(s, 0), default=0x35)
    s_app.add_argument("--whole", type=lambda s: int(s, 0), default=0x5F)
    s_app.add_argument("--slice-s", type=int, default=3)
    s_app.add_argument("--mask8", type=lambda s: int(s, 0), default=0x35)
    s_app.add_argument("--direction-compare", action="store_true", help="Include full odd-displacement vs. even-placement comparison")
    s_app.add_argument("--json", action="store_true", default=True)

    s_pl = sub.add_parser("postlinear", help="Post-linear toolkit: Mobius/Thiele/power, 2-jet curl, SO(3,Q) holonomy, b^m-1, tropical & fixpoint (alias: nonlinear)")
    s_pl.add_argument("--mobius", action="store_true", help="Include 3-trial projective Mobius & affine bias witness")
    s_pl.add_argument("--thiele", action="store_true", help="Include pivoted Thiele rational & pole witness")
    s_pl.add_argument("--power", action="store_true", help="Include homogeneous Berlin 6619 power heap witness")
    s_pl.add_argument("--jet", action="store_true", help="Include 2-jet curved chart, 2^k-1 cube, EM9a & two-plane lensing curl")
    s_pl.add_argument("--nonabelian", action="store_true", help="Include C_4 Cayley SO(3,Q) abelian-blind curvature & K_4 single-fault decode")
    s_pl.add_argument("--unfreeze", action="store_true", help="Include unfrozen b^m-1 cyclotomic trace, 3:8 non-symmetry & AOE")
    s_pl.add_argument("--tropical", nargs="?", const="6,2,0,1,4", default=None, help="Include tropical (min,+) crease roots (optional comma coeffs)")
    s_pl.add_argument("--fixpoint", action="store_true", help="Include Church-Rosser cyclic constraint fixpoint witness")
    s_pl.add_argument("--ambiguity-birth", action="store_true", help="Include composed ambiguity birth B_{R o p}(E) theorem")
    s_pl.add_argument("--relate-text", default=None, help="Optional text to learn with weightless [8,4,4] RelationalEpochLearner")
    s_pl.add_argument("--json", action="store_true", default=True)

    s_vis = sub.add_parser("vision", help="Visual Signal & Spatial Error Correction (10 operators) + Base-as-H-in-a-Tophat")
    s_vis.add_argument("--x", type=int, default=27, help="Signed integer x for Base-as-H epimorphism & carry 2-cocycle")
    s_vis.add_argument("--y", type=int, default=-5, help="Signed integer y for Base-as-H addition carry check")
    s_vis.add_argument("--bases", default="2,3,6", help="Comma-separated radices >= 2 (default: 2,3,6)")
    s_vis.add_argument("--collatz-x", type=int, default=27, help="Signed Collatz start x0 for full-scene 10-operator audit")
    s_vis.add_argument("--steps-L", type=int, default=8, help="Word length L for Collatz out-in stereopsis & parallax cuts")
    s_vis.add_argument("--q-shift", type=int, default=1, help="Odd shift q for 3x+q (default: 1; try -1, 5, 7)")
    s_vis.add_argument("--fault-cam", type=int, default=2, help="Single faulty camera index 0..3 for multi-pointal QEC repair")
    s_vis.add_argument("--fault-delta", default="5/3", help="Exact rational fault delta_u injected on --fault-cam")
    s_vis.add_argument("--json", action="store_true", default=True)

    s_dk = sub.add_parser("engines", help="Spectral flux, multi-modulus reciprocity, Fano extension & calibration engines (aliases: disk-engines, hunt)")
    s_dk.add_argument("--flux", action="store_true", help="Run Jacobi bond-flux sexton, Sturm 3-count timing, & character-twist class number")
    s_dk.add_argument("--seked", action="store_true", help="Run three-modulus reciprocity, [4,2,3] tetracode, Base-b fair-game, & mod-24 audit")
    s_dk.add_argument("--extension", action="store_true", help="Run 10-class reachability, 2048 [8,4,4] punctures, 172 Fano kernels, & overlapping real-H")
    s_dk.add_argument("--calibrate", action="store_true", help="Run double-annihilator calibration, cyclotomic shunts/blind modes, hardware Eq/Im/Miss & 10 falsifiers")
    s_dk.add_argument("--p", type=int, default=419, help="Odd prime p for character twist & class number (default: 419)")
    s_dk.add_argument("--n", type=int, default=23, help="Integer n for three-modulus reciprocity (default: 23)")
    s_dk.add_argument("--m", type=int, default=6, help="Modulus m for cyclotomic shunts & blind-mode sieve (default: 6)")
    s_dk.add_argument("--b", type=int, default=10, help="Radix/base b for period-6 bridge & shunts (default: 10)")
    s_dk.add_argument("--json", action="store_true", default=True)

    s_rev = sub.add_parser("reveal", help="Unfold any payload (file path, JSON, CSV, equation, graph, residuals, ticks) via sequential residual-product cuts")
    s_rev.add_argument("input", nargs="?", default=None, help="File path (.json/.csv/.tsv/.jsonl), equation, vector, graph JSON, timing JSON, or bytes")
    s_rev.add_argument("--galois-audit", action="store_true", help="Run the Face-IV exclusion-tie adjunction & Rest/Motion audit")
    s_rev.add_argument("--purify-contacts", action="store_true", help="Run the Face-III non-inline curvature (Delta-Cancellation) & direct-contact audit")
    s_rev.add_argument("--horizon-decimation", action="store_true", help="Run the Face-II horizon bit decimation, +0 != -0 & reader-graph audit")
    s_rev.add_argument("--harmonic-perspectives", action="store_true", help="Run the 9 harmonic perspective laws, modular null lift, binary carry & continuous seam audits")
    s_rev.add_argument("--max-rounds", type=int, default=8, help="Maximum sequential unfolding rounds (default: 8)")
    s_rev.add_argument("--json", action="store_true", default=True)

    s_per = sub.add_parser("perspective", help="Exact Z/Q flat-view stretch+curl, blind-ring test, moving-anchor kernel, equipoise, Hankel, seam discriminant & shear bridge")
    s_per.add_argument("--stretch-j", default=None, help="JSON matrix J for flat-view stretch M = g^{-1} J^T J and rotational curl W = gJ - J^T g")
    s_per.add_argument("--metric-g", default=None, help="Optional JSON source metric matrix g (default: identity)")
    s_per.add_argument("--blind-ring", default=None, help="JSON list of 3 planar landmarks [[x1,y1],[x2,y2],[x3,y3]]")
    s_per.add_argument("--observer", default=None, help="JSON planar observer point [x0,y0] for --blind-ring")
    s_per.add_argument("--anchor-pos", default=None, help="JSON list of N d-D positions for moving-anchor weight kernel")
    s_per.add_argument("--anchor-vel", default=None, help="JSON list of N d-D velocities for moving-anchor weight kernel")
    s_per.add_argument("--equipoise-roots", default=None, help="Comma-separated distinct rational roots for e = 2gR = 1 - (Delta/4)(v_b - v_a)")
    s_per.add_argument("--hankel-atoms", default=None, help="Comma-separated real rational atoms for exact Cauchy-Binet Hankel minors")
    s_per.add_argument("--hankel-weights", default=None, help="Optional comma-separated rational weights for --hankel-atoms")
    s_per.add_argument("--hankel-conj", default=None, help="Optional JSON list of [re, im, weight] conjugate atom pairs")
    s_per.add_argument("--seam-center", default=None, help="Positive rational center c for exact Q[u] Thiele-Seam-Hankel discriminant 16 c^2 g")
    s_per.add_argument("--seam-g", default="1,0,-1", help="Comma-separated rational g values for --seam-center (default: 1,0,-1)")
    s_per.add_argument("--seam-extra", default="7", help="Comma-separated extra real atoms for --seam-center (default: 7)")
    s_per.add_argument("--shear-bridge", default=None, help="M:B:H or M:B:H:DELTA spec verifying pointwise Gamma_m == 0 base-shear bridge")
    s_per.add_argument("--anti-topography", action="store_true", help="Run the Anti-Topography Gate (Negative Rendition + Dispersed Whole vs. added topography)")
    s_per.add_argument("--json", action="store_true", default=True)
    for _sp in sub.choices.values():
        _sp.add_argument("--summary", action="store_true", help="Print a concise human-readable terminal verdict instead of full JSON")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point supporting negative rational arguments, `--summary`, and dispatching all PRCT subcommands."""
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    want_summary = False
    if "--summary" in raw_argv and "-h" not in raw_argv and "--help" not in raw_argv:
        want_summary = True
        raw_argv = [tok for tok in raw_argv if tok != "--summary"]
    if raw_argv and raw_argv[0] == "swiss":
        raw_argv[0] = "multitool"
    elif raw_argv and raw_argv[0] == "nonlinear":
        raw_argv[0] = "postlinear"
    elif raw_argv and raw_argv[0] in ("hunt", "disk-engines"):
        raw_argv[0] = "engines"
    # Allow negative leading number lists (e.g. "-7/3,0,11/5") as positional input or value-flag args
    if raw_argv and raw_argv[0] in ("analyze", "silicon", "analyze-residuals", "wrap-cleave", "cowork", "cyclotomic-shear", "holonomy-mesh", "timing-jitter", "glossary", "multitool", "aha", "appose", "postlinear", "vision", "engines", "reveal", "perspective") and "--" not in raw_argv:
        value_flags = {
            "--cov", "--summary-p", "--mode", "--step", "--x-nodes", "--rational-pq",
            "--target", "--cleave-step", "--max-faults", "--m", "--b", "--h-shear",
            "--t-block", "--y-sheared", "--y-obs", "--f-circ", "--class-totals",
            "--turn-y", "--bounds", "--edge-bounds", "--multipliers", "--defects",
            "--ticks", "--period", "--jitter-bound", "--work-counts", "--arrivals8",
            "--expected8", "--periods8", "--arrivals8-ticks", "--expected8-ticks",
            "--epoch-id", "--last-epoch-id", "--mod10",
            "--section", "--horizon", "--delay-tau",
            "--initial-error", "--term",
            "--blade", "--blades", "--direction", "--d", "--trial", "--trial2", "--trial3", "--thiele",
            "--horus-bits", "--x", "--y", "--h", "--bits", "--probe", "--whole",
            "--slice-s", "--mask8", "--relate-text", "--collatz-x", "--steps-L", "--q-shift", "--fault-cam", "--fault-delta", "--bases",
            "--stretch-j", "--metric-g", "--blind-ring", "--observer", "--anchor-pos", "--anchor-vel",
            "--equipoise-roots", "--hankel-atoms", "--hankel-weights", "--hankel-conj",
            "--seam-center", "--seam-g", "--seam-extra", "--shear-bridge",
            "--carrier-hint", "--modulus", "--b16-bytes",
        }
        cleaned = [raw_argv[0]]
        trailing_nums: list[str] = []
        i = 1
        while i < len(raw_argv):
            tok = raw_argv[i]
            if tok in value_flags and i + 1 < len(raw_argv):
                val_tok = raw_argv[i + 1]
                if val_tok.startswith("-") and not val_tok.startswith("--"):
                    cleaned.append(f"{tok}={val_tok}")
                else:
                    cleaned.extend((tok, val_tok))
                i += 2
            elif raw_argv[0] in ("analyze", "analyze-residuals", "wrap-cleave", "cowork", "aha", "multitool", "reveal") and re.fullmatch(r"-[0-9./]+(?:,[+-]?[0-9./]+)*", tok):
                trailing_nums.append(tok)
                i += 1
            else:
                cleaned.append(tok)
                i += 1
        if trailing_nums:
            cleaned.append("--")
            cleaned.extend(trailing_nums)
        raw_argv = cleaned
    parser = build_parser()
    args = parser.parse_args(raw_argv)
    want_summary = want_summary or bool(getattr(args, "summary", False))
    eff_cmd = "self-test" if (args.self_test or args.cmd == "self-test") else args.cmd
    ctx_tok = _EMIT_MODE_CTX.set((want_summary, eff_cmd))
    try:
        return _dispatch_cli(parser, args, want_summary=want_summary)
    finally:
        _EMIT_MODE_CTX.reset(ctx_tok)


def _dispatch_cli(parser: argparse.ArgumentParser, args: argparse.Namespace, *, want_summary: bool = False) -> int:
    """Dispatch parsed CLI arguments to the selected subcommand."""
    if args.self_test or args.cmd == "self-test":
        res = run_self_test()
        if want_summary:
            _emit(res, True, summary=True, cmd="self-test")
        elif args.json:
            _emit(res, True)
        else:
            print(f"PRCT SELF-TEST: {res['status']} ({res['suite_count']} suites, {res['total_checks']} checks)")
            for row in res["suites"]:
                print(f"  [PASS] {row['suite']:<42s} checks={row['checks']}")
        return 0

    if args.cmd == "analyze":
        src_an: Any = args.input
        if isinstance(src_an, str) and src_an.strip().startswith(("[", "{")):
            src_an = json.loads(src_an)
        elif isinstance(src_an, str) and "," in src_an and "\n" not in src_an:
            try:
                src_an = _parse_num_list(src_an)
            except PRCTInputError:
                pass
        _emit(analyze(src_an, carrier_hint=args.carrier_hint, modulus=args.modulus))
        return 0

    if args.cmd == "silicon":
        if args.b16_bytes:
            bs = [int(x.strip(), 0) for x in args.b16_bytes.split(",") if x.strip()]
            out_si = run_one_maximum_potential_showcase()
            out_si["carrier_bias"] = audit_carrier_bias(bs)
            _emit(out_si)
        else:
            _emit(run_one_maximum_potential_showcase())
        return 0

    if args.cmd == "showcase":
        _emit(showcase())
        return 0

    if args.cmd == "catalog":
        out: dict[str, Any] = {
            "ascii_signature": ascii_prct_signature(),
            "four_faces": {args.face: PRCT_FOUR_FACES[args.face]} if args.face else PRCT_FOUR_FACES,
            "disambiguations": (
                PRCT_DISAMBIGUATIONS if args.disambiguate == "all"
                else {args.disambiguate: PRCT_DISAMBIGUATIONS[args.disambiguate]}
            ),
        }
        _emit(out)
        return 0

    if args.cmd == "synthesize-scene":
        src: Any = sys.stdin.read() if args.input == "-" else (
            Path(args.input) if Path(args.input).exists() else args.input
        )
        scene = PreparedScene.from_any(src, fmt=args.format)
        known = [k.strip() for k in args.known.split(",") if k.strip()]
        pins = _parse_kv_pins(args.pins)
        out = {
            "rows": scene.n_rows,
            "columns": scene.cols,
            "column_roles": scene.classify_columns(),
            "disagreement_poset": scene.scene_prct_relation(args.anchor),
            "negative_spectrum_query": scene.query_implicative(pins, target_col=args.target) if (pins or args.target) else None,
            "target_probe_plan": scene.plan_target_probes(args.target, known_cols=known) if args.target else None,
        }
        if args.cleave_continuous is not None:
            lifted, cmeta = PreparedScene.from_continuous_cleave(
                scene.rows, scene.cols, target_col=args.target, step=permissive_rational(args.cleave_continuous)
            )
            out["continuous_cleave"] = {
                "cleaved_columns": cmeta["cleaved_columns"],
                "quot_columns": cmeta["quot_columns"],
                "residual_columns": cmeta["residual_columns"],
                "zero_loss_all_columns": cmeta["zero_loss_all_columns"],
                "seam_resolution": (
                    lifted.resolve_cleave_seam_collisions(args.target, cmeta) if args.target else None
                ),
            }
        if args.nkots:
            mf = minimal_forbidden_partials_nkots(scene.rows, col_names=scene.cols)
            out["minimal_forbidden_nkots"] = mf
            out["minimal_forbidden_combinations"] = mf
        if args.decompose_laws:
            out["empirical_law_decomposition"] = decompose_empirical_laws(scene.rows, col_names=scene.cols)
        _emit(out)
        return 0

    if args.cmd == "analyze-residuals":
        nums = _parse_num_list(args.numbers)
        cov = _load_json_or_inline(args.cov) if args.cov else None
        p_mat = _load_json_or_inline(args.summary_p) if args.summary_p else None
        xn = _parse_num_list(args.x_nodes) if args.x_nodes else None
        rpq = None
        if args.rational_pq:
            p_s, q_s = args.rational_pq.split(",")
            rpq = (int(p_s), int(q_s))
        _emit(analyze_arbitrary_residuals(nums, cov_matrix=cov, summary_P=p_mat, x_nodes=xn, rational_pq=rpq))
        return 0

    if args.cmd == "wrap-cleave":
        nums = _parse_num_list(args.numbers)
        fa, lb = make_cleave_pair(args.mode, permissive_rational(args.step))
        _emit(wrap_lossy_cleave(nums, fa, lb))
        return 0

    if args.cmd == "holonomy-mesh":
        out_hm: dict[str, Any] = {}
        if args.edges is not None:
            edges_raw = _load_json_or_inline(args.edges)
            edges = [(int(u), int(v), w) for u, v, w in edges_raw]
            nv = args.num_vertices or (1 + max(max(u, v) for u, v, _ in edges))
            eb_vals = None
            if args.edge_bounds is not None:
                eb_s = args.edge_bounds.strip()
                eb_vals = _load_json_or_inline(eb_s) if eb_s.startswith("[") else _parse_num_list(eb_s)
            out_hm["hodge_helmholtz"] = hodge_helmholtz_graph_solve(nv, edges, edge_bounds=eb_vals)
            if args.locate_faults:
                out_hm["cographic_fault_decode"] = sparse_cographic_fault_decode(
                    nv, edges, max_faults=args.max_faults
                )
        if args.tau is not None:
            tau = [int(x) for x in args.tau.split(",") if x.strip()]
            mults = _parse_num_list(args.multipliers) if args.multipliers else [1] * len(tau)
            defs = _parse_num_list(args.defects) if args.defects else [0] * len(tau)
            out_hm["functional_carry"] = functional_carry_solve(tau, mults, defs)
        if not out_hm:
            raise PRCTInputError("supply --edges and/or --tau")
        _emit(out_hm)
        return 0

    if args.cmd == "reciprocal-match":
        def read_vec(spec: str, col: Optional[str]) -> list[Any]:
            p = Path(spec)
            if p.exists():
                sc = PreparedScene.from_any(p)
                c = col if col else sc.cols[-1]
                ix = sc.col_index[c]
                return [r[ix] for r in sc.rows]
            if spec.strip().startswith("["):
                return list(json.loads(spec))
            return [s.strip() for s in spec.split(",")]

        fa = read_vec(args.left, args.col_a)
        gb = read_vec(args.right, args.col_b)
        _emit(reciprocal_surface_match(fa, gb))
        return 0

    if args.cmd == "repair-views":
        sc = PreparedScene.from_any(Path(args.table))
        views = _load_json_or_inline(args.views)
        _emit(audit_and_repair_views(sc.rows, sc.cols, views, max_arity=args.max_arity))
        return 0

    if args.cmd == "cyclotomic-shear":
        fc = _parse_num_list(args.f_circ) if args.f_circ else None
        st = _parse_num_list(args.class_totals) if args.class_totals else None
        res_cs: dict[str, Any] = {
            "base_shear": base_shear_circulation_and_divisor_inverse(args.m, args.b, fc, st),
        }
        if args.eq74:
            res_cs["eq74_trichotomy"] = audit_floor_quotient_blind_trichotomy_eq74(args.m, args.b)
        if args.y_obs and args.y_sheared:
            res_cs["eq75_shear_inversion"] = invert_base_shear_eq75(
                args.m, args.b, args.h_shear, args.t_block,
                _parse_num_list(args.y_obs), _parse_num_list(args.y_sheared),
            )
        if args.greens_s is not None:
            res_cs["dirichlet_greens"] = dirichlet_greens_carry_kernel(args.greens_s)
        if args.pair_field is not None:
            r_s, d_s, c_s = args.pair_field.split(":")
            res_cs["pair_field_reduction"] = reconstruct_pair_field_triangle_free(
                int(r_s, 0), int(d_s, 0), int(c_s, 0)
            )
        if args.turn_y:
            res_cs["suffix_sum_return"] = suffix_sum_signed_return(_parse_num_list(args.turn_y))
        if args.bounds:
            parsed_b = []
            for item in args.bounds.split(","):
                m_s, h_s, c_s = item.split(":")
                parsed_b.append((int(m_s), int(h_s), int(c_s)))
            res_cs["quotient_intervals"] = quotient_interval_reconstruct(parsed_b)
        if args.shear_bridge:
            res_cs["shear_zero_gamma_bridge"] = verify_shear_zero_gamma_bridge(m=args.m, b=args.b, h=args.h_shear)
        _emit(res_cs)
        return 0

    if args.cmd == "automaton-256":
        res_au: dict[str, Any] = {}
        if args.byte is not None:
            b = args.byte & 0xFF
            bank, syn, ki = split_byte_aperture(b)
            res_au["byte_decomposition"] = {
                "b256": b256_decode(b),
                "klein4": klein4_vcrn_sheets(b),
                "rm33": rm33_anf_mobius(b),
                "aperture": {"bank": bank, "syn": syn, "kernel_idx": ki, "kernel_val": KERNEL_32[ki]},
            }
        if args.text is not None:
            raw_b = args.text.encode("utf-8")
            aut = Automaton256Sitter()
            res_au["text_push"] = aut.step("PUSH", raw_b)
            if args.epoch_codec:
                enc = epoch_inverse_844_encode(raw_b)
                dec = epoch_inverse_844_decode(enc["encoded"])
                res_au["epoch_inverse_844"] = {
                    **{k: v for k, v in enc.items() if k != "encoded"},
                    "encoded_hex": enc["encoded"].hex(),
                    "sequential_roundtrip_exact": dec == raw_b,
                    "o1_random_access_exact": all(
                        epoch_inverse_844_random_access(enc["encoded"], t) == raw_b[t] for t in range(len(raw_b))
                    ),
                }
        if args.hops is not None:
            hops = [int(x, 0) for x in args.hops.split(",") if x.strip()]
            res_au["schreier_zipper"] = schreier_multihop_zipper(hops, args.r_hamming)
        _emit(res_au)
        return 0

    if args.cmd == "automaton-4096":
        res_4k: dict[str, Any] = {}
        if args.audit_all:
            res_4k["architecture_audit"] = run_4096_architecture_audit()
        if args.text is not None:
            router = Arena4096BitRouter()
            raw_b = args.text.encode("utf-8")
            aut = Automaton256Sitter()
            push_rec = aut.step("PUSH", raw_b)
            src16 = bytes([raw_b[k % len(raw_b)] if raw_b else 0 for k in range(16)])
            sip_rec = router.sip_word7(push_rec["S_low7"], src16)
            res_4k["arena_4096_sip"] = {"fold7": push_rec, "sip": sip_rec}
            if args.epoch_codec:
                enc = epoch_inverse_844_encode(raw_b)
                res_4k["epoch_inverse_844"] = {
                    "size_ratio": enc["size_ratio"],
                    "null_pin_closure_count": enc["null_pin_closure_count"],
                    "o1_random_access_exact": all(
                        epoch_inverse_844_random_access(enc["encoded"], t) == raw_b[t] for t in range(len(raw_b))
                    ),
                }
        if args.golay_msg is not None:
            cw24 = golay24_encode(args.golay_msg)
            err_bits = [int(x.strip(), 0) for x in args.golay_corrupt.split(",") if x.strip()]
            err_mask = 0
            for eb in err_bits:
                if not (0 <= eb < 24):
                    raise PRCTInputError(f"bit index {eb} out of 0..23")
                err_mask ^= 1 << eb
            dec = golay24_decode(cw24 ^ err_mask)
            res_4k["golay_24_12_8"] = {
                "msg12": args.golay_msg & 0xFFF,
                "encoded_24bit_hex": f"0x{cw24:06X}",
                "applied_error_mask_hex": f"0x{err_mask:06X}",
                "decoded": dec,
            }
        if args.nibble_triple is not None:
            parts_n = [int(x.strip(), 0) for x in args.nibble_triple.split(",") if x.strip()]
            if len(parts_n) != 3:
                raise PRCTInputError("--nibble-triple requires exactly 3 comma-separated ints")
            res_4k["nibble_borrow_4096"] = nibble_borrow_4096_cocycle((parts_n[0], parts_n[1], parts_n[2]))
        if not res_4k:
            res_4k["architecture_audit"] = run_4096_architecture_audit()
        _emit(res_4k)
        return 0

    if args.cmd == "audit-cleaves":
        _emit({
            "six_domain_witnesses": verify_six_domain_witnesses(),
            "gut13_cleaves": run_gut13_mismeaning_translator(),
            "s7_dichotomy": enumerate_s7_f2_vs_q_dichotomy(),
        })
        return 0

    if args.cmd == "glossary":
        query_term = args.term if args.term is not None else args.query
        res_gl = lookup_glossary(query_term)
        if args.text:
            if not res_gl["entries"]:
                print(f"No glossary matches for {query_term!r}")
                return 0
            for k_gl, v_gl in res_gl["entries"].items():
                print(f"=== {k_gl} ===")
                print(f"  Plain English : {v_gl['plain_english']}")
                print(f"  Formula       : {v_gl['formula']}")
                print(f"  Stats / ML    : {v_gl['statistics_ml']}")
                print(f"  Signal / Ctrl : {v_gl['signal_control_timing']}")
                print(f"  DB / Systems  : {v_gl['databases_systems_coding']}")
                print(f"  Physics / Math: {v_gl['physics_applied_math']}")
                print(f"  Python API    : {v_gl['python_symbols']}")
                print()
        else:
            _emit(res_gl)
        return 0

    if args.cmd == "timing-jitter":
        t_list = _parse_num_list(args.ticks) if args.ticks else None
        per_v = permissive_rational(args.period) if args.period is not None else None
        jb_v = permissive_rational(args.jitter_bound) if args.jitter_bound is not None else None
        wc_list = [int(x.strip(), 0) for x in args.work_counts.split(",") if x.strip()] if args.work_counts else None
        per8 = (
            tuple(int(x.strip(), 0) for x in args.periods8.split(",") if x.strip())
            if args.periods8
            else (0, 0, 0, 0, 0, 0, 0, 0)
        )
        arr8_t = [int(x.strip(), 0) for x in args.arrivals8_ticks.split(",") if x.strip()] if args.arrivals8_ticks else None
        exp8_t = [int(x.strip(), 0) for x in args.expected8_ticks.split(",") if x.strip()] if args.expected8_ticks else None
        m10_c = (
            [None if x.strip().lower() in ("none", "null", "na") else int(x.strip(), 0) for x in args.mod10.split(",")]
            if args.mod10
            else None
        )
        _emit(
            analyze_timing_and_jitter_differentials(
                ticks=t_list,
                period=per_v,
                jitter_bound=jb_v,
                work_counts=wc_list,
                affected8=args.arrivals8,
                expected8=args.expected8,
                periods8=per8,
                arrivals8_ticks=arr8_t,
                expected8_ticks=exp8_t,
                epoch_id=args.epoch_id,
                last_epoch_id=args.last_epoch_id,
                mod10_channels=m10_c,
                section=args.section,
                horizon=args.horizon,
                delay_tau=args.delay_tau,
                initial_error=permissive_rational(args.initial_error),
                include_lag_and_chiral=args.lag_and_chiral,
            )
        )
        return 0

    if args.cmd == "cowork":
        src_cw: Any = sys.stdin.read() if args.input == "-" else args.input
        ys_sh = _parse_num_list(args.y_sheared) if args.y_sheared else None
        xn = _parse_num_list(args.x_nodes) if args.x_nodes else None
        rpq = None
        if args.rational_pq:
            p_s, q_s = args.rational_pq.split(",")
            rpq = (int(p_s), int(q_s))
        _emit(
            cowork_auto_pipeline(
                src_cw,
                mode=args.mode,
                target_col=args.target,
                cleave_step=permissive_rational(args.cleave_step),
                max_faults=args.max_faults,
                shear_m=args.m,
                shear_b=args.b,
                shear_h=args.h_shear,
                t_block=args.t_block,
                y_sheared=ys_sh,
                x_nodes=xn,
                rational_pq=rpq,
                timing_period=permissive_rational(args.period) if args.period is not None else None,
                jitter_bound=permissive_rational(args.jitter_bound) if args.jitter_bound is not None else None,
            )
        )
        return 0

    if args.cmd == "multitool":
        if args.aspects:
            if args.text:
                print(PRCTSwissMultitool.format_aspects_text())
            else:
                _emit({"blade_count": len(PRCT_MULTITOOL_ASPECTS), "aspects": PRCTSwissMultitool.aspects()})
            return 0
        if args.converge:
            _emit(PRCTSwissMultitool.converge())
            return 0
        mt_payload: Any = args.input
        if mt_payload and isinstance(mt_payload, str) and mt_payload.strip().startswith(("[", "{")):
            mt_payload = json.loads(mt_payload)
        if args.reveal:
            res_mt = PRCTSwissMultitool.reveal(mt_payload if mt_payload is not None else "x + 1/7*x = 19")
        elif args.synthesize:
            res_mt = PRCTSwissMultitool.synthesize(
                mt_payload if mt_payload is not None else "x + 1/7*x = 19",
                direction=args.direction,
                m=args.m,
                d=args.d,
                b=args.b,
            )
        elif args.blade:
            res_mt = PRCTSwissMultitool.open_blade(
                args.blade,
                mt_payload,
                direction=args.direction,
                m=args.m,
                d=args.d,
                b=args.b,
                target=args.target,
            )
        else:
            b_list = [x.strip() for x in args.blades.split(",") if x.strip()]
            res_mt = PRCTSwissMultitool.chain(
                mt_payload if mt_payload is not None else "x + 1/7*x = 19",
                blades=b_list,
                direction=args.direction,
                m=args.m,
                d=args.d,
                b=args.b,
            )
        _emit(res_mt)
        return 0

    if args.cmd == "aha":
        t_val = permissive_rational(args.target) if args.target is not None else None
        tw_val = permissive_rational(args.trial) if args.trial is not None else None
        if args.thiele is not None:
            th_raw = args.thiele.strip()
            if th_raw.startswith("["):
                pts_th = [(p[0], p[1]) for p in json.loads(th_raw)]
            else:
                pts_th = []
                for pair_s in th_raw.split(","):
                    if ":" not in pair_s:
                        raise PRCTInputError("--thiele pairs must be 'x:y,x:y,...' or JSON list")
                    xs_p, ys_p = pair_s.split(":", 1)
                    pts_th.append((xs_p.strip(), ys_p.strip()))
            _emit(thiele_rational_aha(pts_th, target=t_val, eval_at=tw_val))
            return 0
        sec_t = None
        thd_t = None
        expr_arg: Any = args.expr
        if args.trial2 is not None or args.trial3 is not None:
            p0 = [permissive_rational(x.strip()) for x in str(args.expr).split(",")]
            if len(p0) != 2:
                raise PRCTInputError("multi-trial aha requires 'x0,y0' as positional arg with --trial2 x1,y1")
            expr_arg = (p0[0], p0[1])
            if args.trial2 is not None:
                p1 = [permissive_rational(x.strip()) for x in str(args.trial2).split(",")]
                if len(p1) != 2:
                    raise PRCTInputError("--trial2 must be 'x1,y1'")
                sec_t = (p1[0], p1[1])
            if args.trial3 is not None:
                p2 = [permissive_rational(x.strip()) for x in str(args.trial3).split(",")]
                if len(p2) != 2:
                    raise PRCTInputError("--trial3 must be 'x2,y2'")
                thd_t = (p2[0], p2[1])
        _emit(
            egyptian_aha_inline(
                expr_arg,
                target=t_val,
                trial_whole=tw_val,
                second_trial=sec_t,
                third_trial=thd_t,
                direction=args.direction,
                horus_bits=args.horus_bits,
            )
        )
        return 0

    if args.cmd == "appose":
        out_app = appose_remainders_and_not_transmutation(
            whole_x=args.x,
            modulus_m=args.m,
            step_d=args.d,
            phase_h=args.h,
            bit_width=args.bits,
            probe_mask=args.probe,
            whole_mask=args.whole,
            slice_s=args.slice_s,
        )
        if args.direction_compare:
            out_app["odd_vs_even_directionality"] = compare_odd_displacement_vs_even_placement(
                mask8=args.mask8,
                m_odd=args.m if (args.m % 2 == 1) else 7,
                m_even=args.m if (args.m % 2 == 0) else 8,
                d_step=args.d,
            )
        _emit(out_app)
        return 0

    if args.cmd == "postlinear":
        all_flags = not any((
            args.mobius,
            args.thiele,
            args.power,
            args.jet,
            args.nonabelian,
            args.unfreeze,
            args.tropical is not None,
            args.fixpoint,
            args.ambiguity_birth,
            args.relate_text is not None,
        ))
        res_pl: dict[str, Any] = {}
        if all_flags or args.mobius:
            res_pl["projective_mobius"] = projective_mobius_aha((0, Fraction(-2, 5)), (1, Fraction(-5, 3)), (3, 11), Fraction(25, 4))
        if all_flags or args.thiele:
            res_pl["thiele_rational"] = thiele_rational_aha([(x, Fraction(x * x - 1, x + 3)) for x in (-1, 1, 0, 2, 4)], target=0, eval_at=-3)
        if all_flags or args.power:
            res_pl["homogeneous_power_berlin6619"] = egyptian_aha_inline("x^2 + (3/4*x)^2 = 100")
        if all_flags or args.jet:
            res_pl["curvature_and_2jet"] = PRCTSwissMultitool.open_blade("jet")["detail"]
        if all_flags or args.nonabelian:
            res_pl["nonabelian_so3_holonomy"] = PRCTSwissMultitool.open_blade("nonabelian")["detail"]
        if all_flags or args.unfreeze:
            res_pl["unfrozen_and_aoe"] = {
                "b2_m1_to_12": trace_unfrozen_modulus_family(2, 12),
                "strict_nonsymmetry_and_aoe": audit_strict_nonsymmetry_and_aoe(7, 10),
            }
        if all_flags or args.tropical is not None:
            t_spec = args.tropical if args.tropical is not None else "6,2,0,1,4"
            t_coeffs = [None if c.strip().lower() in ("none", "inf", "+inf") else c.strip() for c in t_spec.split(",")]
            res_pl["tropical_creases"] = tropical_minplus_crease_roots(t_coeffs)
        if all_flags or args.fixpoint:
            res_pl["cyclic_fixpoint"] = PRCTSwissMultitool.converge()
        if all_flags or args.ambiguity_birth:
            res_pl["composed_ambiguity_birth"] = audit_composed_ambiguity_birth()
        if all_flags or args.relate_text is not None:
            rtxt = args.relate_text if args.relate_text is not None else "the relation returns at every offset and the relation returns at every seam "
            res_pl["relational_epoch_learner"] = RelationalEpochLearner().learn_stream(rtxt)
        _emit(res_pl)
        return 0

    if args.cmd == "vision":
        bases_t = tuple(int(s.strip(), 0) for s in args.bases.split(",") if s.strip())
        _emit({
            "base_as_h_in_tophat": base_as_h_in_tophat(args.x, args.y, bases=bases_t),
            "visual_spatial_qec_scene": visual_spatial_qec_scene(
                single_eye_fault=(0, args.fault_cam, permissive_rational(args.fault_delta))
            ),
            "collatz_visual_spatial_scene": collatz_visual_spatial_scene(
                args.collatz_x, steps_L=args.steps_L, q_shift=args.q_shift, bases=bases_t
            ),
        })
        return 0

    if args.cmd == "engines":
        run_all_dk = not any((args.flux, args.seked, args.extension, args.calibrate))
        res_dk: dict[str, Any] = {}
        if run_all_dk or args.flux:
            res_dk["flux"] = PRCTSwissMultitool.open_blade("flux", p=args.p, b=args.b)["detail"]
        if run_all_dk or args.seked:
            res_dk["seked"] = PRCTSwissMultitool.open_blade("seked", n=args.n)["detail"]
        if run_all_dk or args.extension:
            res_dk["extension"] = PRCTSwissMultitool.open_blade("extension")["detail"]
        if run_all_dk or args.calibrate:
            res_dk["calibrate"] = PRCTSwissMultitool.open_blade("calibrate", m=args.m, b=args.b)["detail"]
        _emit(res_dk)
        return 0

    if args.cmd == "reveal":
        rev_payload: Any = args.input
        if rev_payload and isinstance(rev_payload, str) and rev_payload.strip().startswith(("[", "{")):
            rev_payload = json.loads(rev_payload)
        out_rev: dict[str, Any] = {}
        run_default_audits = (rev_payload is None) and not any((
            args.galois_audit, args.purify_contacts, args.horizon_decimation, args.harmonic_perspectives
        ))
        if args.galois_audit or run_default_audits:
            out_rev["theorem_37_galois_audit"] = not_nt_galois_self_closure_audit()
        if args.purify_contacts or run_default_audits:
            out_rev["theorem_38A_direct_contacts_and_non_curvature"] = purify_direct_contacts_and_non_curvature()
        if args.horizon_decimation or run_default_audits:
            out_rev["theorem_38B_purified_galois_horizon_decimation"] = purify_galois_closure_with_horizon_decimation()
        if args.harmonic_perspectives or run_default_audits:
            th39 = {
                "nine_harmonic_perspectives": verify_nine_harmonic_perspective_laws(),
                "modular_null_to_output_lift": verify_modular_null_to_output_lift(),
                "dynamic_horizon_binary_carry": audit_dynamic_horizon_binary_carry_and_coupled_tower(),
                "continuous_seam_and_hankel_substance_relation": verify_continuous_seam_and_hankel_substance_relation(),
            }
            th39["all_exact"] = all(part.get("all_exact") is True for part in th39.values())
            out_rev["theorem_39_harmonic_perspectives_null_lift_and_dynamic_carry"] = th39
        if rev_payload is not None:
            out_rev["unfolded_whole"] = reveal_from_nots_and_nts(rev_payload, max_rounds=args.max_rounds)
        _emit(out_rev)
        return 0

    if args.cmd == "perspective":
        out_per: dict[str, Any] = {}
        if args.stretch_j is not None:
            J_mat = _load_json_or_inline(args.stretch_j)
            G_mat = _load_json_or_inline(args.metric_g) if args.metric_g is not None else None
            out_per["flat_view_stretch"] = analyze_flat_view_stretch(J_mat, metric_g=G_mat)
        if args.blind_ring is not None:
            if args.observer is None:
                raise PRCTInputError("--blind-ring requires --observer '[x0, y0]'")
            out_per["three_landmark_blind_ring"] = check_three_landmark_blind_ring(
                _load_json_or_inline(args.blind_ring), _load_json_or_inline(args.observer)
            )
        if args.anchor_pos is not None:
            if args.anchor_vel is None:
                raise PRCTInputError("--anchor-pos requires --anchor-vel")
            out_per["moving_anchor_weight_kernel"] = compute_moving_anchor_weight_kernel(
                _load_json_or_inline(args.anchor_pos), _load_json_or_inline(args.anchor_vel)
            )
        if args.equipoise_roots is not None:
            out_per["neighbor_gap_equipoise"] = compute_neighbor_gap_equipoise(_parse_num_list(args.equipoise_roots))
        if args.hankel_atoms is not None or args.hankel_conj is not None:
            h_atoms = _parse_num_list(args.hankel_atoms) if args.hankel_atoms else []
            h_weights = _parse_num_list(args.hankel_weights) if args.hankel_weights else None
            h_conj = [tuple(row) for row in _load_json_or_inline(args.hankel_conj)] if args.hankel_conj else ()
            out_per["cauchy_binet_hankel"] = compute_cauchy_binet_hankel(
                h_atoms, real_weights=h_weights, conj_pairs=h_conj
            )
        if args.seam_center is not None:
            g_list = _parse_num_list(args.seam_g)
            ext_list = _parse_num_list(args.seam_extra) if args.seam_extra else []
            out_per["spectral_seam_thiele_discriminant"] = audit_spectral_seam_thiele_discriminant(
                center_c=permissive_rational(args.seam_center),
                g_values=g_list,
                extra_real_atoms=ext_list,
            )
        if args.shear_bridge is not None:
            sb_parts = [int(x.strip(), 0) for x in args.shear_bridge.split(":") if x.strip()]
            if len(sb_parts) not in (3, 4):
                raise PRCTInputError("--shear-bridge must be M:B:H or M:B:H:DELTA")
            m_sb, b_sb, h_sb = sb_parts[0], sb_parts[1], sb_parts[2]
            d_sb = sb_parts[3] if len(sb_parts) == 4 else 1
            out_per["shear_zero_gamma_bridge"] = verify_shear_zero_gamma_bridge(
                m=m_sb, b=b_sb, h=h_sb, non_multiple_delta=d_sb
            )
        if args.anti_topography:
            out_per["anti_topography_gate"] = audit_anti_topography_principle()
        if not out_per:
            out_per = {
                "anti_topography_gate": audit_anti_topography_principle(),
                "nine_harmonic_perspectives": verify_nine_harmonic_perspective_laws(),
                "continuous_seam_and_hankel": verify_continuous_seam_and_hankel_substance_relation(),
                "spectral_seam_thiele_discriminant": audit_spectral_seam_thiele_discriminant(),
                "shear_zero_gamma_bridge": verify_shear_zero_gamma_bridge(),
            }
        _emit(out_per)
        return 0

    parser.print_help()
    return 0


__all__ = ['_EMIT_MODE_CTX', '_dispatch_cli', '_emit', '_format_summary', 'build_parser', 'main']


if __name__ == "__main__":
    raise SystemExit(main())
