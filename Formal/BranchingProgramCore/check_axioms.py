"""Fail closed on missing/duplicate audit outputs and unapproved axioms."""
import pathlib
import re
import sys

names = re.findall(r'^#print axioms (\S+)$', pathlib.Path('Audit.lean').read_text(), re.M)
assert len(names) == len(set(names)) == 123
expected = {"BranchingProgramCore." + name for name in (
    "pow_half_ge_one_sub_half_mul", "product_survival_overlap_bound",
    "hardcore_edge_rectangle_bound", "falling_factorial_ratio_ge",
    "zero_skipping_syntactic_quota", "splice_inter_le_heavy",
    "anchor_cross_probe_bound", "adaptive_3block_beats_48_percent",
    "lps_53_ramanujan_bound",
)}
expected |= {"BranchingProgramCore.StructuralPaths." + name for name in (
    "walk_append_iff",
    "consistent_append",
    "readCount_append",
    "mem_footprint_iff",
    "footprint_read_positive",
    "footprint_append",
    "weight_flip",
    "parityGuard_isolated",
    "accepted_walk_coverage",
    "split_footprint",
    "exists_cutWitness",
    "cut_coverage",
    "splice_overlap_bound",
    "cut_anchor_masks",
    "hybrid_prefix_consistent",
    "hybrid_suffix_consistent",
    "cut_hybrid_sound",
    "zero_quota_hybrid",
    "mem_acceptedInputs",
    "read_once_state_lower_bound",
)}
expected |= {"BranchingProgramCore.StructuralPaths." + name for name in (
    "probeCode_agree",
    "probeCode_mem_book",
    "probeBook_card_le",
    "card_le_fiber_bound",
    "equal_probe_codes_hybrid",
    "positive_exception_state_lower_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "four_corner_cancellation",
    "bilinear_rectangle_card_le",
    "bitField_injective",
    "encode_hybrid_left",
    "encode_hybrid_right",
    "encode_pair_injective",
    "rectangle_capacity_of_cut_representation",
    "mixed_rank_state_lower_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "extend_encode_partition",
    "mixedMap_apply",
    "quadratic_decomposition",
    "guardedQuadratic_isolated",
    "guardedQuadratic_has_cut_representation",
    "coefficientBilinear_apply",
    "graph_predicate_state_bound",
    "six_regular_centered_rank_arithmetic",
    "signed_volume_block_certificate",
    "six_regular_exponent_margin",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "mem_quadraticZeros",
    "quadratic_second_difference",
    "quadratic_zero_density",
    "bitField_decode",
    "weight_cast_eq_field_sum",
    "guardedQuadratic_acceptance_density",
    "graphPredicate_acceptance_density",
)}
expected |= {"BranchingProgramCore.ComplementaryRank." + name for name in (
    "complementaryKernelEquiv",
    "complementary_rank_identity",
    "complementary_rank_loss_le",
    "card_le_weighted_fibers",
    "card_le_product_weighted_fibers",
    "mem_maskBook",
    "pivotMaskVolume_mono",
    "card_le_pivot_mask_fibers",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "reconstruct_shore",
    "restrictedMixed_apply",
    "fixed_coordinate_rectangle_bound",
    "fixed_mask_family_bound",
    "masked_rank_state_bound",
    "graph_masked_rank_state_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "composition_rank_bounds",
    "shoreEmbed_injective",
    "shoreEmbed_comp",
    "shoreEmbed_rank",
    "selectMixed_apply",
    "restrictedMixed_eq_selectMixed",
    "selectMixed_nested",
    "selectMixed_rank_bounds",
    "selected_minor_rank_loss",
    "maskRankCost_le_pivot",
    "graph_pivot_state_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "shoreEmbed_single",
    "exists_coordinate_image_basis",
    "exists_coordinate_rank_selection",
    "mixed_flip_rank",
    "exists_rank_sized_minor",
    "graph_rank_implies_pivot_state_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "weighted_mask_powerset_identity",
    "pivotMaskVolume_scaled_le",
    "pivot_volume_block_certificate",
    "pivotMaskVolume_degree_six_block",
    "block_exponent_aggregation",
    "degree_six_rank_conditional_block_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "extendShore_single",
    "coefficientBilinear_single",
    "graph_mixed_single_values",
    "mem_adjacentIn",
    "mem_crossNeighbors",
    "crossNeighbors_card_le_rank",
    "degree_six_cut_rank",
    "degree_six_zero_mixing_block_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "indicator_sum_mul",
    "indicator_sum",
    "centeredIndicator_sum",
    "centeredIndicator_sq_sum",
    "realAdjAction_sum",
    "realAdjAction_centered_on_zero_edges",
    "centered_zero_edge_pairing",
    "degree_six_spectral_implies_zero_mixing",
    "degree_six_spectral_block_bound",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "symmetric_zero_sum_eigen_bound",
    "realAdjLinear_apply",
    "realAdjLinear_symmetric",
    "degree_six_eigen_implies_spectral",
    "degree_six_eigen_block_bound",
    "lps_order_block_multiple",
)}
expected |= {"BranchingProgramCore.QuadraticRectangle." + name for name in (
    "exists_lps_five_parameter",
    "lps_order_ge_parameter",
    "lps_five_family_lower_bound",
)}
if set(names) != expected:
    raise SystemExit("Unexpected audit manifest contents")
allowed = {'propext', 'Classical.choice', 'Quot.sound'}
seen = set()
for m in re.finditer(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",
                     pathlib.Path(sys.argv[1]).read_text(), re.DOTALL):
    name, deps = m.groups()
    if name not in expected or name in seen:
        raise SystemExit(f'Unexpected or duplicate audit: {name}')
    seen.add(name)
    actual = {s.strip() for s in (deps or '').split(',') if s.strip()}
    if not actual <= allowed:
        raise SystemExit(f'Unapproved axioms in {name}: {actual - allowed}')
if seen != expected:
    raise SystemExit(f'Missing audits: {expected - seen}')
print(f'All {len(seen)} named theorem axiom audits passed.')
