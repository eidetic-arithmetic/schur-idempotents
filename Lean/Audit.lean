import SchurIdempotents
-- Theorem 1.1
#print axioms SchurIdempotents.finite_below
#print axioms SchurIdempotents.rect_core
#print axioms SchurIdempotents.finite_core
#print axioms SchurIdempotents.suppG_dist_lt
#print axioms SchurIdempotents.schurBound_symMask_iff
#print axioms SchurIdempotents.schurBound_redMask_iff
#print axioms SchurIdempotents.exists_pathF_gt
#print axioms SchurIdempotents.card_reachable_le
#print axioms SchurIdempotents.chain_adj_iff
-- Section 2: elementary facts
#print axioms SchurIdempotents.SchurBound.reindex_rows
#print axioms SchurIdempotents.SchurBound.reindex_cols
#print axioms SchurIdempotents.SchurBound.reindex
#print axioms SchurIdempotents.schurBound_iff_of_factor
#print axioms SchurIdempotents.SchurBound.transpose
#print axioms SchurIdempotents.SchurBound.of_components
#print axioms SchurIdempotents.SchurBound.of_factorization
#print axioms SchurIdempotents.RectBound.reindex
#print axioms SchurIdempotents.RectBound.transpose
#print axioms SchurIdempotents.rectBound_iff_of_factor
-- Section 4: the path lower bound
#print axioms SchurIdempotents.plancherel
#print axioms SchurIdempotents.circ_re_opBound
#print axioms SchurIdempotents.sum_abs_cos_ge
#print axioms SchurIdempotents.path_bound
#print axioms SchurIdempotents.kappa_even_ge
#print axioms SchurIdempotents.exists_path_gt
-- Section 3: forced patterns and the degree bound
#print axioms SchurIdempotents.fan_lower
#print axioms SchurIdempotents.coMatching_lower
#print axioms SchurIdempotents.triangle_large
#print axioms SchurIdempotents.ramsey
#print axioms SchurIdempotents.rootedPatterns
#print axioms SchurIdempotents.row_degree_lt
#print axioms SchurIdempotents.uniform_row_degree
#print axioms SchurIdempotents.row_degree_lt_of
-- The uniform constant at 4/π
#print axioms SchurIdempotents.triangle4_large
#print axioms SchurIdempotents.uniform_row_degree_pi
-- Corollary 1.2
#print axioms SchurIdempotents.kappa_even_lt
#print axioms SchurIdempotents.kappa_odd_bounds
#print axioms SchurIdempotents.cycle_lower
#print axioms SchurIdempotents.cycle_upper
#print axioms SchurIdempotents.rnorm_cycle
#print axioms SchurIdempotents.rnorm_lineMask
#print axioms SchurIdempotents.least_accumulation
#print axioms SchurIdempotents.order_type_omega
#print axioms SchurIdempotents.core_of_comp_bound
-- Counting form of Theorem 1.1
#print axioms SchurIdempotents.finite_core_of
#print axioms SchurIdempotents.rnorm_mem_of_core
#print axioms SchurIdempotents.norms_le_subset
#print axioms SchurIdempotents.count_le
-- Sharp path bound (Lemma 4.2)
#print axioms SchurIdempotents.pathF_lower
#print axioms SchurIdempotents.pathF_lower_quad
-- Corollary 4.4, lower bound
#print axioms SchurIdempotents.xcot_strictAntiOn
#print axioms SchurIdempotents.kappa_even_strictMono
#print axioms SchurIdempotents.kappa_even_upper
#print axioms SchurIdempotents.count_ge
-- Lemma 3.1(f): real and complex scalars agree
#print axioms SchurIdempotents.schurBound_iff_complex
#print axioms SchurIdempotents.crnorm_eq_rnorm
#print axioms SchurIdempotents.cnormSet_eq
#print axioms SchurIdempotents.finite_below_complex
#print axioms SchurIdempotents.least_accumulation_complex
-- The degree bound
#print axioms SchurIdempotents.row_degree_le_four
#print axioms SchurIdempotents.rnorm_fiveStar
#print axioms SchurIdempotents.rnorm_fanFour_lt
-- The structure below 4/π and the count
#print axioms SchurIdempotents.pend_lower
#print axioms SchurIdempotents.inner_nbr
#print axioms SchurIdempotents.Mid.path_case
#print axioms SchurIdempotents.Mid.cycle_case
#print axioms SchurIdempotents.structure_below
#print axioms SchurIdempotents.rnorm_mem_thinCand
#print axioms SchurIdempotents.count_le_sharp
#print axioms SchurIdempotents.connected_codes
-- No interval below σ
#print axioms SchurIdempotents.light_sets
#print axioms SchurIdempotents.thin_upper
#print axioms SchurIdempotents.thin_lower
#print axioms SchurIdempotents.near_limits
#print axioms SchurIdempotents.sigma_gt
#print axioms SchurIdempotents.finite_accPt
#print axioms SchurIdempotents.no_interval
-- Closedness and finite witnesses
#print axioms SchurIdempotents.light_row
#print axioms SchurIdempotents.exists_witness
#print axioms SchurIdempotents.normSetOf_isClosed
#print axioms SchurIdempotents.normSet_isClosed
#print axioms SchurIdempotents.cnormSet_isClosed
#print axioms SchurIdempotents.natNormSet_eq
-- The norm on ℓ²
#print axioms SchurIdempotents.crectBound_iff
#print axioms SchurIdempotents.exists_schurMultiplier
#print axioms SchurIdempotents.leveneSet_eq
-- The half-line
#print axioms SchurIdempotents.pred_unique
#print axioms SchurIdempotents.tree_bound
#print axioms SchurIdempotents.small_bound
#print axioms SchurIdempotents.bulk_bound
#print axioms SchurIdempotents.bulk_quad
#print axioms SchurIdempotents.factor32
#print axioms SchurIdempotents.factor33
#print axioms SchurIdempotents.factor34
#print axioms SchurIdempotents.factor36
#print axioms SchurIdempotents.low32
#print axioms SchurIdempotents.low33
#print axioms SchurIdempotents.low34
#print axioms SchurIdempotents.low36
#print axioms SchurIdempotents.interpolation_class
#print axioms SchurIdempotents.half_line
#print axioms SchurIdempotents.half_line_blocky
#print axioms SchurIdempotents.interval_below_sqrt_two_blocky
-- Two ones per row
#print axioms SchurIdempotents.factor_col_two
#print axioms SchurIdempotents.bulk_two
#print axioms SchurIdempotents.interval_two
-- Infinite index sets
#print axioms SchurIdempotents.RectBound.of_components
#print axioms SchurIdempotents.RectBound.of_vectors
-- The main theorems, in terms of operators on ℓ²
#print axioms SchurIdempotents.isMultiplierNorm_iff
#print axioms SchurIdempotents.idempotent_iff_mask
#print axioms SchurIdempotents.mem_leveneSet_iff
#print axioms SchurIdempotents.main_row_degree
#print axioms SchurIdempotents.main_col_degree
#print axioms SchurIdempotents.main_degree_sharp
#print axioms SchurIdempotents.main_least_accumulation
#print axioms SchurIdempotents.main_order_type
#print axioms SchurIdempotents.main_count
#print axioms SchurIdempotents.main_structure
#print axioms SchurIdempotents.main_sigma
#print axioms SchurIdempotents.main_finite_accPt
#print axioms SchurIdempotents.main_accPt_below
#print axioms SchurIdempotents.main_no_interval
#print axioms SchurIdempotents.main_closed
#print axioms SchurIdempotents.main_closed_row
#print axioms SchurIdempotents.main_closed_blocky
#print axioms SchurIdempotents.main_witness
#print axioms SchurIdempotents.main_half_line
#print axioms SchurIdempotents.main_half_line_subset
#print axioms SchurIdempotents.main_blocky
#print axioms SchurIdempotents.main_interval
#print axioms SchurIdempotents.main_finite_lt
