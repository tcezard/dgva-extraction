-- Every value of the remapped and 'Remap failed' placements of one study on one assembly (non-withdrawn variants),
-- to find the placements stored twice: once under the GenBank and once under the RefSeq accession of one assembly
-- (GRCh38.p2, GRCh37.p13; "Remapped placements stored twice" in reference/dgva-oracle-schema.md). Read only for the
-- two accessions of such an assembly, which hold a few thousand placements at most.
-- Binds: study (a study accession), assembly (an assembly accession).
SELECT
    p.variant_placement_id AS placement_id,
    vs.variant_accession AS accession,
    m.variant_placement_method AS placement_method,
    p.chromosome_name,
    ctg.contig_id,
    st.start_pos,
    sp.stop_pos,
    os.outer_start_pos,
    i_s.inner_start_pos,
    i_p.inner_stop_pos,
    op.outer_stop_pos,
    cs.ci_minus AS ci_start_minus,
    cs.ci_plus AS ci_start_plus,
    ce.ci_minus AS ci_stop_minus,
    ce.ci_plus AS ci_stop_plus,
    str.strand,
    bo.breakpoint_order,
    rm.remap_score,
    al.alignment,
    rk.placement_rank,
    pa.placements_per_assembly,
    au.assembly_unit,
    alt.alt_status,
    fc.remap_failure_code,
    dc.remap_diff_chr,
    bc.remap_best_within_cluster
FROM dgva.variant_study vs
    JOIN dgva.variant_placement p ON p.variant_study_id = vs.variant_study_id
    JOIN dgva.variant_placement_method m ON m.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_contig ctg ON ctg.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_start st ON st.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_stop sp ON sp.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_outer_start os ON os.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_inner_start i_s ON i_s.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_inner_stop i_p ON i_p.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_outer_stop op ON op.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ci_start cs ON cs.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ci_stop ce ON ce.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_strand str ON str.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_breakpoint_order bo ON bo.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_remap rm ON rm.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_align al ON al.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_placement_rank rk ON rk.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_placs_per_assem pa ON pa.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_assem_unit au ON au.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_alt_status alt ON alt.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_remap_failure_code fc ON fc.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_remap_diff_chr dc ON dc.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_remap_best_clust bc ON bc.variant_placement_id = p.variant_placement_id
WHERE vs.study_accession = :study
    AND p.assembly_accession = :assembly
    AND (m.variant_placement_method LIKE 'Remapped%' OR m.variant_placement_method = 'Remap failed')
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
ORDER BY vs.variant_accession, p.variant_placement_id
