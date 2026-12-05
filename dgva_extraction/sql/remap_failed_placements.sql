-- The 'Remap failed' placements of one study's non-withdrawn variants: the remapping that DGVa or NCBI tried and that
-- gave no position, with its failure code. They have no coordinates, so they go on the side list of the remappings
-- file of their assembly (decision D3).
-- Driven by the study index.
-- Binds: study (a study accession).
SELECT
    p.assembly_accession,
    p.variant_placement_id AS placement_id,
    vs.variant_accession AS accession,
    vs.region_or_call,
    fc.remap_failure_code,
    rk.placement_rank
FROM dgva.variant_study vs
    JOIN dgva.variant_placement p ON p.variant_study_id = vs.variant_study_id
    JOIN dgva.variant_placement_method m ON m.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_remap_failure_code fc ON fc.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.var_plac_placement_rank rk ON rk.variant_placement_id = p.variant_placement_id
WHERE vs.study_accession = :study
    AND m.variant_placement_method = 'Remap failed'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
ORDER BY p.assembly_accession, vs.variant_accession, p.variant_placement_id
