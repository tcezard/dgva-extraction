-- The assemblies holding DGVa's remapped placements of one study (decision D3): one row per assembly with a 'Remapped'
-- or 'Remap failed' placement, with the assembly's name (a GenBank and a RefSeq accession of one assembly share it)
-- and the number of placements of each kind. Placements of withdrawn variants are counted apart: they are in no file.
-- Driven by the study index.
-- Binds: study (a study accession).
SELECT
    p.assembly_accession,
    ga.assembly_name,
    SUM(CASE WHEN w.variant_accession IS NULL AND m.variant_placement_method LIKE 'Remapped%' THEN 1 ELSE 0 END)
        AS remapped_placements,
    SUM(CASE WHEN w.variant_accession IS NULL AND m.variant_placement_method = 'Remap failed' THEN 1 ELSE 0 END)
        AS remap_failed_placements,
    SUM(CASE WHEN w.variant_accession IS NULL THEN 0 ELSE 1 END) AS withdrawn_placements
FROM dgva.variant_study vs
    JOIN dgva.variant_placement p ON p.variant_study_id = vs.variant_study_id
    JOIN dgva.variant_placement_method m ON m.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.genome_assembly ga ON ga.assembly_accession = p.assembly_accession
    LEFT JOIN dgva.variant_withdrawn w ON w.variant_accession = vs.variant_accession
WHERE vs.study_accession = :study
    AND (m.variant_placement_method LIKE 'Remapped%' OR m.variant_placement_method = 'Remap failed')
GROUP BY p.assembly_accession, ga.assembly_name
ORDER BY p.assembly_accession
