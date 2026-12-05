-- DGVa JSON: every organism of the study, with its name.
-- Binds: study (a study accession).
SELECT so.study_accession AS parent_id, so.taxonomy_id, oc.species_latin_name
FROM dgva.study_organism so
    LEFT JOIN dgva.organism_cv oc ON oc.taxonomy_id = so.taxonomy_id
WHERE so.study_accession = :study
ORDER BY so.taxonomy_id
