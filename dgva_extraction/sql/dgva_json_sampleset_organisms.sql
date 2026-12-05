-- DGVa JSON: the organisms of the study's samplesets.
-- Binds: study (a study accession).
SELECT ss.sampleset_id AS parent_id, so.sampleset_taxonomy_id
FROM dgva.dgva_sampleset ss
    JOIN dgva.sampleset_organism so ON so.sampleset_id = ss.sampleset_id
WHERE ss.study_accession = :study
ORDER BY ss.sampleset_id, so.sampleset_taxonomy_id
