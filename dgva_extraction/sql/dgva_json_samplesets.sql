-- DGVa JSON: the study's samplesets.
-- Binds: study (a study accession).
SELECT ss.sampleset_id, CAST(ss.submitter_sampleset_id AS VARCHAR(4000)) AS submitter_sampleset_id,
       ss.sampleset_name, ss.sampleset_size, ss.sampleset_type, ss.sampleset_sex, ss.sampleset_population,
       ss.sampleset_description
FROM dgva.dgva_sampleset ss
WHERE ss.study_accession = :study
ORDER BY ss.submitter_sampleset_id, ss.sampleset_id
