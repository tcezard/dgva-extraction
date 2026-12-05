-- DGVa JSON: the study's samples.
-- Binds: study (a study accession).
SELECT s.sample_id, CAST(s.submitter_sample_id AS VARCHAR(4000)) AS submitter_sample_id, s.biosample_accession,
       s.sample_cell_type, s.sample_cancer, s.sample_karyotype
FROM dgva.dgva_sample s
WHERE s.study_accession = :study
ORDER BY s.sample_id
