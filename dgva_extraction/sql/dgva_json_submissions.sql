-- DGVa JSON: the study's submissions (one per study in practice).
-- Binds: study (a study accession).
SELECT s.submission_id, s.study_id, s.vload_id, s.exchange_schema_version, s.validation_schema_version,
       s.is_test_data, s.is_indirect_submission
FROM dgva.dgva_submission s
WHERE s.study_accession = :study
ORDER BY s.submission_id
