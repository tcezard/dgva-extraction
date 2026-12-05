-- DGVa JSON: the samples taken from each subject of the study, by their submitter sample ID.
-- Binds: study (a study accession).
SELECT su.subject_id AS parent_id, CAST(s.submitter_sample_id AS VARCHAR(4000)) AS submitter_sample_id
FROM dgva.dgva_subject su
    JOIN dgva.subject_sample ssu ON ssu.subject_id = su.subject_id
    JOIN dgva.dgva_sample s ON s.sample_id = ssu.sample_id
WHERE su.study_accession = :study
ORDER BY su.subject_id, s.sample_id
