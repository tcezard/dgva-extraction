-- DGVa JSON: the study's subjects.
-- Binds: study (a study accession).
SELECT su.subject_id, su.submitter_subject_id, su.subject_taxonomy_id, su.subject_sex, su.subject_karyotype,
       su.subject_population, su.subject_age, su.subject_age_units
FROM dgva.dgva_subject su
WHERE su.study_accession = :study
ORDER BY su.subject_id
