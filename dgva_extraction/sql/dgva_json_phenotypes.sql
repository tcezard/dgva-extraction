-- DGVa JSON: the phenotype terms of the study's samplesets and subjects (owner_type says which).
-- Binds: study (a study accession).
SELECT 'sampleset' AS owner_type, ss.sampleset_id AS parent_id, p.phenotype_database_name, p.phenotype_database_id
FROM dgva.dgva_sampleset ss
    JOIN dgva.sampleset_phenotype sp ON sp.sampleset_id = ss.sampleset_id
    JOIN dgva.phenotype_cv p ON p.phenotype_cv_id = sp.phenotype_cv_id
WHERE ss.study_accession = :study
UNION ALL
SELECT 'subject', su.subject_id, p.phenotype_database_name, p.phenotype_database_id
FROM dgva.dgva_subject su
    JOIN dgva.subject_phenotype sp ON sp.subject_id = su.subject_id
    JOIN dgva.phenotype_cv p ON p.phenotype_cv_id = sp.phenotype_cv_id
WHERE su.study_accession = :study
ORDER BY 1, 2, 3, 4
