-- DGVa JSON: the free-text phenotypes of the study's samplesets and subjects (owner_type says which).
-- Binds: study (a study accession).
SELECT 'sampleset' AS owner_type, ss.sampleset_id AS parent_id, pd.sampleset_pheno_description AS phenotype_description
FROM dgva.dgva_sampleset ss
    JOIN dgva.sampleset_pheno_description pd ON pd.sampleset_id = ss.sampleset_id
WHERE ss.study_accession = :study
UNION ALL
SELECT 'subject', su.subject_id, pd.phenotype_description
FROM dgva.dgva_subject su
    JOIN dgva.subject_phenotype_description pd ON pd.subject_id = su.subject_id
WHERE su.study_accession = :study
ORDER BY 1, 2, 3
