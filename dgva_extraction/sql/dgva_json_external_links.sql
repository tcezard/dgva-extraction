-- DGVa JSON: the external links of the study's experiments, platforms, samplesets, samples and subjects.
-- owner_type says which; parent_id is the owner's ID. A platform shared by two experiments is listed once.
-- Binds: study (a study accession).
SELECT DISTINCT 'experiment' AS owner_type, e.experiment_id AS parent_id, el.external_db_name, el.external_db_id
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_ext_link x ON x.experiment_id = e.experiment_id
    JOIN dgva.external_link el ON el.external_link_id = x.external_link_id
WHERE e.study_accession = :study
UNION
SELECT DISTINCT 'platform', ep.platform_id, el.external_db_name, el.external_db_id
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_platform ep ON ep.experiment_id = e.experiment_id
    JOIN dgva.platform_ext_link x ON x.platform_id = ep.platform_id
    JOIN dgva.external_link el ON el.external_link_id = x.external_link_id
WHERE e.study_accession = :study
UNION
SELECT DISTINCT 'sampleset', ss.sampleset_id, el.external_db_name, el.external_db_id
FROM dgva.dgva_sampleset ss
    JOIN dgva.sampleset_ext_link x ON x.sampleset_id = ss.sampleset_id
    JOIN dgva.external_link el ON el.external_link_id = x.external_link_id
WHERE ss.study_accession = :study
UNION
SELECT DISTINCT 'sample', s.sample_id, el.external_db_name, el.external_db_id
FROM dgva.dgva_sample s
    JOIN dgva.sample_ext_link x ON x.sample_id = s.sample_id
    JOIN dgva.external_link el ON el.external_link_id = x.external_link_id
WHERE s.study_accession = :study
UNION
SELECT DISTINCT 'subject', su.subject_id, el.external_db_name, el.external_db_id
FROM dgva.dgva_subject su
    JOIN dgva.subject_ext_link x ON x.subject_id = su.subject_id
    JOIN dgva.external_link el ON el.external_link_id = x.external_link_id
WHERE su.study_accession = :study
ORDER BY 1, 2, 3, 4
