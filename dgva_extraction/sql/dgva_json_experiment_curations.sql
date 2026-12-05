-- DGVa JSON: the curation of the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, c.curator_name, c.curator_email, c.curated_set_name, c.curated_set_link
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_curation c ON c.experiment_id = e.experiment_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, c.experiment_curation_id
