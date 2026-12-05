-- DGVa JSON: the URLs of the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, elu.url
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_link_url elu ON elu.experiment_id = e.experiment_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, elu.experiment_link_url_id
