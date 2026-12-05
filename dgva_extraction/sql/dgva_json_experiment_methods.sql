-- DGVa JSON: the methods of the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, m.method_type, m.method_resolution, m.method_description
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_method em ON em.experiment_id = e.experiment_id
    JOIN dgva.dgva_method m ON m.method_id = em.method_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, m.method_id
