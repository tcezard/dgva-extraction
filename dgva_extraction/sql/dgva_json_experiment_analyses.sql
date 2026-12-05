-- DGVa JSON: the analyses of the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, a.analysis_type, a.reference_type, a.reference_value, a.analysis_description
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_analysis ea ON ea.experiment_id = e.experiment_id
    JOIN dgva.dgva_analysis a ON a.analysis_id = ea.analysis_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, a.analysis_id
