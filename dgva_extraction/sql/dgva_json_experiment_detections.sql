-- DGVa JSON: the detection methods of the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, d.detection_method, d.detection_description
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_detection ed ON ed.experiment_id = e.experiment_id
    JOIN dgva.dgva_detection d ON d.detection_id = ed.detection_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, d.detection_id
