-- DGVa JSON: the experiments each experiment of the study is linked to, by their submitter experiment ID.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, le.linked_experiment_id, linked.submitter_experiment_id, linked.study_accession
FROM dgva.dgva_experiment e
    JOIN dgva.linked_experiment le ON le.experiment_id = e.experiment_id
    LEFT JOIN dgva.dgva_experiment linked ON linked.experiment_id = le.linked_experiment_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, le.linked_experiment_id
