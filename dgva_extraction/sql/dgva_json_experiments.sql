-- DGVa JSON: the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id, e.submitter_experiment_id, e.experiment_type, e.experiment_site, e.experiment_resolution,
       e.sra_accession
FROM dgva.dgva_experiment e
WHERE e.study_accession = :study
ORDER BY e.submitter_experiment_id, e.experiment_id
