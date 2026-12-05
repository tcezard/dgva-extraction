-- DGVa JSON: the libraries of the study's experiments.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, el.library_abbrev, el.external_db_id, el.external_db_abbrev_name
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_library el ON el.experiment_id = e.experiment_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, el.experiment_library_id
