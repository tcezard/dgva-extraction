-- DGVa JSON: the platforms of the study's experiments. Their links are in dgva_json_external_links.sql.
-- Binds: study (a study accession).
SELECT e.experiment_id AS parent_id, p.platform_id, p.platform_name
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_platform ep ON ep.experiment_id = e.experiment_id
    JOIN dgva.dgva_platform p ON p.platform_id = ep.platform_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id, p.platform_id
