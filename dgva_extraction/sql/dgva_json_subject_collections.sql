-- DGVa JSON: the collections each subject of the study comes from.
-- Binds: study (a study accession).
SELECT su.subject_id AS parent_id, sc.subject_collection_name
FROM dgva.dgva_subject su
    JOIN dgva.subject_collection sc ON sc.subject_id = su.subject_id
WHERE su.study_accession = :study
ORDER BY su.subject_id, sc.subject_collection_name
