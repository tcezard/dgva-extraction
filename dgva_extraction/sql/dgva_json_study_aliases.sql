-- DGVa JSON: the study's aliases.
-- Binds: study (a study accession).
SELECT sa.study_accession AS parent_id, sa.study_alias_name
FROM dgva.study_alias sa
WHERE sa.study_accession = :study
ORDER BY sa.study_alias_name
