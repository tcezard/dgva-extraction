-- DGVa JSON: the study's comments.
-- Binds: study (a study accession).
SELECT sc.study_comment_id, sc.study_comment, sc.comment_user_name, sc.comment_timestamp
FROM dgva.study_comment sc
WHERE sc.study_accession = :study
ORDER BY sc.study_comment_id
