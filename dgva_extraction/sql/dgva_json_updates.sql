-- DGVa JSON: the study's updates.
-- Binds: study (a study accession).
SELECT su.study_update_id, su.submission_version, su.update_comment, su.new_feature, su.correction
FROM dgva.study_update su
WHERE su.study_accession = :study
ORDER BY su.study_update_id
