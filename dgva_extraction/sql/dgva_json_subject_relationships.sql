-- DGVa JSON: the family relationships of the study's subjects, the related subject by its submitter subject ID.
-- Binds: study (a study accession).
SELECT su.subject_id AS parent_id, r.family_relationship, related.submitter_subject_id AS related_submitter_subject_id
FROM dgva.dgva_subject su
    JOIN dgva.subject_family_relationship r ON r.subject_id = su.subject_id
    LEFT JOIN dgva.dgva_subject related ON related.subject_id = r.related_subject_id
WHERE su.study_accession = :study
ORDER BY su.subject_id, r.related_subject_id, r.family_relationship
