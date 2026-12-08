-- DGVa JSON: every contact of the study, as submitted.
-- Binds: study (a study accession).
SELECT sc.study_contact_id, sc.contact_role, sc.first_name, sc.last_name, sc.contact_email, sc.contact_phone,
       sc.affiliation_name, sc.affiliation_address, sc.affiliation_url
FROM dgva.study_contact sc
WHERE sc.study_accession = :study
ORDER BY sc.study_contact_id
