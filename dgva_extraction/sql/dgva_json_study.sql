-- DGVa JSON: the study row, with the description of its study type.
-- Binds: study (a study accession).
SELECT ds.study_accession, ds.display_name, ds.study_type, stc.study_type_description, ds.study_description,
       ds.bioproject_accession, ds.dbgap_id, ds.ega_id, ds.study_url, ds.hold_date, ds.creation_date,
       ds.study_complete, ds.submitter_version, ds.is_curated
FROM dgva.dgva_study ds
    LEFT JOIN dgva.study_type_cv stc ON stc.study_type = ds.study_type
WHERE ds.study_accession = :study
