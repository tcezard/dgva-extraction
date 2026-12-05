-- DGVa JSON: the files of the study's submission, without their content (archived with the study instead).
-- Binds: study (a study accession).
SELECT sf.file_name, sf.file_type, sf.date_added, sf.file_checksum, sf.file_description
FROM dgva.study_file sf
WHERE sf.study_accession = :study
ORDER BY sf.date_added, sf.file_name
