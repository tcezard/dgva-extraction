-- DGVa JSON: the samplesets each sample of the study belongs to, by their submitter sampleset ID.
-- Binds: study (a study accession).
SELECT s.sample_id AS parent_id, CAST(ss.submitter_sampleset_id AS VARCHAR(4000)) AS submitter_sampleset_id
FROM dgva.dgva_sample s
    JOIN dgva.sample_sampleset sss ON sss.sample_id = s.sample_id
    JOIN dgva.dgva_sampleset ss ON ss.sampleset_id = sss.sampleset_id
WHERE s.study_accession = :study
ORDER BY s.sample_id, ss.submitter_sampleset_id
