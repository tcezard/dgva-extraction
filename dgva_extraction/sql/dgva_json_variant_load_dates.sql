-- DGVa JSON: the days the study's variants were loaded, with the number of regions and calls loaded each day.
-- Binds: study (a study accession).
SELECT TRUNC(vs.created_date) AS load_date, vs.region_or_call, COUNT(*) AS variants
FROM dgva.variant_study vs
WHERE vs.study_accession = :study
GROUP BY TRUNC(vs.created_date), vs.region_or_call
ORDER BY 1, 2
