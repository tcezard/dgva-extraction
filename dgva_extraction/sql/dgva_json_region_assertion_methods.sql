-- DGVa JSON: the submission's own numbering of its assertion methods (the Exchange ID of each method used by the
-- study's regions), so that an Exchange XML can be rebuilt. Reads every region of the study.
-- Binds: study (a study accession).
SELECT r.exchange_assertion_method_id, am.assertion_method, COUNT(*) AS regions
FROM dgva.variant_study vs
    JOIN dgva.variant_region r ON r.variant_region_accession = vs.variant_accession
    LEFT JOIN dgva.var_reg_assert_method am ON am.var_reg_assert_method_id = r.var_reg_assert_method_id
WHERE vs.study_accession = :study AND vs.region_or_call = 'region'
GROUP BY r.exchange_assertion_method_id, am.assertion_method
ORDER BY r.exchange_assertion_method_id, am.assertion_method
