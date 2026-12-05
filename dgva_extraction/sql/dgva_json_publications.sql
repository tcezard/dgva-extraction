-- DGVa JSON: the study's PubMed publications, with what DGVa stored about each.
-- Binds: study (a study accession).
SELECT spp.pubmed_id, pp.article_title, pp.first_author, pp.journal_title, pp.publication_year, pp.article_abstract
FROM dgva.study_pubmed_publication spp
    LEFT JOIN dgva.pubmed_publication pp ON pp.pubmed_id = spp.pubmed_id
WHERE spp.study_accession = :study
ORDER BY spp.pubmed_id
