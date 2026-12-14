-- A full page of canonical ID prefixes outranks every other prefix or word match.
-- An exact match from either inventory must still go through the full ranking.
SELECT g.gene_id,g.species,g.description,g.names_json,g.component,g.annotation_source,
       1 AS tier,3 AS src,0 AS field,g.gene_id AS term
FROM ann_gene g WHERE g.gene_id>=? AND g.gene_id<?
  AND NOT EXISTS (SELECT 1 FROM ann_term WHERE skey=?)
  AND NOT EXISTS (SELECT 1 FROM wimp_maize_v5_terms WHERE term_key=?)
ORDER BY g.gene_id LIMIT __LIMIT__
