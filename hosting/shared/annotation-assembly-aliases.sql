-- The canonical index already contains the verified RefGen v5 symbols and full names.
-- Some alternate locus names occur only in the assembly term inventory (kind 2).
WITH hits AS (
    SELECT e.v4_gene_id,t.term,CASE WHEN t.term_key=? THEN 0 ELSE 1 END AS tier,
           CASE WHEN LOWER(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(
               TRIM(t.term),';','-'),'.','-'),'_','-'),'α','alpha'),'β','beta'),'γ','gamma'),'Α','alpha'),'Β','beta'),'Γ','gamma'))=?
               OR REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(
                   LOWER(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(
                       TRIM(t.term),';','-'),'.','-'),'_','-'),'α','alpha'),'β','beta'),'γ','gamma'),'Α','alpha'),'Β','beta'),'Γ','gamma')),
                   '-alpha','alpha'),' alpha','alpha'),'-beta','beta'),' beta','beta'),'-gamma','gamma'),' gamma','gamma')=?
               THEN 0 ELSE 1 END AS spelling
    FROM wimp_maize_v5_terms t JOIN wimp_maize_v4_v5 e ON e.v5_gene_id=t.v5_gene_id AND e.auto_lookup=1
    WHERE t.kind=2 AND t.term_key>=? AND t.term_key<? AND t.term_key NOT LIKE 'zm00001eb%'
), ranked AS (
    SELECT hits.*,ROW_NUMBER() OVER(PARTITION BY v4_gene_id ORDER BY tier,spelling,term) AS pos FROM hits
)
SELECT g.gene_id,g.species,g.description,g.names_json,g.component,g.annotation_source,
       r.tier,10 AS src,2 AS field,r.term
FROM ranked r JOIN ann_gene g ON g.gene_id=r.v4_gene_id WHERE r.pos=1
ORDER BY r.tier,r.spelling,r.v4_gene_id LIMIT __LIMIT__
