SELECT a.gene_id,a.symbol,a.symbol_source,a.gene_name,a.gene_name_source,a.swiss_prot_name,
       CASE WHEN a.mercator_family IS NOT NULL AND EXISTS (
           SELECT 1 FROM ann_link l WHERE l.gid=g.gid AND l.field=?
       ) THEN a.mercator_family END AS mercator_family
FROM __CATALOGUE__ a JOIN ann_gene g ON g.gene_id=a.gene_id
WHERE a.gene_id IN (__IDS__)
