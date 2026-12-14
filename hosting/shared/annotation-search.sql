WITH hits AS (
      SELECT l.gid,l.tid,l.src,CASE WHEN t.skey=? THEN 0 ELSE 1 END tier
      FROM ann_term t JOIN ann_link l ON l.tid=t.tid
      WHERE t.skey>=? AND t.skey<? AND l.kind=0
      UNION ALL
      SELECT l.gid,l.tid,l.src,2 FROM ann_link l JOIN
       (SELECT tid FROM ann_word WHERE word IN (__WORDS__) GROUP BY tid HAVING COUNT(*)=?) w
       ON w.tid=l.tid WHERE l.kind=1
    ), ranked AS (
      SELECT hits.*,ROW_NUMBER() OVER(PARTITION BY gid ORDER BY tier,src,tid) pos FROM hits
    )
    SELECT g.gene_id,g.species,g.description,g.names_json,g.component,g.annotation_source,
           r.tier,r.src,t.term FROM ranked r JOIN ann_gene g ON g.gid=r.gid
           JOIN ann_term t ON t.tid=r.tid WHERE pos=1
    ORDER BY r.tier,CASE WHEN g.gene_id=? THEN -1 ELSE r.src END,g.gene_id LIMIT __LIMIT__
