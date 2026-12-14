WITH hits AS (
    SELECT l.gid,l.tid,l.src,l.field,CASE WHEN t.skey=? THEN 0 ELSE 1 END AS tier,
           CASE WHEN LOWER(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(
               TRIM(t.term),';','-'),'.','-'),'_','-'),'α','alpha'),'β','beta'),'γ','gamma'),'Α','alpha'),'Β','beta'),'Γ','gamma'))=?
               OR REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(
                   LOWER(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(REPLACE(
                       TRIM(t.term),';','-'),'.','-'),'_','-'),'α','alpha'),'β','beta'),'γ','gamma'),'Α','alpha'),'Β','beta'),'Γ','gamma')),
                   '-alpha','alpha'),' alpha','alpha'),'-beta','beta'),' beta','beta'),'-gamma','gamma'),' gamma','gamma')=?
               THEN 0 ELSE 1 END AS spelling
    FROM ann_term t JOIN ann_link l ON l.tid=t.tid
    WHERE __PHASE__=0 AND t.skey>=? AND t.skey<? AND l.kind IN (0,2)
    UNION ALL
    SELECT l.gid,l.tid,l.src,l.field,2,1
    FROM (SELECT tid FROM ann_word WHERE __PHASE__=1 AND word IN (__WORDS__) GROUP BY tid HAVING COUNT(*)=?) w
    JOIN ann_link l ON l.tid=w.tid WHERE l.kind IN (1,2)
), scored AS (
    -- Four bits each for field and source. gid is allocated in canonical ID order.
    SELECT gid,tid,(tier*2+spelling)*256+field*16+src AS score FROM hits
), page AS (
    SELECT gid,MIN(score) AS score FROM scored GROUP BY gid ORDER BY score,gid LIMIT __LIMIT__
), matched AS (
    SELECT p.gid,p.score,MIN(t.term) AS term FROM page p
    JOIN scored h ON h.gid=p.gid AND h.score=p.score JOIN ann_term t ON t.tid=h.tid
    GROUP BY p.gid,p.score
)
SELECT g.gene_id,g.species,g.description,g.names_json,g.component,g.annotation_source,
       r.score >> 9 AS tier,r.score & 15 AS src,(r.score >> 4) & 15 AS field,r.term
FROM matched r JOIN ann_gene g ON g.gid=r.gid ORDER BY r.score,r.gid
