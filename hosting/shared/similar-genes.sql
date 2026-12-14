WITH reference_hits AS (
    SELECT q.src,q.field,q.tid,
           CASE WHEN MIN(n.term)=MAX(n.term) THEN MIN(n.term) END AS reference_symbol
    FROM ann_gene g
    JOIN ann_link q ON q.gid=g.gid AND q.src=? AND q.field=?
    LEFT JOIN ann_link s ON s.gid=q.gid AND s.src=q.src AND s.field=?
    LEFT JOIN ann_term n ON n.tid=s.tid
    WHERE g.gene_id IN (__IDS__)
      AND NOT EXISTS (SELECT 1 FROM ann_link other WHERE other.gid=q.gid
                      AND other.src=q.src AND other.field=q.field AND other.tid<>q.tid)
    GROUP BY q.src,q.field,q.tid
)
SELECT g.gene_id,g.species,t.term AS agi,r.reference_symbol
FROM reference_hits r
JOIN ann_term t ON t.tid=r.tid
JOIN ann_link l ON l.tid=r.tid AND l.src=r.src AND l.field=r.field
JOIN ann_gene g ON g.gid=l.gid
WHERE g.species IN (__SPECIES__)
  AND NOT EXISTS (SELECT 1 FROM ann_link other WHERE other.gid=l.gid
                  AND other.src=l.src AND other.field=l.field AND other.tid<>l.tid)
ORDER BY g.gene_id
