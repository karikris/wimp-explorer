import type {Family} from './alignment-data';

const labels = {
  query: 'Query locus',
  ortholog: 'Predicted ortholog',
  paralog: 'Predicted paralog',
  unresolved: 'Relationship unresolved',
} as const;

type Page = {
  release_id: string, run_id: string, group_id: string, anchor: {gene: string},
  rows: {species: string, gene: string, relationship_type: keyof typeof labels}[],
  next_offset: number | null,
};
const cache = new Map<string, Map<string, string>>();

export async function queryRelationships(family: Family, gene: string, signal: AbortSignal) {
  const key = family.release_id + '/' + gene;
  const cached = cache.get(key);
  if (cached) return cached;
  const params = new URLSearchParams({
    release_id: family.release_id, gene, width: '60', plants: family.cohort.map(p => p.species).join(','),
  });
  const result = new Map<string, string>();
  let offset: number | null = 0;
  while (offset !== null) {
    params.set('offset', String(offset));
    const response = await fetch('/api/v2/homology?' + params, {signal});
    if (!response.ok) throw Error('Relationship details unavailable');
    const page: Page = await response.json();
    if (page.release_id !== family.release_id || page.group_id !== family.group_id ||
        page.run_id !== family.run_id || page.anchor.gene !== gene) throw Error('Unexpected relationship response');
    for (const row of page.rows) {
      const id = row.species + '_' + row.gene;
      if (result.has(id) || !Object.hasOwn(labels, row.relationship_type)) throw Error('Invalid relationship row');
      result.set(id, labels[row.relationship_type]);
    }
    if (page.next_offset !== null && (page.next_offset !== result.size || page.next_offset <= offset)) {
      throw Error('Incomplete relationship page');
    }
    offset = page.next_offset;
  }
  if (result.size !== family.rows.length || family.rows.some(row => !result.has(row.key))) {
    throw Error('Incomplete family relationships');
  }
  cache.set(key, result);
  if (cache.size > 3) cache.delete(cache.keys().next().value!);
  return result;
}
