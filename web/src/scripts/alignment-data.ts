export type Plant = {species: string, name: string};
export type Protein = {key: string, gene: string, species: string, aligned: string | null, sequence?: string};
export type Tree = {label: string, length: number | null, children: Tree[]};
export type Family = {
  release_id: string, group_id: string, run_id: string, columns: number,
  alignment_state: string, cohort: Plant[], tree: Tree | null, rows: Protein[], plot_codes?: Record<string,string|null>, refgen_v5_symbols?: Record<string,string>
};

export const anchorTint = 'rgba(116,84,129,0.14)';
export const colours = {same: '#e4f0e5', different: '#ffd9b7', gap: '#e5e5e5', unknown: '#f4eaf8'};
export const overviewColours = {same: '#23834f', different: '#e36c13', gap: '#e5e5e5', unknown: '#b69ac3'};
export const colourLabels = {same: 'Anchor match', different: 'Difference or insertion', gap: 'Gap', unknown: 'Ambiguous'};
export function residueClass(letter: string, anchor: string): keyof typeof colours {
  if (letter === '-') return 'gap';
  const known = 'ACDEFGHIKLMNPQRSTVWYUO';
  if (!known.includes(letter) || (anchor !== '-' && !known.includes(anchor))) return 'unknown';
  return letter === anchor ? 'same' : 'different';
}

// Keep unary branches when filtering so their native lengths are preserved.
export function visibleAlignment(family: Family, plants: Set<string>) {
  const rows = family.rows.filter(row => plants.has(row.species));
  if (!family.tree) return {rows, tree: undefined};
  const byKey = new Map(rows.map(row => [row.key, row]));
  const ordered: Protein[] = [];
  function visit(node: Tree): string {
    let children = '';
    if (node.children.length) {
      const branches = node.children.map(visit).filter(Boolean);
      if (!branches.length) return '';
      children = '(' + branches.join(',') + ')';
    } else {
      const row = byKey.get(node.label);
      if (!row) return '';
      ordered.push(row);
      byKey.delete(node.label);
    }
    return children + "'" + node.label.replaceAll("'", "''") + "'" + (node.length == null ? '' : ':' + node.length);
  }
  const tree = visit(family.tree);
  if (byKey.size) throw new Error('The native tree and alignment contain different loci');
  return {rows: ordered, tree: tree ? tree + ';' : undefined};
}

export function fasta(rows: Protein[]) {
  return rows.map(row => '>' + row.key + '\n' + row.aligned + '\n').join('');
}

// One-based. Fragmentary families can lack a column occupied by every protein.
export function firstSharedColumn(rows: Protein[]) {
  const sequences = rows.map(row => row.aligned ?? '');
  const width = sequences[0]?.length ?? 0;
  let best = 0, most = 0;
  for (let col = 0; col < width; col++) {
    let occupied = 0;
    for (const seq of sequences) {
      const code = seq.charCodeAt(col);
      // Protein FASTA uses ASCII letters, including ambiguous residues such as X.
      if ((code >= 65 && code <= 90) || (code >= 97 && code <= 122)) occupied++;
    }
    if (occupied === sequences.length) return col + 1;
    if (occupied > most) { most = occupied; best = col; }
  }
  return best + 1;
}
