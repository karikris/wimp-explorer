"""Build the native ten-plant SQLite index using the December release algorithm (0977973)."""

import csv
import gzip
import hashlib
import json
import re
import sqlite3
from pathlib import Path

def fasta(path):
    name, parts = None, []
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            elif line.strip():
                if name is None:
                    raise ValueError("FASTA sequence before header")
                parts.append(line.strip().upper())
        if name is not None:
            yield name, "".join(parts)


def parse_tree(text):
    tokens = re.findall(r"'([^']*(?:''[^']*)*)'|([(),:;])|([^\s(),:;]+)", text)
    tokens = [a.replace("''", "'") if a else b or c for a, b, c in tokens]
    pos = 0
    def node():
        nonlocal pos
        result = dict(children=[], label='', length=0)
        if tokens[pos] == '(':
            pos += 1
            result['children'].append(node())
            while tokens[pos] == ',':
                pos += 1
                result['children'].append(node())
            if tokens[pos] != ')':
                raise ValueError('Malformed Newick')
            pos += 1
        if pos < len(tokens) and tokens[pos] not in [':', ',', ')', ';']:
            result['label'] = tokens[pos]
            pos += 1
        if pos < len(tokens) and tokens[pos] == ':':
            pos += 1
            result['length'] = float(tokens[pos])
            pos += 1
        return result
    result = node()
    if tokens[pos:] not in [[], [';']]:
        raise ValueError('Trailing Newick data')
    return result


def terminals(tree):
    if not tree['children']:
        yield tree['label']
    for child in tree['children']:
        yield from terminals(child)


def native_groups(result, run_id):
    compressed = sorted((result / "Orthologs").glob("*.tsv.gz"))
    paths = compressed or sorted((result / "Orthologs").glob("Orthologs_*/*__v__*.tsv"))
    if not paths:
        raise ValueError("No native ortholog outputs")
    for path in paths:
        source = path.name.removesuffix(".tsv.gz") if compressed else path.stem.split("__v__")[0]
        with (gzip.open(path, "rt") if compressed else path.open()) as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            expected = ["Orthogroup", "Species", source, "Orthologs"] if compressed else ["Orthogroup", source, path.stem.split("__v__")[1]]
            if reader.fieldnames != expected:
                raise ValueError("Unexpected ortholog header: " + str(path))
            for number, row in enumerate(reader, 2):
                target = row["Species"] if compressed else expected[2]
                left = [s.strip() for s in row[source].split(",") if s.strip()]
                right = [s.strip() for s in row["Orthologs" if compressed else target].split(",") if s.strip()]
                if not left or not right or len(left) != len(set(left)) or len(right) != len(set(right)):
                    raise ValueError("Empty/duplicated native ortholog member list")
                yield dict(run_id=run_id, group_id=row["Orthogroup"], source_species=source, target_species=target,
                           source_genes=left, target_genes=right, native_file=str(path.relative_to(result)), native_row=number)


def build_index(result, inputs, output):
    """Keep native pair assertions compact; never expand all within-family pairs."""
    result, inputs, output = map(Path, [result, inputs, output])
    db = sqlite3.connect(output)
    db.executescript('''
      create table genes(species text,gene text,sequence_sha256 text,sequence text,group_id text,assigned integer,
        primary key(species,gene));
      create table pairs(group_id text,source text,target text,left_genes text,right_genes text,witness text);
      create table trees(group_id text primary key,newick text,tree_json text);
      create table duplications(group_id text,node text,support real,kind text,left_genes text,right_genes text);
      create table aliases(species text,alias text,gene text,primary key(species,alias,gene));
    ''')
    for path in sorted(inputs.glob('*.fa')):
        for gene, sequence in fasta(path):
            seq = sequence.removesuffix('*')
            db.execute('insert into genes values(?,?,?,?,null,0)',
                       (path.stem, gene, hashlib.sha256(seq.encode()).hexdigest(), seq))
        db.commit()
    for assigned, filename in [(1, 'Orthogroups.tsv'), (0, 'Orthogroups_UnassignedGenes.tsv')]:
        with (result / 'Orthogroups' / filename).open() as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                for sp, genes in row.items():
                    if sp == 'Orthogroup':
                        continue
                    for gene in filter(None, map(str.strip, genes.split(','))):
                        changed = db.execute('update genes set group_id=?,assigned=? where species=? and gene=? and group_id is null',
                                             (row['Orthogroup'], assigned, sp, gene)).rowcount
                        if changed != 1:
                            raise ValueError('Unknown or duplicate membership: ' + sp + ':' + gene)
    for row in native_groups(result, result.parent.parent.parent.name):
        db.execute('insert into pairs values(?,?,?,?,?,?)', (row['group_id'], row['source_species'],
                   row['target_species'], json.dumps(row['source_genes']), json.dumps(row['target_genes']),
                   row['native_file'] + ':' + str(row['native_row'])))
    db.execute('create index gene_group on genes(group_id)')
    for path in sorted((result / 'Resolved_Gene_Trees').glob('*')):
        if not path.is_file():
            continue
        with path.open() as stream:
            for line in stream:
                if not line.strip():
                    continue
                group, newick = line.split(':', 1)
                tree = parse_tree(newick)
                leaves = list(terminals(tree))
                expected = {sp + '_' + gene for sp, gene in db.execute('select species,gene from genes where group_id=?', (group.strip(),))}
                if len(leaves) != len(set(leaves)) or set(leaves) != expected:
                    raise ValueError('Tree/input mismatch: ' + group)
                db.execute('insert into trees values(?,?,?)', (group.strip(), newick.strip(), json.dumps(tree)))
    path = result / 'Gene_Duplication_Events/Duplications.tsv'
    if path.exists():
        with path.open() as stream:
            # Some compact native releases use literal escaped delimiters.
            lines = (line.replace('\\t', '\t') for line in stream)
            for row in csv.DictReader(lines, delimiter='\t'):
                db.execute('insert into duplications values(?,?,?,?,?,?)',
                           (row['Orthogroup'], row['Gene Tree Node'], float(row['Support']), row['Type'],
                            json.dumps(row['Genes 1'].split(', ')), json.dumps(row['Genes 2'].split(', '))))
    if db.execute('select count(*) from genes where group_id is null').fetchone()[0]:
        raise ValueError('Input genes missing from memberships')
    db.executescript('create index pair_group on pairs(group_id); create index dup_group on duplications(group_id); create index alias_lookup on aliases(alias);')
    db.commit()
    count = db.execute('select count(*) from genes').fetchone()[0]
    db.close()
    with output.open("rb") as stream:
        return dict(genes=count, index_sha256=hashlib.file_digest(stream, "sha256").hexdigest())
