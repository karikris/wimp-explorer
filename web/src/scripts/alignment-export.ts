import type {MsaViewModel} from 'react-msaview';
import type {Protein} from './alignment-data';
import {downloadBlob, svg as svgNode, SVG_FONT} from './svg-kit';
import {italicSpecies} from './tree-labels';

export function download(text: string, mime: string, filename: string) {
  downloadBlob(new Blob([text], {type: mime}), filename);
}

// Native tree gestures can rotate or focus a clade. Expand collapsed tips for
// the FASTA so a drawn triangle still exports each locus it represents.
export function treeRows(model: MsaViewModel, rows: Protein[]) {
  const keyed = new Map(rows.map(r => [r.key, r]));
  const ordered: Protein[] = [];
  function collect(node: MsaViewModel['tree']) {
    const row = keyed.get(node.name);
    if (row) ordered.push(row);
    else node.children?.forEach(collect);
  }
  model.leaves.forEach(leaf => collect(leaf.data));
  return ordered;
}

export function treeSvg(model: MsaViewModel) {
  const root = svgNode('svg', {
    viewBox: '0 0 1220 ' + (model.leaves.length * 20 + 30),
    'font-family': SVG_FONT,
    'font-size': 13,
  });
  function draw(node: MsaViewModel['treeLayout']['root'], parentX: number, parentY: number) {
    const x = 12 + (model.rootToTipLength ? 600 * node.branchLength / model.rootToTipLength : 600 * node.depthFraction);
    const y = 15 + node.row * 20;
    root.append(svgNode('path', {d: 'M' + parentX + ' ' + parentY + 'V' + y + 'H' + x, stroke: '#52685a', fill: 'none'}));
    if (node.children?.length) node.children.forEach(child => draw(child, x, y));
    else {
      const label = model.rowLabelOf(node.data.name);
      const name = svgNode('text', {x: x + 6, y: y + 4, 'aria-label': italicSpecies(label, species => species, 'Anchor').join('')});
      name.append(...italicSpecies(label, species => {
        const taxon = svgNode('tspan', {'font-style': 'italic'});
        taxon.textContent = species;
        return taxon;
      }));
      root.append(name);
    }
  }
  draw(model.treeLayout.root, 12, 15 + model.treeLayout.root.row * 20);
  return new XMLSerializer().serializeToString(root);
}
