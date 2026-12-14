import type {ExportSvgOptions, MsaViewModel} from 'react-msaview';
import {fasta, type Protein} from './alignment-data';
import {download, treeRows, treeSvg} from './alignment-export';
import {goTo,ExportSvgDialog} from './viewer-dialogs';

export function mountAlignmentTools(host: HTMLElement, model: MsaViewModel, rows: Protein[], group: string,
  hasTree: boolean, showConservation: boolean, setConservation: (show: boolean) => void) {
  const template = document.querySelector<HTMLTemplateElement>('#alignment-tools')!;
  host.replaceChildren(template.content.cloneNode(true));
  const find = host.querySelector<HTMLButtonElement>('[data-tool="find"]')!;
  const form = host.querySelector('form')!;
  const input = form.querySelector('input')!;
  const options = form.querySelector('datalist')!;
  const message = form.querySelector('small')!;
  const conservation = host.querySelector<HTMLButtonElement>('[data-tool="conservation"]')!;
  const newick = host.querySelector<HTMLButtonElement>('[data-tool="newick"]')!;

  // A locus shared by two species needs its qualified FASTA identifier.
  const counts = new Map<string, number>();
  for (const row of rows) {
    const id = row.gene.toLowerCase();
    counts.set(id, (counts.get(id) ?? 0) + 1);
  }
  function matches(term: string) {
    const query = term.toLowerCase();
    const visible = model.rowNamesSet;
    return rows.filter(row => visible.has(row.key) && row.key.toLowerCase().includes(query));
  }
  function suggest() {
    const term = input.value.trim();
    const choices = term && !/^[\d,]+$/.test(term) ? matches(term).slice(0, 50) : [];
    options.replaceChildren(...choices.map(row => new Option(counts.get(row.gene.toLowerCase()) === 1 ? row.gene : row.key)));
    message.hidden = true;
  }
  function toggleFind(open: boolean) {
    form.hidden = !open;
    find.setAttribute('aria-expanded', String(open));
    message.hidden = true;
    if (open) { input.focus(); input.select(); }
    else find.focus({preventScroll:true});
  }
  find.onclick = () => toggleFind(form.hasAttribute('hidden'));
  form.onkeydown = e => {
    if (e.key === 'Escape') { e.preventDefault(); toggleFind(false); }
  };
  input.oninput = suggest;
  form.onsubmit = event => {
    event.preventDefault();
    const term = input.value.trim();
    if (goTo(model, term)) { toggleFind(false); return; }
    const [, locus, position] = /^(.+?)(:[\d,]+)?$/.exec(term) ?? [];
    const hits = locus && !/^[\d,]+$/.test(locus) ? matches(locus) : [];
    const id = locus?.toLowerCase();
    const exact = hits.filter(row => row.gene.toLowerCase() === id || row.key.toLowerCase() === id);
    const candidates = exact.length ? exact : hits;
    if (candidates.length === 1 && goTo(model, candidates[0].key + (position ?? ''))) { toggleFind(false); return; }
    message.textContent = candidates.length > 1 ? 'Choose a matching locus from the suggestions.' : 'No visible locus or column matches.';
    message.hidden = false;
  };
  conservation.setAttribute('aria-pressed', String(showConservation));
  conservation.onclick = () => {
    const show = conservation.getAttribute('aria-pressed') !== 'true';
    conservation.setAttribute('aria-pressed', String(show));
    model.setTracksShown(['conservation'], show);
    setConservation(show);
  };
  host.querySelector<HTMLButtonElement>('[data-tool="svg"]')!.onclick = () => {
    const downloadTree = hasTree ? () => download(treeSvg(model), 'image/svg+xml', group + '.tree.svg') : undefined;
    const downloadAlignment = async (options: ExportSvgOptions) => {
      const {renderToSvg} = await import('react-msaview');
      download(await renderToSvg(model, options), 'image/svg+xml', group + '.alignment.svg');
    };
    model.queueDialog(onClose => [ExportSvgDialog, {model, onClose, downloadTree, downloadAlignment}]);
  };
  newick.hidden = !hasTree;
  newick.onclick = () => download(model.treeNewick, 'text/plain', group + '.nwk');
  host.querySelector<HTMLButtonElement>('[data-tool="fasta"]')!.onclick = () => {
    download(fasta(treeRows(model, rows)), 'text/plain', group + '.aligned.fasta');
  };
}
