import {renderFilterAccordion} from './filter-controls';
import {appendScientific, isGeneSymbol, scientificText} from './scientific-names';
import type {MountedViewer, MsaViewModel, MSAViewerProps} from 'react-msaview';
import {anchorTint, colours, colourLabels, fasta, firstSharedColumn, visibleAlignment, type Family, type Protein} from './alignment-data';

import {anchorSymbol} from './tree-labels';
import {geneLabel, type PlotGene} from './gene-labels';
import {queryRelationships} from './homolog-relationships';
import {coreSpecies as core} from './selection';
import type {HomologGroup} from './annotation-comparison';
import {comparisonController} from './comparison-controls';

type ViewerLibrary = typeof import('./alignment-viewer');

type Query = {name: string, gene: string, genes: PlotGene[], maizeNames?: ReadonlyMap<string,readonly string[]>, groupId?: string, comparisons?: HomologGroup[]};
const families = new Map<string, Family>();
type GeneSelection = {plants: Set<string>, hidden: Set<string>};
function geneSelection(plants: string[]): GeneSelection {
  return {plants: new Set(plants), hidden: new Set()};
}

function el<K extends keyof HTMLElementTagNameMap>(tag: K, text = '') {
  const node = document.createElement(tag);
  appendScientific(node, text);
  return node;
}
function button(text: string, action: () => void) {
  const node = el('button', text);
  node.type = 'button';
  node.onclick = action;
  return node;
}
function label(text: string, control: HTMLElement) {
  const node = el('label', text);
  control.setAttribute('aria-label', text);
  node.append(control);
  return node;
}
async function fetchFamily(release: string, {gene, groupId}: Query, signal: AbortSignal) {
  const matches = (family: Family) => family.release_id === release && !!family.group_id && (!groupId || family.group_id === groupId)
    && family.rows.some(row => row.gene === gene);
  for (const [key, family] of families) {
    if (matches(family)) {
      families.delete(key);
      families.set(key, family);
      return family;
    }
  }
  const params = new URLSearchParams({release_id: release, gene, plot_labels:'1'});
  if (groupId) params.set('group_id', groupId);
  const response = await fetch('/api/v2/homology/alignment?' + params, {signal});
  if (!response.ok) throw new Error((await response.json().catch(()=>null))?.detail || 'Family unavailable (HTTP '+response.status+')');
  const family: Family = await response.json();
  signal.throwIfAborted();
  if (!matches(family)) throw new Error('Unexpected family or release');
  families.set(release + '/' + family.group_id, family);
  if (families.size > 3) families.delete(families.keys().next().value!);
  return family;
}

export function homologWorkspace(parent: HTMLElement, queries: Query[], release: string) {
  const section = el('section');
  section.className = 'homolog-workspace';
  parent.append(section);
  const plantMenu = document.querySelector<HTMLDetailsElement>('#details-menu')!;
  const plantSummary = plantMenu.querySelector('summary')!;
  const plantChoices = document.getElementById('homolog-options')!;
  const selectionCount = document.getElementById('homolog-selection-count')!;
  comparisonController.reset();
  function closeFilters() {
    comparisonController.reset();
  }
  selectionCount.textContent = '';
  plantChoices.replaceChildren();
  if (!queries.length) {
    plantChoices.append(el('p', 'No resolved locus for this selection.'));
    section.append(el('p', 'No resolved locus for this selection.'));
    return closeFilters;
  }

  const familySelect = el('select'), anchorSelect = el('select');
  queries.forEach((q, i) => {
    const option = new Option(scientificText(q.name), String(i));
    option.style.fontStyle = isGeneSymbol(q.name) ? 'italic' : 'normal';
    familySelect.add(option);
  });
  const toolbar = el('div');
  toolbar.className = 'msa-toolbar';
  const anchorLabel = label('Anchor', anchorSelect);
  const anchorMark = el('span', anchorSymbol);
  anchorMark.setAttribute('aria-hidden', 'true');
  anchorLabel.prepend(anchorMark);
  toolbar.append(label('Query', familySelect), anchorLabel);
  const detailStatus = el('div');
  detailStatus.setAttribute('role', 'status');
  const relationLabels = new Map<string, HTMLElement>();
  let relationships: Map<string, string> | undefined;
  let loadingDetails = false;
  const status = el('p');
  status.className = 'msa-status';
  status.setAttribute('role', 'status');

  const host = el('div'), actions = el('div'), guide = el('div');
  host.className = 'msa-viewer';
  host.id = 'homolog-alignment';
  host.setAttribute('role', 'group');
  host.setAttribute('aria-label', 'Protein alignment with sequence logo and column positions');
  actions.className = 'msa-actions';
  actions.setAttribute('role', 'group');
  actions.setAttribute('aria-label', 'Alignment controls');
  guide.className = 'msa-guide';
  for (const key of Object.keys(colours) as (keyof typeof colours)[]) {
    const item = el('span'), swatch = el('i');
    swatch.style.backgroundColor = colours[key];
    item.append(swatch, colourLabels[key]);
    guide.append(item);
  }
  const unaligned = el('details');
  section.append(toolbar, status, actions, host, guide, unaligned);

  let family: Family | undefined, rows: Protein[] = [], included: Protein[] = [], anchor: Protein | undefined;
  const originalSelection = geneSelection(core);
  const comparisonSelections = new Map<string, GeneSelection>();
  let savedSelection = originalSelection, selection = savedSelection;
  let originalAll = false;
  const expandedPlants = new Set(core);
  let viewer: MountedViewer | undefined, model: MsaViewModel | undefined;
  let library: ViewerLibrary;
  let showConservation = false;
  let controller: AbortController | undefined;
  const anchors = new Map<string, string>();
  const original = () => queries[familySelect.selectedIndex];
  let target = original(), anchorKey = target.gene;
  function applyExpansion() {
    selection = comparisonController.allChecked && family ? geneSelection(family.cohort.map(p => p.species)) : savedSelection;
  }
  function editSelection() {
    if (comparisonController.allChecked) {
      comparisonController.allChecked = false;
      savedSelection.plants = selection.plants;
      savedSelection.hidden = selection.hidden;
      selection = savedSelection;
    }
  }
  function symbolButton(symbol: string, name: string, action: () => void) {
    const control = button(symbol, action);
    control.className = 'msa-symbol';
    control.title = name; control.setAttribute('aria-label', name); control.setAttribute('aria-controls', host.id);
    return control;
  }
  const narrower = symbolButton('−', 'Zoom out', () => model?.setColWidth(Math.max(0.05, model.colWidth / 1.5)));
  const wider = symbolButton('+', 'Zoom in', () => model?.setColWidth(Math.min(80, model.colWidth * 1.5)));
  const fit = button('Fit', () => model?.zoomToRegion({start: 1, end: family!.columns}));
  const tools = el('div'), viewport = el('span');
  tools.className = 'msa-tools';
  viewport.className = 'msa-range';
  const rowNav = el('span'), rowRange = el('span');
  rowNav.className = 'msa-row-nav';
  rowNav.setAttribute('role', 'group'); rowNav.setAttribute('aria-label', 'Alignment row navigation');
  const up = symbolButton('↑', 'Scroll up one gene', () => model?.doScrollY(model.rowHeight));
  const down = symbolButton('↓', 'Scroll down one gene', () => model?.doScrollY(-model.rowHeight));
  rowNav.append(rowRange, up, down);
  actions.append(narrower, wider, fit, tools, viewport, rowNav);
  function clearViewer() {
    tools.replaceChildren(); tools.hidden = rowNav.hidden = true;
    model = undefined;
    viewer?.destroy(); viewer = undefined;
    host.replaceChildren(); viewport.textContent = '';
    anchorSelect.replaceChildren();
    rows = []; included = []; anchor = undefined;
    actions.hidden = host.hidden = guide.hidden = true;
    unaligned.replaceChildren(); unaligned.hidden = true;
    anchorSelect.disabled = true;
  }
  function closePlants() {
    plantMenu.open = false;
    plantSummary.focus({preventScroll:true});
  }
  function menuKeydown(event: KeyboardEvent) {
    if (event.key === 'Escape' && plantMenu.open) {
      event.preventDefault();
      closePlants();
    }
  }
  plantMenu.addEventListener('keydown', menuKeydown);
  function outside(event: PointerEvent) {
    if (plantMenu.open && !plantMenu.contains(event.target as Node)) plantMenu.open = false;
  }
  document.addEventListener('pointerdown', outside);
  function plantCount() {
    if (!family) return;
    const available = family.cohort.filter(plant => family!.rows.some(row => row.species === plant.species));
    const count = available.filter(plant => {
      const members = family!.rows.filter(row => row.species === plant.species);
      return selection.plants.has(plant.species) && (!members.length || members.some(row => !selection.hidden.has(row.key)));
    }).length;
    selectionCount.textContent = count + ' out of ' + available.length + ' Plants selected';
  }
  function relationshipLabel(label: string) {
    return comparisonController.similarChecked && label === 'Query locus' ? 'Comparison reference locus' : label;
  }
  async function loadDetails() {
    const active = controller;
    if (!family || !active || !plantMenu.open || loadingDetails || relationships) return;
    loadingDetails = true;
    detailStatus.textContent = 'Loading relationships…';
    try {
      const result = await queryRelationships(family, target.gene, active.signal);
      if (active.signal.aborted) return;
      relationships = result;
      for (const [key, node] of relationLabels) node.textContent = relationshipLabel(result.get(key)!);
      detailStatus.replaceChildren();
    } catch {
      if (!active.signal.aborted) detailStatus.replaceChildren('Relationship details unavailable. ', button('Retry', loadDetails));
    } finally {
      if (!active.signal.aborted) loadingDetails = false;
    }
  }
  function plantControls() {
    if (!family) return;
    plantCount();
    if (!plantMenu.open) return;
    const current = family;
    const preset = (codes: string[]) => {
      editSelection();
      selection.plants = new Set(codes);
      closePlants(); plantCount(); display();
    };
    const actions = el('div');
    actions.className = 'bulk';
    actions.append(button('Core 3', () => preset(core)),
      button('All ' + current.cohort.filter(plant => current.rows.some(row => row.species === plant.species)).length, () => preset(current.cohort.map(p => p.species))),
      button('Close', closePlants));
    const origin = el('p', (comparisonController.similarChecked ? 'Relationships to comparison locus ' : 'Relationships to ') + target.gene);
    origin.className = 'relationship-origin';
    relationLabels.clear();
    const identities = new Map(target.genes.map(gene => [gene.gene_id, gene]));
    const plants = current.cohort.filter(plant => current.rows.some(row => row.species === plant.species)).sort((a, b) => {
      const aCore = core.includes(a.species), bCore = core.includes(b.species);
      if (aCore !== bCore) return aCore ? -1 : 1;
      return a.name.localeCompare(b.name, 'en');
    });
    const groups = plants.map(plant => {
      const members = current.rows.filter(row => row.species === plant.species);
      const isSelected = (row: Protein) => selection.plants.has(plant.species) && !selection.hidden.has(row.key);
      return {
        key: 'homolog:' + plant.species,
        species: plant.species,
        heading: plant.name,
        unit: 'genes' as const,
        total: members.length,
        selectedCount: () => members.filter(isSelected).length,
        open: expandedPlants.has(plant.species),
        onToggle: (open: boolean) => { if (open) expandedPlants.add(plant.species); else expandedPlants.delete(plant.species); },
        onBulk: (select: boolean, inputs: HTMLInputElement[], updateCount: () => void) => {
          editSelection();
          if (select) {
            selection.plants.add(plant.species);
            for (const row of members) selection.hidden.delete(row.key);
          } else selection.plants.delete(plant.species);
          for (const input of inputs) input.checked = select;
          updateCount(); plantCount(); display();
        },
        items: members.map(row => {
          const relation = el('span');
          relation.id = 'msa-relationship-' + row.key;
          relation.className = 'locus-relationship';
          relation.textContent = relationshipLabel(relationships?.get(row.key) || (row.gene === target.gene ? 'Query locus' : ''));
          relationLabels.set(row.key, relation);
          const identity = {gene_id: row.gene, species: row.species, plot_code: current.plot_codes?.[row.gene], refgen_v5_symbol: current.refgen_v5_symbols?.[row.gene], ...identities.get(row.gene)};
          return {
            checked: isSelected(row),
            label: target.name + ' · ' + geneLabel(identity, target.maizeNames?.get(row.gene)) + ' · ',
            names: {names: [target.name, ...(identity.names || []), ...(target.maizeNames?.get(row.gene) ?? []), identity.refgen_v5_symbol ?? '', identity.plot_code ?? '']},
            value: row.key,
            ariaLabel: 'Include ' + row.gene,
            ariaDescribedBy: relation.id,
            suffix: relation,
            onChange: (checked: boolean, updateCount: () => void) => {
              editSelection();
              if (checked && !selection.plants.has(plant.species)) {
                selection.plants.add(plant.species);
                for (const member of members) selection.hidden.add(member.key);
                selection.hidden.delete(row.key);
                display();
              } else setGeneIncluded(row.key, checked);
              updateCount(); plantCount();
            },
          };
        }),
      };
    });
    renderFilterAccordion(plantChoices, groups, {prepend: [actions, origin, detailStatus]});
    void loadDetails();
  }
  function togglePlants() { if (plantMenu.open) plantControls(); }
  plantMenu.addEventListener('toggle', togglePlants);
  function selectionSummary() {
    included = rows.filter(row => !selection.hidden.has(row.key));
    updateComparisonControls();
    status.textContent = !family!.tree && included.length && family!.alignment_state === 'available'
      ? 'Native tree unavailable.' : '';
  }
  function locusOptions() {
    anchorSelect.replaceChildren(...included.map(row => new Option(row.gene, row.key)));
    const reference = anchor!;
    if (!included.includes(reference)) {
      const reason = selection.plants.has(reference.species) ? 'hidden gene' : 'hidden plant';
      anchorSelect.add(new Option(reference.gene + ' (' + reason + ')', reference.key));
    }
    anchorSelect.value = reference.key;
  }
  function setGeneIncluded(key: string, show: boolean) {
    if (show) selection.hidden.delete(key); else selection.hidden.add(key);
    if (!model || (!show && included.length === 1)) {
      display();
    } else {
      selectionSummary(); locusOptions();
      model.setMouseClickPos(undefined, undefined);
      library.updateAlignmentRows(model, annotation());
    }
  }
  function annotation() {
    const seed = target.gene;
    const names = new Map(family!.cohort.map(p => [p.species, p.name]));
    const highlights: NonNullable<MSAViewerProps['highlights']> = [{rows: [anchor!.key], color: anchorTint}];
    const queryRow = rows.find(r => r.gene === seed);
    if (queryRow && queryRow !== anchor) highlights.push({rows: [queryRow.key], color: 'rgba(51,127,112,0.14)'});
    const rowData: NonNullable<MSAViewerProps['rowData']> = Object.fromEntries(rows.map(r => [r.key, {included:selection.hidden.has(r.key) ? 'no' : 'yes', label:
      [r.gene, names.get(r.species), r === anchor ? 'Anchor' : ''].filter(Boolean).join(' · ')}]));
    if (!included.includes(anchor!)) rowData[anchor!.key] = {...rowData[anchor!.key], reference:anchor!.aligned};
    const rowTransform = included.length < rows.length ? {filter:[{field:'included', oneOf:['yes']}]} : undefined;
    return {highlights, rowData, rowTransform};
  }
  function chooseAnchor(key: string) {
    const next = family?.rows.find(row => row.key === key);
    if (!next) return;
    // Only a hidden reference adds an extra option after the included loci.
    const hiddenReference = anchorSelect.options.item(included.length);
    if (hiddenReference && hiddenReference.value !== key) hiddenReference.remove();
    anchor = next; anchorSelect.value = key; anchors.set(anchorKey, key);
    if (model) library.updateAlignmentRows(model, annotation());
  }
  anchorSelect.onchange = () => chooseAnchor(anchorSelect.value);
  function display() {
    clearViewer();
    if (!family) return;
    const visible = visibleAlignment(family, selection.plants);
    rows = visible.rows;
    selectionSummary();
    if (!rows.length) { status.textContent = 'No loci from the selected plants.'; return; }
    if (!included.length) { status.textContent = 'All genes from the selected plants are hidden.'; return; }
    if (family.alignment_state !== 'available' || !family.columns || rows.some(r => r.aligned == null)) {
      status.textContent = family.alignment_state === 'singleton' ? 'Single protein; no comparative alignment.' : 'Full alignment unavailable.';
      unaligned.append(el('summary', 'Protein sequences'));
      for (const row of included) if (row.sequence) unaligned.append(el('p', row.gene), el('code', row.sequence));
      unaligned.hidden = unaligned.childElementCount === 1;
      return;
    }
    anchor = family.rows.find(r => r.key === anchors.get(anchorKey)) ?? family.rows.find(r => r.gene === target.gene) ?? included[0];
    locusOptions();
    const startColumn = firstSharedColumn(included);
    actions.hidden = host.hidden = guide.hidden = false;
    anchorSelect.disabled = false;
    viewer = library.mountAlignment(host, {
      msa: fasta(rows), tree: visible.tree, drawTree: !!visible.tree, treeOrder: 'input', allowedGappyness: 100,
      ...library.alignmentDimensions(section.clientWidth), hideHeader: true,
      encodings: [{channel: 'rowLabel', field: 'label'}], ...annotation(),
      residueColor: {channel: 'fill', field: 'residue', scale: {scheme: 'clustal'}},
      onViewportChange(range) {
        if (range) {
          tools.hidden = false;
          viewport.textContent = 'Columns ' + range.startColumn + '–' + range.endColumn;
        }
      },
      onModel(current) {
        model = current;
        current.setLabelsAlignRight(true);
        current.setTracksShown(['property-conservation'], false);
        current.setTracksShown(['conservation'], showConservation);
        current.setTracksShown(['sequence-logo', 'position-ruler'], true);
        library.mountAlignmentTools(tools, current, rows, family!.group_id, !!visible.tree, showConservation,
          show => { showConservation = show; });
      },
    }, chooseAnchor, startColumn, range => {
      rowNav.hidden = !range;
      if (range) {
        rowRange.textContent = 'Rows ' + range.first + '–' + range.last + ' of ' + range.total;
        up.disabled = range.atTop; down.disabled = range.atBottom;
      }
    });
  }
  async function openFamily() {
    controller?.abort();
    const active = new AbortController();
    controller = active;
    const query = original();
    const compared = comparisonController.similarChecked ? query.comparisons?.find(item => item.id === comparisonController.groupValue) : undefined;
    if (compared) {
      target = {name: compared.id, gene: compared.gene, groupId: compared.id, genes: []};
      anchorKey = compared.id;
      savedSelection = comparisonSelections.get(compared.id) ?? geneSelection(core);
      comparisonSelections.set(compared.id, savedSelection);
    } else {
      target = query;
      anchorKey = query.gene;
      savedSelection = originalSelection;
    }
    clearViewer(); family = undefined; relationships = undefined; loadingDetails = false;
    delete section.dataset.orthogroup;
    comparisonController.hide();
    relationLabels.clear(); detailStatus.replaceChildren(); plantChoices.replaceChildren();
    selectionCount.textContent = '';
    plantChoices.append(el('p', 'Loading alignment…'));
    status.textContent = 'Loading alignment…';
    try {
      const [loaded, viewerLibrary] = await Promise.all([fetchFamily(release, target, active.signal), import('./alignment-viewer')]);
      if (active.signal.aborted) return;
      family = loaded; library = viewerLibrary;
      applyExpansion();
      plantControls(); display();
      section.dataset.orthogroup = loaded.group_id;
      updateComparisonControls();
    } catch (error) {
      if (active.signal.aborted) return;
      family = undefined;
      comparisonController.hide();
      selectionCount.textContent = '';
      plantChoices.replaceChildren(el('p', 'Alignment unavailable.'));
      clearViewer(); status.textContent = 'Alignment unavailable for ' + (target.groupId || target.gene) + '. ' + (error as Error).message + ' ';
      status.append(button('Retry', openFamily));
    }
  }
  function updateComparisonControls() {
    const groups = original().comparisons ?? [];
    const compared = comparisonController.similarChecked;
    const selectedGroup = comparisonController.groupValue;
    const canExpand = !!family?.rows.some(row => !savedSelection.plants.has(row.species) || savedSelection.hidden.has(row.key));
    comparisonController.bind({
      showAll: canExpand,
      showSimilar: !!family && groups.length > 0,
      allChecked: comparisonController.allChecked,
      similarChecked: compared,
      groups: groups.map(item => ({id: item.id, label: item.id + ' · ' + item.references.join(', ')})),
      selectedGroup,
      onAllChange: () => {
        applyExpansion();
        plantControls(); display();
      },
      onSimilarChange: checked => {
        if (checked) {
          originalAll = comparisonController.allChecked;
          comparisonController.selectFirstGroup();
        }
        else comparisonController.allChecked = originalAll;
        void openFamily();
      },
      onGroupChange: () => { void openFamily(); },
    });
  }
  function openOriginal() {
    const nextAll = comparisonController.similarChecked ? originalAll : comparisonController.allChecked;
    comparisonController.reset();
    const groups = original().comparisons ?? [];
    comparisonController.bind({
      showAll: false, showSimilar: false, allChecked: nextAll, similarChecked: false,
      groups: groups.map(item => ({id: item.id, label: item.id + ' · ' + item.references.join(', ')})),
    });
    comparisonController.allChecked = nextAll;
    void openFamily();
  }
  familySelect.onchange = openOriginal;
  openOriginal();
  return () => {
    closeFilters();
    plantMenu.removeEventListener('toggle', togglePlants);
    plantMenu.removeEventListener('keydown', menuKeydown);
    document.removeEventListener('pointerdown', outside);
    controller?.abort(); clearViewer(); plantChoices.replaceChildren();
  };
}
