// Keep React, the viewer and its reactive model behind the Homologs import.
import {mount, type MsaViewModel, type MSAViewerProps} from 'react-msaview';
import {autorun, compareStructural, reaction, transaction} from 'mobx';
import {treeGutter} from './tree-labels';
export {mountAlignmentTools} from './alignment-tools';

type RowRange = {first: number, last: number, total: number, atTop: boolean, atBottom: boolean};

// Update the existing model together so its tree, residue statistics and
// overview all use the same rows while preserving zoom, rotation and scroll.
export function updateAlignmentRows(model: MsaViewModel,
  props: Required<Pick<MSAViewerProps, 'rowData' | 'highlights'>> & Pick<MSAViewerProps, 'rowTransform'>) {
  transaction(() => {
    model.setRowData(props.rowData);
    model.setRowTransform(props.rowTransform);
    model.setHighlights(props.highlights);
  });
}

export function alignmentDimensions(width: number) {
  const {compact, rowHeight} = treeGutter(width);
  return {treeAreaWidth: compact, rowHeight, colWidth: Math.max(12, rowHeight / 2 + 2), height: Math.round(width * 9 / 16)};
}

function fitRows(model: MsaViewModel) {
  if (!model.viewInitialized || !model.numColumns) return;
  const top = model.headerHeight + model.topBandHeight;
  // Leave room for a protein on narrow screens, even with optional tracks.
  let excess = top + model.totalTrackAreaHeight + Math.min(model.totalHeight, model.rowHeight) - model.height;
  if (excess > 0) {
    for (const {model: track} of model.turnedOnTracks) {
      if (!track.heightKey) continue;
      const reduction = Math.min(excess, Math.max(0, track.height - 10));
      if (reduction > 0) model.setTrackHeight(track.heightKey, track.height - reduction);
      excess -= reduction;
      if (excess <= 0) break;
    }
  }
  const height = Math.min(model.height, Math.ceil(top + model.totalTrackAreaHeight + model.totalHeight));
  if (model.availableHeight !== height) model.setAvailableHeight(height);
  if (model.scrollY < model.maxScrollY) model.setScrollY(model.maxScrollY);
  if (model.scrollX < model.maxScrollX) model.setScrollX(model.maxScrollX);
}

function visibleRows(model: MsaViewModel): RowRange | null {
  if (!model.viewInitialized || !model.showVerticalScrollbar) return null;
  const offset = -model.scrollY, total = model.leaves.length;
  return {
    first: Math.floor(offset / model.rowHeight) + 1, last: Math.min(total, Math.ceil((offset + model.msaAreaHeight) / model.rowHeight)),
    total, atTop: offset <= 0.5, atBottom: model.scrollY <= model.maxScrollY + 0.5,
  };
}

export function mountAlignment(host: HTMLElement, props: MSAViewerProps, pickAnchor: (key: string) => void,
  initialColumn: number, showRows: (range: RowRange | null) => void) {
  let disconnect: (() => void) | undefined;
  const viewer = mount(host, {...props, onModel(model) {
    props.onModel?.(model);
    // The native tree-tip menu also offers a reference row. Route that choice
    // through WIMP's anchor control so matching letters stay visible.
    disconnect?.();
    const anchor = reaction(() => model.relativeTo, key => {
      if (key) {
        pickAnchor(key);
        model.drawRelativeTo(undefined);
      }
    });
    // Recompute the opening range on resize until the reader pans or zooms.
    let opening: {scrollX: number, colWidth: number} | undefined;
    const width = reaction(() => model.viewInitialized && model.numColumns ? model.width : 0, (current, previous) => {
      if (current <= 0) return;
      const next = alignmentDimensions(current), prior = previous ? alignmentDimensions(previous) : undefined;
      const atOpening = !prior || (opening !== undefined && opening.scrollX === model.scrollX && opening.colWidth === model.colWidth);
      const col = atOpening ? initialColumn - 1 : -model.scrollX / model.colWidth;
      const row = -model.scrollY / model.rowHeight;
      model.setHeight(next.height);
      model.setTreeAreaWidth(next.treeAreaWidth);
      if (!prior || model.rowHeight === prior.rowHeight) model.setRowHeight(next.rowHeight);
      if (atOpening || model.colWidth === prior?.colWidth) model.setColWidth(next.colWidth);
      model.setTrackHeight('logo', Math.min(128, Math.round(current / 6)));
      model.setTrackHeight('bar', 40);
      fitRows(model);
      if (atOpening && model.totalWidth < model.msaCanvasWidth) model.fitHorizontally();
      // Native scrolling fills the window with earlier columns at the right edge.
      model.setScrollX(-col * model.colWidth);
      model.setScrollY(-row * model.rowHeight);
      opening = atOpening ? {scrollX:model.scrollX, colWidth:model.colWidth} : undefined;
    }, {fireImmediately:true});
    const size = autorun(() => fitRows(model));
    const rows = reaction(() => visibleRows(model), showRows, {equals:compareStructural, fireImmediately:true});
    disconnect = () => { anchor(); width(); size(); rows(); };
  }});
  return {update: viewer.update, destroy() { disconnect?.(); viewer.destroy(); }};
}
