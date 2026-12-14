import {defineConfig} from 'astro/config';
import {fileURLToPath} from 'node:url';

// JBrowseMSA 11.2 colour layers address ungapped residues. WIMP also colours
// gaps and insertions. Supply its tiled painter with a column-aware colour
// function and invalidate the raster cache whenever the anchor changes.
const colourModule = fileURLToPath(new URL('./src/scripts/alignment-data.ts', import.meta.url));
const overviewModule = fileURLToPath(new URL('./src/scripts/alignment-overview.ts', import.meta.url));
const alignmentCanvas = {
  name: 'wimp-msa-canvas',
  enforce: 'pre',
  transform(source, id) {
    if (id.endsWith('/react-msaview/dist/components/minimap/minimapLayout.js')) {
      // The native canvas, drag target and viewport indicator share this height.
      const height = 'export const MINIMAP_BAR_HEIGHT = 12;';
      const thumb = 'Math.min(msaCanvasWidth, Math.max(msaCanvasWidth * unit, 20))';
      if (!source.includes(height) || !source.includes(thumb)) this.error('Check the JBrowseMSA minimap dimensions');
      return source.replace(height, 'export const MINIMAP_BAR_HEIGHT = 40;')
        .replace(thumb, 'Math.max(0, Math.min(msaCanvasWidth - s, Math.max(msaCanvasWidth * unit, 20)))');
    }
    if (id.endsWith('/react-msaview/dist/components/MSAView.js')) {
      const scrollOnly = 'showHorizontalScrollbar ? React.createElement(Minimap,';
      if (!source.includes(scrollOnly)) this.error('Check the JBrowseMSA overview mount');
      return source.replace(scrollOnly, 'model.numColumns > 0 ? React.createElement(Minimap,');
    }
    if (id.endsWith('/react-msaview/dist/model.js')) {
      const scrollOnly = 'self.showHorizontalScrollbar ? self.minimapHeight : 0';
      if (!source.includes(scrollOnly)) this.error('Check the JBrowseMSA overview height');
      return source.replace(scrollOnly, 'self.numColumns > 0 ? self.minimapHeight : 0');
    }
    if (id.endsWith('/react-msaview/dist/exportLayout.js')) {
      const scrollOnly = /!!opts\.includeMinimap &&\s*showHorizontalScrollbar;/;
      if (!scrollOnly.test(source)) this.error('Check the JBrowseMSA viewport export');
      return source.replace(scrollOnly, '!!opts.includeMinimap && model.numColumns > 0;');
    }
    if (id.endsWith('/react-msaview/dist/components/minimap/Minimap.js')) {
      const smoothing = 'ctx.imageSmoothingEnabled = true;';
      const canvas = 'React.createElement("canvas", { ref: ref,';
      if (!source.includes(smoothing) || !source.includes(canvas)) this.error('Check the JBrowseMSA overview drawing');
      return `import { overviewControls } from ${JSON.stringify(overviewModule)};\n` +
        source.replace(smoothing, 'ctx.imageSmoothingEnabled = barWidth < thumbnail.width;')
          .replace(canvas, 'React.createElement("canvas", { ...overviewControls(model), ref: ref,');
    }
    if (id.endsWith('/react-msaview/dist/components/msa/msaRaster.js')) {
      // Average every residue into the native cached overview, including proteins between screen pixels.
      const thumbnail = source.indexOf('export function msaThumbnail(');
      const body = source.slice(thumbnail);
      const spec = 'spec: cache.spec,';
      const sampling = /\bcolStep,\s*rowStep,\s*out,/;
      if (thumbnail < 0 || !body.includes(spec) || !sampling.test(body)) this.error('Check the JBrowseMSA overview raster');
      return `import { overviewColours } from ${JSON.stringify(colourModule)};\n` + source.slice(0, thumbnail)
        + body.replace(spec, 'spec: { ...cache.spec, colorAt: tileColorFn(model, overviewColours) },')
          .replace(sampling, 'colSpan: colStep, rowSpan: rowStep, out,');
    }
    if (id.endsWith('/react-msaview/dist/components/dialogs/ExportSVGDialog.js')) {
      const props = 'model, onClose,';
      const actions = 'React.createElement(DialogActions, null,';
      const exportCall = /model\s*\.exportSVG\(\{/;
      if (!source.includes(props) || !source.includes(actions) || !exportCall.test(source)) this.error('Check the JBrowseMSA SVG export actions');
      return source.replace(exportCall, 'downloadAlignment({')
        .replace(props, 'model, onClose, downloadTree, downloadAlignment = opts => model.exportSVG(opts),')
        .replace(actions, actions +
        "downloadTree ? React.createElement(Button, {disabled: exporting, onClick: () => { downloadTree(); onClose(); }}, 'Download tree SVG') : null,");
    }
    if (!id.endsWith('/react-msaview/dist/components/msa/tileColor.js')) return;
    const input = 'export function tileColorFn(model) {';
    const table = 'export function tileColorTable(model) {';
    if (!source.includes(input) || !source.includes(table)) this.error('Check the JBrowseMSA tile colour adapter');
    return `import { anchorTint, colours, residueClass } from ${JSON.stringify(colourModule)};
      function anchorSequence(model) {
        const row = model.highlights.find(h => h.color === anchorTint)?.rows?.[0];
        return row && (model.columns.get(row) ?? model.rowDataOf(row)?.reference);
      }
    ` + source.replace(input, `export function tileColorFn(model, palette = colours) {
      const sequence = anchorSequence(model);
      if (sequence) return (col, letter) => palette[residueClass(letter, sequence[col])];
    `).replace(table, table + `
      const sequence = anchorSequence(model);
      if (sequence) return sequence;
    `);
  },
};
// JBrowseMSA accepts one plain-text label per tip. Use WIMP's formatter
// at its drawing boundary so scrolling, native branch positions and picking
// still use the viewer's layout.
const labelModule = fileURLToPath(new URL('./src/scripts/tree-labels.ts', import.meta.url));
const compactTreeLabels = {
  name: 'wimp-msa-tree-labels',
  enforce: 'pre',
  transform(source, id) {
    if (id.endsWith('/react-msaview/dist/model.js')) {
      // Newick and the tree overview ordinarily use the unfiltered input.
      // Apply the same locus filter as the drawn tree, including collapsed tips.
      const root = 'buildTreeRoot(this.tree, {';
      if (source.split(root).length !== 3) this.error('Check the JBrowseMSA tree export and overview');
      return source.replaceAll(root, 'buildTreeRoot(this.arrangedTree, {');
    }
    if (id.endsWith('/react-msaview/dist/renderToSvg.js')) {
      // The logo and ruler use the same unlabelled gutters in the figure and on screen.
      const trackLabel = 'return size < 5 ? null :';
      if (!source.includes(trackLabel)) this.error('Check the JBrowseMSA figure track labels');
      return source.replace(trackLabel, "return id === 'sequence-logo' || id === 'position-ruler' || size < 5 ? null :");
    }
    const treeCanvas = '/react-msaview/dist/components/tree/renderTreeCanvas.js';
    if (id.endsWith(treeCanvas)) {
      const marker = 'ctx.fillStyle = tipLabelColors?.get(name) ?? theme.palette.text.primary;';
      if (!source.includes(marker)) this.error('Check the JBrowseMSA tree label adapter');
      return `import { drawTipLabel } from ${JSON.stringify(labelModule)};\n` +
        source.replace(marker, marker + `
          const bounds = drawTipLabel(ctx, displayName, {
            start: treeDrawn ? xp + radius + 2 : 0, right: treeAreaWidthMinusMargin - 2,
            y, baseline: yp, leader: treeDrawn && labelsAlignRight,
            viewWidth: model.width, gutterWidth: model.effectiveTreeAreaWidth,
            rowHeight: model.rowHeight, fontSize,
          }, ellipsize);
          if (bounds) {
            clickMap?.insert({
              minX: marginLeft + bounds.left, maxX: marginLeft + bounds.left + boxWidth(bounds.width),
              minY: y - model.rowHeight / 2, maxY: y + model.rowHeight / 2, name, id, label: displayName,
            });
            continue;
          }`);
    }
    // Display the same label on hover, on tap, and in the node's details.
    const richText = value => `italicSpecies(${value}, s => React.createElement('i', {key: 'species'}, s))`;
    let field, replacement;
    if (id.endsWith('/react-msaview/dist/components/tree/TreeCanvasBlock.js')) {
      field = 'anchor.value.label ?? anchor.value.name';
      replacement = richText(field);
    } else if (id.endsWith('/react-msaview/dist/components/tree/TreeMenu.js')) {
      field = 'disabled: true }, name)';
      replacement = `disabled: true }, ${richText('leaf ? model.rowLabelOf(name) : name')})`;
    } else if (id.endsWith('/react-msaview/dist/components/MetadataTable.js')) {
      field = 'String(value)';
      replacement = richText(field);
    } else return;
    if (!source.includes(field)) this.error('Check the JBrowseMSA tip text adapter');
    return `import { italicSpecies } from ${JSON.stringify(labelModule)};\n` + source.replace(field, replacement);
  },
};
export default defineConfig({
  site: 'https://wimp.plantenergy.com.au', output: 'static',
  vite: {
    resolve: {alias: {
      '@wimp/viewer-navigator': fileURLToPath(new URL('./node_modules/react-msaview/dist/components/dialogs/goTo.js', import.meta.url)),
      '@wimp/viewer-export': fileURLToPath(new URL('./node_modules/react-msaview/dist/components/dialogs/ExportSVGDialog.js', import.meta.url)),
    }},
    plugins: [alignmentCanvas, compactTreeLabels],
    optimizeDeps: {exclude: ['react-msaview']},
    server: {proxy: {'/api': 'http://127.0.0.1:8000', '/readyz': 'http://127.0.0.1:8000'}},
  },
});
