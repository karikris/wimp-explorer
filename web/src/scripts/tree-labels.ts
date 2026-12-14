// Tree tips use short taxa. The plant selector and row metadata use full names.
const separator = ' · ';
export const anchorSymbol = '⚓︎';

function shortSpecies(name: string) {
  return name.replace(/^([A-Z])[a-z-]+ (?=[a-z])/, '$1. ');
}

function parts(label: string) {
  const [locus, fullName, ...roles] = label.split(separator);
  if (!fullName) return;
  const species = shortSpecies(fullName);
  if (species === fullName) return;
  return {locus, species, anchor: roles.includes('Anchor')};
}

export function italicSpecies<T>(label: string, italic: (name: string) => T, anchorLabel = anchorSymbol) {
  const tip = parts(label);
  return tip ? [tip.locus + separator, italic(tip.species), tip.anchor ? separator + anchorLabel : ''] : [label];
}

export function treeGutter(viewWidth: number) {
  const full = Math.min(405, Math.round(viewWidth * 0.42));
  return {full, compact: Math.min(368, full), rowHeight: full <= 210 ? 28 : 17};
}

type Canvas = Pick<CanvasRenderingContext2D,
  'font' | 'textAlign' | 'save' | 'restore' | 'measureText' | 'fillText' |
  'beginPath' | 'moveTo' | 'lineTo' | 'stroke'>;
type Ellipsize = (measure: (text: string) => number, text: string, room: number) => {text: string, width: number};
type TipPosition = {start: number, right: number, y: number, baseline: number, leader: boolean,
  viewWidth: number, gutterWidth: number, rowHeight: number, fontSize: number};

// The viewer supplies the native branch position, row coordinates and text
// fitter. Dots span 30% of the original full-name, right-aligned leader.
export function drawTipLabel(ctx: Canvas, label: string, pos: TipPosition, ellipsize: Ellipsize) {
  const tip = parts(label);
  if (!tip) return;
  const {start, right, y, baseline} = pos;
  const padding = 2;
  const room = Math.max(0, right - start - padding);
  const referenceRoom = room + Math.max(0, treeGutter(pos.viewWidth).full - pos.gutterWidth);
  const measure = (text: string) => ctx.measureText(text).width;
  const stacked = pos.gutterWidth <= 210 && pos.rowHeight >= 26;

  ctx.save();
  ctx.textAlign = 'left';
  const font = ctx.font;
  const sized = (size: number) => font.replace(/[\d.]+px/, size + 'px');
  ctx.font = sized(Math.min(14, pos.fontSize));
  const natural = ellipsize(measure, label, referenceRoom);
  const leaderLength = pos.leader ? 0.30 * Math.min(room, Math.max(0, referenceRoom - natural.width)) : 0;
  if (leaderLength > 0) {
    ctx.beginPath();
    ctx.moveTo(start, y);
    ctx.lineTo(start + leaderLength, y);
    ctx.stroke();
  }

  const left = start + leaderLength + padding;
  const available = Math.max(0, right - left);
  const roman = sized(stacked ? 11 : Math.max(6, pos.fontSize - 1));
  ctx.font = roman;
  const marker = tip.anchor ? ' ' + anchorSymbol : '';
  const markerWidth = measure(marker);
  const space = Math.max(0, available - markerWidth);
  ctx.font = 'italic ' + roman;
  const taxon = ellipsize(measure, tip.species, stacked ? available : space);
  ctx.font = roman;
  let width: number;
  if (stacked) {
    // Narrow screens get two lines within a single leaf row.
    const locus = ellipsize(measure, tip.locus, space);
    ctx.fillText(locus.text + marker, left, y - 1);
    ctx.font = 'italic ' + roman;
    ctx.fillText(taxon.text, left, y + 11);
    width = Math.max(locus.width + markerWidth, taxon.width);
  } else {
    const locusRoom = Math.max(0, space - taxon.width - measure(separator));
    const locus = ellipsize(measure, tip.locus, locusRoom);
    const prefix = locus.text ? locus.text + separator : '';
    const prefixWidth = measure(prefix);
    width = prefixWidth + taxon.width + markerWidth;
    if (prefix) ctx.fillText(prefix, left, baseline);
    ctx.font = 'italic ' + roman;
    ctx.fillText(taxon.text, left + prefixWidth, baseline);
    if (marker) {
      ctx.font = roman;
      ctx.fillText(marker, left + prefixWidth + taxon.width, baseline);
    }
  }
  ctx.restore();
  return {left, width};
}
