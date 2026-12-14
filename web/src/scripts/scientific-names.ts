// Emit the same text runs in HTML and SVG so figure downloads retain their typography.
export const svgNS = 'http://www.w3.org/2000/svg';
const svg = svgNS;
const taxa = /\b(?:A\. thaliana|Arabidopsis(?: thaliana)?|Andropogon gerardii|Cenchrus (?:americanus|purpureus)|Paspalum notatum|Saccharum spontaneum|Setaria (?:italica|viridis)|Sorghum bicolor|Themeda triandra|Zea mays|[ACPSTZ]\. (?:gerardii|americanus|purpureus|notatum|spontaneum|italica|viridis|bicolor|triandra|mays)|Andropogon|Cenchrus|Paspalum|Saccharum|Setaria|Themeda|Zea)\b/g;
const accession = /^(?:AT[1-5MC]G\d+|OG\d+|Zm\d|Zm[-_]|SEVIR[._]|SORBI[._]|Sobic[._]|GRMZM|AC\d|ZemaCp|ZeamMp|[A-Z]{1,4}_?\d{5,}|(?:A0A|[OPQ]\d)[A-Z\d]{3,})/i;

export function scientificText(value: string): string {
 return value.replace(/\bC4\b/g, 'C₄').replace(/\blog2(?=\b|FC\b)/gi, 'log₂')
  .replace(/log₂\s*(?=\(BS\/M\b)/g, 'log₂ ').replace(/PGRL1alpha/gi, 'PGRL1α').replace(/PGRL1beta/gi, 'PGRL1β');
}
export function isGeneSymbol(value: string): boolean {
 return Boolean(value) && !accession.test(value);
}
export type NameContext = {names?: readonly string[], protein?: boolean};

function appendTaxa(parent: Element, value: string) {
 let start = 0;
 for (const match of value.matchAll(taxa)) {
  parent.append(value.slice(start, match.index));
  appendStyled(parent, match[0], true);
  start = match.index! + match[0].length;
 }
 parent.append(value.slice(start));
}
function appendStyled(parent: Element, value: string, italic: boolean) {
 const node = parent.namespaceURI === svg ? document.createElementNS(svg, 'tspan')
  : document.createElement(italic ? 'i' : 'span');
 node.setAttribute('class', italic ? 'scientific-italic' : 'scientific-roman');
 if (parent.namespaceURI === svg) node.setAttribute('font-style', italic ? 'italic' : 'normal');
 node.textContent = value;
 parent.append(node);
}
export function appendScientific(parent: Element, value: string, context: NameContext = {}) {
 const text = scientificText(value);
 if (parent.localName === 'title' || parent.localName === 'option') { parent.append(text); return; }
 const names = [...new Set((context.names || []).map(scientificText).filter(isGeneSymbol))].sort((a,b)=>b.length-a.length);
 if (!names.length) { appendTaxa(parent, text); return; }
 const query = names.map(name=>name.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')).join('|');
 const pattern = new RegExp('(?<![\\p{L}\\p{N}_.])(?:' + query + ')(?![\\p{L}\\p{N}_])', 'gu');
 let start = 0;
 for (const match of text.matchAll(pattern)) {
  appendTaxa(parent, text.slice(start, match.index));
  appendStyled(parent, match[0], !context.protein);
  start = match.index! + match[0].length;
 }
 appendTaxa(parent, text.slice(start));
}
