import metadata from '../../../config/evidence-metadata.json' with {type:'json'};
import {scientificProbability,smallProbability} from './probability-format';
import {studyFeature, type FeatureIdentity, type LocusLabel} from './gene-labels';

type StudyDisplay = {markerTestsOnly?:boolean; test?:string; uncertainty?:string; groupPrefix?:string};
const studyDisplay: Readonly<Record<string,StudyDisplay | undefined>> = metadata.studyDisplay;

type Numeric = number | null | undefined;
const minus = (text: string) => text.replace(/^-/, '−');

export const EFFECT_LABEL = 'log₂ (BS/M)';

export function heatmapColour(effect: number): string {
 const lightness = 95 - Math.min(1, Math.abs(effect) / 8) * 25;
 return effect === 0 ? '#f2f2f2' : `hsl(${effect > 0 ? 205 : 0},60%,${lightness}%)`;
}

export {scientificText} from './scientific-names';

const assayHeadings: Record<string, string> = {
 rna_seq: 'RNA-seq',
 single_cell_rna: 'Single-cell RNA-seq',
 protein: 'Proteomics',
 ribo_seq: 'Ribo-seq',
 single_cell_markers: 'Single-cell markers · cluster versus other cells',
};

export function assayHeading(type?: string): string | undefined {
 return type ? assayHeadings[type] : undefined;
}

// Keep small nonzero values readable without exponential notation.
const threeFigures = new Intl.NumberFormat('en-AU', {
 notation: 'standard', useGrouping: false, minimumSignificantDigits: 3, maximumSignificantDigits: 3,
});
const plainNumber = new Intl.NumberFormat('en-AU', {
 notation: 'standard', useGrouping: false, maximumSignificantDigits: 21,
});
const compactFigures = new Intl.NumberFormat('en-AU', {
 notation: 'standard', useGrouping: false, maximumSignificantDigits: 3,
});
function scaledText(value: number): string | undefined {
 const magnitude = Math.abs(value);
 if (magnitude < 10_000) return undefined;
 // Promote a rounded 1000k to 1m.
 const millions = magnitude >= 999500;
 return minus(compactFigures.format(value / (millions ? 1e6 : 1e3))) + (millions ? 'm' : 'k');
}
export const decimalText = (value: number) => scaledText(value) ?? minus(plainNumber.format(value));

export function effectText(value: Numeric): string {
 if (value == null || !Number.isFinite(value)) return 'Unavailable';
 const scaled = scaledText(value);
 if (scaled) return scaled;
 const text = value.toFixed(2);
 return text === '-0.00' ? '0.00' : minus(text);
}

export function abundanceText(value: Numeric): string {
 if (value == null || !Number.isFinite(value)) return 'Unavailable';
 const scaled = scaledText(value);
 if (scaled) return scaled;
 if (Math.abs(value) >= 1000) {
  const rounded = Number(value.toFixed(0));
  return decimalText(Math.abs(rounded) < 10_000 ? rounded : value);
 }
 return minus(threeFigures.format(value || 0));
}

export function unitText(unit = ''): string {
 const labels: Record<string, string> = {
  'TPM (rounded Atlas mean)': 'TPM',
  'footprint RPKM': 'Footprint RPKM',
  'spectral counts': 'Spectral counts',
  'nSAF × 1000': 'nSAF × 1,000',
  'normalized abundance': 'Normalised abundance',
  'riBAQ ppm': 'riBAQ (ppm)',
 };
 const base = unit.split(';')[0].trim();
 return labels[base] ?? base;
}

type SourceRecord = FeatureIdentity & {
 dataset_id:string; feature_id:string; annotation_match?:string;
 effect?: Numeric; effect_semantics?: string; significance?: string; p?: Numeric; q?: Numeric;
 m?: Numeric; bs?: Numeric; m_se?: Numeric; bs_se?: Numeric; n_m?: Numeric; n_bs?: Numeric;
 metric?: string; sample_unit?: string; protein_group?: string;
 mapping_review_required?: boolean; source_json?: {n_sig?: number | string; protein_group?: string};
};

function statisticText(value: Numeric, cutoff: number, inclusive = false): string {
 if (value == null || !Number.isFinite(value) || value < 0 || value > 1) return '';
 if (smallProbability(value)) return scientificProbability(value, cutoff);
 if(value===0)return '0';
 const formatted = value > 0 && value < 0.01 ? threeFigures.format(value)
  : Number(value.toPrecision(4)).toLocaleString('en-AU', {minimumFractionDigits: 2, maximumFractionDigits: 6});
 const passes = (n: number) => inclusive ? n <= cutoff : n < cutoff;
 return passes(value) === passes(Number(formatted)) && Math.sign(value-cutoff)===Math.sign(Number(formatted)-cutoff) ? formatted : decimalText(value);
}

export function testResult(point: SourceRecord, scientificP = false): string {
 const id = point.dataset_id;
 const call = point.significance === 'significant' ? 'significant'
  : point.significance === 'not_significant' ? 'not significant' : '';
 const describe = (method: string, value: Numeric, cutoff: number, rule: string, inclusive = false) => {
  const reported = statisticText(value, cutoff, inclusive);
  return reported ? `${method} = ${reported} · ${call || 'test call not reported'} (${rule})`
   : `${method} result not reported (${rule})`;
 };
 const display = studyDisplay[id];
 if (display?.markerTestsOnly && point.effect_semantics !== 'marker') return 'Single-cell re-analysis · cell-level tests not reported (one library)';
 if (display?.test === 'slice_count') {
  const sourceCount = point.source_json?.n_sig;
  const slices = sourceCount == null || sourceCount === '' ? NaN : Number(sourceCount);
  const count = Number.isInteger(slices) && slices >= 0 && slices <= 5 ? `${slices} of 5 slices meet FDR < 0.05` : 'Slice results not reported';
  return `${count}${call ? ' · ' + call : ''} (at least 3 slices must meet the threshold)`;
 }
 if (point.effect_semantics?.includes('TE')) return describe('XTAIL FDR', point.q, 0.001, 'FDR < 0.001 and |log₂ TE| > 1.585');
 const rule=Object.entries(metadata.statistics).find(([key])=>key.endsWith('_')?id.startsWith(key):id===key)?.[1];
 if(rule){
  const value=rule.field==='q'?point.q:point.p;
  if(value==null && 'missing' in rule)return scientificP && 'detail' in rule?rule.detail:rule.missing;
  return describe(rule.method,value,rule.cutoff,rule.rule,'inclusive' in rule && rule.inclusive);
 }
 return call ? call[0].toUpperCase() + call.slice(1) + ' · test rule unavailable'
  : point.significance === 'unavailable' ? 'Test result unavailable' : 'No significance test reported';
}

export function cellValueText(cell: string, value: Numeric, unit: string, uncertainty: Numeric,
 count?: Numeric, countUnit?: string, uncertaintyType = 'SE'): string {
 const units: Record<string, string> = {
  replicate: 'replicates', gradient_slice: 'gradient slices', quantified_biological_plants: 'quantified plants',
  'cells from one library; not biological replicates': 'cells from one library',
 };
 const sampleUnit = units[countUnit ?? ''];
 const sampleSize = count != null && Number.isInteger(count)
  ? ` · n = ${count}${sampleUnit ? ' ' + sampleUnit : ''}` : '';
 if (value == null || !Number.isFinite(value)) return cell + ': abundance not reported' + sampleSize;
 const precision = uncertainty != null && Number.isFinite(uncertainty) && uncertainty >= 0
  ? `± ${abundanceText(uncertainty)} ${uncertaintyType === 'SD' ? 'SD' : 'SE'}`
  : 'SE not reported';
 return `${cell}: ${abundanceText(value)}${unit ? ' ' + unit : ''} (${precision})${sampleSize}`;
}

export function sourceFeatureLine(point:FeatureIdentity,identity:LocusLabel):string{
 const original=studyFeature(point);
 if(!original)return '';
 const groupPrefix=studyDisplay[point.dataset_id ?? '']?.groupPrefix;
 if(original===point.protein_group || original===point.source_json?.protein_group || (groupPrefix && original.startsWith(groupPrefix)))return 'Source protein group: '+original;
 const loci=new Set((point.gene_ids||[]).map(id=>id.toLowerCase()));
 if(identity.lines.includes(original) || original.split(';').every(id=>loci.has(id.trim().toLowerCase())))return '';
 return 'Source feature: '+original;
}

export function observationCard(point: SourceRecord, identity:LocusLabel, dataset: string, abundanceUnit?: string,
 {abundances, scientificP = false}: {abundances?: string[]; scientificP?: boolean} = {}): string[] {
 const uncertainty = studyDisplay[point.dataset_id]?.uncertainty;
 const marker = point.effect_semantics === 'marker';
 const effectLabel = marker ? 'Marker contrast' : point.effect_semantics?.includes('TE')
  ? 'XTAIL log₂(BS/M TE)' : EFFECT_LABEL;
 const unit = unitText(abundanceUnit || point.metric);
 return [
  dataset,
  ...identity.lines,
  point.effect == null ? 'Effect not reported' : `${effectLabel}: ${effectText(point.effect)}`,
  ...(!marker ? abundances ?? [
   cellValueText('Mesophyll (M)', point.m, unit, point.m_se, point.n_m, point.sample_unit),
   cellValueText('Bundle sheath (BS)', point.bs, unit, point.bs_se, point.n_bs, point.sample_unit),
  ] : []),
  ...(uncertainty ? [uncertainty] : []),
  testResult(point, scientificP),
  sourceFeatureLine(point,identity),
  ...(point.annotation_match?[point.annotation_match]:[]),
  point.mapping_review_required ? 'Provisional locus mapping' : '',
 ];
}
