export const SMALL_PROBABILITY_CUTOFF = 0.001;
export function smallProbability(value:number):boolean { return value>0 && value<SMALL_PROBABILITY_CUTOFF; }

// Retain three significant figures while preserving both any study threshold and the < 0.001 notation boundary.
export function scientificProbability(value: number, cutoff?: number): string {
 if (!Number.isFinite(value) || value < 0 || value > 1) return '';
 if (value === 0) return '0';
 const boundaries = cutoff === undefined ? [SMALL_PROBABILITY_CUTOFF] : [cutoff, SMALL_PROBABILITY_CUTOFF];
 const crosses = (formatted: string) => {
  const rounded = Number(formatted);
  return boundaries.some(boundary => Math.sign(value - boundary) !== Math.sign(rounded - boundary));
 };
 let digits = 2;
 let text = value.toExponential(digits);
 while (crosses(text) && digits < 16) text = value.toExponential(++digits);
 const [mantissa, exponent] = text.split('e');
 const superscript = String(Number(exponent)).replace(/[-0-9]/g, c => '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]);
 return mantissa + ' × 10' + superscript;
}
