import {test,expect} from '@playwright/test';
import fixtures from './fixtures/dataset-t-scipy.json' with {type:'json'};
import {tProbability,oneSampleT,decemberDatasetMeans,datasetTests,probabilityText} from '../src/scripts/dataset-statistics';
import curated from '../../tests/fixtures/december-contributors.json' with {type:'json'};
import {testResult} from '../src/scripts/evidence-display';

test('two-sided t probabilities agree with the independent SciPy fixtures', {tag: '@both'},()=>{
  for(const {t,df,p} of fixtures.t_two_sided)expect(Math.abs(tProbability(t,df)/p-1)).toBeLessThan(1e-8);
  for(const sample of Object.values(fixtures.one_sample)){
    const result=oneSampleT(sample.values);
    expect(result.df).toBe(sample.df);
    if(sample.p===null){expect(result.p).toBeNull();continue;}
    expect(result.t).toBeCloseTo(sample.t!,12);
    expect(Math.abs(result.p!/sample.p-1)).toBeLessThan(1e-8);
  }
  for(const xs of [[],[1],[0,0],[0.1,0.1,0.1]])expect(oneSampleT(xs).p).toBeNull();
  expect(oneSampleT([-1,1]).p).toBe(1);
  expect(probabilityText(0.04999)).toBe('0.04999');
  expect(probabilityText(0.05001)).toBe('0.05001');
  expect(probabilityText(0)).toBe('< 0.001');
  expect(probabilityText(0.0000033,true)).toBe('3.30 × 10⁻⁶');
});

test('RNA-seq and single-cell RNA-seq have independent tests and retain each dataset once in all data', {tag: '@both'},()=>{
  const sources=[{observation:'one',loci:['locus-a'],q:0},{observation:'two',loci:['locus-b'],q:null}];
  const value=(dataset:string,type:string,x:number)=>({dataset,type,value:x,sources});
  const summary=datasetTests([value('a','rna_seq',1),value('b','rna_seq',3),
    value('c','single_cell_rna',-10),value('d','single_cell_rna',10),value('e','ribo_seq',2)]);
  const assays=Object.fromEntries(summary.assays.map(({type,test})=>[type,test]));
  expect(summary.all).toMatchObject({n:5,mean:1.2});
  expect(assays.rna_seq).toMatchObject({n:2,mean:2,t:2,df:1});
  expect(assays.rna_seq.p).toBeCloseTo(0.2951672353008665,12);
  expect(assays.single_cell_rna).toMatchObject({n:2,mean:0,p:1});
  expect(assays.protein).toMatchObject({n:0,mean:null,p:null});
  expect(assays.ribo_seq).toMatchObject({dataset:'e',mean:2,n:1,p:null,sources});
});

test('Majeran contributor selection preserves other loci, shared observations and the abundance fallback', {tag:'@both'},()=>{
  const row=(oid:string)=>({
    dataset_id:'majeran08',dataset_type:'protein',observation_id:oid,species:'Zm',q:null,
    m:null,bs:null,status:'observed',effect_semantics:'direct',summary_eligible:true,
    ...curated.rows[oid as keyof typeof curated.rows],
  });
  for(const sample of curated.cases){
    const expected=[...sample.expected].sort();
    for(const ids of [sample.rows,[...sample.rows].reverse()]){
      const datasets=decemberDatasetMeans(ids.map(row),()=>'Zm');
      expect(datasets.flatMap(d=>d.sources.map(source=>source.observation)).sort()).toEqual(expected);
      expect(datasets).toHaveLength(expected.length?1:0);
      if(expected.length)expect(datasets[0].value).toBeCloseTo(expected.reduce((s,id)=>s+row(id).effect,0)/expected.length,12);
    }
  }
});

test('source p formatting retains threshold distinctions, zero, missing values and original statistic types', {tag:'@both'},()=>{
  const source={dataset_id:'calace',feature_id:'test'};
  const display=(p:number|null)=>testResult({...source,p},true);
  expect(display(4.49318217041581e-10)).toContain('Perseus p = 4.49 × 10⁻¹⁰');
  expect(display(0.05)).toContain('0.05');
  expect(display(0.049999)).toContain('0.049999');
  expect(display(0.050001)).toContain('0.050001');
  expect(display(0)).toContain('Perseus p = 0 ·');
  for(const value of [null,NaN,Infinity,-1,1.01])expect(display(value)).toContain('result not reported');
  expect(testResult({...source,dataset_id:'borba_10h',q:1.01402484726416e-22},true)).toContain('DESeq2 adjusted p = 1.01 × 10⁻²²');
  expect(testResult({...source,dataset_id:'borba_10h',q:null},true)).toContain('result not reported');
  for(const dataset_id of ['doring','john','nix2026_ribaq_hl']){
    const q={...source,dataset_id,q:0.004};
    expect(testResult(q,true)).toContain('0.00400');
  }
});

test('John FDR and statistics cutoffs retain precision in scientific notation', {tag:'@both'},()=>{
 for(const [q,expected] of [[7.45e-116,'7.45 × 10⁻¹¹⁶'],[8.48e-90,'8.48 × 10⁻⁹⁰']] as const){
  for(const detail of [true,false]){
   const text=testResult({dataset_id:'john',feature_id:'locus',q},detail);
   expect(text).toContain('edgeR FDR = '+expected);
   expect(text).not.toMatch(/0{10}/);
  }
 }
 expect(probabilityText(0.0009996,true)).toBe('9.996 × 10⁻⁴');
 expect(testResult({dataset_id:'john',feature_id:'locus',q:0.0009996},true)).toContain('edgeR FDR = 9.996 × 10⁻⁴');
 expect(probabilityText(0.8,true)).toBe('0.80');
 expect(probabilityText(1,true)).toBe('1.00');
 for(const value of [NaN,Infinity,-1,1.1])expect(probabilityText(value,true)).toBe('—');
});
