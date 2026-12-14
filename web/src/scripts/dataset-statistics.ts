import type {Point} from './plot';
import {scientificProbability,smallProbability} from './probability-format';
import policy from '../../../src/wimp/december-contributors.json' with {type:'json'};

export const contributorPolicyRevision=policy.revision;

// Two-sided Student probability via the regularised incomplete beta function.
const lanczos = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
  -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];

function logGamma(z:number):number {
  const shifted=z-1;
  let series=lanczos[0];
  for(let i=1;i<lanczos.length;i++)series+=lanczos[i]/(shifted+i);
  const t=shifted+7.5;
  return 0.5*Math.log(2*Math.PI)+(shifted+0.5)*Math.log(t)-t+Math.log(series);
}

function betaFraction(a:number,b:number,x:number):number {
  const safe=(v:number)=>Math.abs(v)<1e-300?1e-300:v;
  let c=1,d=1/safe(1-(a+b)*x/(a+1)),value=d;
  for(let i=1;i<=300;i++){
    const m=2*i;
    const even=i*(b-i)*x/((a+m-1)*(a+m));
    d=1/safe(1+even*d); c=safe(1+even/c);
    value*=c*d;
    const odd=-(a+i)*(a+b+i)*x/((a+m)*(a+m+1));
    d=1/safe(1+odd*d); c=safe(1+odd/c);
    const change=c*d;
    value*=change;
    if(Math.abs(change-1)<3e-14)return value;
  }
  throw Error('Student probability failed to converge');
}

export function tProbability(t:number,df:number):number {
  if(!Number.isInteger(df)||df<1||Number.isNaN(t))throw RangeError('Invalid Student statistic');
  const square=t*t;
  if(square===0)return 1;
  if(!Number.isFinite(square))return 0;
  const a=df/2,b=0.5,x=df/(df+square),y=square/(df+square);
  // Form each tail directly, including very small t where 1 - x loses precision.
  const logBeta=logGamma(a)+logGamma(b)-logGamma(a+b);
  const front=Math.exp(-logBeta-a*Math.log1p(square/df)-b*Math.log1p(df/square));
  const p=x<(a+1)/(a+b+2) ? front*betaFraction(a,b,x)/a : 1-front*betaFraction(b,a,y)/b;
  return Math.max(0,Math.min(1,p));
}

export function moments(values:readonly number[]){
  const n=values.length;
  const mean=n?values.reduce((sum,value)=>sum+value,0)/n:null;
  const se=n>1?Math.sqrt(values.reduce((sum,v)=>sum+(v-mean!)**2,0)/(n-1)/n):null;
  return {n,mean,se};
}

export function oneSampleT(values:readonly number[]){
  const summary=moments(values);
  const df=summary.n>=2?summary.n-1:null;
  let t:number|null=null,p:number|null=null;
  if(df!==null && summary.se && values.some(v=>v!==values[0])){
    t=summary.mean!/summary.se;
    p=tProbability(t,df);
  }
  return {...summary,df,t,p};
}

export type SourceQ={observation:string;loci:string[];q:number|null};
export type DatasetValue={dataset:string;type:string;value:number;sources:SourceQ[]};

type DatasetPoint=Pick<Point,'observation_id'|'feature_id'|'dataset_id'|'dataset_type'|'effect'|'effect_semantics'|
 'summary_eligible'|'effect_display_eligible'|'status'|'m'|'bs'|'gene_ids'|'species'|'q'>;

export function decemberDatasetMeans(points:DatasetPoint[],speciesOf:(locus:string)=>string|undefined):DatasetValue[]{
  const by=new Map<string,Map<string,DatasetPoint>>();
  for(const point of points){
    if(!point.summary_eligible || point.effect_semantics!=='direct' ||
       point.effect_display_eligible===false || !Number.isFinite(point.effect) || ['missing','not_detected','censored'].includes(point.status))continue;
    const rows=by.get(point.dataset_id)??new Map<string,DatasetPoint>();
    rows.set(point.observation_id,point);
    by.set(point.dataset_id,rows);
  }
  const curated=by.get(policy.dataset);
  if(curated){
    const target=[...curated.values()].filter(p=>p.gene_ids.includes(policy.locus));
    const preferred=target.filter(p=>p.feature_id===policy.preferred_feature).map(p=>p.observation_id).sort()[0];
    if(preferred!==undefined || !target.some(p=>p.m!=null || p.bs!=null)){
      for(const row of target){
        if(row.observation_id!==preferred && row.gene_ids.every(id=>id===policy.locus))curated.delete(row.observation_id);
      }
    }
    if(!curated.size)by.delete(policy.dataset);
  }
  return Array.from(by,([dataset,observations])=>{
    const rows=[...observations.values()];
    const sources=rows.map(p=>{
      const local=p.gene_ids.filter(id=>speciesOf(id)===p.species);
      return {observation:p.observation_id,loci:local.length?local:[p.feature_id],q:p.q??null};
    });
    return {dataset,type:rows[0].dataset_type??'',value:rows.reduce((sum,p)=>sum+p.effect!,0)/rows.length,sources};
  });
}

function testDatasets(group:DatasetValue[]){
  const test=oneSampleT(group.map(d=>d.value));
  const single=group.length===1?group[0]:undefined;
  return {...test,dataset:single?.dataset,sources:single?.sources||[]};
}

export function datasetTests(values:DatasetValue[]){
  const types=['rna_seq','ribo_seq','protein','single_cell_rna'] as const;
  const assays=types.map(type=>({type,test:testDatasets(values.filter(ds=>ds.type===type))}));
  const studyMeans=new Map<string,number[]>();
  for(const {dataset,value} of values){
    const study=dataset.startsWith('nix2026_ribaq_')?'Nix':dataset.startsWith('chote_')?'Chotewutmontri':dataset;
    const effects=studyMeans.get(study)??[];
    effects.push(value);
    studyMeans.set(study,effects);
  }
  const grouped=oneSampleT([...studyMeans.values()].map(effects=>moments(effects).mean!));
  return {all:testDatasets(values),assays,grouped,dataset_ids:values.map(d=>d.dataset),
    observation_ids:values.flatMap(d=>d.sources.map(s=>s.observation))};
}
export type DatasetTests=ReturnType<typeof datasetTests>;

// Preserve the side of the 0.05 threshold when rounding a displayed result.
export function probabilityText(value:number|null,detail=false):string {
  if(value===null || !Number.isFinite(value) || value<0 || value>1)return '—';
  if(value<0.001 && (!detail||value===0))return '< 0.001';
  if(smallProbability(value))return scientificProbability(value,0.001);
  let digits=detail?4:3;
  while(value!==0.05 && Math.sign(value-0.05)!==Math.sign(Number(value.toFixed(digits))-0.05) && digits<15)digits++;
  const trimmed=value.toFixed(digits).replace(/(\.\d*?[1-9])0+$|\.0+$/,'$1');
  if(!trimmed.includes('.') || trimmed.split('.')[1].length<2)return value.toFixed(2);
  return trimmed;
}
