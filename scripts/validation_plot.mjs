// Independent hand fixture against the actual TypeScript plotting function.
import ts from '../web/node_modules/typescript/lib/typescript.js';
import {readFileSync} from 'node:fs';
const source=readFileSync(new URL('../web/src/scripts/plot.ts', import.meta.url),'utf8');
const js=ts.transpileModule(source,{compilerOptions:{module:ts.ModuleKind.ESNext}}).outputText;
const {datasetPoints,positionDots}=await import('data:text/javascript;base64,'+Buffer.from(js).toString('base64'));
const point=(id,ds,effect,cluster='',semantics='direct')=>({observation_id:id,dataset_id:ds,effect,species:'Zm',cluster,effect_semantics:semantics});
const rows=[point('a','one',-2),point('b','one',4),point('d','one',-2),point('c','two',5),point('missing','one',null),point('M','marker',-2,'MS1','marker'),point('BS','marker',2,'abBS','marker')];
const groups=datasetPoints(rows);
const tests=[];
function check(name,expected,actual){tests.push({case:name,expected,actual,outcome:JSON.stringify(expected)===JSON.stringify(actual)?'Pass':'Fail'});}
const study=groups.filter(g=>g.dataset_id==='one');
check('individual_observations',[-2,4,-2],study.map(g=>g.effect));
check('source_membership',['a','b','d'],study.map(p=>p.observation_id));
check('no_inter_observation_SE',false,study.some(p=>p.se!=null));
check('single_observation',5,groups.find(g=>g.dataset_id==='two').effect);
check('separate_cluster_contrasts',[-2,2],groups.filter(g=>g.dataset_id==='marker').map(g=>g.effect));
check('null_effect_excluded',false,groups.some(p=>p.observation_id==='missing'));
const family=[point('maize','one',2),{...point('sorghum','two',2),species:'Sb'},{...point('setaria','three',-1),species:'Sv'}];
const {marks}=positionDots(family,value=>value*30,null);
check('family_observations_keep_species_and_effects',[['Zm','maize',60],['Sb','sorghum',60],['Sv','setaria',-30]],marks.map(m=>[m.point.species,m.point.observation_id,m.x]));
check('overlapping_family_marks_are_separate',true,marks[0].dy!==marks[1].dy);
console.log(JSON.stringify({status:tests.every(t=>t.outcome==='Pass')?'Pass':'Fail',cases:tests}));
if(tests.some(t=>t.outcome==='Fail'))process.exitCode=1;
