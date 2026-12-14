import metadata from '../../../config/evidence-metadata.json' with {type:'json'};
export type Plant={species:string,name:string,common_name:string,evolutionary_group:string|null,core:boolean,reference_only:boolean};
export type MarkerStyle={key:string,label:string,color:string,shape:string};
export const speciesNames=metadata.species;
export const coreSpecies=Object.keys(speciesNames);
const palette=['#0072b2','#d55e00','#00805e','#cc79a7','#6a3d9a','#9a6700','#007f86','#a13d39'];
const shapes=['circle','square','triangle','diamond','cross','hexagon'];
export function selectionCountText(selected:number,total:number){return `${selected} of ${total} selected`;}
export function bulkSelection(selected:Set<string>,members:string[],checked:boolean){const next=new Set(selected);for(const id of members)checked?next.add(id):next.delete(id);return next;}
export function markerStyle(plant:Plant,_selected:Set<string>,plants:Plant[]):MarkerStyle{
 const core=coreSpecies.indexOf(plant.species);
 if(core>=0)return {key:plant.species,label:plant.name,color:palette[core],shape:shapes[core]};
 const reserved=new Set(coreSpecies.map((_,i)=>`${i}:${i}`)),slots:{color:number,shape:number}[]=[];
 const seen=new Set(reserved);
 const add=(color:number,shape:number)=>{const key=`${color}:${shape}`;if(!seen.has(key)){seen.add(key);slots.push({color,shape});}};
 palette.forEach((_,i)=>add(i,i%shapes.length));
 palette.forEach((_,color)=>shapes.forEach((_,shape)=>add(color,shape)));
 const other=[...new Set(plants.filter(p=>!coreSpecies.includes(p.species)).map(p=>p.species))].sort();
 const index=other.indexOf(plant.species),slot=slots[index];
 if(!slot)throw new Error('Species marker palette must be expanded for this registry');
 return {key:plant.species,label:plant.name,color:palette[slot.color],shape:shapes[slot.shape]};
}
