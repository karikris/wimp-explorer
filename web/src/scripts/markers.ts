import {svg} from './svg-kit';
export type MarkerStyle={key:string,label:string,color:string,shape:string};
export function markerNode(style:MarkerStyle,x:number,y:number,fill=style.color,size=5){
 const attr:Record<string,string|number>={fill,stroke:style.color,'stroke-width':1.5,'data-species':style.key,'data-marker-shape':style.shape};
 let tag='circle';
 if(style.shape==='square'){tag='rect';Object.assign(attr,{x:x-size,y:y-size,width:2*size,height:2*size});}
 else if(style.shape==='triangle'){tag='path';attr.d=`M ${x} ${y-size-1} L ${x+size+1} ${y+size} L ${x-size-1} ${y+size} Z`;}
 else if(style.shape==='diamond'){tag='path';attr.d=`M ${x} ${y-size-1} L ${x+size+1} ${y} L ${x} ${y+size+1} L ${x-size-1} ${y} Z`;}
 else if(style.shape==='cross'){tag='path';attr.fill='none';attr.d=`M ${x-size} ${y-size} L ${x+size} ${y+size} M ${x-size} ${y+size} L ${x+size} ${y-size}`;}
 else if(style.shape==='hexagon'){tag='path';attr.d=`M ${x-size-1} ${y} L ${x-size/2} ${y-size} L ${x+size/2} ${y-size} L ${x+size+1} ${y} L ${x+size/2} ${y+size} L ${x-size/2} ${y+size} Z`;}
 else Object.assign(attr,{cx:x,cy:y,r:size});
 return svg(tag,attr);
}

export const cellMarkers = [
 {cell:'M',label:'Mesophyll (M)',colour:'#d62728'},
 {cell:'BS',label:'Bundle sheath (BS)',colour:'#0072b2'},
] as const;
export function markerIcon(mark:SVGElement){
 const icon=svg('svg',{width:18,height:18,viewBox:'0 0 18 18','aria-hidden':'true'});
 icon.append(mark);return icon;
}
