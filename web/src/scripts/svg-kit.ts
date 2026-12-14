import {appendScientific,scientificText,svgNS,type NameContext} from './scientific-names';

export {svgNS};
export const SVG_FONT='Arial, sans-serif';
let textContext:CanvasRenderingContext2D|null|undefined;

export function svg<K extends keyof SVGElementTagNameMap>(tag:K,attrs?:Record<string,string|number>,text?:string,names?:NameContext):SVGElementTagNameMap[K];
export function svg(tag:string,attrs?:Record<string,string|number>,text?:string,names?:NameContext):SVGElement;
export function svg(tag:string,attrs:Record<string,string|number>={},text?:string,names?:NameContext){
 const element=document.createElementNS(svgNS,tag);
 if(tag==='svg')element.setAttribute('font-family',SVG_FONT);
 for(const [key,value] of Object.entries(attrs)){
  element.setAttribute(key,key==='aria-label'?scientificText(String(value)):String(value));
 }
 if(text!==undefined)appendScientific(element,text,names);
 return element;
}

export function measureTextWidth(text:string,size=11,weight='normal',style='normal',font=SVG_FONT):number{
 if(!text)return 0;
 if(textContext===undefined && typeof document!=='undefined')textContext=document.createElement('canvas').getContext('2d');
 if(!textContext)return text.length*size*0.6;
 textContext.font=`${style} ${weight} ${size}px ${font}`;
 return textContext.measureText(text).width;
}

export function downloadBlob(blob:Blob,filename:string,revokeMs=1000){
 const link=document.createElement('a');
 link.href=URL.createObjectURL(blob);
 link.download=filename;
 link.click();
 setTimeout(()=>URL.revokeObjectURL(link.href),revokeMs);
}
