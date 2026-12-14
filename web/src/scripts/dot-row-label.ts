import {appendScientific, scientificText} from './scientific-names';
import {measureTextWidth, svg, SVG_FONT} from './svg-kit';
import {bindTooltip} from './tooltip';
import type {LocusLabel} from './gene-labels';

const defaultWidth = 188;
const defaultRight = 120;
const rowPadding = 16;
export const dotViewBoxLeft = defaultRight-defaultWidth-8;
type Line = {start:number, end:number, prefix:string, suffix:string};

function textBlock(value:string, names:string[], size:number, width:number, right:number, maxLines=Infinity){
 const source=svg('text');
 appendScientific(source,value.trim().replace(/\s+/g,' '),{names});
 const text=source.textContent!;
 let offset=0;
 const runs=Array.from(source.childNodes, node=>{
  const content=node.textContent!;
  const start=offset;
  offset+=content.length;
  const style=(node instanceof Element && node.getAttribute('font-style')) || 'normal';
  return {node, start, end:offset, content, style};
 });
 function pixels(start:number,end:number){
  let total=0;
  for(const run of runs){
   if(run.end<=start || run.start>=end)continue;
   total+=measureTextWidth(run.content.slice(Math.max(0,start-run.start),end-run.start),size,'normal',run.style);
  }
  return total;
 }
 function wrap(clamp:boolean){
  const lines:Line[]=[];
  let start=0;
  while(start<text.length && lines.length<maxLines){
   const prefix=clamp && !lines.length?'(':'';
   const suffix=clamp && lines.length===maxLines-1?'...)':'';
   const available=width-measureTextWidth(prefix+suffix,size);
   let lo=start, hi=text.length;
   while(lo<hi){
    const mid=Math.ceil((lo+hi)/2);
    if(pixels(start,mid)<=available)lo=mid;
    else hi=mid-1;
   }
   let end=Math.max(start+1,lo);
   if(end<text.length && !suffix && text[end]!==' '){
    const space=text.lastIndexOf(' ',end);
    if(space>start)end=space;
   }
   if(end<text.length && /[\uDC00-\uDFFF]/.test(text[end]))end=end>start+1?end-1:end+1;
   lines.push({start,end,prefix,suffix});
   start=end;
   while(text[start]===' ')start++;
  }
  return {lines, clipped:start<text.length};
 }
 const natural=wrap(false);
 const lines=natural.clipped?wrap(true).lines:natural.lines;
 function draw(parent:SVGGElement, baseline:number, step:number){
  for(const [i,{start,end,prefix,suffix}] of lines.entries()){
   const row=svg('text',{x:right,y:baseline+i*step,'text-anchor':'end','font-family':SVG_FONT,'font-size':size});
   row.append(prefix);
   for(const run of runs){
    if(run.end<=start || run.start>=end)continue;
    const fragment=run.node.cloneNode(false);
    fragment.textContent=run.content.slice(Math.max(0,start-run.start),end-run.start);
    row.append(fragment);
   }
   row.append(suffix);parent.append(row);
   if(text[end]===' ')parent.append(' ');
  }
 }
 return {count:lines.length,clipped:natural.clipped,draw};
}

// All distances are in the plot's viewBox. Resizing or exporting scales the same text and marks together.
export function dotRowLabel(loci:string[], annotation:LocusLabel, compactRight?:number){
 const right=compactRight??defaultRight, width=compactRight===undefined?defaultWidth:right-4;
 const title=loci.join(', ');
 const query=textBlock(title,[],compactRight===undefined?13:12,width,right);
 const name=textBlock(annotation.lines.join('; '),annotation.names,12,width,right,2);
 const contentHeight=query.count*16+(name.count?4+name.count*14:0);
 const height=contentHeight+rowPadding;
 function draw(graph:SVGElement,mid:number){
  const top=mid-contentHeight/2;
  const header=svg('g',{class:'gene-label','aria-label':scientificText(title),fill:'#222'});
  query.draw(header,top+13,16);graph.append(header);
  if(!name.count)return;
  const group=svg('g',{class:'gene-annotation',fill:'#46564c'});
  const labelTop=top+query.count*16+4;
  if(name.clipped){
   group.append(svg('rect',{x:right-width,y:labelTop,width,height:name.count*14,fill:'transparent'}));
   group.setAttribute('tabindex','0');group.setAttribute('role','button');
   group.setAttribute('aria-label',scientificText(annotation.lines.join('; ')));
   bindTooltip(group,()=>annotation.lines,{names:annotation.names});
  }
  name.draw(group,labelTop+11,14);graph.append(group);
 }
 return {height,draw};
}
