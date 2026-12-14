import {appendScientific, type NameContext} from './scientific-names';
import {selectionCountText} from './selection';

export function filterGroup(title:string,total:number,selected:number,open:boolean){
 const group=document.createElement('details'), heading=document.createElement('summary');
 const caption=document.createElement('span'), counter=document.createElement('small'), body=document.createElement('div');
 group.className='filter-group';group.open=open;
 appendScientific(caption,title);
 counter.className='selection-count';counter.textContent=selectionCountText(selected,total);
 heading.append(caption,' ',counter);group.append(heading);body.className='group-children';
 return {group,heading,counter,body};
}

export function bulkButtons(group:HTMLElement,title:string,unit:string,change:(select:boolean)=>void,key?:string){
 const actions=document.createElement('div');actions.className='bulk';
 for(const select of [true,false]){
  const label=select?'Select all':'Clear',button=document.createElement('button');
  button.type='button';button.textContent=label;button.setAttribute('aria-label',label+' '+title+' '+unit);
  if(key)button.dataset.selectionKey=key+':'+label;
  button.onclick=()=>change(select);actions.append(button);
 }
 group.append(actions);
}

export function filterChoice(parent:HTMLElement,checked:boolean,text:HTMLElement){
 const row=document.createElement('label'),input=document.createElement('input');
 input.type='checkbox';input.checked=checked;row.append(input,text);parent.append(row);
 return {row,input};
}

export type FilterAccordionItem = {
 checked: boolean;
 disabled?: boolean;
 title?: string;
 label: string;
 names?: NameContext;
 selectionKey?: string;
 id?: string;
 value?: string;
 ariaLabel?: string;
 ariaDescribedBy?: string;
 className?: string;
 suffix?: Node;
 after?: Node;
 onChange: (checked: boolean, updateCount: () => void) => void;
};

export type FilterAccordionGroup = {
 key: string;
 species?: string;
 heading: string;
 unit: 'genes' | 'datasets';
 total: number;
 selectedCount: () => number;
 open: boolean;
 bulkAlways?: boolean;
 selectionKey?: string;
 onBulk?: (select: boolean, inputs: HTMLInputElement[], updateCount: () => void) => void;
 onToggle?: (open: boolean) => void;
 items: FilterAccordionItem[];
};

export type FilterAccordionOptions = {
 prepend?: Node[];
 emptyText?: string;
 preserveScroll?: boolean;
};

export function renderFilterAccordion(
 container: HTMLElement,
 groups: FilterAccordionGroup[],
 options: FilterAccordionOptions = {},
) {
 const scrollTop = options.preserveScroll ? container.scrollTop : 0;
 container.replaceChildren(...(options.prepend ?? []));
 if (!groups.length && options.emptyText) {
  const empty = document.createElement('p');
  appendScientific(empty, options.emptyText);
  container.append(empty);
 }
 for (const spec of groups) {
  const {group, heading, counter, body} = filterGroup(spec.heading, spec.total, spec.selectedCount(), spec.open);
  group.dataset.key = spec.key;
  if (spec.species) group.dataset.species = spec.species;
  if (spec.selectionKey) heading.dataset.selectionKey = spec.selectionKey;
  const updateCount = () => { counter.textContent = selectionCountText(spec.selectedCount(), spec.total); };
  if (spec.onToggle) {
   group.ontoggle = () => { if (group.isConnected) spec.onToggle!(group.open); };
  }
  const inputs: HTMLInputElement[] = [];
  if (spec.onBulk && (spec.bulkAlways || spec.total > 1)) {
   bulkButtons(group, spec.heading, spec.unit, select => {
    spec.onBulk!(select, inputs, updateCount);
   }, spec.selectionKey);
  }
  if (spec.bulkAlways || spec.items.length > 0) group.append(body);
  for (const item of spec.items) {
   const text = document.createElement('span');
   appendScientific(text, item.label, item.names);
   if (item.suffix) text.append(item.suffix);
   const {row, input} = filterChoice(body, item.checked, text);
   input.disabled = item.disabled ?? false;
   if (item.title) row.title = item.title;
   if (item.className) row.className = item.className;
   if (item.selectionKey) input.dataset.selectionKey = item.selectionKey;
   if (item.id) input.id = item.id;
   if (item.value !== undefined) input.value = item.value;
   if (item.ariaLabel) input.setAttribute('aria-label', item.ariaLabel);
   if (item.ariaDescribedBy) input.setAttribute('aria-describedby', item.ariaDescribedBy);
   input.addEventListener('change', () => item.onChange(input.checked, updateCount));
   inputs.push(input);
   if (item.after) body.append(item.after);
  }
  container.append(group);
 }
 if (options.preserveScroll) container.scrollTop = scrollTop;
}
