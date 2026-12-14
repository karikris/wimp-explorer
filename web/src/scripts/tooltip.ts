import {appendScientific, type NameContext} from './scientific-names';

let anchor: Element | null = null;
let touchTarget: Element | null = null;

const openMarks = new WeakMap<Element, () => void>();
let selecting = false;
let releasedOutside = false;
let crossing: {x: number, y: number, target: DOMRect} | null = null;
let pointerX=0, pointerY=0;

// Scrolling a mark into keyboard focus can move other cells underneath a stationary pointer.
function stationaryAtFocus(event:PointerEvent) {
 return anchor!==null && anchor===document.activeElement && event.clientX===pointerX && event.clientY===pointerY;
}

function inCrossing(x: number, y: number) {
 if (!crossing) return false;
 const {x: start, y: origin, target} = crossing;
 const end = target.top > origin ? target.top : target.bottom;
 if (end === origin) return false;
 const t = (y - origin) / (end - origin);
 return t >= 0 && t <= 1 && x >= start + t * (target.left - start) - 5 &&
  x <= start + t * (target.right - start) + 5;
}

function tooltip() {
 return document.getElementById('tooltip')!;
}

export function closeTooltip(mark?: Element) {
 if (!anchor || (mark && anchor !== mark)) return;
 const description = (anchor.getAttribute('aria-describedby') || '').split(/\s+/).filter(id => id && id !== 'tooltip');
 if (description.length) anchor.setAttribute('aria-describedby', description.join(' '));
 else anchor.removeAttribute('aria-describedby');
 crossing = null;
 selecting = false;
 releasedOutside = false;
 anchor = null;
 tooltip().hidden = true;
}

export function bindTooltip(mark: Element, content: () => readonly string[], names: NameContext = {}) {
 mark.setAttribute('data-tooltip-mark', '');
 function show() {
  if (anchor === mark) return;
  closeTooltip();
  const box = tooltip();
  box.replaceChildren(...content().filter(Boolean).map((line, index) => {
   const node = document.createElement(index ? 'p' : 'strong');
   appendScientific(node, line, names);
   return node;
  }));
  anchor = mark;
  box.hidden = false;
  const rect = mark.getBoundingClientRect();
  box.style.maxHeight = '';
  const below = rect.bottom + 8;
  const spaceBelow = innerHeight - below - 12;
  const spaceAbove = rect.top - 20;
  const opensBelow = box.offsetHeight <= spaceBelow || spaceBelow >= spaceAbove;
  box.style.maxHeight = Math.max(40, opensBelow ? spaceBelow : spaceAbove) + 'px';
  const above = rect.top - box.offsetHeight - 8;
  box.style.left = Math.max(12, Math.min(rect.left, innerWidth - box.offsetWidth - 12)) + 'px';
  box.style.top = Math.max(12, opensBelow ? below : above) + 'px';
  const description = mark.getAttribute('aria-describedby');
  mark.setAttribute('aria-describedby', description ? description + ' tooltip' : 'tooltip');
 }
 openMarks.set(mark,show);
 mark.addEventListener('pointerenter', event => {
  const pointer = event as PointerEvent;
  if (pointer.pointerType !== 'touch' && !selecting && !stationaryAtFocus(pointer) && !inCrossing(pointer.clientX,pointer.clientY)) show();
 });
 mark.addEventListener('pointerleave', event => {
  const pointer = event as PointerEvent;
  if (anchor !== mark || pointer.pointerType === 'touch' || selecting || stationaryAtFocus(pointer)) return;
  const target = tooltip().getBoundingClientRect(), rect = mark.getBoundingClientRect();
  crossing = {x: Math.max(rect.left, Math.min(rect.right,pointer.clientX)), y: Math.max(rect.top, Math.min(rect.bottom,pointer.clientY)), target};
  if (!tooltip().contains(pointer.relatedTarget as Node | null) && !inCrossing(pointer.clientX,pointer.clientY)) closeTooltip(mark);
 });
 mark.addEventListener('pointerup', event => {
  if ((event as PointerEvent).pointerType === 'touch' && touchTarget === mark) show();
 });
 mark.addEventListener('focus', () => { if (touchTarget !== mark) show(); });
 mark.addEventListener('blur', () => { if (!selecting) closeTooltip(mark); });
 mark.addEventListener('keydown', event => {
  const key = (event as KeyboardEvent).key;
  if (key === 'Enter' || key === ' ') {
   event.preventDefault();
   show();
  }
 });
}

function eventElement(event:Event){
 return event.target instanceof Element?event.target:event.target instanceof Node?event.target.parentElement:null;
}
document.addEventListener('pointerdown', event => {
 if(event.pointerType!=='touch'){pointerX=event.clientX;pointerY=event.clientY;}
 if (tooltip().contains(event.target as Node)) {
  selecting = true;
  crossing = null;
  return;
 }
 const target = eventElement(event)?.closest('[data-tooltip-mark]')??null;
 touchTarget = event.pointerType === 'touch' ? target : null;
 if (target !== anchor) closeTooltip();
}, true);
document.addEventListener('keydown', event => {
 touchTarget = null;
 if (event.key === 'Escape') closeTooltip();
}, true);

document.addEventListener('pointermove', event => {
 if (event.pointerType === 'touch') return;
 const moved=event.clientX!==pointerX || event.clientY!==pointerY;
 pointerX=event.clientX;pointerY=event.clientY;
 if (!anchor || selecting || (!moved && anchor===document.activeElement)) return;
 const target = eventElement(event);
 if(!target)return;
 if (tooltip().contains(target) || anchor.contains(target)) { crossing = null; return; }
 const next = target.closest('[data-tooltip-mark]');
 const hoverAfterFocus=moved && next && anchor===document.activeElement;
 if (releasedOutside || ((crossing || hoverAfterFocus) && !inCrossing(event.clientX,event.clientY))) {
  closeTooltip();
  if (next) openMarks.get(next)?.();
 }
});
tooltip().addEventListener('pointerleave', event => {
 if (event.pointerType !== 'touch' && !selecting && !stationaryAtFocus(event) && !anchor?.contains(event.relatedTarget as Node | null)) closeTooltip();
});
document.addEventListener('pointerup', event => {
 releasedOutside = selecting && !tooltip().contains(document.elementFromPoint(event.clientX,event.clientY));
 selecting = false;
}, true);
document.addEventListener('focusin', event => {
 if (anchor && !anchor.contains(event.target as Node) && !tooltip().contains(event.target as Node)) closeTooltip();
});
document.addEventListener('pointercancel', () => { selecting = false; }, true);
document.addEventListener('pointerout', event => {
 // A resize can move the pointer outside the window while a different mark has keyboard focus.
 if (!event.relatedTarget && !selecting && event.pointerType !== 'touch' && anchor !== document.activeElement) closeTooltip();
});
