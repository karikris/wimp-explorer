// Expression and alignment views share the comparison toggles and family selector.
export const comparisonControls = {
  all: document.querySelector<HTMLInputElement>('#family-overlay')!,
  similar: document.querySelector<HTMLInputElement>('#similar-genes')!,
  group: document.querySelector<HTMLSelectElement>('#similar-group')!,
  groupLabel: document.getElementById('similar-group-label')!,
};

export type ComparisonOption = {id: string; label: string};
export type ComparisonControlState = {
  showAll: boolean;
  showSimilar: boolean;
  allChecked: boolean;
  similarChecked: boolean;
  groups?: ComparisonOption[];
  selectedGroup?: string;
  onAllChange?: (checked: boolean) => void;
  onSimilarChange?: (checked: boolean) => void;
  onGroupChange?: (groupId: string) => void;
};

let focusedControl: HTMLInputElement | HTMLSelectElement | undefined;

export const comparisonController = {
  get allChecked(): boolean { return comparisonControls.all.checked; },
  set allChecked(value: boolean) { comparisonControls.all.checked = value; },
  get similarChecked(): boolean { return comparisonControls.similar.checked; },
  set similarChecked(value: boolean) { comparisonControls.similar.checked = value; },
  get groupValue(): string { return comparisonControls.group.value; },
  selectFirstGroup() { comparisonControls.group.selectedIndex = 0; },
  hide() {
    const {all, similar, group, groupLabel} = comparisonControls;
    const active = document.activeElement;
    const focused = [all, similar, group].find(control => control === active);
    if (focused) focusedControl = focused;
    all.parentElement!.hidden = similar.parentElement!.hidden = groupLabel.hidden = true;
  },
  bind(state: ComparisonControlState) {
    const {all, similar, group, groupLabel} = comparisonControls;
    all.parentElement!.hidden = !state.showAll;
    similar.parentElement!.hidden = !state.showSimilar;
    all.checked = state.showAll && state.allChecked;
    similar.checked = state.showSimilar && state.similarChecked;
    if (state.groups !== undefined) {
      group.replaceChildren(...state.groups.map(item => new Option(item.label, item.id)));
    }
    if (state.selectedGroup) group.value = state.selectedGroup;
    groupLabel.hidden = !(state.showSimilar && state.similarChecked && group.options.length > 1);
    all.onchange = state.onAllChange ? () => state.onAllChange!(all.checked) : null;
    similar.onchange = state.onSimilarChange ? () => state.onSimilarChange!(similar.checked) : null;
    group.onchange = state.onGroupChange ? () => state.onGroupChange!(group.value) : null;
    if (focusedControl && !focusedControl.parentElement!.hidden) focusedControl.focus({preventScroll:true});
    focusedControl = undefined;
  },
  reset() {
    const {all, similar, group} = comparisonControls;
    this.hide();
    focusedControl = undefined;
    all.checked = similar.checked = false;
    all.onchange = similar.onchange = group.onchange = null;
    group.replaceChildren();
  },
};
