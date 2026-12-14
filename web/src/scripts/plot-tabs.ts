export function bindPlotTabs(list: HTMLElement, onSelect: (plot: string) => void) {
  const tabs = Array.from(list.querySelectorAll<HTMLButtonElement>('[role="tab"]'));
  const panels = new Map(tabs.map(tab => [tab, document.getElementById(tab.getAttribute('aria-controls')!)!]));
  const content = document.getElementById('plot-content')!;
  const unavailable = document.getElementById('plot-unavailable')!;
  let selected = tabs.find(tab => tab.getAttribute('aria-selected') === 'true');

  function tabStop(target: HTMLButtonElement | undefined) {
    const stop=target && !target.hidden && !target.disabled?target:tabs.find(tab=>!tab.hidden && !tab.disabled);
    for (const tab of tabs) tab.tabIndex = tab === stop ? 0 : -1;
  }

  for (const tab of tabs) {
    tab.addEventListener('click', () => {
      if (!tab.hidden && !tab.disabled && tab !== selected) onSelect(tab.value);
    });
  }
  list.addEventListener('keydown', event => {
    const current = event.target;
    if (!(current instanceof HTMLButtonElement) || event.altKey || event.ctrlKey || event.metaKey) return;
    const visible = tabs.filter(tab => !tab.hidden && !tab.disabled);
    const index = visible.indexOf(current);
    if (index < 0) return;
    let next: number;
    switch (event.key) {
      case 'ArrowLeft': next = (index + visible.length - 1) % visible.length; break;
      case 'ArrowRight': next = (index + 1) % visible.length; break;
      case 'Home': next = 0; break;
      case 'End': next = visible.length - 1; break;
      default: return;
    }
    event.preventDefault();
    tabStop(visible[next]);
    visible[next].focus();
  });
  list.addEventListener('focusout', event => {
    if (!list.contains(event.relatedTarget as Node | null)) tabStop(selected);
  });

  return {
    show(choices: {id: string}[], view: string) {
      selected = choices.length ? tabs.find(tab => tab.value === view) : undefined;
      const offered = new Set(choices.map(plot => plot.id));
      for (const tab of tabs) {
        // A filtered plot may still be open so its plant and dataset filters can be restored.
        tab.hidden = tab !== selected && !offered.has(tab.value);
        tab.setAttribute('aria-selected', String(tab === selected));
      }
      list.hidden = !choices.length;
      tabStop(selected);
      const activePanel = selected ? panels.get(selected)! : unavailable;
      activePanel.hidden = false;
      if (content.parentElement !== activePanel) activePanel.append(content);
      for (const panel of panels.values()) panel.hidden = panel !== activePanel;
      unavailable.hidden = activePanel !== unavailable;
    },
    setBusy(busy: boolean) {
      for (const tab of tabs) tab.disabled = busy;
      tabStop(selected);
    },
  };
}
