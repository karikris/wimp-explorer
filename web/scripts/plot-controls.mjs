// Capture tools also run against published releases that still use the native selector.
export function availablePlotControls(page) {
  return page.locator('#plot-tabs [role="tab"]:not([hidden]), select#plot-view option');
}

export async function selectPlot(page, id) {
  if (await page.locator('#plot-tabs').count()) {
    await page.locator('#plot-tab-' + (id || 'expression')).click();
  } else {
    await page.locator('select#plot-view').selectOption(id);
  }
}
