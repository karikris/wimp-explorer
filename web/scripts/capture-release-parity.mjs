import { chromium, expect } from '@playwright/test';
import { mkdir, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { availablePlotControls, selectPlot } from './plot-controls.mjs';

const [origin, directory] = process.argv.slice(2);
if (!origin || !directory) throw Error('Supply a WIMP URL and a capture directory');
await mkdir(directory, { recursive: true });
const browser = await chromium.launch();
try {
  for (const [width, height] of [[1280, 900], [390, 844]]) {
    const page = await browser.newPage({ viewport: { width, height }, deviceScaleFactor: 1, reducedMotion: 'reduce' });
    const errors = [];
    page.on('pageerror', error => errors.push(error.message));
    await page.goto(origin);
    await expect(availablePlotControls(page)).toHaveCount(4, { timeout: 60000 });
    for (const view of ['dots', 'heatmap', 'abundance_dots', 'homologs']) {
      const folder = join(directory, String(width), view);
      await mkdir(folder, { recursive: true });
      await selectPlot(page, view);
      const plot = page.locator('#panels');
      await expect(plot).not.toHaveAttribute('aria-busy', 'true', {timeout:60000});
      if (view === 'homologs') {
        await expect(plot.locator('.msa-range')).toHaveText(/Columns .+ of .+|Columns .+–.+/, {timeout:60000});
        await expect(plot.getByRole('button',{name:'Download FASTA',exact:true})).toBeEnabled();
        await expect(plot.locator('.msa-viewer canvas').first()).toBeVisible();
      } else {
        await expect(plot.locator('svg').first()).toBeVisible();
      }
      await page.evaluate(async () => {
        await document.fonts.ready;
        document.activeElement?.blur();
        document.getElementById('panels').scrollIntoView({block:'start',behavior:'instant'});
        await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      });
      await page.mouse.move(0, 0);
      // Wait for canvas tiling and scrolling to settle, then require consecutive identical captures.
      let previous;
      for (let attempt = 0; attempt < 12; attempt++) {
        await page.waitForTimeout(150);
        const shot = await page.screenshot({animations:'disabled'});
        if (previous?.equals(shot)) { await writeFile(join(folder,'screen.png'), shot); break; }
        if (attempt === 11) throw Error('The ' + view + ' screenshot did not settle');
        previous = shot;
      }
      const download = async (button, filename) => {
        const pending = page.waitForEvent('download');
        await button.click();
        await (await pending).saveAs(join(folder, filename));
      };
      if (view === 'homologs') {
        for (const [name, filename] of [['Download FASTA','family.fasta'], ['Download Newick','tree.nwk']])
          await download(plot.getByRole('button', {name,exact:true}), filename);
        await plot.getByRole('button', {name:'Export SVG',exact:true}).click();
        const dialog = page.getByRole('dialog', {name:'Export SVG'});
        await dialog.getByRole('radio', {name:'Entire MSA'}).check();
        await download(dialog.getByRole('button', {name:'Export',exact:true}), 'figure.svg');
      } else {
        await download(page.locator('#download-csv'), 'measurements.csv');
        for (const format of ['svg','png']) {
          await page.locator('#download-figure').click();
          await download(page.locator('[data-format="' + format + '"]'), 'figure.' + format);
        }
        const geometry = await plot.locator('svg').evaluateAll(svgs => svgs.map(svg => svg.outerHTML));
        await writeFile(join(folder,'geometry.json'), JSON.stringify(geometry));
      }
    }
    if (errors.length) throw Error(errors.join('\n'));
    await page.close();
  }
} finally {
  await browser.close();
}
