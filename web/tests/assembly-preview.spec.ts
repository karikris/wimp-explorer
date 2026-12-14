import {test,expect} from '@playwright/test';
import {readFile} from 'node:fs/promises';


test('equivalent IDs in an uploaded list share a plot and a canonical query in the CSV', {tag: '@prepared'},async({page})=>{
  await page.goto('/?genes=Zm00001eb378140');
  const diamond=page.locator('.summary-point');
  await expect(diamond).toHaveCount(1);
  const mean=await diamond.getAttribute('data-mean');
  const observations=await page.locator('.point').count();
  await page.locator('#upload').setInputFiles({name:'genes.csv',mimeType:'text/csv',buffer:Buffer.from('\uFEFF"gene_id"\r\n"Zm00001eb378140"\r\n\r\nZm00001d045462\r\n')});
  await expect(page.locator('#status')).toContainText('2 of 2');
  await expect(page.locator('#identifiers')).toHaveValue(/Zm00001eb378140\nZm00001d045462/);
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  await expect(diamond).toHaveCount(1);
  await expect(diamond).toHaveAttribute('data-mean',mean!);
  await expect(page.locator('.point')).toHaveCount(observations);
  const download=page.waitForEvent('download');
  await page.locator('#download-csv').click();
  const csv=await readFile((await (await download).path())!,'utf8');
  const [header,...rows]=csv.trimEnd().split('\r\n');
  expect(header.split(',').slice(0,5)).toEqual(['Query','Locus','Species','log2 (BS/M)','Dataset']);
  expect([...new Set(rows.map(row=>row.split(',')[0]))]).toEqual(['Zm00001d045462']);
  expect(csv).not.toContain('Zm00001eb378140');
});

test('merged NiR1 requires an explicit locus and the review filter identifies both historical genes', {tag: '@prepared'},async({page})=>{
  await page.goto('/');
  await expect(page.locator('.point').first()).toBeVisible();
  await page.locator('#upload').setInputFiles({name:'genes.txt',mimeType:'text/plain',buffer:Buffer.from('Zm00001eb193660')});
  await expect(page.locator('#resolution')).toContainText(/choose a locus/i);
  await expect(page.locator('#resolution button')).toHaveCount(2);
  await expect(page.locator('#resolution')).not.toContainText('Zm00001eb');
  await expect(page.locator('.point')).toHaveCount(0);
  const button=page.locator('#resolution button').first();
  const v4=(await button.innerText()).match(/Zm00001d\d{6}/)![0];
  await button.click();
  await expect(page.locator('#identifiers')).toHaveValue(v4);
  await expect(page.locator('.gene-label')).toHaveText([v4]);
  await expect(page.locator('#resolution')).toBeEmpty();
  await expect(page.locator('.summary-point')).toHaveCount(1);
  await page.locator('#search button[type="submit"]').click();
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  const download=page.waitForEvent('download');await page.locator('#download-csv').click();
  const csv=await readFile((await (await download).path())!,'utf8');
  expect(csv.trimEnd().split('\r\n').slice(1).every(row=>row.startsWith(v4+','))).toBe(true);
  expect(csv).not.toContain('explicit_selection');
  await page.goto('/annotations/?flag=v4_v5_mapping_ambiguous&gene='+v4);
  const sourceOptions=page.getByLabel('Label source').locator('option');
  await expect(sourceOptions).toHaveText(['All sources','Weissmann 2021','Nix','RefGen_5','MaizeGDB v4','A. thaliana best hit','Swiss-Prot','Mercator4','OrthoFinder']);
  await expect(page.locator('tbody tr')).toHaveCount(1);
  await expect(page.locator('tbody tr')).toContainText('Split or merged maize mapping');
  await page.locator('tbody summary').click();
  await expect(page.locator('tbody dt')).toHaveCount(8);
  await expect(page.locator('tbody dt').first()).toHaveText('Weissmann 2021');
});

test('a pasted v5 ID shows the same v4 observations, diamond, labels and figure as its canonical ID', {tag: '@prepared'},async({page})=>{
  const v4='Zm00001d046599',v5='Zm00001eb387090';
  const snapshot=()=>page.locator('#panels').evaluate(p=>({
    marks:[...p.querySelectorAll<SVGElement>('.point')].map(e=>[e.dataset.observation,e.dataset.effect]).sort(),
    summary:[...p.querySelectorAll<SVGElement>('.summary-point')].map(e=>[e.dataset.mean,e.dataset.se,e.dataset.n]),
  }));
  await page.goto('/?genes='+v4);
  await expect(page.locator('.gene-label')).toHaveText([v4]);
  const expected=await snapshot();
  expect(expected.marks.length).toBeGreaterThan(0);
  const input=page.locator('#identifiers');
  await input.fill(v5);
  const choice=page.locator('#gene-suggestions button');
  await expect(choice).toHaveCount(1);
  await expect(choice).toContainText(v4);
  await expect(choice).not.toContainText(v5);
  await choice.click();await expect(input).toHaveValue(v4);
  await page.locator('#search button[type="submit"]').click();
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  const dl=page.waitForEvent('download');await page.locator('#download-csv').click();
  const csv=await readFile((await (await dl).path())!,'utf8');
  expect(csv).toContain(v4);expect(csv).not.toContain(v5);expect(csv).not.toContain('Pan-genes');
  await page.goto('/?genes='+v5);
  await expect(page.locator('.gene-label')).toHaveText([v4]);
  expect(await snapshot()).toEqual(expected);
  await expect(page.locator('#resolution')).toBeEmpty();
  await page.locator('.summary-point').focus();
  await expect(page.getByRole('tooltip')).toContainText(v4);
  await page.keyboard.press('Escape');
  await page.locator('.evidence-table summary').click();
  const table=page.locator('#evidence-body');
  await expect(table.locator('tr').first().locator('td').first()).toHaveText(v4);
  await expect(table).not.toContainText(v5);
  await page.locator('#plot-tab-heatmap').click();
  await expect(page.locator('#panels')).toContainText(v4);
  await expect(page.locator('#panels')).not.toContainText(v5);
  await page.locator('#download-figure').click();
  const figure=page.waitForEvent('download');await page.locator('[data-format="svg"]').click();
  const svg=await readFile((await (await figure).path())!,'utf8');
  expect(svg).toContain(v4);expect(svg).not.toContain(v5);
  for(const view of ['abundance_dots','homologs']){
    await page.locator('#plot-tab-'+view).click();
    await expect(page.locator('#panels')).toContainText(v4);
    await expect(page.locator('#panels')).not.toContainText(v5);
  }
});

test('reference-only model is distinguishable from an unknown model', {tag: '@prepared'},async({request,page})=>{
  const inventory=await request.get('/annotation-data/wimp_maize_v5_models.tsv.gz');
  expect(inventory.ok()).toBeTruthy();
  const res=await (await request.post('/api/v1/resolve',{data:{identifiers:['Zm00001eb000030','Zm00001eb999999']}})).json();
  expect(res.results[0].status).toBe('reference_only');
  await page.goto('/?genes=Zm00001eb000030');
  await expect(page.locator('#resolution')).toContainText('No WIMP data for this gene');
  await expect(page.locator('#dataset-options input[type="checkbox"]')).toHaveCount(14);
  await expect(page.locator('#dataset-options input:enabled')).toHaveCount(0);
  await expect(page.locator('#dataset-selection-count')).toHaveText('0 out of 14 Datasets selected');
  for(const id of ['similar-genes','family-overlay'])await expect(page.locator('#'+id)).toBeHidden();
  expect(res.results[1].status).toBe('unknown');
  await page.goto('/?genes=PGR5');
  await expect(page.locator('.summary-point')).toHaveCount(1);
  await expect(page.locator('#dataset-selection-count')).toHaveText('12 out of 14 Datasets selected');
  await expect(page.locator('#dataset-options input[type="checkbox"]')).toHaveCount(14);
  await expect(page.locator('.summary-point')).toHaveAttribute('data-n','12');
});

