import {test, expect, type Page, type Locator} from '@playwright/test';
import {readFile} from 'node:fs/promises';
import type {Family, Protein} from '../src/scripts/alignment-data';

test('identical histone proteins retain every locus across pages', {tag: '@prepared'},async({page})=>{
 const plants='Zm,Sb,Sv,Si,Ag,Ca,Cp,Pn,Ssp,Tt';let offset=0;const loci=new Set<string>();let total=0;let patterns:number|undefined;
 do{
  const response=await page.request.get('/api/v2/homology?'+new URLSearchParams({gene:'Zm00001d021422',plants,offset:String(offset)}));expect(response.ok()).toBe(true);const data=await response.json();total=data.filtered_genes;
  patterns??=data.unique_patterns;expect(data.unique_patterns).toBe(patterns);expect(data.alignment_state).toBe('available');for(const r of data.rows){expect(loci.has(r.gene)).toBe(false);loci.add(r.gene);}
  offset=data.next_offset;
 }while(offset!==null);
 expect(total).toBeGreaterThan(0);expect(loci.size).toBe(total);
});
test('compatibility gene details use native assertions and expose copies separately', {tag: '@prepared'},async({request})=>{
 const gene='Zm00001d031850';const details=await (await request.get('/api/v1/genes/'+gene)).json();const context=await (await request.get('/api/v2/relationships?gene_id='+gene)).json();
 expect(context.contract.inference_species_count).toBe(10);expect(details.relationships).toEqual(context.relationships);
 expect(details.relationships.every((r:any)=>r.group_id.startsWith(context.contract.run_id+':'))).toBe(true);
 const evidence=await (await request.post('/api/v2/availability',{data:{identifiers:[gene]}})).json();
 const displayedLoci=evidence.evidence.results[0].genes.map((g:any)=>g.gene_id).sort();
 expect(displayedLoci).toEqual([gene,...new Set(context.relationships.map((r:any)=>r.related_gene_id))].sort());
 const family=await (await request.get('/api/v2/homology?gene='+gene)).json();
 expect(context.group_ids).toContain(context.contract.run_id+':'+family.group_id);
 expect(family.run_id).toBe(context.contract.run_id);
});

const route = '/api/v2/homology/alignment';
async function open(page: Page, genes = 'PGR5,PGRL1alpha,PGRL1beta') {
  await page.goto('/?genes='+encodeURIComponent(genes));
  const count = genes.split(',').length;
  await expect(page.locator('#status')).toContainText(`${count} of ${count}`);
  await page.locator('#plot-tab-homologs').click();
  return page.locator('.homolog-workspace');
}

async function openDetails(page: Page) {
  const menu = page.locator('#details-menu');
  if (!await menu.evaluate(el => (el as HTMLDetailsElement).open)) await menu.locator(':scope > summary').click();
  return menu;
}

async function findInAlignment(section: Locator, term: string) {
  await section.getByRole('button', {name:'Find', exact:true}).click();
  const input = section.getByLabel('Find locus or column', {exact:true});
  await input.fill(term);
  await input.press('Enter');
  await expect(input).toBeHidden();
}

async function expectFamilyFasta(page: Page, group: string, rows: Protein[]) {
  const downloading = page.waitForEvent('download');
  await page.getByRole('button', {name:'Download FASTA', exact:true}).click();
  const file = await downloading;
  expect(file.suggestedFilename()).toBe(group + '.aligned.fasta');
  const fasta = await readFile((await file.path())!, 'utf8');
  expect(fasta.split('>').slice(1).map(record => record.trimEnd()).sort()).toEqual(
    rows.map(row => row.key + '\n' + row.aligned).sort());
}

test('Show all homologs restores individual exclusions and yields to manual edits and presets', {tag: '@prepared'}, async ({page}) => {
  const loading = page.waitForResponse(r => r.url().includes(route));
  const section = await open(page, 'Zm00001d031850');
  const family: Family = await (await loading).json();
  const all = page.getByRole('checkbox', {name:'Show all homologs'});
  const anchor = section.getByLabel('Anchor', {exact:true});
  await expect(all).toBeEnabled();
  await expect(all).not.toBeChecked();
  const menu = await openDetails(page);
  const copy = menu.getByRole('checkbox', {name:'Include Zm00001d049883',exact:true});
  await copy.uncheck();
  const coreRows = family.rows.filter(row => ['Zm','Sb','Sv'].includes(row.species));
  const partial = coreRows.filter(row => row.gene !== 'Zm00001d049883');
  await expectFamilyFasta(page, family.group_id, partial);
  await all.focus();
  await all.press('Space');
  await expect(anchor.locator('option')).toHaveCount(family.rows.length);
  await openDetails(page);
  for (const plant of family.cohort) {
    const total = family.rows.filter(row => row.species === plant.species).length;
    const counter = menu.locator('[data-species="'+plant.species+'"] > summary .selection-count');
    if(total) await expect(counter).toHaveText(total+' of '+total+' selected');
    else await expect(counter).toHaveCount(0);
  }
  await expectFamilyFasta(page, family.group_id, family.rows);
  await all.uncheck();
  await expectFamilyFasta(page, family.group_id, partial);
  await all.check();
  await openDetails(page);
  await copy.uncheck();
  await expect(all).not.toBeChecked();
  await expectFamilyFasta(page, family.group_id, family.rows.filter(row => row.gene !== 'Zm00001d049883'));
  await all.check();
  await openDetails(page);
  await menu.getByRole('button', {name:'Core 3'}).click();
  await expect(all).not.toBeChecked();
  await expectFamilyFasta(page, family.group_id, coreRows);
});

test('similar families use the active query and their native trees even with all expression datasets cleared', {tag: '@prepared'}, async ({page}) => {
  const release = await (await page.request.get('/api/v2/release')).json();
  await page.setViewportSize({width:390,height:844});
  await page.goto('/?genes=SEVIR.4G143500,Zm00001d053453,Zm00001d031850');
  await expect(page.locator('#status')).toContainText('3 of 3');
  await page.locator('#datasets-menu > summary').click();
  await page.locator('#no-datasets').click();
  await expect(page.locator('#panels')).not.toHaveAttribute('aria-busy','true');
  const similar = page.getByRole('checkbox',{name:'Show similar genes'});
  await expect(similar).toBeHidden();
  await page.locator('#plot-tab-homologs').click();
  const section = page.locator('.homolog-workspace');
  const all = page.getByRole('checkbox',{name:'Show all homologs'});
  const group = page.getByLabel('Comparison orthogroup');
  const anchor = section.getByLabel('Anchor',{exact:true});
  await expect(section).toHaveAttribute('data-orthogroup','OG0018424');
  await expect(section.locator('.msa-toolbar')).not.toContainText('Orthogroup OG0018424');
  await expect(section.getByLabel('Displayed orthogroup')).toHaveCount(0);
  await anchor.selectOption('Sb_Sobic.010G160700');
  const menu = await openDetails(page);
  await menu.getByRole('checkbox',{name:'Include Zm00001d046170',exact:true}).uncheck();
  const originalKeys = await anchor.locator('option').evaluateAll(opts => opts.map(o => (o as HTMLOptionElement).value));
  await similar.focus();
  await similar.press('Space');
  await expect(group.locator('option')).toHaveText(['OG0004500 · PPC2 (AT2G42600)','OG0022224 · PPC2 (AT2G42600)']);
  await expect(group).toHaveValue('OG0004500');
  await expect(section).toHaveAttribute('data-orthogroup','OG0004500');
  const groupBox = (await group.boundingBox())!;
  expect(groupBox.x + groupBox.width).toBeLessThanOrEqual(390);
  await openDetails(page);
  await expect(menu.getByRole('checkbox',{name:'Include Zm00001d053453',exact:true})).toHaveAccessibleDescription('Comparison reference locus');
  if(release.plot_label_revision){
    await expect(menu.locator('#homolog-options label').filter({hasText:'Sobic.004G106900'})).toContainText('Sobic.004G106900 (PPC1)');
    await expect(menu.locator('#homolog-options label').filter({hasText:'SEVIR.1G020600'})).toContainText('SEVIR.1G020600 (PPC)');
  }
  await all.check();
  for (const groupId of ['OG0004500','OG0022224']) {
    await group.selectOption(groupId);
    await expect(section).toHaveAttribute('data-orthogroup',groupId);
    await expect(all).toBeChecked();
    const response = await page.request.get(route,{params:{release_id:release.release_id,group_id:groupId}});
    expect(response.ok()).toBe(true);
    const family: Family = await response.json();
    await expect(section.locator('.msa-viewer')).toHaveCount(1);
    await expectFamilyFasta(page, groupId, family.rows);
    const downloading = page.waitForEvent('download');
    await section.getByRole('button',{name:'Download Newick'}).click();
    const file = await downloading;
    expect(file.suggestedFilename()).toBe(groupId+'.nwk');
    const tree = await readFile((await file.path())!, 'utf8');
    const tips = [...tree.matchAll(/[(,]([^():,]+):/g)].map(hit => hit[1]).sort();
    expect(tips).toEqual(family.rows.map(row => row.key).sort());
    for (const [button, suffix] of [['Export','alignment'],['Download tree SVG','tree']]) {
      await section.getByRole('button',{name:'Export SVG',exact:true}).click();
      const saving = page.waitForEvent('download');
      await page.getByRole('dialog',{name:'Export SVG'}).getByRole('button',{name:button,exact:true}).click();
      const svg = await saving;
      expect(svg.suggestedFilename()).toBe(groupId+'.'+suffix+'.svg');
      const xml = await readFile((await svg.path())!,'utf8');
      expect(xml).toContain('<svg');
      if (suffix === 'tree') {
        for (const row of family.rows) expect(xml).toContain(row.gene);
      }
    }
  }
  await similar.uncheck();
  await expect(section).toHaveAttribute('data-orthogroup','OG0018424');
  await expect(all).not.toBeChecked();
  await expect(anchor).toHaveValue('Sb_Sobic.010G160700');
  expect(await anchor.locator('option').evaluateAll(opts => opts.map(o => (o as HTMLOptionElement).value))).toEqual(originalKeys);
  await similar.check();
  await expect(group).toHaveValue('OG0004500');
  await section.getByLabel('Query',{exact:true}).selectOption('2');
  await expect(section).toHaveAttribute('data-orthogroup','OG0012283');
  await expect(page.locator('#similar-genes')).not.toBeChecked();
  await expect(similar).toBeHidden();
  await expect(group).toBeHidden();
  await expect(page.locator('#plot-tab-dots')).toBeHidden();
  await page.locator('#plot-tab-expression').click();
  await expect(page.locator('#dataset-selection-count')).toHaveText(/^0 out of /);
  await expect(similar).toBeHidden();
});

test('a mismatched comparison clears exports, Retry recovers, and a late family cannot replace the current one', {tag: '@prepared'}, async ({page}) => {
  let comparisons = 0;
  await page.route('**'+route+'?**',async request => {
    if (new URL(request.request().url()).searchParams.get('group_id') === 'OG0004500' && ++comparisons === 1) {
      const response = await request.fetch();
      const body = await response.json();
      return request.fulfill({json:{...body,group_id:'OG0022224'}});
    }
    await request.continue();
  });
  // Hold a parsed response after transport completes, so aborting the request alone cannot discard it.
  await page.addInitScript(() => {
    const read = Response.prototype.json;
    Response.prototype.json = async function() {
      const result = await read.call(this);
      if (this.url.includes('/homology/alignment?') && result.group_id === 'OG0022224' &&
          new URL(this.url).searchParams.get('group_id') === result.group_id) {
        await new Promise<void>(resolve => {Object.assign(window, {releaseHeldFamily:resolve});});
      }
      return result;
    };
  });
  const section = await open(page,'SEVIR.4G143500');
  const similar = page.getByRole('checkbox',{name:'Show similar genes'});
  await expect(section).toHaveAttribute('data-orthogroup','OG0018424');
  await similar.check();
  await expect(section.locator('.msa-status')).toContainText('Alignment unavailable for OG0004500. Unexpected family or release');
  for(const id of ['family-overlay','similar-genes','similar-group'])await expect(page.locator('#'+id)).toBeHidden();
  await expect(section).not.toHaveAttribute('data-orthogroup');
  await expect(section.locator('.msa-viewer canvas')).toHaveCount(0);
  await expect(section.getByRole('button',{name:/Download|Export/})).toHaveCount(0);
  await section.getByRole('button',{name:'Retry'}).click();
  await expect(section).toHaveAttribute('data-orthogroup','OG0004500');
  await expect(section.getByRole('button',{name:'Download FASTA'})).toBeVisible();
  expect(comparisons).toBe(2);
  await page.getByLabel('Comparison orthogroup').selectOption('OG0022224');
  await page.waitForFunction(() => 'releaseHeldFamily' in window);
  await expect(section.getByRole('button',{name:/Download|Export/})).toHaveCount(0);
  await expect(similar).toBeHidden();
  await page.locator('#plot-tab-dots').click();
  await page.locator('#plot-tab-homologs').click();
  await expect(section).toHaveAttribute('data-orthogroup','OG0018424');
  await page.evaluate(async () => {
    if (!('releaseHeldFamily' in window) || typeof window.releaseHeldFamily !== 'function') throw Error('Missing delayed response');
    window.releaseHeldFamily();
    await new Promise(requestAnimationFrame);
  });
  await expect(section).toHaveAttribute('data-orthogroup','OG0018424');
  await expect(section.getByLabel('Anchor',{exact:true})).toHaveValue('Sv_SEVIR.4G143500');
});

test('comparison families retain their singleton and unavailable-alignment displays', {tag: '@prepared'}, async ({page}) => {
  await page.route('**'+route+'?**',async request => {
    const {group_id,gene,release_id} = Object.fromEntries(new URL(request.request().url()).searchParams);
    if (!['OG0004500','OG0022224'].includes(group_id)) return request.continue();
    const makeRow = (id:string) => ({key:'Zm_'+id,gene:id,species:'Zm',aligned:null,sequence:'MAC'});
    const single = group_id === 'OG0004500';
    await request.fulfill({json:{group_id,release_id,run_id:'test',columns:0,tree:null,
      alignment_state:single?'singleton':'unavailable',cohort:[{species:'Zm',name:'Zea mays'}],
      rows:single?[makeRow(gene)]:[makeRow(gene),makeRow('copy')]}});
  });
  const section = await open(page,'SEVIR.4G143500');
  await page.getByRole('checkbox',{name:'Show similar genes'}).check();
  await expect(section.locator('.msa-status')).toHaveText('Single protein; no comparative alignment.');
  await section.getByText('Protein sequences',{exact:true}).click();
  await expect(section.locator('code')).toHaveText('MAC');
  await page.getByLabel('Comparison orthogroup').selectOption('OG0022224');
  await expect(section.locator('.msa-status')).toHaveText('Full alignment unavailable.');
  await expect(section.getByRole('button',{name:/Download|Export/})).toHaveCount(0);
});

for (const fixture of [
  {name: 'PGR5', gene: 'PGR5', count: 14, width: 216, coreStart: 84, allStart: 84},
  {name: 'histone', gene: 'Zm00001d021422', count: 114, width: 192, coreStart: 56, allStart: 56},
  {name: 'OG0000003', gene: 'SEVIR.2G024700', count: 1045, width: 2410, coreStart: 1353, allStart: 1852},
]) {
  test(fixture.name + ' exports every locus in native tip order and reaches the final column', {tag: '@prepared'}, async ({page}) => {
    const calls: string[] = [];
    page.on('request', req => { if (req.url().includes(route)) calls.push(req.url()); });
    const response = page.waitForResponse(r => r.url().includes(route));
    const section = await open(page, fixture.gene);
    const data = await (await response).json();
    expect(data.rows).toHaveLength(fixture.count); expect(data.columns).toBe(fixture.width);
    const byKey = new Map<string, string>(data.rows.map((r: any) => [r.key, r.aligned]));
    function leaves(node: any): string[] { return node.children.length ? node.children.flatMap(leaves) : [node.label]; }
    const ids = data.tree ? leaves(data.tree) : data.rows.map((r: any) => r.key);
    expect(new Set(ids)).toEqual(new Set(byKey.keys()));
    const expected = ids.map((key: string) => '>' + key + '\n' + byKey.get(key) + '\n').join('');
    expect(data.rows.every((r: any) => r.aligned.length === fixture.width)).toBe(true);
    await expect(section.locator('.msa-range')).toHaveText(new RegExp('^Columns ' + fixture.coreStart + '–'));
    await page.locator('#details-menu > summary').filter({hasText:/\d+ out of \d+ Plants selected/}).click();
    await page.locator('#homolog-options').getByRole('button', {name:/^All \d+$/}).click();
    await expect(page.locator('#details-menu > summary').filter({hasText:/(\d+) out of \1 Plants selected/})).toBeFocused();
    await expect(page.locator('#homolog-options').getByRole('button', {name:/^All \d+$/})).toBeHidden();
    await expect(section.locator('.msa-status')).toBeEmpty();
    await expect(section.getByLabel('Anchor', {exact:true}).locator('option')).toHaveCount(fixture.count);
    await expect(section.locator('.msa-range')).toHaveText(new RegExp('^Columns ' + fixture.allStart + '–'));
    await expect(section.locator('summary').filter({hasText:/Inspect a residue|Whole-protein overview/i})).toHaveCount(0);
    await expect(section.getByRole('slider', {name:'Whole-protein overview'})).toBeVisible();
    if (fixture.count > 100) {
      await expect(section.getByRole('group', {name:'Alignment row navigation'})).toBeVisible();
      await expect(section.locator('.msa-viewer input[type=checkbox]')).toHaveCount(0);
    }
    await section.getByLabel('Anchor', {exact:true}).selectOption(ids.at(-1)!);
    const download = page.waitForEvent('download');
    await section.getByRole('button', {name:'Download FASTA'}).click();
    const file = await download;
    expect(file.suggestedFilename()).toBe(data.group_id + '.aligned.fasta');
    expect(await readFile((await file.path())!, 'utf8')).toBe(expected);
    await section.getByRole('button', {name:'Zoom in'}).click();
    await findInAlignment(section, ids.at(-1)!);
    await section.getByRole('slider', {name:'Whole-protein overview'}).press('End');
    await expect(section.locator('.msa-range')).toHaveText(new RegExp('–' + fixture.width + '$'));
    if (fixture.count === 1045) {
      const menu = await openDetails(page);
      const last = menu.locator('input[value="' + ids.at(-1) + '"]');
      const species = menu.locator('#homolog-options .filter-group').filter({has:page.locator('input[value="' + ids.at(-1) + '"]')});
      if (!await species.evaluate(node => (node as HTMLDetailsElement).open)) await species.locator('summary').click();
      await expect(last).toHaveAccessibleDescription(/ortholog|paralog|unresolved/i);
      await last.uncheck();
      await expect(section.locator('.msa-row-nav')).toContainText('–1044 of 1044');
      await expect(section.locator('.msa-range')).toHaveText(/–2410$/);
      await last.check();
      await expect(section.getByLabel('Anchor', {exact:true}).locator('option')).toHaveCount(1045);
      await menu.getByRole('button', {name:'Close',exact:true}).click();
    }
    await section.getByRole('button', {name:'Fit',exact:true}).click();
    await expect(section.locator('.msa-range')).toHaveText('Columns 1–' + fixture.width);
    expect(calls).toHaveLength(1);
  });
}

test('Plants/Genes filters copies, figures and downloads and restores the last hidden gene', {tag: '@prepared'}, async ({page}) => {
  const section = await open(page);
  await section.getByRole('button', {name:'Zoom in'}).click();
  const range = await section.locator('.msa-range').innerText();
  const plants = await openDetails(page);
  const firstMaize = 'Zm00001d031850', otherMaize = 'Zm00001d049883';
  const geneCheck = (gene: string) => plants.getByRole('checkbox', {name:'Include ' + gene, exact:true});
  const selectedGenes = plants.locator('#homolog-options .group-children:visible input:checked');
  const maizeCount = plants.locator('[data-species="Zm"] > summary .selection-count');
  await expect(maizeCount).toHaveText('2 of 2 selected');
  await expect(selectedGenes).toHaveCount(4);
  await expect(geneCheck(firstMaize)).toHaveAccessibleDescription('Query locus');
  await expect(geneCheck(otherMaize)).toHaveAccessibleDescription('Predicted paralog');
  const emptyPlant = plants.locator('[data-species="Pn"]');
  await expect(emptyPlant).toHaveCount(0);
  const singlePlant = plants.locator('[data-species="Sv"]');
  await expect(singlePlant.locator('input')).toHaveCount(1);
  await expect(singlePlant.locator('.bulk')).toHaveCount(0);
  const setaria = geneCheck('SEVIR.6G259600');
  const alignedSetaria = section.getByLabel('Anchor', {exact:true}).locator('option', {hasText:'SEVIR.6G259600'});
  await setaria.uncheck();
  await expect(singlePlant.locator('summary .selection-count')).toHaveText('0 of 1 selected');
  await expect(alignedSetaria).toHaveCount(0);
  await setaria.check();
  await expect(singlePlant.locator('summary .selection-count')).toHaveText('1 of 1 selected');
  await expect(alignedSetaria).toHaveCount(1);
  await geneCheck(firstMaize).press('Space');
  await expect(geneCheck(firstMaize)).toBeFocused();
  await expect(maizeCount).toHaveText('1 of 2 selected');
  await expect(selectedGenes).toHaveCount(3);
  await expect(section.getByLabel('Anchor', {exact:true}).locator('option:checked')).toContainText(firstMaize + ' (hidden gene)');
  await expect(section.locator('.msa-range')).toHaveText(range);
  await geneCheck(firstMaize).press('Escape');
  await expect(plants.locator(':scope > summary')).toBeFocused();
  for (const name of ['Download FASTA','Download Newick','Download tree SVG']) {
    if (name === 'Download tree SVG') await section.getByRole('button', {name:'Export SVG',exact:true}).click();
    const downloading = page.waitForEvent('download');
    await page.getByRole('button', {name,exact:true}).click();
    const data = await readFile((await (await downloading).path())!, 'utf8');
    expect(data).not.toContain(firstMaize); expect(data).toContain(otherMaize);
  }
  await section.getByRole('button', {name:'Export SVG',exact:true}).click();
  const dialog = page.getByRole('dialog', {name:'Export SVG'});
  await dialog.getByRole('radio', {name:'Entire MSA'}).check();
  const saving = page.waitForEvent('download');
  await dialog.getByRole('button', {name:'Export',exact:true}).click();
  const figure = await readFile((await (await saving).path())!, 'utf8');
  expect(figure).not.toContain(firstMaize); expect(figure).toContain(otherMaize);

  await openDetails(page);
  await plants.getByRole('button', {name:'Clear Zea mays genes'}).click();
  await expect(maizeCount).toHaveText('0 of 2 selected');
  await expect(selectedGenes).toHaveCount(2);
  await geneCheck(otherMaize).check();
  await expect(maizeCount).toHaveText('1 of 2 selected');
  await expect(geneCheck(firstMaize)).not.toBeChecked();
  await plants.getByRole('button', {name:'Select all Zea mays genes'}).click();
  await expect(maizeCount).toHaveText('2 of 2 selected');
  await expect(selectedGenes).toHaveCount(4);
  for (let left = 4; left > 0; left--) {
    await selectedGenes.first().uncheck();
    await expect(selectedGenes).toHaveCount(left - 1);
  }
  await expect(section.locator('.msa-status')).toContainText('All genes from the selected plants are hidden');
  await expect(maizeCount).toHaveText('0 of 2 selected');
  await expect(section.getByRole('button', {name:'Download FASTA'})).toBeHidden();
  await geneCheck(firstMaize).press('Space');
  await expect(maizeCount).toHaveText('1 of 2 selected');
  await expect(selectedGenes).toHaveCount(1);
  await expect(section.getByRole('button', {name:'Download FASTA'})).toBeVisible();
  await expect(section.locator('.msa-viewer input[type=checkbox]')).toHaveCount(0);
});

test('the frame fits the selected proteins and scrolls rows at its landscape height limit', {tag: '@prepared'}, async ({page}) => {
  await page.setViewportSize({width:1400, height:950});
  const section = await open(page);
  const frame = section.locator('.msa-viewer'), columns = section.locator('.msa-range');
  const arrows = section.getByRole('group', {name:'Alignment row navigation'});
  const up = arrows.getByRole('button', {name:'Scroll up one gene'});
  const down = arrows.getByRole('button', {name:'Scroll down one gene'});
  const height = () => frame.evaluate(el => el.getBoundingClientRect().height);
  await expect(columns).toHaveText(/^Columns 84–/);
  await expect(arrows).toBeHidden();
  const coreHeight = await height();
  expect(coreHeight).toBeLessThan(350);
  // Measure the actual overview thumb against the complete 216-column alignment.
  const bar = section.locator('canvas:has(~ svg polygon)');
  await expect.poll(() => bar.evaluate(canvas => {
    const rect = canvas.getBoundingClientRect();
    return (canvas.nextElementSibling!.getBoundingClientRect().left - rect.left) * 216 / rect.width;
  })).toBeCloseTo(83, 0);
  const plants = page.locator('#details-menu > summary');
  await plants.click(); await page.locator('#homolog-options').getByRole('button', {name:/^All \d+$/}).click();
  await expect(section.getByLabel('Anchor', {exact:true}).locator('option')).toHaveCount(14);
  await expect.poll(height).toBe(coreHeight + 10 * 17);
  await expect(arrows).toBeHidden();

  await page.setViewportSize({width:390, height:844});
  await expect(arrows).toContainText('Rows 1–3 of 14');
  await expect(columns).toHaveText(/^Columns 84–/);
  await expect.poll(() => frame.evaluate(el => Math.abs(el.clientHeight - el.clientWidth * 9 / 16))).toBeLessThan(2);
  await expect(up).toBeDisabled(); await down.click();
  await expect(arrows).toContainText('Rows 2–4 of 14');
  await up.click(); await expect(arrows).toContainText('Rows 1–3 of 14');
  const lastKey = await section.getByLabel('Anchor', {exact:true}).locator('option').last().getAttribute('value');
  await findInAlignment(section, lastKey!);
  await section.getByRole('slider', {name:'Whole-protein overview'}).press('Home');
  await expect(arrows).toContainText(/–14 of 14/);
  await expect(down).toBeDisabled(); await expect(up).toBeEnabled();
  await section.getByLabel('Anchor', {exact:true}).selectOption({index:0});
  await expect(columns).toHaveText(/^Columns 1–/);

  await page.setViewportSize({width:320, height:700});
  await section.getByRole('button', {name:'Conservation', exact:true}).click();
  await expect(arrows).toBeVisible();
  await page.setViewportSize({width:1400, height:950});
  await expect(arrows).toBeHidden();
  await expect.poll(() => section.getByTestId('track_sequence-logo').evaluate(el => el.clientHeight)).toBe(128);
  await expect.poll(height).toBeGreaterThan(coreHeight + 10 * 17);
  await expect(columns).toHaveText(/^Columns 1–/);
});

test('queries share one workspace, cache revisits and discard failed refreshes', {tag: '@prepared'}, async ({page}) => {
  let calls = 0;
  await page.route('**' + route + '?**', async req => {
    calls++;
    if (calls === 2) return req.fulfill({status:503,json:{detail:'Fixture outage'}});
    await req.continue();
  });
  const section = await open(page);
  await expect(section).toHaveCount(1);
  await expect(section.locator('.msa-range')).toContainText('Columns');
  const chooser = section.getByLabel('Query', {exact:true});
  const anchor = section.getByLabel('Anchor', {exact:true});
  await anchor.selectOption({index:0});
  const remembered = await anchor.inputValue();
  const menu = await openDetails(page);
  await menu.getByRole('checkbox', {name:'Include Zm00001d049883',exact:true}).uncheck();
  await menu.getByRole('button', {name:'Close',exact:true}).click();
  await chooser.selectOption('1');
  await expect(section.getByText(/Fixture outage/)).toBeVisible();
  await expect(section.getByRole('button', {name:'Download FASTA'})).toHaveCount(0);
  await expect(section.locator('.msa-viewer canvas')).toHaveCount(0);
  await section.getByRole('button', {name:'Retry'}).click();
  await expect(section.locator('.msa-range')).toContainText('Columns');
  await openDetails(page);
  const maize = menu.locator('#homolog-options [data-species="Zm"]');
  await expect(maize.locator('input')).toHaveCount(1);
  await expect(maize.locator('summary .selection-count')).toHaveText('1 of 1 selected');
  await expect(maize.locator('.bulk')).toHaveCount(0);
  await expect(maize.getByRole('checkbox')).toHaveAccessibleDescription(/query locus|ortholog|paralog|unresolved/i);
  await chooser.selectOption('0');
  await expect(anchor).toHaveValue(remembered);
  await openDetails(page);
  await expect(menu.getByRole('checkbox', {name:'Include Zm00001d049883',exact:true})).not.toBeChecked();
  await expect(maize.locator('summary .selection-count')).toHaveText('1 of 2 selected');
  await expect(menu.locator('#homolog-options .group-children:visible input:checked')).toHaveCount(3);
  expect(calls).toBe(3);
});

test('a late shared column fills the window back from the final residue', {tag: '@prepared'}, async ({page}) => {
  await page.setViewportSize({width:390, height:844});
  const query = 'A'.repeat(32), fragment = '-'.repeat(29) + 'CDE';
  await page.route('**' + route + '?**', async req => {
    const {gene,release_id,group_id} = Object.fromEntries(new URL(req.request().url()).searchParams);
    return req.fulfill({json:{group_id,release_id,run_id:'test',columns:32,tree:null,alignment_state:'available',
      cohort:[{species:'Zm',name:'Zea mays'}], rows:[{key:'Zm_'+gene,gene,species:'Zm',aligned:query},
        {key:'Zm_fragment',gene:'fragment',species:'Zm',aligned:fragment}]}});
  });
  const section = await open(page);
  const range = section.locator('.msa-range'), msa = section.getByTestId('msa_canvas');
  await expect(section.getByRole('slider', {name:'Whole-protein overview'})).toBeVisible();
  const width = (await msa.boundingBox())!.width;
  const narrowStart = 33 - Math.ceil(width / 16);
  expect(narrowStart).toBeGreaterThan(1);
  expect(narrowStart).toBeLessThan(30);
  await expect(range).toHaveText('Columns ' + narrowStart + '–32');
  const bar = section.locator('canvas:has(~ svg polygon)');
  await expect.poll(() => bar.evaluate(canvas => {
    const rect = canvas.getBoundingClientRect(), thumb = canvas.nextElementSibling!.getBoundingClientRect();
    return Math.abs(thumb.right - rect.right);
  })).toBeLessThan(1);
  await page.setViewportSize({width:1400, height:950});
  await expect(range).toHaveText('Columns 1–32');
  await expect(section.getByRole('img', {name:'Whole-protein overview'})).toBeVisible();
  await expect(bar).toBeVisible();
  await page.setViewportSize({width:390, height:844});
  await expect(range).toHaveText('Columns ' + narrowStart + '–32');
  const downloading = page.waitForEvent('download');
  await section.getByRole('button', {name:'Download FASTA'}).click();
  const file = await readFile((await (await downloading).path())!, 'utf8');
  expect(file).toContain('\n' + query + '\n');
  expect(file).toContain('\n' + fragment + '\n');
  await section.getByRole('slider', {name:'Whole-protein overview'}).press('Home');
  await expect(range).toHaveText(/^Columns 1–/);
});

test('labels-only alignment retains gap-only columns, duplicate loci and ambiguity', {tag: '@prepared'}, async ({page}) => {
  await page.route('**' + route + '?**', async req => {
    const {gene,release_id,group_id} = Object.fromEntries(new URL(req.request().url()).searchParams);
    const query = 'A-XDK'.repeat(36), other = 'A-KDE'.repeat(36);
    return req.fulfill({json:{group_id,release_id,run_id:'test',columns:query.length,tree:null,alignment_state:'available',
      cohort:[{species:'Zm',name:'Zea mays'}], rows:[{key:'Zm_'+gene,gene,species:'Zm',aligned:query},
        {key:'Zm_copy',gene:'copy',species:'Zm',aligned:query},{key:'Zm_other',gene:'other',species:'Zm',aligned:other}]}});
  });
  const section = await open(page);
  const tile = section.getByTestId('msa_canvas').locator('canvas').first();
  // Read the actual residue raster before row highlighting is composited.
  // The 'other' locus is on row three. Column five has E against anchor K.
  const pixel = (col: number) => tile.evaluate((canvas: HTMLCanvasElement, col) => {
    const scale = canvas.width / parseFloat(canvas.style.width);
    return Array.from(canvas.getContext('2d')!.getImageData(Math.floor(((col - 1) * 12 + 1) * scale), Math.floor(35 * scale), 1, 1).data).slice(0,3);
  }, col);
  await expect.poll(() => pixel(1)).toEqual([228,240,229]);
  await expect.poll(() => pixel(2)).toEqual([229,229,229]);
  await expect.poll(() => pixel(3)).toEqual([244,234,248]);
  await expect.poll(() => pixel(5)).toEqual([255,217,183]);
  const logo = section.getByTestId('track_sequence-logo'), ruler = section.getByTestId('track_position-ruler');
  for (const title of ['Sequence logo', 'Position']) {
    await expect(section.getByText(title, {exact:true})).toBeHidden();
    await expect(section.getByRole('button', {name:'Hide ' + title + ' track'})).toHaveCount(0);
    await expect(section.getByRole('button', {name:title + ' track menu'})).toHaveCount(0);
  }
  await expect(logo).toBeVisible();
  await expect(ruler).toBeVisible();
  expect((await logo.boundingBox())!.height).toBe(128);
  expect((await logo.boundingBox())!.y).toBeLessThan((await ruler.boundingBox())!.y);
  const logoTile = logo.locator('canvas').first();
  // The first column is conserved A, the second is entirely gaps.
  await expect.poll(() => logoTile.evaluate((canvas: HTMLCanvasElement) => {
    const cell = Math.round(12 * canvas.width / parseFloat(canvas.style.width));
    const hasInk = (x: number) => canvas.getContext('2d')!.getImageData(x + 1, 0, cell - 2, canvas.height).data
      .some((value, i) => i % 4 === 3 && value > 0);
    return [hasInk(0), hasInk(cell)];
  })).toEqual([true, false]);
  // The native overview canvas and its draggable thumb sit above the viewport polygon.
  const bar = section.locator('canvas:has(~ svg polygon)');
  const box = (await bar.boundingBox())!;
  expect(box.height).toBe(40);
  const overviewPixel = (column: number, row: number) => bar.evaluate((canvas: HTMLCanvasElement, [c,r]) => {
    const pixel = canvas.getContext('2d')!.getImageData(Math.floor((c - 0.5) * canvas.width / 180), Math.floor((r - 0.5) * canvas.height / 3), 1, 1);
    return Array.from(pixel.data).slice(0, 3);
  }, [column,row]);
  await expect.poll(() => overviewPixel(1,3)).toEqual([35,131,79]);
  await expect.poll(() => overviewPixel(2,3)).toEqual([229,229,229]);
  await expect.poll(() => overviewPixel(5,3)).toEqual([227,108,19]);
  await expect(section.getByText(/Native tree unavailable/)).toBeVisible();
  await expect(section.getByRole('button', {name:'Download Newick'})).toHaveCount(0);
  await section.getByLabel('Anchor', {exact:true}).selectOption('Zm_other');
  await expect.poll(() => pixel(5)).toEqual([228,240,229]);
  await expect.poll(() => overviewPixel(5,3)).toEqual([35,131,79]);
  // The third protein supplies the only E at column five. Removing it must
  // change the actual logo raster and keep its hidden anchor usable for colour.
  const logoColumn = () => logoTile.evaluate((canvas: HTMLCanvasElement) => {
    const cell = Math.round(12 * canvas.width / parseFloat(canvas.style.width));
    return Array.from(canvas.getContext('2d')!.getImageData(4 * cell, 0, cell, canvas.height).data).join(',');
  });
  const mixedLogo = await logoColumn();
  const menu = await openDetails(page);
  await menu.getByRole('checkbox', {name:'Include other',exact:true}).uncheck();
  await menu.getByRole('button', {name:'Close',exact:true}).click();
  await expect.poll(logoColumn).not.toBe(mixedLogo);
  await expect.poll(() => overviewPixel(5,1)).toEqual([227,108,19]);
  await bar.click({position:{x:box.width - 2, y:box.height - 3}});
  await expect(section.locator('.msa-range')).toHaveText(/–180$/);
});

test('the top selector represents residues between pixels across the full family', {tag: '@prepared'}, async ({page}) => {
  const columns = 2002;
  await page.route('**' + route + '?**', async req => {
    const {gene,release_id,group_id} = Object.fromEntries(new URL(req.request().url()).searchParams);
    const rows = Array.from({length: 42}, (_, index) => {
      const name = index ? 'copy' + index : gene;
      return {key:'Zm_' + name, gene:name, species:'Zm', aligned:(index % 2 ? 'AC' : 'AA').repeat(columns / 2)};
    });
    return req.fulfill({json:{group_id, release_id, run_id:'test', columns, rows, tree:null,
      alignment_state:'available', cohort:[{species:'Zm',name:'Zea mays'}]}});
  });
  const section = await open(page);
  const bar = section.getByRole('slider', {name:'Whole-protein overview'});
  await expect(bar).toBeVisible();
  // Every 2 × 2 bin has three green matches and one orange difference, even between sampled rows and columns.
  await expect.poll(() => bar.evaluate((canvas: HTMLCanvasElement) =>
    Array.from(canvas.getContext('2d')!.getImageData(Math.floor(canvas.width / 2), 10, 1, 1).data).slice(0,3),
  )).toEqual([83,125,64]);
  await bar.press('End');
  await expect(bar).toHaveAttribute('aria-valuetext', /–2002 of 2002$/);
  await bar.press('Home');
  await expect(bar).toHaveAttribute('aria-valuenow','1');
  await bar.press('ArrowRight');
  await expect(bar).toHaveAttribute('aria-valuenow','2');
});

test('immutable release identity is required for a full family', {tag: '@prepared'},async ({request})=>{
  expect((await request.get(route + '?group_id=OG0012283&release_id=stale')).status()).toBe(409);
  const release = (await (await request.get('/api/v2/release')).json()).release_id;
  const exact = await request.get(route, {params:{release_id:release,gene:'SEVIR.6G259600'}});
  expect(exact.ok()).toBe(true);
  expect((await exact.json()).group_id).toBe('OG0012283');
  const lower = await request.get(route, {params:{release_id:release,gene:'sevir.6g259600'}});
  expect(lower.status()).toBe(404);
  const members = await request.get('/api/v2/relationships', {params:{gene_id:'sevir.6g259600'}});
  expect((await members.json()).typed_relationships).toEqual([]);
});

test('the alignment toolbar finds and exports the loaded family on a phone', {tag: '@prepared'}, async ({page}) => {
  await page.setViewportSize({width:390,height:844});
  const calls: string[] = [];
  page.on('request', req => { if (req.url().includes(route)) calls.push(req.url()); });
  const section = await open(page);
  const controls = section.getByRole('group', {name:'Alignment controls'});
  const find = controls.getByRole('button', {name:'Find', exact:true});
  const field = controls.getByLabel('Find locus or column', {exact:true});
  await expect(controls.getByRole('button', {name:'Zoom out'})).toHaveText('−');
  await expect(controls.getByRole('button', {name:'Zoom in'})).toHaveText('+');
  await expect(controls.getByRole('button')).toHaveText(['−','+','Fit','Find','Conservation','Export SVG','Download Newick','Download FASTA','↑','↓']);
  await controls.getByRole('button', {name:'Download Newick'}).focus();
  await page.keyboard.press('Tab'); await expect(controls.getByRole('button', {name:'Download FASTA'})).toBeFocused();
  for (const width of [320, 700, 390]) {
    await page.setViewportSize({width,height:844});
    for (const name of ['Find','Conservation','Export SVG','Download Newick','Download FASTA']) {
      const button = controls.getByRole('button', {name,exact:true});
      await expect(button).toBeVisible();
      const box = (await button.boundingBox())!;
      expect(box.x).toBeGreaterThanOrEqual(0); expect(box.x + box.width).toBeLessThanOrEqual(width);
    }
  }
  await find.click(); await expect(field).toBeFocused();
  await field.fill('unknown-locus');
  await field.press('Enter'); await expect(controls.getByRole('status')).toContainText('No visible locus');
  await field.fill('sevir.6g259600');
  await expect(controls.locator('datalist option')).toHaveText('SEVIR.6G259600');
  await field.press('Enter'); await expect(find).toBeFocused();
  await expect(field).toBeHidden();
  await find.click(); await field.fill('216'); await field.press('Enter');
  await expect(section.locator('.msa-range')).toHaveText(/–216$/);
  const conservation = controls.getByRole('button', {name:'Conservation',exact:true});
  await expect(conservation).toHaveAttribute('aria-pressed','false');
  await conservation.click(); await expect(conservation).toHaveAttribute('aria-pressed','true');
  await expect(section.getByTestId('track_conservation')).toBeVisible();
  await find.click(); await field.press('Escape'); await expect(field).toBeHidden(); await expect(find).toBeFocused();
  const newick = page.waitForEvent('download');
  await controls.getByRole('button', {name:'Download Newick'}).click();
  const treeFile = await newick;
  expect(treeFile.suggestedFilename()).toBe('OG0012283.nwk');
  const tree = await readFile((await treeFile.path())!, 'utf8');
  expect(tree.trim()).toMatch(/;$/);
  expect([...tree.matchAll(/(?:\(|,)((?:Sv|Sb|Zm)_[^:,()]+):/g)].map(hit => hit[1]).sort()).toEqual([
    'Sb_Sobic.007G161500','Sv_SEVIR.6G259600','Zm_Zm00001d031850','Zm_Zm00001d049883',
  ]);
  await controls.getByRole('button', {name:'Export SVG',exact:true}).click();
  const dialog = page.getByRole('dialog', {name:'Export SVG'});
  await expect(dialog.getByRole('radio', {name:'Current viewport only'})).toBeChecked();
  await dialog.getByRole('radio', {name:'Entire MSA'}).check();
  const svg = page.waitForEvent('download');
  await dialog.getByRole('button', {name:'Export', exact:true}).click();
  const xml = await readFile((await (await svg).path())!, 'utf8');
  const figure = await page.evaluate(source => {
    const doc = new DOMParser().parseFromString(source, 'image/svg+xml');
    return {tag:doc.documentElement.localName, panels:[...doc.querySelectorAll('[id]')].map(el => el.id),
      labels:[...doc.querySelectorAll('text')].map(el => el.textContent)};
  }, xml);
  expect(figure.tag).toBe('svg'); expect(figure.panels).toContain('tracks-panel');
  expect(figure.labels).toContain('S. viridis'); expect(figure.labels).toContain('Conservation');
  expect(figure.labels).not.toContain('Sequence logo'); expect(figure.labels).not.toContain('Position');
  expect(calls).toHaveLength(1);
});

test('the tree and residues share row baselines during vertical scroll and zoom', {tag: '@prepared'}, async ({page}) => {
  // Observe text positions on the real tree and MSA canvases. Use the current
  // CSS position of each tile so the assertion also covers vertical scrolling.
  await page.addInitScript(() => {
    const labels = new WeakMap<HTMLCanvasElement, Set<number>>();
    (window as any).paintedRows = labels;
    const draw = CanvasRenderingContext2D.prototype.fillText;
    CanvasRenderingContext2D.prototype.fillText = function(text, x, y, max) {
      const tile = this.canvas;
      if (tile.closest('.msa-viewer') && (text.length === 1 || text.includes(' · '))) {
        const m = this.getTransform();
        let lines = labels.get(tile);
        if (!lines) { lines = new Set(); labels.set(tile, lines); }
        lines.add(m.b*x + m.d*y + m.f);
      }
      draw.call(this, text, x, y, max);
    };
  });
  const section = await open(page, 'Zm00001d021422');
  await page.locator('#details-menu > summary').filter({hasText:/\d+ out of \d+ Plants selected/}).click();
  await page.locator('#homolog-options').getByRole('button', {name:/^All \d+$/}).click();
  const msa = section.getByTestId('msa_canvas');
  await expect(msa).toBeVisible();
  async function alignmentError() {
    return msa.evaluate(msa => {
      const pos = msa.getBoundingClientRect();
      const ys = (nodes: HTMLCanvasElement[]) => nodes.flatMap(canvas => {
        const box = canvas.getBoundingClientRect();
        const baselines: number[] = [...((window as any).paintedRows.get(canvas) || [])];
        return baselines.map(y => box.top + y * box.height / canvas.height).filter(y => y > pos.top+1 && y < pos.bottom-1);
      });
      const tree = ys(Array.from(document.querySelectorAll<HTMLCanvasElement>('.msa-viewer canvas')).filter(c => {
        const box = c.getBoundingClientRect();
        return box.right <= pos.left && box.width > 100 && box.height >= 256;
      }));
      const residues = ys([...msa.querySelectorAll('canvas')]);
      return tree.length > 4 && residues.length ? Math.max(...tree.map(t => Math.min(...residues.map(y => Math.abs(t-y))))) : 999;
    });
  }
  await expect.poll(alignmentError).toBeLessThan(1);
  await section.getByRole('button', {name:'Zoom in'}).click();
  const beforeScroll = await section.locator('.msa-range').innerText();
  await msa.dispatchEvent('wheel', {deltaY:680,deltaX:160});
  await expect(section.locator('.msa-range')).not.toHaveText(beforeScroll);
  await expect.poll(alignmentError).toBeLessThan(1);
});

test('the compact tree draws and picks italic taxa at the shortened leader ends', {tag: '@prepared'}, async ({page}) => {
  await page.setViewportSize({width:1400,height:950});
  await page.addInitScript(() => {
    const proto = CanvasRenderingContext2D.prototype;
    const {moveTo, lineTo, fillText} = proto;
    let start = 0, length = 0;
    proto.moveTo = function(x, y) { start = x; moveTo.call(this, x, y); };
    proto.lineTo = function(x, y) { length = x - start; lineTo.call(this, x, y); };
    proto.fillText = function(text, x, y, max) {
      if (/ortholog|paralog|unresolved|\bquery\b|\banchor\b/i.test(text) && this.canvas.closest('.msa-viewer'))
        (window as any).paintedTreeRole = text;
      if (text.includes('⚓') && this.canvas.closest('.msa-viewer')) (window as any).paintedAnchor = text.trim();
      if (text === 'S. viridis' && this.canvas.closest('.msa-viewer')) {
        const canvas = this.canvas, font = this.font, transform = this.getTransform();
        const leader = length * transform.a, tipX = start * transform.a + transform.e;
        const textX = (x + this.measureText(text).width / 2) * transform.a + transform.e;
        const textY = (y - 4) * transform.d + transform.f;
        (window as any).tipGeometry = () => {
          const rect = canvas.getBoundingClientRect(), scale = rect.width / canvas.width;
          const ctx = document.createElement('canvas').getContext('2d')!;
          ctx.font = '14px sans-serif';
          const natural = 405 - 4 - tipX * scale - ctx.measureText('SEVIR.6G259600 · Setaria viridis').width;
          return {font, ratio:leader * scale / natural, x:rect.left + textX * scale, y:rect.top + textY * scale};
        };
      }
      fillText.call(this, text, x, y, max);
    };
  });
  const section = await open(page);
  const menu = await openDetails(page);
  await expect(menu.getByRole('checkbox', {name:'Include SEVIR.6G259600'})).toHaveAccessibleDescription('Predicted ortholog');
  await menu.getByRole('button', {name:'Close',exact:true}).click();
  await page.waitForFunction(() => !!(window as any).tipGeometry);
  await section.locator('.msa-viewer').scrollIntoViewIfNeeded();
  expect(await page.evaluate(() => (window as any).paintedAnchor)).toBe('⚓︎');
  const tip = await page.evaluate(() => (window as any).tipGeometry());
  expect(tip.font).toContain('italic');
  expect(tip.ratio).toBeCloseTo(0.30, 2);
  await page.mouse.move(tip.x, tip.y);
  await expect(page.getByRole('tooltip').locator('i')).toHaveText('S. viridis');
  await expect(page.getByRole('tooltip')).toHaveText('SEVIR.6G259600 · S. viridis');
  expect(await page.evaluate(() => (window as any).paintedTreeRole)).toBeUndefined();
  await page.mouse.click(tip.x, tip.y);
  await expect(page.getByRole('menu').locator('i')).toHaveText('S. viridis');
});

test('the mobile workspace fits the viewport and a hidden plant can remain the anchor', {tag: '@prepared'}, async ({page}) => {
  await page.setViewportSize({width:390,height:844});
  const section = await open(page);
  const anchor = section.getByLabel('Anchor', {exact:true});
  await page.locator('#details-menu > summary').filter({hasText:/\d+ out of \d+ Plants selected/}).click();
  const nonCoreCount = page.locator('#homolog-options [data-species="Ag"] > summary .selection-count');
  await expect(nonCoreCount).toHaveText('0 of 3 selected');
  await page.locator('#homolog-options').getByRole('button', {name:/^All \d+$/}).click();
  await page.locator('#details-menu > summary').filter({hasText:/(\d+) out of \1 Plants selected/}).click();
  await expect(nonCoreCount).toHaveText('3 of 3 selected');
  const plantNames = page.locator('#homolog-options .filter-group > summary i');
  await expect(plantNames).toHaveText([
    'Setaria viridis', 'Sorghum bicolor', 'Zea mays',
    'Andropogon gerardii', 'Cenchrus americanus', 'Cenchrus purpureus',
    'Saccharum spontaneum', 'Setaria italica', 'Themeda triandra',
  ]);
  for (const name of await plantNames.all()) {
    await expect(name).toHaveCSS('font-style', 'italic');
  }
  await page.locator('#homolog-options').getByRole('button', {name:'Close',exact:true}).click();
  await expect(page.locator('#details-menu > summary')).toBeFocused();
  await expect(page.locator('#homolog-options').getByRole('button', {name:'Core 3'})).toBeHidden();
  const key = await anchor.locator('option').evaluateAll(opts => (opts as HTMLOptionElement[]).find(o => o.value.startsWith('Ca_'))!.value);
  await anchor.selectOption(key);
  await page.locator('#details-menu > summary').filter({hasText:/(\d+) out of \1 Plants selected/}).click();
  await page.locator('#homolog-options').getByRole('button', {name:'Core 3'}).click();
  await expect(page.locator('#details-menu > summary').filter({hasText:/\d+ out of \d+ Plants selected/})).toBeFocused();
  await expect(page.locator('#homolog-options').getByRole('button', {name:'Close',exact:true})).toBeHidden();
  await expect(anchor).toHaveValue(key);
  await expect(anchor.locator('option:checked')).toContainText('hidden plant');
  for (const [width, height] of [[390,844], [844,390], [1400,950]]) {
    await page.setViewportSize({width, height});
    await expect.poll(async () => {
      const box = (await section.locator('.msa-viewer').boundingBox())!;
      return box.x >= 0 && box.x + box.width <= width && box.height <= Math.ceil(box.width * 9 / 16) + 2;
    }).toBe(true);
  }
  await anchor.selectOption({label:'SEVIR.6G259600'});
  await section.getByRole('button', {name:'Export SVG',exact:true}).click();
  const download = page.waitForEvent('download');
  await page.getByRole('dialog', {name:'Export SVG'}).getByRole('button', {name:'Download tree SVG'}).click();
  const tree = await readFile((await (await download).path())!, 'utf8');
  expect(tree).toContain('SEVIR.6G259600');
  expect(tree).toContain('<tspan font-style="italic">S. viridis</tspan>');
  expect(tree).not.toContain('Setaria viridis');
  const tips = await page.evaluate(xml => Array.from(new DOMParser().parseFromString(xml, 'image/svg+xml').querySelectorAll('text'),
    tip => ({label:tip.getAttribute('aria-label'), text:tip.textContent})), tree);
  expect(tips.map(tip => tip.text).join(' ')).not.toMatch(/ortholog|paralog|unresolved|query|anchor/i);
  expect(tips.filter(tip => tip.text?.includes('⚓'))).toEqual([
    {label:'SEVIR.6G259600 · S. viridis · Anchor', text:'SEVIR.6G259600 · S. viridis · ⚓︎'},
  ]);
});

for (const width of [390, 1280]) {
  test('the shared plant menu remains accessible below the alignment at ' + width + 'px', {tag: '@prepared'}, async ({page}) => {
    await page.setViewportSize({width, height:900});
    const section = await open(page);
    const menu = await openDetails(page);
    const maize = menu.getByRole('checkbox', {name:'Include Zm00001d049883', exact:true});
    await expect(maize).toHaveAccessibleDescription('Predicted paralog');
    await expect(page.locator('#controls > #details-menu')).toHaveCount(1);
    await expect(section.locator('.msa-toolbar details')).toHaveCount(0);
    await maize.scrollIntoViewIfNeeded();
    expect(await maize.evaluate(check => {
      const box = check.getBoundingClientRect();
      const viewer = document.querySelector('.msa-viewer')!.getBoundingClientRect();
      return box.top >= viewer.bottom && document.elementFromPoint(box.x+box.width/2,box.y+box.height/2) === check;
    })).toBe(true);
    await maize.uncheck();
    await maize.press('Space');
    await expect(maize).toBeChecked();
    await maize.press('Escape');
    await expect(menu.locator(':scope > summary')).toBeFocused();
    await expect(section).not.toContainText(/OG\d+\s*·\s*\d+ loci\s*·\s*\d+ alignment columns/);
    await section.getByRole('slider', {name:'Whole-protein overview'}).press('Home');
    await expect(section.locator('.msa-range')).toHaveText(/^Columns 1–/);
    await expect(section.locator('.msa-viewer input[type=checkbox]')).toHaveCount(0);
  });
}

test('the same Plants/Genes control shows gene relationships on expression and Homologs views', {tag: '@prepared'}, async ({page}) => {
  await page.goto('/?genes=Zm00001d031850');
  await expect(page.locator('#status')).toContainText('1 of 1');
  const summary = page.locator('#details-menu > summary');
  await expect(summary).toHaveAccessibleName(/^Plants\/Genes\b/);
  const trigger = await summary.elementHandle();
  const overlay = page.locator('#family-overlay');
  if (!await overlay.isChecked()) await overlay.check();
  await summary.click();
  const group = page.locator('#species-options .filter-group').filter({has:page.locator('summary[data-selection-key="loci:Zm"]')});
  await group.locator('summary').click();
  const expressionCopy = group.locator('label').filter({hasText:'Zm00001d049883'});
  await expect(expressionCopy).toContainText(/predicted paralog/i);
  await page.locator('#plot-tab-homologs').click();
  await expect(page.locator('.msa-range')).toContainText('Columns');
  const menu = await openDetails(page);
  expect(await summary.evaluate((current, previous) => current === previous, trigger)).toBe(true);
  await expect(summary).toHaveAccessibleName(/^Plants\/Genes\b/);
  await expect(menu.getByRole('checkbox', {name:'Include Zm00001d049883'})).toHaveAccessibleDescription(/predicted paralog/i);
  await expect(menu.getByRole('checkbox', {name:'Include SEVIR.6G259600'})).toHaveAccessibleDescription(/predicted ortholog/i);
  await expect(menu.locator('#homolog-options')).toContainText('Relationships to Zm00001d031850');
  await expect(page.locator('.msa-toolbar details, .msa-viewer input[type="checkbox"]')).toHaveCount(0);
  await page.locator('#plot-tab-dots').click();
  await expect(page.locator('#plant-selection-count')).toBeVisible();
  await expect(page.locator('#homolog-options')).toBeHidden();
  await expect(summary).toHaveAccessibleName(/^Plants\/Genes\b/);
});

test('relationship details retry and follow the query locus across copies in one family', {tag: '@prepared'}, async ({page}) => {
  const first = 'Zm00001d031850', second = 'Zm00001d049883';
  const lookedUp: string[] = [];
  await page.route('**/api/v2/homology?**', async route => {
    lookedUp.push(new URL(route.request().url()).searchParams.get('gene')!);
    if (lookedUp.length === 1) return route.fulfill({status:503, json:{detail:'Fixture outage'}});
    await route.continue();
  });
  await page.goto('/?genes=' + first + ',' + second);
  await expect(page.locator('#status')).toContainText('2 of 2');
  await page.locator('#plot-tab-homologs').click();
  const section = page.locator('.homolog-workspace'), menu = await openDetails(page);
  await expect(menu).toContainText('Relationship details unavailable.');
  await expect(section.locator('.msa-viewer')).toBeVisible();
  await menu.getByRole('button', {name:'Retry'}).click();
  const gene = (id: string) => menu.getByRole('checkbox', {name:'Include ' + id, exact:true});
  await expect(gene(second)).toHaveAccessibleDescription('Predicted paralog');
  const close = menu.getByRole('button', {name:'Close', exact:true});
  await close.click();
  await section.getByLabel('Anchor', {exact:true}).selectOption('Zm_' + second);
  await openDetails(page);
  await expect(gene(second)).toHaveAccessibleDescription('Predicted paralog');
  await close.click();
  await section.getByLabel('Query', {exact:true}).selectOption('1');
  await openDetails(page);
  await expect(gene(second)).toHaveAccessibleDescription('Query locus');
  await expect(gene(first)).toHaveAccessibleDescription('Predicted paralog');
  expect(lookedUp).toEqual([first, first, second]);
});
