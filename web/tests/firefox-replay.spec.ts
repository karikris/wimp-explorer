import {expect,test} from '@playwright/test';

test.use({browserName:'firefox'});
 test('loads the abundance tab directly',{tag:'@synthetic'},async({page})=>{
  const errors:string[]=[];
  page.on('pageerror',err=>errors.push(err.message));
  await page.goto('/?'+new URLSearchParams({genes:'ZmSYNTHETIC0',selection:JSON.stringify({
   release_id:'SYNTHETIC-CI-ONLY',plot:'abundance_dots',datasets:['chote_rna']})}));
  await expect(page.locator('#plot-tab-abundance_dots')).toHaveAttribute('aria-selected','true');
  await expect(page.locator('.measurement-point').first()).toBeVisible();
  expect(errors).toEqual([]);
 });
