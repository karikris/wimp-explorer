import assert from 'node:assert/strict';
import { readdir, readFile } from 'node:fs/promises';
import { join, relative } from 'node:path';
import { chromium } from 'playwright';

const [reference, candidate] = process.argv.slice(2);
if (!reference || !candidate) throw Error('Supply reference and candidate capture directories');

async function files(root) {
  const items = await readdir(root, { recursive: true, withFileTypes: true });
  return items.filter(item => item.isFile()).map(item => relative(root, join(item.parentPath, item.name))).sort();
}
function canonicalSvg(xml) {
  // JBrowse assigns one random suffix to its three clipping paths on every export.
  const ids = Array.from(xml.matchAll(/<clipPath id="((?:tracks|tree|msa)-[^"]+)"/g), match => match[1]);
  assert.equal(ids.length, 3);
  for (const id of ids) {
    assert(xml.includes('url(#' + id + ')'));
    xml = xml.replaceAll(id, id.split('-')[0] + '-clip-id');
  }
  return xml;
}
const expected = await files(reference);
assert.equal(expected.length, 38);
assert.deepEqual(await files(candidate), expected);
const browser = await chromium.launch();
try {
  const page = await browser.newPage();
  await page.route('https://wimp-parity.invalid/', route => route.fulfill({body:'<!doctype html>',contentType:'text/html'}));
  await page.goto('https://wimp-parity.invalid/');
  for (const path of expected) {
    const [a,b] = await Promise.all([reference,candidate].map(root => readFile(join(root, path))));
    if (path.endsWith('.png')) {
      const pixels = await page.evaluate(async input => Promise.all(input.map(async base64 => {
        const img = new Image();
        img.src = 'data:image/png;base64,' + base64;
        await img.decode();
        const canvas = document.createElement('canvas');
        canvas.width = img.naturalWidth; canvas.height = img.naturalHeight;
        const ctx = canvas.getContext('2d');
        ctx.drawImage(img,0,0);
        const digest = await crypto.subtle.digest('SHA-256',ctx.getImageData(0,0,canvas.width,canvas.height).data);
        return [canvas.width,canvas.height,Array.from(new Uint8Array(digest))];
      })), [a,b].map(x => x.toString('base64')));
      assert.deepEqual(pixels[0],pixels[1],path);
    } else if (path.endsWith('homologs/figure.svg')) {
      assert.equal(canonicalSvg(a.toString()), canonicalSvg(b.toString()), path);
    } else {
      assert(a.equals(b),path);
    }
  }
  console.log(expected.length + ' matching screenshots, figure exports, plot geometries and data downloads');
} finally {
  await browser.close();
}
