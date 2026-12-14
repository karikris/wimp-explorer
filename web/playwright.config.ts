import {defineConfig} from '@playwright/test';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';

const web=fileURLToPath(new URL('./',import.meta.url));

const external = process.env.WIMP_BASE_URL;
const target = process.env.WIMP_BROWSER_TARGET ?? (external ? 'prepared' : 'synthetic');
if (!['inventory', 'synthetic', 'prepared'].includes(target)) throw Error('Unknown browser target: ' + target);
const port = process.env.WIMP_TEST_PORT ?? '8000';
const origin = external || 'http://127.0.0.1:' + port;
const report = process.env.WIMP_BROWSER_REPORT_DIR;
const inventory = target === 'inventory';
const command = 'cd .. && exec uv run --no-sync wimp serve --host 127.0.0.1 --port "$WIMP_TEST_PORT" --release "${WIMP_TEST_RELEASE:-.local/ci}"';
export default defineConfig({
  testDir: join(web,'tests'),
  projects: [
    {name: target, use:{browserName:'chromium'}, grep: inventory ? undefined : new RegExp('@(' + target + '|both)\\b')},
    ...(target !== 'inventory' ? [{name:`${target}-firefox`,use:{browserName:'firefox' as const},grep:new RegExp(`(?=.*@(${target}|both)\\b)(?=.*@cross-browser\\b)`)}] : []),
  ],
  globalSetup: inventory ? undefined : join(web,'scripts/browser-preflight.mjs'),
  forbidOnly: Boolean(process.env.CI || report),
  use: {baseURL: origin, navigationTimeout: external ? 60000 : 30000, trace: report ? 'retain-on-failure' : 'off'},
  expect: {timeout: external ? 15000 : 5000},
  workers: 3,
  retries: 0,
  reporter: report ? [['list'], ['json', {outputFile: join(report, 'playwright.json')}]] : 'list',
  outputDir: report ? join(report, 'test-results') : join(web,'test-results'),
  webServer: external || inventory ? undefined : {
    cwd: web,
    command: command + (report ? ' > "$WIMP_BROWSER_REPORT_DIR/server.log" 2>&1' : ''),
    env: {WIMP_ALLOW_STAGING: '1', WIMP_TEST_PORT: port},
    url: origin + '/readyz', reuseExistingServer: !(process.env.CI || report),
  },
  timeout: 60000,
});
