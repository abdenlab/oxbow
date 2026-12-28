// Run bench/kernel.html in headless Chromium and print the timings.
//
//   npm run bench
//
// Uses `playwright-core` (a dev dependency) and a Chromium:
// Playwright's own (`npx playwright-core install chromium-headless-shell`),
// or the binary named by CHROME. To compare with another commit, first run
// `scripts/bench-baseline.sh <ref>`.
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { extname, join } from "node:path";
import { homedir } from "node:os";
import { readdirSync, existsSync } from "node:fs";

const { chromium } = await import("playwright-core");
const root = new URL("../", import.meta.url).pathname;
const types = { ".html": "text/html", ".mjs": "text/javascript", ".js": "text/javascript", ".wasm": "application/wasm" };
const server = createServer(async (req, res) => {
  try {
    const path = decodeURIComponent(req.url.split("?")[0]);
    const body = await readFile(join(root, path));
    res.writeHead(200, { "content-type": types[extname(path)] ?? "application/octet-stream" });
    res.end(body);
  } catch {
    res.writeHead(404);
    res.end();
  }
}).listen(0);

function playwrightChromium() {
  const cache = join(homedir(), process.platform === "darwin" ? "Library/Caches/ms-playwright" : ".cache/ms-playwright");
  if (!existsSync(cache)) return undefined;
  const dirs = readdirSync(cache).filter((d) => d.startsWith("chromium_headless_shell-")).sort();
  if (!dirs.length) return undefined;
  const dir = join(cache, dirs.at(-1));
  const sub = readdirSync(dir).find((d) => d.startsWith("chrome-headless-shell"));
  return sub ? join(dir, sub, "chrome-headless-shell") : undefined;
}

const browser = await chromium.launch({ executablePath: process.env.CHROME ?? playwrightChromium() });
const page = await browser.newPage();
page.on("pageerror", (e) => {
  console.error("page error:", e.message);
  process.exit(1);
});
await page.goto(`http://localhost:${server.address().port}/bench/kernel.html`);
await page.waitForFunction(() => document.getElementById("out").textContent !== "running", null, { timeout: 300_000 });
const rows = JSON.parse(await page.textContent("#out"));
console.log(`browser: Chromium ${browser.version()}; median of 9 runs`);
for (const r of rows) {
  const base = typeof r.baseline === "number" ? `   baseline ${String(r.baseline).padStart(6)} ms   ${(r.current / r.baseline).toFixed(2)}x` : "";
  console.log(`${r.name.padEnd(56)} ${String(r.current).padStart(6)} ms${base}`);
}
await browser.close();
server.close();
