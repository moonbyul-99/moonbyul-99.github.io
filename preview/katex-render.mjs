// Batch-render LaTeX with a locally vendored KaTeX build.
// stdin : [{ "id": 0, "tex": "...", "display": true }, ...]
// stdout: { "results": [{ "id": 0, "html": "..." }], "errors": [...] }
import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const katexPath = path.resolve(process.argv[2] || path.join(here, "theme", "vendor", "katex", "katex.js"));

const require = createRequire(import.meta.url);
const katex = require(katexPath);

const input = fs.readFileSync(0, "utf8");
const items = JSON.parse(input || "[]");

const results = [];
const errors = [];

for (const item of items) {
  try {
    const html = katex.renderToString(item.tex, {
      displayMode: Boolean(item.display),
      throwOnError: true,
      strict: "ignore",
      trust: false,
      output: "htmlAndMathml",
    });
    results.push({ id: item.id, html });
  } catch (error) {
    errors.push({ id: item.id, tex: item.tex, error: String(error && error.message ? error.message : error) });
    results.push({ id: item.id, html: "" });
  }
}

process.stdout.write(JSON.stringify({ results, errors }));
