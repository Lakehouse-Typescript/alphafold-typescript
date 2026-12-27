import assert from "node:assert/strict";
import { execFile } from "node:child_process";
import { once } from "node:events";
import { mkdtemp, readFile, rm } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { promisify } from "node:util";
import { readPrediction, renderReport } from "alphafold-typescript/node";

const example = await readFile(
  new URL("../examples/hemoglobin/AF-P69905-F1-model_v6.cif", import.meta.url),
  "utf8",
);
const report = renderReport(await readPrediction("examples/hemoglobin"));
const server = createServer(async (req, res) => {
  if (req.url === "/report") {
    res
      .writeHead(200, { "Content-Type": "text/html; charset=utf-8" })
      .end(report);
    return;
  }
  if (req.url === "/") {
    res.writeHead(200, { "Content-Type": "text/html; charset=utf-8" })
      .end(`<!doctype html>
      <body><script type="module">
      import {computePLDDT, parseStructure, toAtom37, atom37ToPdb, compareStructures} from "/dist/index.js";
      const original=parseStructure(${JSON.stringify(example).replaceAll("<", "\\u003c")});
      const result=parseStructure(atom37ToPdb(toAtom37(original)));
      const comparison=compareStructures(original,result);
      if(comparison.matched===142 && comparison.rmsd<1e-9 && computePLDDT([[0,0]])[0]===50) document.body.dataset.test="pass";
      </script>`);
    return;
  }
  if (/^\/dist\/[a-z0-9]+\.js$/.test(req.url)) {
    try {
      const content = await readFile(new URL(".." + req.url, import.meta.url));
      res.writeHead(200, { "Content-Type": "text/javascript" }).end(content);
      return;
    } catch {}
  }
  res.writeHead(404).end();
});
const temp = await mkdtemp(join(tmpdir(), "alphafold-web-"));
try {
  server.listen(0, "127.0.0.1");
  await once(server, "listening");
  const dump = async (path, profile) => {
    const { stdout } = await promisify(execFile)(
      process.env.CHROME ?? "google-chrome",
      [
        "--headless",
        "--disable-gpu",
        "--no-first-run",
        "--disable-background-networking",
        "--user-data-dir=" + join(temp, profile),
        "--dump-dom",
        "http://127.0.0.1:" + server.address().port + path,
      ],
      { timeout: 30000, maxBuffer: 2 ** 22 },
    );
    return stdout;
  };
  assert.ok(
    (await dump("/", "lib")).includes('data-test="pass"'),
    "Browser library check failed",
  );
  const html = await dump("/report", "report");
  assert.ok(
    html.includes('id="profile-detail">A MET 1 · 65.38 pLDDT</output>'),
    "Report failed to initialize",
  );
  assert.ok(html.includes('id="map-detail">Row 1 · Col 1 · 0.00 Å</output>'));
  console.log(
    "Browser imports, PDB round trip, coordinate comparison and report rendering passed.",
  );
} finally {
  server.close();
  await rm(temp, { recursive: true, force: true, maxRetries: 5 });
}
