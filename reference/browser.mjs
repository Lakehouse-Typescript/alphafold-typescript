import assert from "node:assert/strict";
import { execFile } from "node:child_process";
import { once } from "node:events";
import { mkdtemp, readFile, rm } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { promisify } from "node:util";
import { parseResult } from "alphafold-typescript";
import { readPrediction, renderReport } from "alphafold-typescript/node";

const example = await readFile(
  new URL("../examples/hemoglobin/AF-P69905-F1-model_v6.cif", import.meta.url),
  "utf8",
);
const report = renderReport(await readPrediction("examples/hemoglobin"));
const profileOnly = renderReport(parseResult("[97,78,42]"), {
  credit: "example".repeat(40),
});

function inspectViewer() {
  const byId = (id) => document.getElementById(id);
  const { labels, pae } = JSON.parse(byId("data").textContent);
  const profile = byId("profile");
  const trace = byId("trace");
  const map = byId("map");
  const key = (canvas, key, options) =>
    canvas.dispatchEvent(new KeyboardEvent("keydown", { key, ...options }));
  function point(canvas, pointerType, x) {
    const rect = canvas.getBoundingClientRect();
    canvas.dispatchEvent(
      new PointerEvent(
        pointerType === "touch" ? "pointerdown" : "pointermove",
        {
          pointerType,
          clientX: rect.left + x,
          clientY: rect.top + 1,
        },
      ),
    );
  }
  function check(condition, message) {
    if (!condition) throw new Error(message);
  }
  function selected(i) {
    return byId("profile-detail").textContent.startsWith(labels.at(i) + " ·");
  }
  try {
    check(byId("legend").offsetWidth > 0, "Missing color legend");
    check(document.documentElement.scrollWidth <= innerWidth, "Page overflow");
    point(profile, "touch", profile.clientWidth - 11);
    check(selected(-1), "Profile tap");
    point(profile, "mouse", 32);
    check(selected(0), "Profile mouse");
    key(profile, "ArrowRight");
    check(selected(1), "Profile keyboard");
    key(profile, "End");
    check(selected(-1), "Profile end");
    key(profile, "Home");
    check(selected(0), "Profile home");
    if (pae) {
      const initial = trace.toDataURL();
      key(trace, "ArrowRight", { shiftKey: true });
      check(
        selected(1) &&
          byId("point").textContent === labels[1] &&
          trace.toDataURL() !== initial,
        "Trace selection",
      );
      point(map, "touch", map.clientWidth - 1);
      check(selected(-1), "Matrix tap");
      point(map, "mouse", 1);
      check(
        selected(0) && trace.toDataURL() === initial,
        "Matrix mouse and marker restoration",
      );
      key(map, "ArrowDown");
      key(map, "ArrowRight");
      check(
        byId("map-detail").textContent.startsWith("Row 2 · Col 2 ·") &&
          selected(1),
        "Matrix keyboard",
      );
      key(map, "Home");
      key(map, "ArrowUp");
    }
    document.body.dataset.test = "pass";
  } catch (error) {
    document.body.dataset.test = error.message;
  }
}

const server = createServer(async (req, res) => {
  if (req.url === "/report" || req.url === "/profile") {
    const html = req.url === "/report" ? report : profileOnly;
    res
      .writeHead(200, { "Content-Type": "text/html; charset=utf-8" })
      .end(
        html.replace(
          "</body>",
          `<script type="module">(${inspectViewer})();</script></body>`,
        ),
      );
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
        "--window-size=520,760",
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
  for (const page of [html, await dump("/profile", "profile")]) {
    assert.equal(page.match(/<body data-test="([^"]+)"/)?.[1], "pass");
  }
  assert.ok(
    html.includes('id="profile-detail">A MET 1 · 65.38 pLDDT</output>'),
    "Report failed to initialize",
  );
  assert.ok(html.includes('id="map-detail">Row 1 · Col 1 · 0.00 Å</output>'));
  console.log(
    "Browser imports, PDB round trip, coordinate comparison, report rendering and chart interactions passed.",
  );
} finally {
  server.close();
  await rm(temp, { recursive: true, force: true, maxRetries: 5 });
}
