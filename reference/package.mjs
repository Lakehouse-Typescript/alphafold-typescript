import { execFileSync } from "node:child_process";
import assert from "node:assert/strict";
import {
  copyFileSync,
  existsSync,
  mkdtempSync,
  readFileSync,
  rmSync,
  writeFileSync,
} from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";

const root = fileURLToPath(new URL("../", import.meta.url));
const cwd = mkdtempSync(join(tmpdir(), "alpha-consumer-"));
function run(file, args, dir = cwd) {
  return execFileSync(file, args, {
    cwd: dir,
    encoding: "utf8",
    timeout: 60000,
  });
}
try {
  const [pack] = JSON.parse(
    run("npm", ["pack", "--silent", "--json", "--pack-destination", cwd], root),
  );
  const paths = new Set(pack.files.map((f) => f.path));
  for (const name of [
    "LICENSE",
    "NOTICE",
    "README.md",
    "FEATURES.md",
    "dist/cli.js",
    "dist/error-catalog.d.ts",
    "dist/error-catalog.js",
    "dist/index.d.ts",
    "dist/index.js",
    "dist/node.d.ts",
    "dist/node.js",
    "dist/report.html",
    "dist/viewer.js",
  ])
    assert.ok(paths.has(name), "Missing file " + name);
  writeFileSync(
    join(cwd, "package.json"),
    JSON.stringify({ type: "module", private: true }),
  );
  run("npm", [
    "install",
    "--offline",
    "--ignore-scripts",
    "--no-fund",
    "--no-audit",
    "./" + pack.filename,
  ]);
  const pkg = join(cwd, "node_modules/alphafold-typescript");
  const readme = readFileSync(join(pkg, "README.md"), "utf8");
  for (const [, target] of readme.matchAll(/\]\(([^)]+)\)/g)) {
    if (!/^(https?:|#)/.test(target))
      assert.ok(
        existsSync(join(pkg, target.split("#")[0])),
        "Missing link " + target,
      );
  }
  copyFileSync(join(pkg, "examples/confidence.ts"), join(cwd, "consumer.ts"));
  copyFileSync(join(root, "test/imports.ts"), join(cwd, "imports.ts"));
  run(join(root, "node_modules/.bin/tsc"), [
    "--target",
    "ES2022",
    "--strict",
    "--module",
    "NodeNext",
    "consumer.ts",
    "imports.ts",
  ]);
  assert.match(run(process.execPath, ["consumer.js"]), /^62\.5\b/);
  run(process.execPath, ["imports.js"]);
  const cli = join(cwd, "node_modules/.bin/alphafold-ts");
  assert.match(
    run(process.execPath, [join(pkg, "examples/inspect.mjs")]),
    /98\.06/,
  );
  const value = JSON.parse(
    run(cli, ["inspect", join(pkg, "examples/hemoglobin"), "--json"]),
  );
  assert.equal(value.structure.atomCount, 1077);
  run(cli, [
    "report",
    join(pkg, "examples/hemoglobin"),
    "--out",
    "report.html",
  ]);
  assert.match(
    readFileSync(join(cwd, "report.html"), "utf8"),
    /142 residues|AF-P69905|A MET 1/,
  );
  console.log(
    "Clean offline install, types, CLI, report and examples passed.",
    pack.size,
    "bytes in",
    pack.files.length,
    "files.",
  );
} finally {
  rmSync(cwd, { recursive: true, force: true });
}
