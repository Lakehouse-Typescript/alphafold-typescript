import { test } from "node:test";
import assert from "node:assert/strict";
import { mkdir, mkdtemp, readFile, rm, writeFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { gzipSync } from "node:zlib";
import { spawnSync } from "node:child_process";
import {
  readPrediction,
  readRanking,
  readText,
  renderReport,
} from "alphafold-typescript/node";
import { parseResult } from "alphafold-typescript";

const cif = await readFile(
  new URL("fixtures/three.cif", import.meta.url),
  "utf8",
);
const sample = fileURLToPath(
  new URL("../examples/hemoglobin", import.meta.url),
);
const full = {
  atom_plddts: [95, 88, 65],
  atom_chain_ids: ["AA", "AA", "B"],
  token_chain_ids: ["AA", "B"],
  pae: [
    [0, 10],
    [15, 0],
  ],
};
const summary = {
  ptm: 0.9,
  iptm: 0.72,
  fraction_disordered: 0,
  has_clash: false,
  ranking_score: 0.756,
};
const tmp = async (t) => {
  const dir = await mkdtemp(join(tmpdir(), "af-ts-test-"));
  t.after(() => rm(dir, { recursive: true, force: true }));
  return dir;
};
const put = (dir, file, text) =>
  writeFile(
    join(dir, file),
    typeof text === "string" || Buffer.isBuffer(text)
      ? text
      : JSON.stringify(text),
  );
const cli = (args, input) =>
  spawnSync(
    process.execPath,
    [fileURLToPath(new URL("../dist/cli.js", import.meta.url)), ...args],
    { encoding: "utf8", input, timeout: 12000 },
  );

test("AF2 directory selects sidecars by the ranked model name, including gzip files", async (t) => {
  const dir = await tmp(t);
  await put(dir, "ranking_debug.json", {
    order: ["second", "first"],
    plddts: { first: 60, second: 80 },
  });
  await put(dir, "ranked_0.cif.gz", gzipSync(cif));
  await put(dir, "ranked_1.cif", cif);
  await put(dir, "confidence_first.json", [60, 60]);
  await put(dir, "confidence_second.json.gz", gzipSync("[80,80]"));
  await put(dir, "pae_second.json", [
    {
      predicted_aligned_error: [
        [0, 1],
        [3, 0],
      ],
    },
  ]);
  assert.equal((await readRanking(dir))[0].model, "second");
  const best = await readPrediction(dir);
  assert.equal(best.residueConfidence.confidenceScore[0], 80);
  assert.equal(best.pae.predictedAlignedError[0][1], 1);
  const other = await readPrediction(dir, { rank: 1 });
  assert.equal(other.residueConfidence.confidenceScore[0], 60);
  assert.equal(other.pae, undefined);
  await assert.rejects(readPrediction(dir, { rank: 2 }), {
    code: "MISSING_DATA",
  });
});

test("AF3 top-level, sample, and server directories pair only matching prefixes", async (t) => {
  const dir = await tmp(t);
  const sub = join(dir, "seed-2_sample-0");
  await mkdir(sub);
  for (const [base, prefix] of [
    [dir, "abc"],
    [sub, "abc_seed-2_sample-0"],
  ]) {
    await put(base, prefix + "_model.cif", cif);
    await put(base, prefix + "_confidences.json", full);
    await put(base, prefix + "_summary_confidences.json", {
      ...summary,
      ranking_score: base === dir ? 0.756 : 0.6,
    });
  }
  await put(
    dir,
    "abc_ranking_scores.csv",
    "seed,sample,ranking_score\n2,0,0.6\n1,0,0.756",
  );
  assert.equal((await readPrediction(dir)).summary.rankingScore, 0.756);
  assert.equal(
    (await readPrediction(dir, { rank: 1 })).summary.rankingScore,
    0.6,
  );
  await assert.rejects(readPrediction(dir, { rank: 2 }), {
    code: "MISSING_DATA",
  });
  const server = await tmp(t);
  await put(server, "fold_test_model_0.cif", cif);
  await put(server, "fold_test_full_data_0.json", full);
  await put(server, "fold_test_summary_confidences_0.json", summary);
  await put(server, "fold_unrelated_full_data_0.json", "{}");
  assert.equal((await readPrediction(server)).atomConfidence.atomPlddts[1], 88);
});

test("local input limits apply after decompression and failures close streams", async (t) => {
  const dir = await tmp(t);
  await put(dir, "one.cif.gz", gzipSync(cif));
  await put(dir, "other.cif", cif);
  await assert.rejects(readPrediction(dir), { code: "AMBIGUOUS" });
  await assert.rejects(readText(join(dir, "one.cif.gz"), 20), {
    code: "SIZE_LIMIT",
  });
  await assert.rejects(readText(join(dir, "missing.gz")), { code: "ENOENT" });
  await put(dir, "invalid.gz", "bad data");
  await assert.rejects(readText(join(dir, "invalid.gz")), {
    code: "Z_DATA_ERROR",
  });
  await assert.rejects(readPrediction(join(dir, "other.cif"), { rank: 1 }), {
    code: "INVALID_DATA",
  });
});

test("explicit sidecars and model selection work on individual files", async (t) => {
  const dir = await tmp(t);
  await put(dir, "structure.cif", cif);
  await put(dir, "confidence.json", [22]);
  await put(dir, "pae.json", [[1]]);
  const result = await readPrediction(join(dir, "structure.cif"), {
    model: 2,
    confidence: join(dir, "confidence.json"),
    pae: join(dir, "pae.json"),
  });
  assert.equal(result.structure.model, 2);
  assert.deepEqual(result.residueConfidence.confidenceScore, [22]);
  assert.equal(
    (await readPrediction(sample)).pae.predictedAlignedError.length,
    142,
  );
});

test("standalone report encodes arbitrary titles and works with a single confidence document", async () => {
  const title = "</script><div>title $&";
  const doc = renderReport(parseResult("[95,70,40]"), { title });
  assert.ok(!doc.includes(title));
  assert.ok(doc.includes("default-src 'none'"));
  assert.ok(!doc.includes("/*VIEWER*/"));
  const payload = JSON.parse(doc.match(/id="data">(.+?)<\/script>/s)[1]);
  assert.equal(payload.title, title);
  assert.deepEqual(payload.scores, [95, 70, 40]);
  const structure = renderReport(await readPrediction(sample));
  const data = JSON.parse(structure.match(/id="data">(.+?)<\/script>/s)[1]);
  assert.equal(data.points.length, 142);
  assert.equal(data.points[0].link, false);
  assert.equal(data.points[1].link, true);
});

test("CLI supports file, standard input, directory, JSON, ranking and comparison", () => {
  const one = cli(["inspect", "-", "--json"], JSON.stringify(full));
  assert.equal(one.status, 0, one.stderr);
  assert.equal(JSON.parse(one.stdout).atomConfidence.count, 3);
  assert.match(cli(["inspect", sample]).stdout, /98\.06/);
  const ranked = cli(
    ["rank", "-", "--json"],
    "seed,sample,ranking_score\n9,0,.5\n9,1,.72",
  );
  assert.equal(JSON.parse(ranked.stdout)[0].sample, 1);
  const comparison = cli(["compare", sample, sample, "--json"]);
  assert.equal(JSON.parse(comparison.stdout).matched, 142);
  assert.match(cli(["--help"]).stdout, /inspect/);
});

test("CLI report creation preserves existing files and sends errors to stderr", async (t) => {
  const dir = await tmp(t);
  const out = join(dir, "output.html");
  const args = ["report", sample, "--out", out];
  assert.equal(cli(args).status, 0);
  const before = await readFile(out, "utf8");
  assert.match(before, /<!doctype html>/);
  assert.equal(cli([...args, "--title", "Other"]).status, 1);
  assert.equal(await readFile(out, "utf8"), before);
  for (const invalid of [
    ["inspect", "-", "--model", "0"],
    ["inspect", sample, "--list"],
    ["bad"],
    ["rank"],
    ["inspect", "-"],
  ]) {
    const result = cli(invalid, "invalid");
    assert.equal(result.status, 1);
    assert.equal(result.stdout, "");
    assert.match(result.stderr, /alphafold-ts/);
  }
});

test("CLI validates file arguments before consuming input", () => {
  for (const [args, message] of [
    [["report", "-"], /--out/],
    [["report", "-", "--out", "result.txt"], /--out/],
    [["pdb", "-", "--out", "report.html"], /--out/],
    [["inspect", "-", "--model", "0"], /--model/],
    [["inspect", "-", "--rank", "9007199254740992"], /--rank/],
    [["inspect", "-", "--confidence="], /--confidence/],
    [["inspect", "-", "--summary="], /--summary/],
    [["inspect", "-", "--pae="], /--pae/],
  ]) {
    const result = cli(args, "invalid input");
    assert.equal(result.status, 1);
    assert.equal(result.stdout, "");
    assert.match(result.stderr, message);
  }
});

test("CLI scores exported heads and feeds the resulting JSON to inspect", () => {
  const heads = {
    predicted_lddt: {
      logits: [
        [1, 1],
        [0, 1],
      ],
    },
    predicted_aligned_error: {
      logits: [
        [
          [0, 0, 0],
          [2, 2, 2],
        ],
        [
          [1, 2, 3],
          [0, 1, 2],
        ],
      ],
      breaks: [0, 1],
      asym_id: [0, 1],
    },
  };
  const score = cli(["score", "-", "--multimer"], JSON.stringify(heads));
  assert.equal(score.status, 0, score.stderr);
  const metrics = JSON.parse(score.stdout);
  assert.equal(
    metrics.ranking_confidence,
    0.8 * metrics.iptm + 0.2 * metrics.ptm,
  );
  const info = cli(["inspect", "-", "--json"], score.stdout);
  assert.equal(JSON.parse(info.stdout).pae.size, 2);
  assert.equal(JSON.parse(info.stdout).af2Scores.iptm, metrics.iptm);
  assert.match(cli(["inspect", "-"], score.stdout).stdout, /ipTM/);
  assert.match(
    cli(["inspect", "-"], JSON.stringify(summary)).stdout,
    /ranking 0.756/,
  );
  assert.match(
    cli(["rank", "-"], "seed,sample,ranking_score\n1,2,.5").stdout,
    /seed-1_sample-2/,
  );
  assert.match(cli(["compare", sample, sample]).stdout, /RMSD 0.0000/);
});

test("CLI writes canonical protein PDB files with exclusive creation", async (t) => {
  const dir = await tmp(t);
  const out = join(dir, "export.pdb");
  const command = ["pdb", sample, "--out", out];
  assert.equal(cli(command).status, 0);
  assert.equal((await readPrediction(out)).structure.atoms.length, 1077);
  assert.equal(cli(command).status, 1);
});

test("a missing rank zero is distinct from the first available file", async (t) => {
  for (const name of ["ranked_1.cif", "run_model_1.cif"]) {
    const dir = await tmp(t);
    await put(dir, name, cif);
    await assert.rejects(readPrediction(dir), { code: "MISSING_DATA" });
    assert.equal(
      (await readPrediction(dir, { rank: 1 })).structure.atoms.length,
      3,
    );
  }
});

test("CLI database listing, entry selection and summaries use archived metadata", () => {
  const source = [
    "globalThis.fetch=async url=>url.endsWith('.cif')?",
    "new Response(" + JSON.stringify(cif) + "):",
    "Response.json([{entryId:'AF-TEST-F1',latestVersion:9,cifUrl:'https://alphafold.ebi.ac.uk/files/model.cif'}]);",
  ].join("");
  const run = (...args) => {
    const command = spawnSync(
      process.execPath,
      [
        "--import",
        "data:text/javascript," + encodeURIComponent(source),
        fileURLToPath(new URL("../dist/cli.js", import.meta.url)),
        "db",
        "TEST",
        ...args,
      ],
      { encoding: "utf8", timeout: 10000 },
    );
    assert.equal(command.status, 0, command.stderr);
    return command.stdout;
  };
  assert.match(run("--list"), /AF-TEST-F1 · v9/);
  assert.equal(JSON.parse(run("--list", "--json"))[0].entryId, "AF-TEST-F1");
  assert.equal(
    JSON.parse(run("--entry", "AF-TEST-F1", "--json")).summary.structure
      .atomCount,
    3,
  );
  assert.match(run(), /AF-TEST-F1 · TEST/);
});

test("report data keeps AF3 token labels apart from atom and residue positions", async (t) => {
  const dir = await tmp(t);
  await put(dir, "job_model.cif", cif);
  const details = { ...full, token_res_ids: [14, 2] };
  await put(dir, "job_confidences.json", details);
  const payload = (p) =>
    JSON.parse(renderReport(p).match(/id="data">(.+?)<\/script>/s)[1]);
  const combined = payload(await readPrediction(dir));
  assert.deepEqual(combined.scores, [91.5, 65]);
  assert.deepEqual(combined.tokenLabels, ["AA · 14", "B · 2"]);
  const single = payload(parseResult(JSON.stringify(full)));
  assert.deepEqual(single.scores, full.atom_plddts);
  assert.equal(single.axis, "Atom");
  assert.deepEqual(single.tokenLabels, ["AA · Token 1", "B · Token 2"]);
});
