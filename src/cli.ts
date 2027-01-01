#!/usr/bin/env node
import { createRequire } from "node:module";
import { parseArgs } from "node:util";
import { writeFile } from "node:fs/promises";
import { basename } from "node:path";
import {
  computeConfidenceMetrics,
  atom37ToPdb,
  toAtom37,
  type ConfidenceHeads,
  listPredictions,
  loadPrediction,
  compareStructures,
  summarizePrediction,
  type Prediction,
  type PredictionSummary,
} from "./index.js";
import {
  readPrediction,
  readRanking,
  readText,
  type ReadOptions,
} from "./node.js";
import { check, integer, parseJson } from "./validation.js";
import { renderReport } from "./report.js";

const help = `alphafold-ts · inspect existing AlphaFold predictions

Usage:
  alphafold-ts inspect <file|directory|-> [options] [--json]
  alphafold-ts db <accession|model-id> [--list] [--entry <id>] [--json]
  alphafold-ts rank <file|directory|-> [--json]
  alphafold-ts score <heads.json|-> [--multimer]
  alphafold-ts pdb <file|directory|-> --out <new.pdb> [--model N] [--rank N]
  alphafold-ts compare <prediction> <reference> [--json]
  alphafold-ts report <file|directory|-> --out <new.html> [options]

Local files
  --confidence <file>   Add residue or atom confidence JSON
  --pae <file>          Add predicted aligned error JSON
  --summary <file>      Add AlphaFold 3 summary JSON
  --model <number>      Select a coordinate model, starting at 1
  --rank <index>        Select a directory result, starting at 0
  --title <text>        Choose the offline report title
  -                     Read one uncompressed file from standard input

  -h, --help            Show this help
      --version         Print the installed version

Examples
  alphafold-ts inspect examples/hemoglobin
  alphafold-ts db P69905 --list
  alphafold-ts report examples/hemoglobin --out hemoglobin.html`;

function summaryLines(value: PredictionSummary) {
  const lines: string[] = [];
  if (value.structure) {
    const s = value.structure;
    lines.push(
      s.format === "pdb" ? "PDB model " + s.model : "mmCIF model " + s.model,
    );
    lines.push(
      s.atomCount +
        " atoms · " +
        s.residueCount +
        " residues · " +
        s.chains.length +
        (s.chains.length === 1 ? " chain" : " chains"),
    );
    for (const c of s.chains)
      lines.push(
        "  " +
          (c.id || "(blank)") +
          "  " +
          c.residueCount +
          " residues · " +
          c.atomCount +
          " atoms",
      );
  }
  const res = value.residueConfidence ?? value.structure?.residueConfidence;
  for (const [scope, s] of [
    ["Residue", res],
    ["Atom", value.atomConfidence],
  ] as const) {
    if (!s) continue;
    lines.push(
      scope +
        " pLDDT   " +
        s.mean.toFixed(2) +
        " mean · " +
        s.min.toFixed(2) +
        "–" +
        s.max.toFixed(2) +
        " range",
    );
    lines.push(
      "  " +
        s.categories.H +
        " very high · " +
        s.categories.M +
        " confident · " +
        s.categories.L +
        " low · " +
        s.categories.D +
        " very low",
    );
  }
  if (value.pae) {
    const p = value.pae;
    lines.push(
      "PAE   " +
        p.size +
        " × " +
        p.size +
        " · " +
        p.mean.toFixed(2) +
        " Å mean · " +
        p.min.toFixed(2) +
        "–" +
        p.max.toFixed(2) +
        " Å range",
    );
  }
  if (value.af2Scores) {
    const { ptm, iptm, rankingConfidence } = value.af2Scores;
    lines.push(
      [
        ptm !== undefined ? "pTM " + ptm : null,
        iptm !== undefined ? "ipTM " + iptm : null,
        rankingConfidence !== undefined ? "ranking " + rankingConfidence : null,
      ]
        .filter(Boolean)
        .join(" · "),
    );
  }
  if (value.summary) {
    const a = value.summary;
    lines.push(
      "pTM " +
        (a.ptm ?? "—") +
        " · ipTM " +
        (a.iptm ?? "—") +
        " · ranking " +
        a.rankingScore +
        " · clash " +
        (a.hasClash ? "yes" : "no"),
    );
  }
  return lines.join("\n");
}

async function main() {
  if (process.argv.length === 3 && process.argv[2] === "--version") {
    const { version } = createRequire(import.meta.url)("../package.json") as { version: string };
    console.log(version);
    return;
  }
  const {
    values,
    positionals: [cmd, ...args],
  } = parseArgs({
    allowPositionals: true,
    options: {
      json: { type: "boolean" },
      help: { type: "boolean", short: "h" },
      list: { type: "boolean" },
      multimer: { type: "boolean" },
      entry: { type: "string" },
      model: { type: "string" },
      rank: { type: "string" },
      pae: { type: "string" },
      summary: { type: "string" },
      confidence: { type: "string" },
      out: { type: "string" },
      title: { type: "string" },
    },
  });
  if (values.help || cmd === "help" || !cmd) {
    console.log(help);
    return;
  }
  const local = ["confidence", "pae", "summary", "model", "rank"];
  const accepted: Record<string, string[]> = {
    inspect: [...local, "json"],
    report: [...local, "out", "title"],
    score: ["multimer"],
    pdb: ["model", "rank", "out"],
    compare: ["json"],
    rank: ["json"],
    db: ["json", "entry", "list"],
  };
  check(
    Object.hasOwn(accepted, cmd),
    "Unknown command " + cmd + ". Run alphafold-ts --help.",
  );
  for (const key of Object.keys(values))
    check(
      accepted[cmd].includes(key),
      "--" + key + " is unavailable for " + cmd,
    );
  check(
    args.length === (cmd === "compare" ? 2 : 1),
    "Check arguments for " + cmd + " with alphafold-ts --help.",
  );
  const [path, second] = args;
  const json = (v: unknown) => console.log(JSON.stringify(v, null, 2));
  const print = (v: Prediction) => {
    const summary = summarizePrediction(v);
    if (values.json) json(summary);
    else console.log(summaryLines(summary));
  };
  if (cmd === "score") {
    const heads = parseJson(await readText(path)) as ConfidenceHeads;
    const result = computeConfidenceMetrics(heads, {
      multimer: values.multimer ?? false,
    });
    console.log(
      JSON.stringify({
        plddt: result.plddt,
        ptm: result.ptm,
        iptm: result.iptm,
        ranking_confidence: result.rankingConfidence,
        predicted_aligned_error: result.predictedAlignedError,
        max_predicted_aligned_error: result.maxPredictedAlignedError,
      }),
    );
    return;
  }
  if (cmd === "db") {
    if (values.list) {
      check(!values.entry, "Choose either --list or --entry");
      const entries = await listPredictions(path);
      if (values.json) json(entries);
      else
        for (const e of entries)
          console.log(
            [
              e.entryId,
              "v" + e.latestVersion,
              e.uniprotDescription,
              e.organismScientificName,
            ]
              .filter(Boolean)
              .join(" · "),
          );
      return;
    }
    const { entry, prediction } = await loadPrediction(
      path,
      values.entry === undefined ? {} : { entryId: values.entry },
    );
    if (values.json) json({ entry, summary: summarizePrediction(prediction) });
    else {
      console.log(entry.entryId + " · " + (entry.uniprotDescription ?? path));
      print(prediction);
    }
    return;
  }
  if (cmd === "rank") {
    const ranks = await readRanking(path);
    if (values.json) json(ranks);
    else
      ranks.forEach((r, i) =>
        console.log([i, r.model, r.metric, r.score].join("\t")),
      );
    return;
  }
  if (cmd === "compare") {
    check(path !== "-" || second !== "-", "Standard input can be read once");
    const a = await readPrediction(path),
      b = await readPrediction(second);
    check(a.structure && b.structure, "Both files must include coordinates");
    const s = compareStructures(a.structure, b.structure);
    if (values.json) json(s);
    else
      console.log(
        s.matched +
          " matched Cα atoms (" +
          s.predictedCount +
          " predicted, " +
          s.referenceCount +
          " reference) · RMSD " +
          s.rmsd.toFixed(4) +
          " Å · lDDT " +
          (s.lddt.counts.some(Boolean)
            ? s.lddt.score.toFixed(4)
            : "no eligible pairs"),
      );
    return;
  }
  const options: ReadOptions = {};
  for (const key of ["confidence", "pae", "summary"] as const)
    if (values[key] !== undefined) {
      check(values[key].length, "--" + key + " requires a file path");
      options[key] = values[key];
    }
  for (const key of ["model", "rank"] as const)
    if (values[key] !== undefined) {
      check(/^\d+$/.test(values[key]), "--" + key + " requires an integer");
      options[key] = integer(
        Number(values[key]),
        "--" + key,
        key === "model" ? 1 : 0,
      );
    }
  // Validate the destination before consuming a potentially long stdin stream.
  if (cmd === "pdb") {
    check(
      values.out && /\.pdb$/i.test(values.out),
      "Pass --out with a new .pdb file",
    );
    const prediction = await readPrediction(path, options);
    check(
      prediction.structure,
      "PDB export requires coordinates",
      "MISSING_DATA",
    );
    const protein = toAtom37(prediction.structure);
    const content = atom37ToPdb(protein);
    await writeFile(values.out, content, { flag: "wx" });
    console.log(
      "Saved " +
        values.out +
        " · " +
        protein.aatype.length +
        " atom37 residues from " +
        prediction.structure.residues.length +
        " input residues",
    );
    return;
  }
  if (cmd === "report") {
    check(
      values.out && /\.html?$/i.test(values.out),
      "Pass --out with a new .html file",
    );
    const prediction = await readPrediction(path, options);
    const title =
      values.title ?? (path === "-" ? "Prediction" : basename(path));
    await writeFile(values.out, renderReport(prediction, { title }), {
      flag: "wx",
    });
    console.log("Saved " + values.out);
    return;
  }
  print(await readPrediction(path, options));
}

main().catch((error: unknown) => {
  if (error instanceof Error && "code" in error && error.code === "ERR_PARSE_ARGS_UNKNOWN_OPTION") {
    error.message = error.message.split(". To specify a positional argument")[0] + "\nRun alphafold-ts --help for usage.";
  }
  console.error(
    "alphafold-ts: " +
      (error instanceof Error ? error.message : String(error)),
  );
  process.exitCode = 1;
});
