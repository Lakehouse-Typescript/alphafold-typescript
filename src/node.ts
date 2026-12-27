import { createReadStream } from "node:fs";
import { stat, readdir } from "node:fs/promises";
import { join } from "node:path";
import { createGunzip } from "node:zlib";
import {
  parseResult,
  parsePrediction,
  type Prediction,
  type PredictionInput,
} from "./prediction.js";
import {
  parseAf2Ranking,
  parseAf3Ranking,
  type RankedModel,
} from "./ranking.js";
import { check, integer } from "./validation.js";

export interface ReadOptions {
  /** Select one MODEL number from a coordinate file. */
  model?: number;
  /** Zero-based rank inside a prediction directory. */
  rank?: number;
  confidence?: string;
  pae?: string;
  summary?: string;
  /** Per decoded file, including gzip files. Defaults to 256 MiB. */
  maxBytes?: number;
}

export async function readText(
  path: string,
  maxBytes = 256 * 1024 * 1024,
): Promise<string> {
  integer(maxBytes, "maxBytes", 1);
  const source = path === "-" ? process.stdin : createReadStream(path);
  const stream = /\.gz$/i.test(path) ? source.pipe(createGunzip()) : source;
  if (stream !== source) source.on("error", (e) => stream.destroy(e));
  const decoder = new TextDecoder("utf-8", { fatal: true });
  let text = "",
    bytes = 0;
  try {
    for await (const chunk of stream) {
      bytes += chunk.byteLength;
      check(
        bytes <= maxBytes,
        path + " exceeds " + maxBytes + " decoded bytes",
        "SIZE_LIMIT",
      );
      text += decoder.decode(chunk, { stream: true });
    }
    return text + decoder.decode();
  } finally {
    if (source !== process.stdin) source.destroy();
  }
}

function one(files: string[], description: string) {
  check(
    files.length <= 1,
    "Several " + description + " files match. Select a file explicitly.",
    "AMBIGUOUS",
  );
  return files[0] as string | undefined;
}

async function inventory(dir: string) {
  const paths = new Map<string, string>();
  for (const entry of await readdir(dir, { withFileTypes: true })) {
    if (!entry.isFile()) continue;
    const logical = entry.name.replace(/\.gz$/i, "");
    if (!paths.has(logical) || logical === entry.name)
      paths.set(logical, join(dir, entry.name));
  }
  return paths;
}

function rankings(names: string[]) {
  return names.filter((f) =>
    /^(?:ranking_debug\.json|(?:.*_)?ranking_scores\.csv)$/.test(f),
  );
}

export async function readRanking(
  path: string,
  maxBytes?: number,
): Promise<RankedModel[]> {
  if (path !== "-" && (await stat(path)).isDirectory()) {
    const files = await inventory(path);
    const file = one(rankings([...files.keys()]), "ranking");
    check(file, "No ranking file in " + path, "MISSING_DATA");
    path = files.get(file)!;
  }
  const text = await readText(path, maxBytes);
  return text.trimStart().startsWith("{")
    ? parseAf2Ranking(text)
    : parseAf3Ranking(text);
}

interface Bundle {
  structure: string;
  confidence?: string;
  summary?: string;
  pae?: string;
}

async function selectFiles(dir: string, options: ReadOptions): Promise<Bundle> {
  const files = await inventory(dir);
  const names = [...files.keys()];
  const ranks = rankings(names);
  const rank = integer(options.rank ?? 0, "rank", 0);
  if (
    options.rank !== undefined &&
    ranks.length &&
    !files.has("ranking_debug.json")
  ) {
    const order = await readRanking(dir, options.maxBytes);
    check(order[rank], "Unknown rank " + rank, "MISSING_DATA");
    const subdir = join(dir, order[rank].model);
    const sub = await stat(subdir);
    check(sub.isDirectory(), "Expected a directory for " + order[rank].model);
    const { rank: _, ...rest } = options;
    return selectFiles(subdir, rest);
  }

  const bundle = (
    filename: string,
    confidence?: string,
    pae?: string,
    summary?: string,
  ) => {
    const result: Bundle = { structure: files.get(filename)! };
    if (confidence && files.has(confidence))
      result.confidence = files.get(confidence)!;
    if (pae && files.has(pae)) result.pae = files.get(pae)!;
    if (summary && files.has(summary)) result.summary = files.get(summary)!;
    return result;
  };
  const coordinates = names.filter((name) =>
    /\.(?:pdb|mmcif|cif)$/i.test(name),
  );
  const ranked = coordinates.filter((name) =>
    name.startsWith("ranked_" + rank + "."),
  );
  if (ranked.length) {
    const name = ranked.find((f) => /\.cif$/i.test(f)) ?? ranked[0];
    if (!files.has("ranking_debug.json")) return bundle(name);
    const model = (
      await readRanking(files.get("ranking_debug.json")!, options.maxBytes)
    )[rank]?.model;
    check(
      model,
      "Missing rank " + rank + " in ranking_debug.json",
      "INCONSISTENT_DATA",
    );
    return bundle(
      name,
      "confidence_" + model + ".json",
      "pae_" + model + ".json",
    );
  }

  const server = one(
    coordinates.filter((name) => name.endsWith("_model_" + rank + ".cif")),
    "server model",
  );
  if (server) {
    const prefix = server.slice(0, -("_model_" + rank + ".cif").length);
    return bundle(
      server,
      prefix + "_full_data_" + rank + ".json",
      undefined,
      prefix + "_summary_confidences_" + rank + ".json",
    );
  }
  check(
    rank === 0 &&
      !coordinates.some((name) =>
        /^(?:ranked_\d+\.(?:pdb|cif|mmcif)|.*_model_\d+\.cif)$/i.test(name),
      ),
    "No model for rank " + rank,
    "MISSING_DATA",
  );
  const models = coordinates.filter((name) =>
    /^(?:.*_)?model\.cif$/.test(name),
  );
  const af3 = one(models, "AF3 model");
  if (af3) {
    const prefix = af3.slice(0, -"model.cif".length);
    return bundle(
      af3,
      prefix + "confidences.json",
      undefined,
      prefix + "summary_confidences.json",
    );
  }
  const archive = coordinates.filter((name) =>
    /-model_v\d+\.(?:pdb|cif)$/.test(name),
  );
  if (archive.length) {
    const root = one(
      [...new Set(archive.map((name) => name.replace(/\.(?:pdb|cif)$/, "")))],
      "database model",
    )!;
    const name = files.has(root + ".cif") ? root + ".cif" : root + ".pdb";
    return bundle(
      name,
      root.replace(/-model_v(\d+)$/, "-confidence_v$1.json"),
      root.replace(/-model_v(\d+)$/, "-predicted_aligned_error_v$1.json"),
    );
  }
  const name = one(coordinates, "structure");
  check(name, "No coordinate file found in " + dir, "MISSING_DATA");
  return bundle(name);
}

/** Read a standalone result, a coordinated set of files, or a prediction directory. */
export async function readPrediction(
  path: string,
  options: ReadOptions = {},
): Promise<Prediction> {
  const directory = path !== "-" && (await stat(path)).isDirectory();
  check(
    directory || options.rank === undefined,
    "rank selects a model inside a directory",
  );
  const selected = directory
    ? await selectFiles(path, options)
    : { structure: path };
  const structureOptions =
    options.model === undefined ? {} : { model: options.model };
  const input: PredictionInput = { structureOptions };
  const paths = {
    structure: selected.structure,
    confidence: options.confidence ?? selected.confidence,
    pae: options.pae ?? selected.pae,
    summary: options.summary ?? selected.summary,
  };
  check(
    Object.values(paths).filter((p) => p === "-").length <= 1,
    "Standard input can be read once",
  );
  const text = await readText(paths.structure, options.maxBytes);
  if (!paths.confidence && !paths.pae && !paths.summary)
    return parseResult(text, structureOptions);
  input.structure = text;
  for (const key of ["confidence", "pae", "summary"] as const) {
    const file = paths[key];
    if (file) input[key] = await readText(file, options.maxBytes);
  }
  return parsePrediction(input);
}
export { renderReport, type ReportOptions } from "./report.js";
