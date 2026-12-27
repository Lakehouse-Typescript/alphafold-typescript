import {
  array,
  check,
  integer,
  label,
  object,
  parseJson,
  scalar,
} from "./validation.js";

export interface RankedModel {
  model: string;
  score: number;
  metric: "plddts" | "iptm+ptm" | "ranking_score";
  seed?: string;
  sample?: number;
}

/** Read the explicit model order from AlphaFold 2 ranking_debug.json. */
export function parseAf2Ranking(input: unknown): RankedModel[] {
  const data = object(parseJson(input), "ranking");
  const metric = "iptm+ptm" in data ? "iptm+ptm" : "plddts";
  const values = object(data[metric], metric);
  const order = array(data.order, "order");
  const seen = new Set<string>();
  const result = Array.from(order, (id) => {
    const model = label(id, "model");
    check(
      Object.hasOwn(values, model) && !seen.has(model),
      "Missing or duplicate model " + model,
    );
    seen.add(model);
    return {
      model,
      score: scalar(values[model], model, 0, metric === "plddts" ? 100 : 1),
      metric,
    } as RankedModel;
  });
  check(
    Object.keys(values).length === seen.size,
    "Model order and scores disagree",
    "INCONSISTENT_DATA",
  );
  return result;
}

/** Seeds remain strings to preserve all digits. Ties keep their file order. */
export function parseAf3Ranking(csv: string): RankedModel[] {
  const lines = csv
    .trim()
    .split(/\r?\n/)
    .filter((line) => line.trim().length);
  const fields = (line: string) =>
    line.split(",").map((s) => s.trim().replace(/^"([^"]*)"$/, "$1"));
  const headers = fields(lines.shift() ?? "");
  const needed = ["seed", "sample", "ranking_score"];
  check(
    needed.every((k) => headers.includes(k)) &&
      new Set(headers).size === headers.length &&
      lines.length > 0,
    "Expected seed, sample and ranking_score CSV columns and rows",
  );
  const seen = new Set<string>();
  const result = lines.map((line, i): RankedModel => {
    const row = fields(line);
    check(
      row.length === headers.length,
      "Wrong number of columns at row " + (i + 2),
    );
    const [seed, sampleText, scoreText] = needed.map(
      (k) => row[headers.indexOf(k)],
    );
    check(
      /^\d+$/.test(seed) && /^\d+$/.test(sampleText),
      "Invalid seed or sample at row " + (i + 2),
    );
    check(
      /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(scoreText),
      "Invalid ranking_score at row " + (i + 2),
    );
    const sample = integer(Number(sampleText), "sample", 0);
    const model = "seed-" + seed + "_sample-" + sample;
    check(!seen.has(model), "Duplicate " + model);
    seen.add(model);
    return {
      model,
      seed,
      sample,
      score: scalar(Number(scoreText), "ranking_score", -100, 1.5),
      metric: "ranking_score",
    };
  });
  return result.sort((a, b) => b.score - a.score);
}
