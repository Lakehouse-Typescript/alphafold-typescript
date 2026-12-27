import { readFileSync } from "node:fs";
import {
  summarizePrediction,
  type Prediction,
  type PredictionSummary,
} from "./prediction.js";
import { check } from "./validation.js";

export interface ReportOptions {
  title?: string;
  credit?: string;
}
export interface ReportPoint {
  xyz: number[];
  i: number;
  link: boolean;
}
export interface ReportData {
  title: string;
  credit: string;
  summary: PredictionSummary;
  points: ReportPoint[];
  labels: string[];
  scores: (number | null)[];
  pae?: number[][];
  tokenLabels?: string[];
  maxPae?: number;
  axis: "Atom" | "Residue";
}

/** Produce one offline HTML file. Local data is never interpolated as markup. */
export function renderReport(
  prediction: Prediction,
  options: ReportOptions = {},
): string {
  const { structure, atomConfidence, residueConfidence, pae } = prediction;
  const data: ReportData = {
    credit: options.credit ?? "",
    title: options.title ?? "AlphaFold prediction",
    summary: summarizePrediction(prediction),
    points: [],
    labels: [],
    scores: [],
    axis: "Residue",
  };
  if (structure) {
    let lastSite = "";
    for (const [i, r] of structure.residues.entries()) {
      data.labels.push(
        [r.chainId, r.name, r.number + r.insertionCode]
          .filter(Boolean)
          .join(" "),
      );
      const atomScore = atomConfidence
        ? r.atomIndices.reduce(
            (sum, k) => sum + atomConfidence.atomPlddts[k],
            0,
          ) / r.atomIndices.length
        : undefined;
      data.scores.push(
        residueConfidence?.confidenceScore[i] ?? atomScore ?? r.meanPLDDT,
      );
      const index =
        r.caIndex ??
        r.atomIndices.find((k) => structure.atoms[k].name === "P") ??
        r.atomIndices[0];
      const a = structure.atoms[index],
        previous = data.points.at(-1);
      const xyz = [a.x, a.y, a.z];
      const site = r.caIndex !== null ? "CA" : a.name === "P" ? "P" : "";
      const link = !!(
        previous &&
        site &&
        site === lastSite &&
        r.chainId === structure.residues[i - 1].chainId &&
        Math.hypot(...xyz.map((x, k) => x - previous.xyz[k])) <=
          (site === "CA" ? 4.6 : 8.5)
      );
      data.points.push({ xyz, i, link });
      lastSite = site;
    }
  } else if (residueConfidence) {
    data.scores = residueConfidence.confidenceScore;
    data.labels = residueConfidence.residueNumber.map((n) => "Residue " + n);
  } else if (atomConfidence) {
    data.scores = atomConfidence.atomPlddts;
    data.labels = atomConfidence.atomChainIds.map(
      (id, i) => id + " · Atom " + (i + 1),
    );
    data.axis = "Atom";
  }
  if (pae) {
    data.pae = pae.predictedAlignedError;
    data.maxPae =
      pae.maxPredictedAlignedError ?? Math.max(1, data.summary.pae!.max);
    if (atomConfidence)
      data.tokenLabels = atomConfidence.tokenChainIds.map(
        (id, i) =>
          id + " · " + (atomConfidence.tokenResIds?.[i] ?? "Token " + (i + 1)),
      );
  }
  check(
    data.points.length ||
      data.scores.length ||
      data.pae ||
      data.summary.summary,
    "Report needs prediction data",
    "MISSING_DATA",
  );
  const template = readFileSync(
    new URL("./report.html", import.meta.url),
    "utf8",
  );
  const runtime = readFileSync(new URL("./viewer.js", import.meta.url), "utf8");
  return template
    .replace("/*VIEWER*/", () => runtime)
    .replace("/*DATA*/", () => JSON.stringify(data).replaceAll("<", "\\u003c"));
}
