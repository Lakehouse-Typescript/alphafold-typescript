import { confidenceCategory, type ConfidenceCategory } from "./confidence.js";
import {
  array,
  check,
  integer,
  object,
  parseJson,
  scalar,
  validateSquare,
  vector,
  type Vector,
  type Matrix,
} from "./validation.js";

export interface ResidueConfidence {
  residueNumber: number[];
  confidenceScore: number[];
  confidenceCategory: ConfidenceCategory[];
}

export interface PaeData {
  predictedAlignedError: number[][];
  /** Maximum of the model's error scale, when provided in the file. */
  maxPredictedAlignedError: number | null;
}

function roundEven(x: number) {
  const lower = Math.floor(x);
  return x - lower === 0.5 ? lower + (lower % 2) : Math.round(x);
}

// Python round(float, 2) uses the exact binary value at decimal ties.
function roundScore(x: number) {
  const fixed = Number(x.toFixed(2));
  if (Number.isInteger(x * 8) && !Number.isInteger(x * 4))
    return roundEven(x * 100) / 100;
  return fixed;
}

function residueData(values: Vector, rounded: boolean): ResidueConfidence {
  vector(values, "pLDDT");
  const categories = Array.from(values, confidenceCategory);
  return {
    residueNumber: Array.from({ length: values.length }, (_, i) => i + 1),
    confidenceScore: rounded
      ? Array.from(values, roundScore)
      : Array.from(values),
    confidenceCategory: categories,
  };
}

/** Serializes residue scores in the AlphaFold 2 confidence format. */
export function confidenceJson(scores: Vector): string {
  return JSON.stringify(residueData(scores, true));
}

export function parseConfidence(input: unknown): ResidueConfidence {
  const raw = parseJson(input);
  const data = Array.isArray(raw) ? { plddt: raw } : object(raw, "confidence");
  const scores = data.confidenceScore ?? data.plddt;
  vector(scores, "confidenceScore");
  const result = residueData(scores, false);
  if (data.residueNumber !== undefined) {
    const seen = new Set<number>();
    result.residueNumber = Array.from(
      array(data.residueNumber, "residueNumber", scores.length),
      (v) => {
        const id = integer(v, "residueNumber", 1);
        check(!seen.has(id), "Duplicate residueNumber " + id);
        seen.add(id);
        return id;
      },
    );
  }
  if (data.confidenceCategory !== undefined) {
    result.confidenceCategory = Array.from(
      array(data.confidenceCategory, "confidenceCategory", scores.length),
      (c, i) => {
        const x = scores[i];
        // Categories precede score rounding in the reference writer.
        check(
          c === result.confidenceCategory[i] ||
            ((x === 50 || x === 70 || x === 90) &&
              c === confidenceCategory(x - 0.001)),
          "confidenceCategory[" + i + "] disagrees with pLDDT",
          "INCONSISTENT_DATA",
        );
        return c as ConfidenceCategory;
      },
    );
  }
  return result;
}

/** Serializes a directional PAE matrix with the reference one-decimal rounding. */
export function paeJson(matrix: Matrix, maxPae: number): string {
  scalar(maxPae, "maxPae", 0);
  validateSquare(matrix, "PAE", maxPae + 0.5);
  return JSON.stringify([
    {
      predicted_aligned_error: matrix.map((row) =>
        Array.from(row, (x) => roundEven(x * 10) / 10),
      ),
      max_predicted_aligned_error: maxPae,
    },
  ]);
}

function legacyMatrix(data: Record<string, unknown>): number[][] {
  const distances = array(data.distance, "distance");
  const n = Math.sqrt(distances.length);
  check(
    Number.isInteger(n),
    "Legacy PAE must contain a square number of pairs",
  );
  const rows = array(data.residue1, "residue1", distances.length);
  const columns = array(data.residue2, "residue2", distances.length);
  const matrix = Array.from({ length: n }, () => new Array<number>(n));
  for (let k = 0; k < distances.length; k++) {
    const i = integer(rows[k], "residue1", 1) - 1,
      j = integer(columns[k], "residue2", 1) - 1;
    check(i < n && j < n, "Legacy PAE index outside matrix");
    check(matrix[i][j] === undefined, "Duplicate legacy PAE pair");
    matrix[i][j] = scalar(distances[k], "distance", 0);
  }
  return matrix;
}

/** Reads AFDB, AlphaFold 2/3, ColabFold, raw matrices, and indexed legacy PAE. */
export function parsePae(input: unknown): PaeData {
  let raw = parseJson(input);
  if (Array.isArray(raw) && Array.isArray(raw[0])) raw = { pae: raw };
  if (Array.isArray(raw)) raw = array(raw, "PAE records", 1)[0];
  const data = object(raw, "PAE");
  const max = data.max_predicted_aligned_error ?? data.max_pae;
  const maxPredictedAlignedError =
    max == null ? null : scalar(max, "max_predicted_aligned_error", 0);
  const matrix =
    data.predicted_aligned_error ??
    data.pae ??
    (data.distance !== undefined ? legacyMatrix(data) : undefined);
  // The archive may round values to whole angstroms.
  validateSquare(
    matrix,
    "PAE",
    maxPredictedAlignedError === null
      ? Infinity
      : maxPredictedAlignedError + 0.5,
  );
  return {
    predictedAlignedError: matrix.map((row) => Array.from(row)),
    maxPredictedAlignedError,
  };
}

export interface PaeSummary {
  size: number;
  mean: number;
  min: number;
  max: number;
}

export function summarizePae(matrix: Matrix): PaeSummary {
  validateSquare(matrix, "PAE");
  let sum = 0,
    min = Infinity,
    max = 0;
  for (const row of matrix)
    for (const value of row) {
      sum += value;
      min = Math.min(min, value);
      max = Math.max(max, value);
    }
  return { size: matrix.length, mean: sum / matrix.length ** 2, min, max };
}
