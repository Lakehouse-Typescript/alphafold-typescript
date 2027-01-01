// Confidence and lDDT calculations adapted to TypeScript from AlphaFold 2.
// Copyright 2021 DeepMind Technologies Limited. Licensed under Apache 2.0.
import {
  array,
  check,
  scalar,
  vector,
  type Matrix,
  type Vector,
} from "./validation.js";

export type ConfidenceCategory = "D" | "L" | "M" | "H";
export interface ConfidenceSummary {
  count: number;
  mean: number;
  min: number;
  max: number;
  categories: Record<ConfidenceCategory, number>;
}

export function confidenceCategory(score: number): ConfidenceCategory {
  scalar(score, "pLDDT", 0, 100);
  return score < 50 ? "D" : score < 70 ? "L" : score < 90 ? "M" : "H";
}

export function summarizePLDDT(scores: Vector): ConfidenceSummary {
  vector(scores, "pLDDT");
  const categories = { D: 0, L: 0, M: 0, H: 0 };
  let sum = 0,
    min = Infinity,
    max = -Infinity;
  for (const score of scores) {
    categories[confidenceCategory(score)]++;
    sum += score;
    min = Math.min(min, score);
    max = Math.max(max, score);
  }
  return {
    count: scores.length,
    mean: sum / scores.length,
    min,
    max,
    categories,
  };
}

/** Compute a softmax expectation with a reusable, row-sized buffer. */
function expectation(
  logits: Vector,
  values: Float64Array,
  probs: Float64Array,
) {
  let peak = -Infinity;
  for (let i = 0; i < values.length; i++) {
    const x = logits[i];
    if (!Number.isFinite(x)) scalar(x, "logits[" + i + "]");
    if (x > peak) peak = x;
  }
  let normalizer = 0;
  for (let i = 0; i < values.length; i++)
    normalizer += probs[i] = Math.exp(logits[i] - peak);
  let mean = 0;
  for (let i = 0; i < values.length; i++)
    mean += (probs[i] /= normalizer) * values[i];
  return mean;
}

/** [residue][bin] logits to confidence percentages in residue order. */
export function computePLDDT(logits: Matrix): number[] {
  array(logits, "logits");
  vector(logits[0], "logits[0]");
  const bins = logits[0].length;
  const centers = Float64Array.from(
    { length: bins },
    (_, i) => (i + 0.5) / bins,
  );
  const scratch = new Float64Array(bins);
  return Array.from(logits, (row, i) => {
    vector(row, "logits[" + i + "]", bins);
    return 100 * expectation(row, centers, scratch);
  });
}

/** Error logits can be nested [row][column][bin] or contiguous in that order. */
export type PairLogits =
  readonly Matrix[] | { readonly size: number; readonly data: Vector };

function distribution(logits: PairLogits, breaks: Vector) {
  vector(breaks, "breaks");
  check(breaks.length >= 2, "At least two break points are required");
  for (let i = 0; i < breaks.length; i++) {
    scalar(breaks[i], "breaks[" + i + "]", 0);
    if (i)
      check(breaks[i] > breaks[i - 1], "breaks must be strictly increasing");
  }
  const step = breaks[1] - breaks[0],
    bins = breaks.length + 1;
  const centers = Float64Array.from({ length: bins }, (_, i) =>
    scalar(
      (i === breaks.length ? breaks[i - 1] + step : breaks[i]) + step / 2,
      "bin center",
    ),
  );
  const scratch = new Float64Array(bins);
  let size: number;
  let get: (i: number, j: number) => Vector;
  if (Array.isArray(logits)) {
    size = array(logits, "logits").length;
    for (let i = 0; i < size; i++) array(logits[i], "logits[" + i + "]", size);
    get = (i, j) => {
      const v = logits[i][j];
      if (
        !v ||
        v.length !== bins ||
        (!Array.isArray(v) &&
          !(v instanceof Float32Array) &&
          !(v instanceof Float64Array))
      )
        vector(v, "logits[" + i + "][" + j + "]", bins);
      return v;
    };
  } else {
    check(
      logits && typeof logits === "object" && "data" in logits,
      "Expected pair logits",
    );
    size = logits.size;
    check(
      Number.isSafeInteger(size) && size > 0,
      "size must be a positive integer",
    );
    const data = logits.data;
    vector(data, "data", size * size * bins);
    get = (i, j) => {
      const start = (i * size + j) * bins;
      return "subarray" in data
        ? data.subarray(start, start + bins)
        : data.slice(start, start + bins);
    };
  }
  return { size, centers, scratch, get };
}

export interface AlignedErrorOptions {
  includeProbabilities?: boolean;
}

export interface AlignedError {
  predictedAlignedError: number[][];
  maxPredictedAlignedError: number;
  alignedConfidenceProbs?: number[][][];
}

/** Aligned error in angstroms. Keep the full probability tensor only on request. */
export function computePredictedAlignedError(
  logits: PairLogits,
  breaks: Vector,
  options: AlignedErrorOptions = {},
): AlignedError {
  return aligned(distribution(logits, breaks), options.includeProbabilities);
}

function tmTerms(centers: Float64Array, total: number) {
  const d0 = 1.24 * Math.cbrt(Math.max(Math.trunc(total), 19) - 15) - 1.8;
  return centers.map((c) => 1 / (1 + (c / d0) ** 2));
}

function chainIds(values: TmOptions["asymId"], size: number) {
  check(values, "asymId is required for ipTM");
  array(values, "asymId", size);
  for (const id of values)
    check(
      (typeof id === "string" && !!id.trim()) || Number.isSafeInteger(id),
      "Invalid chain ID",
    );
  return values;
}

function aligned(
  pair: ReturnType<typeof distribution>,
  includeProbabilities = false,
  scores?: { ptm: number; iptm?: number },
  chains?: readonly (string | number)[],
): AlignedError {
  const { size, centers, scratch, get } = pair;
  const terms = scores ? tmTerms(centers, size) : undefined;
  const alignedConfidenceProbs: number[][][] | undefined = includeProbabilities
    ? []
    : undefined;
  const predictedAlignedError = Array.from({ length: size }, (_, i) => {
    const probs: number[][] = [];
    alignedConfidenceProbs?.push(probs);
    let total = 0,
      inter = 0,
      other = 0;
    const row = Array.from({ length: size }, (_, j) => {
      const mean = expectation(get(i, j), centers, scratch);
      if (alignedConfidenceProbs) probs.push(Array.from(scratch));
      // All metrics share the same softmax. Consume this row before reusing it.
      if (terms) {
        let tm = 0;
        for (let k = 0; k < terms.length; k++) tm += terms[k] * scratch[k];
        total += tm;
        if (chains && chains[i] !== chains[j]) {
          inter += tm;
          other++;
        }
      }
      return mean;
    });
    if (scores) {
      scores.ptm = Math.max(scores.ptm, total / (size + 1e-8));
      if (chains)
        scores.iptm = Math.max(scores.iptm ?? 0, inter / (other + 1e-8));
    }
    return row;
  });
  const result: AlignedError = {
    predictedAlignedError,
    maxPredictedAlignedError: centers[centers.length - 1],
  };
  if (alignedConfidenceProbs)
    result.alignedConfidenceProbs = alignedConfidenceProbs;
  return result;
}

export interface ConfidenceHeads {
  predicted_lddt: { logits: Matrix };
  predicted_aligned_error?: {
    logits: PairLogits;
    breaks: Vector;
    asym_id?: readonly (string | number)[];
  };
}

export interface ConfidenceOptions extends AlignedErrorOptions {
  multimer?: boolean;
}

export interface ConfidenceMetrics extends Partial<AlignedError> {
  plddt: number[];
  rankingConfidence: number;
  ptm?: number;
  iptm?: number;
}

/** Postprocess exported AF2 confidence heads. Pair probabilities are computed once. */
export function computeConfidenceMetrics(
  heads: ConfidenceHeads,
  options: ConfidenceOptions = {},
): ConfidenceMetrics {
  check(heads?.predicted_lddt?.logits, "Expected predicted_lddt.logits");
  const plddt = computePLDDT(heads.predicted_lddt.logits);
  const rankingConfidence = summarizePLDDT(plddt).mean;
  const error = heads.predicted_aligned_error;
  if (error === undefined) {
    check(
      !options.multimer,
      "Multimer scores require predicted_aligned_error",
      "MISSING_DATA",
    );
    return { plddt, rankingConfidence };
  }
  check(
    error?.logits && error.breaks,
    "Expected predicted_aligned_error logits and breaks",
  );
  const pair = distribution(error.logits, error.breaks);
  check(
    pair.size === plddt.length,
    "Confidence heads disagree about residue count",
    "INCONSISTENT_DATA",
  );
  const ids = options.multimer ? chainIds(error.asym_id, pair.size) : undefined;
  const scores: { ptm: number; iptm?: number } = { ptm: 0 };
  const result = aligned(pair, options.includeProbabilities, scores, ids);
  return {
    ...result,
    ...scores,
    plddt,
    rankingConfidence:
      scores.iptm === undefined
        ? rankingConfidence
        : 0.8 * scores.iptm + 0.2 * scores.ptm,
  };
}

export interface TmOptions {
  residueWeights?: Vector;
  asymId?: readonly (string | number)[];
  interface?: boolean;
}

/** AlphaFold 2 pTM, or ipTM when interface is set and chain IDs are supplied. */
export function predictedTmScore(
  logits: PairLogits,
  breaks: Vector,
  options: TmOptions = {},
): number {
  const { size, centers, scratch, get } = distribution(logits, breaks);
  const { asymId, residueWeights: weights = new Float64Array(size).fill(1) } =
    options;
  vector(weights, "residueWeights", size);
  if (options.interface) chainIds(asymId, size);
  let total = 0;
  for (const w of weights) total += scalar(w, "residue weight", 0, 1);
  const terms = tmTerms(centers, total);
  let bestWeighted = -1,
    best = 0;
  for (let i = 0; i < size; i++) {
    let sum = 0,
      denom = 0;
    for (let j = 0; j < size; j++) {
      const term = expectation(get(i, j), terms, scratch);
      if (options.interface && asymId![i] === asymId![j]) continue;
      const w = weights[i] * weights[j];
      sum += w * term;
      denom += w;
    }
    const score = sum / (1e-8 + denom);
    if (score * weights[i] > bestWeighted) {
      bestWeighted = score * weights[i];
      best = score;
    }
  }
  return best;
}

export interface LddtOptions {
  mask?: Vector;
  cutoff?: number;
}

export interface LddtResult {
  score: number;
  perResidue: number[];
  /** Number of eligible neighbors for each point. */
  counts: number[];
}

/** Approximate lDDT for corresponding points, normalized on [0, 1]. */
export function computeLddt(
  predicted: Matrix,
  reference: Matrix,
  options: LddtOptions = {},
): LddtResult {
  const n = array(predicted, "predicted").length;
  array(reference, "reference", n);
  const { mask, cutoff = 15 } = options;
  scalar(cutoff, "cutoff", Number.MIN_VALUE);
  if (mask !== undefined) vector(mask, "mask", n);
  for (let i = 0; i < n; i++) {
    if (mask)
      check(mask[i] === 0 || mask[i] === 1, "mask values must be zero or one");
    for (const p of [predicted[i], reference[i]]) {
      vector(p, "point[" + i + "]", 3);
      for (const v of p) scalar(v, "coordinate");
    }
  }
  const counts = Array<number>(n).fill(0),
    sums = Array<number>(n).fill(0);
  const eps = 1e-10;
  const distance = (a: Vector, b: Vector) =>
    Math.sqrt(
      eps + (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2,
    );
  let total = 0,
    pairs = 0;
  for (let i = 0; i < n; i++) {
    if (mask && !mask[i]) continue;
    for (let j = i + 1; j < n; j++) {
      if (mask && !mask[j]) continue;
      const d = distance(reference[i], reference[j]);
      if (d >= cutoff) continue;
      const delta = Math.abs(d - distance(predicted[i], predicted[j]));
      const score =
        delta < 0.5
          ? 1
          : delta < 1
            ? 0.75
            : delta < 2
              ? 0.5
              : delta < 4
                ? 0.25
                : 0;
      sums[i] += score;
      sums[j] += score;
      counts[i]++;
      counts[j]++;
      total += 2 * score;
      pairs += 2;
    }
  }
  return {
    score: (eps + total) / (eps + pairs),
    perResidue: sums.map((sum, i) => (eps + sum) / (eps + counts[i])),
    counts,
  };
}
