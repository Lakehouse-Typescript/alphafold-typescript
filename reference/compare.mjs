import assert from "node:assert/strict";
import { createInterface } from "node:readline";
import {
  computeConfidenceMetrics,
  computePLDDT,
  computePredictedAlignedError,
  predictedTmScore,
} from "../dist/confidence.js";

export function compare(sample) {
  const stats = { values: 0, maxError: 0 };
  function near(actual, expected) {
    if (Array.isArray(expected)) {
      assert.equal(actual.length, expected.length);
      for (let i = 0; i < expected.length; i++) near(actual[i], expected[i]);
      return;
    }
    const error = Math.abs(actual - expected);
    assert.ok(error < 1e-10, actual + " vs " + expected);
    stats.values++;
    stats.maxError = Math.max(stats.maxError, error);
  }
  const { logits, breaks, chains, local } = sample;
  near(computePLDDT(local), sample.scores);
  for (const input of [
    logits,
    { size: logits.length, data: new Float64Array(logits.flat(2)) },
  ]) {
    const a = computePredictedAlignedError(input, breaks, {
      includeProbabilities: true,
    });
    const combined = computeConfidenceMetrics(
      {
        predicted_lddt: { logits: local },
        predicted_aligned_error: { logits: input, breaks, asym_id: chains },
      },
      { multimer: true },
    );
    assert.deepEqual(combined.predictedAlignedError, a.predictedAlignedError);
    near(combined.ptm, sample.ptm);
    near(combined.iptm, sample.iptm);
    near(combined.rankingConfidence, 0.8 * sample.iptm + 0.2 * sample.ptm);
    near(a.predictedAlignedError, sample.predicted_aligned_error);
    near(a.maxPredictedAlignedError, sample.max_predicted_aligned_error);
    near(a.alignedConfidenceProbs, sample.aligned_confidence_probs);
    near(predictedTmScore(input, breaks), sample.ptm);
    near(
      predictedTmScore(input, breaks, { asymId: chains, interface: true }),
      sample.iptm,
    );
  }
  return stats;
}
if (process.argv[1]?.endsWith("compare.mjs")) {
  let cases = 0,
    values = 0,
    maxError = 0;
  for await (const line of createInterface({ input: process.stdin })) {
    const report = compare(JSON.parse(line));
    cases++;
    values += report.values;
    maxError = Math.max(maxError, report.maxError);
  }
  assert.ok(cases > 0);
  console.log({ cases, values, maxError });
}
