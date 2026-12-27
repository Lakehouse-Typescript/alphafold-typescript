import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { compare } from "../reference/compare.mjs";
import {
  AlphaFoldError,
  computeConfidenceMetrics,
  computePLDDT,
  computePredictedAlignedError,
  predictedTmScore,
  computeLddt,
  confidenceCategory,
  confidenceJson,
  summarizePLDDT,
  paeJson,
  parsePae,
  parseConfidence,
  summarizePae,
} from "alphafold-typescript";

const sample = JSON.parse(
  readFileSync(new URL("fixtures/af2.json", import.meta.url)),
);
const close = (a, b, tol = 1e-10) =>
  assert.ok(Math.abs(a - b) < tol, a + " vs " + b);

test("matches the upstream confidence reference, including file serialization", () => {
  assert.ok(compare(sample).values > 100);
  assert.deepEqual(
    JSON.parse(confidenceJson(computePLDDT(sample.local))),
    sample.confidence,
  );
  const pae = computePredictedAlignedError(sample.logits, sample.breaks);
  assert.deepEqual(
    JSON.parse(
      paeJson(pae.predictedAlignedError, pae.maxPredictedAlignedError),
    ),
    sample.pae,
  );
});

test("pLDDT has stable normalization and accepts typed rows", () => {
  assert.deepEqual(
    computePLDDT([
      [1e6, -1e6],
      new Float32Array([0, 0]),
      new Float64Array([-1e4, 1e4]),
    ]),
    [25, 50, 75],
  );
  assert.deepEqual(computePLDDT([[50]]), [50]);
  const p = computePLDDT([
    [1, 2, 3],
    [1001, 1002, 1003],
  ]);
  close(p[0], p[1]);
});

test("handles exact pLDDT thresholds and scores at both limits", () => {
  const values = [0, 49.999, 50, 69.99, 70, 89.999, 90, 100];
  assert.deepEqual(values.map(confidenceCategory), Array.from("DDLLMMHH"));
  const info = summarizePLDDT(values);
  assert.deepEqual(info.categories, { D: 2, L: 2, M: 2, H: 2 });
  assert.equal(info.count, 8);
  assert.equal(info.min, 0);
  assert.equal(info.max, 100);
  assert.deepEqual(
    parseConfidence(confidenceJson(values)).confidenceCategory,
    Array.from("DDLLMMHH"),
  );
  for (const x of [-1, 101, NaN, Infinity, "59", null])
    assert.throws(() => confidenceCategory(x), AlphaFoldError);
});

test("serializers follow Python binary ties and NumPy decimal ties", () => {
  const scores = [0.125, 0.375, 2.675, 2.685, 90.125, 90.375];
  assert.deepEqual(
    JSON.parse(confidenceJson(scores)).confidenceScore,
    [0.12, 0.38, 2.67, 2.69, 90.12, 90.38],
  );
  const matrix = [new Float64Array([0.25, 0.75]), [1.25, 1.75]];
  assert.deepEqual(parsePae(paeJson(matrix, 2)).predictedAlignedError, [
    [0.2, 0.8],
    [1.2, 1.8],
  ]);
});

test("PAE stays directional, includes a final overflow bin, and skips probability storage by default", () => {
  const high = [0, 0, 1000],
    low = [1000, 0, 0],
    mid = [0, 1000, 0],
    uniform = [0, 0, 0];
  const logits = [
    [low, high],
    [mid, uniform],
  ];
  const out = computePredictedAlignedError(logits, [0, 2]);
  assert.equal(out.maxPredictedAlignedError, 5);
  assert.ok(!("alignedConfidenceProbs" in out));
  assert.deepEqual(out.predictedAlignedError, [
    [1, 5],
    [3, 3],
  ]);
  assert.deepEqual(summarizePae(out.predictedAlignedError), {
    size: 2,
    min: 1,
    max: 5,
    mean: 3,
  });
  assert.deepEqual(
    computePredictedAlignedError({ data: logits.flat(2), size: 2 }, [0, 2]),
    out,
  );
  const p = computePredictedAlignedError(logits, [0, 2], {
    includeProbabilities: true,
  });
  assert.deepEqual(p.alignedConfidenceProbs[0][1], [0, 0, 1]);
});

test("pTM and ipTM respect weights, masks, and empty interfaces", () => {
  const focus = [2000, 0, 0],
    other = [0, 0, 2000],
    edges = [0, 1];
  const logits = [
    [focus, other],
    [other, focus],
  ];
  const tm = predictedTmScore(logits, edges);
  const iptm = predictedTmScore(logits, edges, {
    interface: true,
    asymId: ["A", "B"],
  });
  assert.ok(tm > iptm && iptm > 0);
  assert.equal(
    predictedTmScore(logits, edges, { interface: true, asymId: ["A", "A"] }),
    0,
  );
  assert.equal(predictedTmScore(logits, edges, { residueWeights: [0, 0] }), 0);
  const single = predictedTmScore([[focus]], edges);
  close(predictedTmScore(logits, edges, { residueWeights: [1, 0] }), single);
  const d0 = 1.24 * Math.cbrt(4) - 1.8;
  close(
    predictedTmScore(logits, edges, { residueWeights: [0, 0.5] }),
    0.25 / (0.25 + 1e-8) / (1 + 0.25 / d0 ** 2),
  );
});

test("incorrect dimensions, holes and nonfinite confidence inputs fail before use", () => {
  for (const value of [
    [],
    [[]],
    [[1], [1, 2]],
    [[Infinity]],
    [[NaN]],
    new Array(2),
    [["1"]],
  ]) {
    assert.throws(() => computePLDDT(value), AlphaFoldError);
  }
  for (const [x, b] of [
    [[], [0, 1]],
    [[[[0, 0]]], [0, 1]],
    [sample.logits, []],
    [sample.logits, [1, 0]],
    [sample.logits, [0, Infinity]],
    [{ data: [1], size: 2 }, [0, 1]],
    [[[[1, NaN, 0]]], [0, 1]],
  ]) {
    assert.throws(() => computePredictedAlignedError(x, b), AlphaFoldError);
  }
  for (const options of [
    { interface: true },
    { interface: true, asymId: [1] },
    { residueWeights: [0, 1, -1] },
    { residueWeights: [1, 2, 1] },
  ])
    assert.throws(
      () => predictedTmScore(sample.logits, sample.breaks, options),
      AlphaFoldError,
    );
  for (const value of [[], [[0, 1]], [[NaN]], [[-1]]])
    assert.throws(() => paeJson(value, 1), AlphaFoldError);
});

test("lDDT weights eligible pairs, omits self, and exposes unscored points", () => {
  const reference = [
    [0, 0, 0],
    [1, 0, 0],
    [3, 0, 0],
    [50, 0, 0],
  ];
  const predicted = [
    [0, 0, 0],
    [1, 0, 0],
    [9, 0, 0],
    [100, 0, 0],
  ];
  const value = computeLddt(predicted, reference);
  close(value.score, 1 / 3);
  close(value.perResidue[1], 0.5);
  close(value.perResidue[2], 0);
  assert.deepEqual(value.counts, [2, 2, 2, 0]);
  assert.equal(value.perResidue[3], 1);
  assert.equal(
    computeLddt(predicted, reference, { mask: [1, 1, 0, 1] }).score,
    1,
  );
  assert.deepEqual(
    computeLddt(predicted, reference, { cutoff: 2 }).counts,
    [1, 1, 0, 0],
  );
  for (const options of [{ mask: [1] }, { cutoff: 0 }, { mask: [0, 1, 2, 0] }])
    assert.throws(
      () => computeLddt(predicted, reference, options),
      AlphaFoldError,
    );
  assert.throws(() => computeLddt([[0, 1]], [[1, 2, 3]]), AlphaFoldError);
});

test("combined confidence heads use monomer and multimer ranking conventions", () => {
  const head = { predicted_lddt: { logits: sample.local } };
  const mono = computeConfidenceMetrics(head);
  close(mono.rankingConfidence, summarizePLDDT(sample.scores).mean);
  assert.equal(mono.ptm, undefined);
  assert.throws(() => computeConfidenceMetrics(head, { multimer: true }), {
    code: "MISSING_DATA",
  });
  const full = {
    ...head,
    predicted_aligned_error: { logits: sample.logits, breaks: sample.breaks },
  };
  const ptm = computeConfidenceMetrics(full, { includeProbabilities: true });
  assert.equal(ptm.rankingConfidence, mono.rankingConfidence);
  assert.equal(ptm.iptm, undefined);
  close(ptm.ptm, sample.ptm);
  assert.deepEqual(
    ptm.alignedConfidenceProbs,
    computePredictedAlignedError(sample.logits, sample.breaks, {
      includeProbabilities: true,
    }).alignedConfidenceProbs,
  );
  assert.throws(
    () => computeConfidenceMetrics(full, { multimer: true }),
    /asymId/,
  );
  assert.throws(
    () =>
      computeConfidenceMetrics({
        ...full,
        predicted_lddt: { logits: [[0, 0]] },
      }),
    { code: "INCONSISTENT_DATA" },
  );
  assert.throws(() => computeConfidenceMetrics({}), AlphaFoldError);
  assert.throws(() => computePredictedAlignedError(17, [0, 1]), AlphaFoldError);
});
