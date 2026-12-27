import { test } from "node:test";
import assert from "node:assert/strict";
import {
  AlphaFoldError,
  parseAf3Confidence,
  parseAf3Summary,
  parsePae,
  parseConfidence,
  parsePrediction,
  parseResult,
  summarizePrediction,
  parseAf2Ranking,
  parseAf3Ranking,
} from "alphafold-typescript";

const pae = [
  [0, 12],
  [7, 1],
];
const full = {
  atom_plddts: [95, 88, 65],
  atom_chain_ids: ["A", "A", "B"],
  token_chain_ids: ["A", "B"],
  token_res_ids: [1, 1],
  contact_probs: [
    [1, 0.1],
    [0.1, 1],
  ],
  pae,
};
const summary = {
  ptm: 0.73,
  iptm: 0.68,
  ranking_score: 0.74,
  has_clash: 0,
  fraction_disordered: 0.1,
  chain_ids: ["A", "B"],
  chain_ptm: [0.7, 0.9],
  chain_iptm: [0.8, null],
  chain_pair_iptm: [
    [0.7, 0.8],
    [0.8, 0.9],
  ],
  chain_pair_pae_min: [
    [0, 12],
    [7, 1],
  ],
  num_recycles: 10,
};

test("modern PAE formats preserve axis order and copy caller data", () => {
  for (const raw of [
    { pae },
    pae,
    { predicted_aligned_error: pae },
    [{ predicted_aligned_error: pae, max_predicted_aligned_error: 31.75 }],
  ]) {
    const doc = parsePae(raw);
    assert.deepEqual(doc.predictedAlignedError, pae);
    doc.predictedAlignedError[0][0] = 42;
    assert.equal(pae[0][0], 0);
    assert.equal(
      parseResult(JSON.stringify(raw)).pae.predictedAlignedError[0][1],
      12,
    );
  }
  assert.equal(parsePae({ pae, max_pae: 12 }).maxPredictedAlignedError, 12);
  assert.equal(
    parsePae({ pae: [[32]], max_pae: 31.75 }).maxPredictedAlignedError,
    31.75,
  );
});

test("indexed legacy PAE is reconstructed by coordinate and checked for duplicates", () => {
  const legacy = {
    residue1: [1, 2, 2, 1],
    residue2: [2, 1, 2, 1],
    distance: [12, 7, 1, 0],
  };
  assert.deepEqual(parsePae([legacy]).predictedAlignedError, pae);
  for (const bad of [
    { residue2: [2, 1, 1, 1] },
    { residue1: [0, 1, 1, 2] },
    { distance: [1, 2, 3] },
    { distance: [1, 2, 3, 4, 5, 6, 7, 8, 9] },
    { residue2: [1, 1, 2, 7] },
  ]) {
    assert.throws(() => parsePae({ ...legacy, ...bad }), AlphaFoldError);
  }
});

test("invalid JSON, schemas and dimensions are rejected with typed errors", () => {
  for (const input of [
    "{",
    "null",
    "[]",
    "[{}]",
    "[1,2,3,4,5,6,7,8,9,101]",
    '{"status":"ok"}',
  ])
    assert.throws(() => parseResult(input), AlphaFoldError);
  for (const input of [
    [{ pae }, { pae }],
    { pae: [[0, 1]] },
    { pae: [[-1]] },
    { pae, max_pae: 5 },
    { pae: [[null]] },
  ])
    assert.throws(() => parsePae(input), AlphaFoldError);
  for (const raw of [
    { confidenceScore: [22], confidenceCategory: ["H"] },
    { plddt: [1, 2], residueNumber: [4, 4] },
    { plddt: [1], residueNumber: [1, 2] },
  ])
    assert.throws(() => parseConfidence(raw), AlphaFoldError);
  assert.throws(() => parsePrediction({}), { code: "MISSING_DATA" });
});

test("AF2 confidence and ColabFold combined fields share a residue axis", () => {
  const c = parseConfidence({
    confidenceScore: [50, 90],
    residueNumber: [10, 11],
  });
  assert.deepEqual(c.confidenceCategory, ["L", "H"]);
  assert.deepEqual(c.residueNumber, [10, 11]);
  assert.deepEqual(
    parseResult("\uFEFF[50,90]").residueConfidence.confidenceScore,
    [50, 90],
  );
  const r = parseResult(JSON.stringify({ plddt: [50, 90], pae }));
  assert.deepEqual(r.pae.predictedAlignedError, pae);
  assert.equal(summarizePrediction(r).residueConfidence.mean, 70);
  assert.throws(() => parsePrediction({ confidence: { plddt: [80] }, pae }), {
    code: "INCONSISTENT_DATA",
  });
  assert.throws(
    () =>
      parsePrediction({
        confidence: { plddt: [90, 90], pae },
        pae: [
          [1, 1],
          [1, 1],
        ],
      }),
    { code: "INCONSISTENT_DATA" },
  );
});

test("AF3 splits atoms and tokens, including repeated residue IDs", () => {
  const r = parsePrediction({ confidence: full, summary });
  assert.equal(r.atomConfidence.atomPlddts.length, 3);
  assert.equal(r.pae.predictedAlignedError.length, 2);
  assert.deepEqual(r.atomConfidence.tokenResIds, [1, 1]);
  assert.deepEqual(r.atomConfidence.contactProbs, full.contact_probs);
  assert.equal(summarizePrediction(r).atomConfidence.mean, 248 / 3);
  assert.equal(r.summary.chainIptm[1], null);
  assert.equal(r.summary.numRecycles, 10);
  assert.equal(parseResult(JSON.stringify(summary)).summary.hasClash, false);
  assert.equal(parseResult(JSON.stringify(full)).atomConfidence.pae[1][0], 7);
  assert.ok(
    parseAf3Summary({ ...summary, has_clash: true, ranking_score: -99.4 })
      .hasClash,
  );
  assert.equal(
    parseAf3Summary({
      fraction_disordered: 0.2,
      ptm: 0.8,
      has_clash: 0,
      ranking_score: 0.9,
    }).iptm,
    null,
  );
});

test("AF3 shape, chain and score inconsistencies identify the offending input", () => {
  for (const changes of [
    { atom_plddts: [2] },
    { atom_chain_ids: ["C", "B", "A"] },
    { token_res_ids: [1] },
    {
      contact_probs: [
        [1, 1],
        [1, 1.2],
      ],
    },
    { pae: [[1]] },
    { atom_plddts: [200, 0, 0] },
  ])
    assert.throws(
      () => parseAf3Confidence({ ...full, ...changes }),
      AlphaFoldError,
    );
  for (const bad of [
    { chain_ids: ["A", "A"] },
    { chain_iptm: [0] },
    { chain_pair_pae_min: [[0]] },
    { ptm: 1.1 },
    { fraction_disordered: -1 },
    { has_clash: 2 },
    { ranking_score: -101 },
  ])
    assert.throws(
      () => parseAf3Summary({ ...summary, ...bad }),
      AlphaFoldError,
    );
  assert.throws(
    () =>
      parsePrediction({
        confidence: full,
        summary: { ...summary, chain_ids: ["B", "C"] },
      }),
    { code: "INCONSISTENT_DATA" },
  );
  assert.throws(() => parsePrediction({ confidence: [60, 80], summary }), {
    code: "INCONSISTENT_DATA",
  });
});

test("AF2 rankings preserve recorded order and validate both metric scales", () => {
  const original = { order: ["c", "a"], plddts: { a: 81, c: 81 } };
  assert.deepEqual(
    parseAf2Ranking(original).map((r) => r.model),
    ["c", "a"],
  );
  assert.equal(
    parseAf2Ranking({ order: ["a"], "iptm+ptm": { a: 0.75 } })[0].metric,
    "iptm+ptm",
  );
  for (const input of [
    { ...original, order: ["a", "a"] },
    { ...original, order: ["c"] },
    { order: ["a"], "iptm+ptm": { a: 75 } },
    { order: ["b"], plddts: { a: 50 } },
  ])
    assert.throws(() => parseAf2Ranking(input), AlphaFoldError);
});

test("AF3 CSV handles large seeds, ties, quoted columns and negative scores", () => {
  const csv =
    '\uFEFF"sample",ranking_score,seed\r\n2,0.5,9999999999999999999\r\n3,0.5,8\r\n1,-99.5,8\r\n0,1e0,42\r\n';
  const rows = parseAf3Ranking(csv);
  assert.deepEqual(
    rows.map((r) => r.sample),
    [0, 2, 3, 1],
  );
  assert.equal(rows[1].model, "seed-9999999999999999999_sample-2");
  for (const data of [
    "",
    "s,s,r\n1,2,3",
    "seed,sample,ranking_score\n1,2,",
    "seed,sample,ranking_score\n1,2,.5\n1,2,.6",
    csv + "4,NaN,0",
  ])
    assert.throws(() => parseAf3Ranking(data), AlphaFoldError);
});

test("archived categories precede score rounding in prediction summaries", () => {
  const result = parsePrediction({
    confidence: {
      confidenceScore: [50, 70, 90],
      confidenceCategory: ["D", "L", "M"],
    },
  });
  assert.deepEqual(summarizePrediction(result).residueConfidence.categories, {
    D: 1,
    L: 1,
    M: 1,
    H: 0,
  });
  assert.throws(() => parseResult("[90]", { model: 2 }), AlphaFoldError);
});

test("combined AF2 score documents preserve global confidence values", () => {
  const result = parseResult(
    JSON.stringify({
      plddt: [97, 98],
      ptm: 0.88,
      iptm: 0.7,
      ranking_confidence: 0.736,
    }),
  );
  assert.deepEqual(summarizePrediction(result).af2Scores, {
    ptm: 0.88,
    iptm: 0.7,
    rankingConfidence: 0.736,
  });
  assert.throws(() => parseResult('{"plddt":[90],"ptm":2}'), AlphaFoldError);
});
