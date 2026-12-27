import assert from "node:assert/strict";
import { createInterface } from "node:readline";
import { computeLddt, compareStructures } from "alphafold-typescript";

function structure(points) {
  return {
    residues: points.map((_, i) => ({
      number: i,
      insertionCode: "",
      name: "GLY",
      caIndex: i,
    })),
    atoms: points.map(([x, y, z]) => ({ x, y, z, authorChainId: "A" })),
  };
}
let cases = 0,
  maxRmsdError = 0,
  maxLddtError = 0;
for await (const line of createInterface({ input: process.stdin })) {
  const { a, b, score, perResidue, mask, rmsd } = JSON.parse(line);
  const lddt = computeLddt(a, b, { mask });
  const fit = compareStructures(structure(a), structure(b));
  maxRmsdError = Math.max(maxRmsdError, Math.abs(fit.rmsd - rmsd));
  assert.equal(lddt.perResidue.length, perResidue.length);
  maxLddtError = Math.max(
    maxLddtError,
    Math.abs(lddt.score - score),
    ...perResidue.map((v, i) => Math.abs(v - lddt.perResidue[i])),
  );
  cases++;
}
console.log({ cases, maxRmsdError, maxLddtError });
assert.equal(cases, 100);
assert.ok(maxRmsdError < 1e-10 && maxLddtError < 1e-10);
