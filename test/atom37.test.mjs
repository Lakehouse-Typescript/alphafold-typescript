import assert from "node:assert/strict";
import { test } from "node:test";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import {
  ATOM37_NAMES,
  RESIDUE_NAMES,
  parseStructure,
  toAtom37,
  atom37ToPdb,
  AlphaFoldError,
} from "alphafold-typescript";
const input = readFileSync(
  new URL("../examples/hemoglobin/AF-P69905-F1-model_v6.cif", import.meta.url),
  "utf8",
);
const structure = parseStructure(input);

test("matches upstream atom37 order and canonical Python PDB byte for byte", () => {
  const protein = toAtom37(structure);
  assert.equal(ATOM37_NAMES.length, 37);
  assert.equal(ATOM37_NAMES[1], "CA");
  assert.equal(ATOM37_NAMES[36], "OXT");
  assert.equal(RESIDUE_NAMES[protein.aatype[0]], "MET");
  assert.equal(RESIDUE_NAMES[protein.aatype[141]], "ARG");
  assert.equal(
    protein.atomMask.reduce((total, n) => total + n),
    1077,
  );
  assert.deepEqual(Array.from(protein.atomPositions.slice(3, 6)), [
    structure.atoms[1].x,
    structure.atoms[1].y,
    structure.atoms[1].z,
  ]);
  const pdb = atom37ToPdb(protein);
  assert.equal(
    createHash("sha256").update(pdb).digest("hex"),
    "1b74d3da376ae1b48a1cbe9d0a697a7bdde8f3f6a7e7daf8082ac408930bf99d",
  );
  assert.ok(
    pdb
      .trimEnd()
      .split("\n")
      .slice(0, -1)
      .every((line) => line.length === 80),
  );
  assert.deepEqual(toAtom37(parseStructure(pdb)), protein);
});

test("preserves author numbering and selects whole chains with a sorted chain index", () => {
  const two =
    parseStructure(`ATOM      1  CA  UNK C  -1      11.104  13.207   9.223  1.00 50.00           C
ATOM      2  H   UNK C  -1      11.105  13.207   9.223  1.00 80.00           H
ATOM      3  CA  GLY B  12      12.000  10.000   9.223  1.00 90.00           C
END`);
  const p = toAtom37(two);
  assert.deepEqual([...p.chainIndex], [1, 0]);
  assert.deepEqual([...p.residueIndex], [-1, 12]);
  assert.deepEqual([...p.aatype], [20, 7]);
  assert.deepEqual([...toAtom37(two, "B").aatype], [7]);
  assert.throws(() => toAtom37(two, "A"), { code: "MISSING_DATA" });
  const pdb = atom37ToPdb(p);
  assert.equal(pdb.match(/^TER/gm).length, 2);
  assert.deepEqual(toAtom37(parseStructure(pdb)), p);
});

test("rejects unrepresentable residues, atom masks, fields and indexing", () => {
  const withInsertion = structuredClone(structure);
  withInsertion.residues[0].insertionCode = "A";
  assert.throws(() => toAtom37(withInsertion), { code: "UNSUPPORTED_FORMAT" });
  for (const set of [
    (p) => (p.atomPositions[0] = 1e8),
    (p) => (p.bFactors[0] = Number.NaN),
    (p) => (p.atomMask[0] = 2),
    (p) => (p.aatype[0] = 21),
    (p) => (p.residueIndex[0] = 10000),
    (p) => (p.chainIndex[0] = 63),
    (p) => (p.bFactors = new Float64Array(1)),
  ]) {
    const p = toAtom37(structure);
    set(p);
    assert.throws(() => atom37ToPdb(p), AlphaFoldError);
  }
});
