import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import {
  parseStructure,
  parsePrediction,
  parseResult,
  summarizeStructure,
  compareStructures,
  AlphaFoldError,
} from "alphafold-typescript";

const cif = readFileSync(
  new URL("./fixtures/three.cif", import.meta.url),
  "utf8",
);
const pdb = `HEADER    EXAMPLE
MODEL        1
ATOM      1  CA AALA A  11A     11.104  13.207   9.223  0.40 50.00           C
ATOM      2  CA BALA A  11A     11.105  13.207   9.223  0.60 80.00           C
ATOM      3  CA  GLY A  12      12.000  10.000   9.223  1.00 90.00           C
ATOM      4  CA  LEU B  12      12.000  13.207   9.225  1.00 95.00           C
ENDMDL
MODEL        2
ATOM      5  CA  GLY A  12      14.000  10.000   9.223  1.00 92.00           C
ENDMDL
END`;

test("PDB selects one model and the highest occupancy conformer per site", () => {
  const s = parseStructure(pdb.replaceAll("\n", "\r\n"));
  assert.equal(s.atoms.length, 4);
  assert.equal(s.chains.length, 2);
  assert.equal(s.residues.length, 3);
  assert.equal(s.residues[0].insertionCode, "A");
  assert.equal(s.residues[0].caIndex, 1);
  assert.equal(s.residues[0].meanPLDDT, 80);
  assert.deepEqual(s.chains[0].residueIndices, [0, 1]);
  assert.deepEqual(summarizeStructure(s).chains[0].residueConfidence.mean, 85);
  assert.equal(parseStructure(pdb, { model: 2 }).atoms[0].x, 14);
  assert.throws(() => parseStructure(pdb, { model: 3 }), {
    code: "MISSING_DATA",
  });
});

test("mmCIF skips unrelated loops and multiline text, preserving quoted values, atom order and both chain IDs", () => {
  const s = parseStructure(cif);
  assert.deepEqual(
    s.chains.map((c) => c.id),
    ["AA", "B"],
  );
  assert.equal(s.atoms[0].authorChainId, "X");
  assert.equal(s.atoms[0].x, 3);
  assert.equal(s.atoms[0].labelResidueNumber, 1);
  assert.equal(s.atoms[2].labelResidueNumber, null);
  assert.equal(s.atoms[2].record, "HETATM");
  assert.equal(s.residues[1].caIndex, null);
  assert.equal(s.residues[0].number, 14);
  assert.equal(s.residues[0].insertionCode, "A");
  assert.equal(s.residues[0].meanPLDDT, 91.5);
  const second = parseResult(cif, { model: 2 }).structure;
  assert.equal(second.atoms.length, 1);
  assert.equal(second.atoms[0].x, 33);
  assert.deepEqual(parseStructure(cif.replaceAll("\n", "\r\n")), s);
});

test("single-site mmCIF reads mixed-case tags and unknown temperature factors", () => {
  const single = `data_single
_atom_site.id 1
_atom_site.auth_asym_id A
_atom_site.auth_seq_id -2
_atom_site.auth_atom_id "C1'"
_atom_site.auth_comp_id DA
_atom_site.cartn_x 1e1
_atom_site.Cartn_Y 2
_atom_site.Cartn_z -12.5
_atom_site.B_iso_or_equiv ?
`;
  const s = parseStructure(single);
  assert.equal(s.atoms[0].name, "C1'");
  assert.equal(s.atoms[0].x, 10);
  assert.equal(s.residues[0].meanPLDDT, null);
  assert.equal(summarizeStructure(s).residueConfidence, null);
  assert.equal(s.atoms[0].authorChainId, "A");
  assert.equal(s.atoms[0].residueNumber, -2);
});

test("malformed coordinates, missing values and partial records give parsing errors", () => {
  for (const text of [
    "",
    "ATOM      2",
    "data_empty\n#",
    cif.replace("2.03 3.0(1)", "? 3.0"),
    cif.replace("14 11 22 33", "14 22 33"),
    cif.replace("'CA'", "'CA"),
    cif + "\ndata_more\n",
    cif + "\n;unclosed",
    cif.replace(
      "_atom_site.id\n_atom_site.label_atom_id",
      "_atom_site.id\n_atom_site.id",
    ),
    pdb.replace("11.104", "11.xxx"),
  ]) {
    assert.throws(() => parseStructure(text), AlphaFoldError);
  }
  assert.throws(() => parseStructure(pdb, { model: 0 }), AlphaFoldError);
});

test("bundle cross checks preserve AF3 per-atom values separately from token counts", () => {
  const confidence = {
    atom_chain_ids: ["AA", "AA", "B"],
    token_chain_ids: ["AA", "B", "B"],
    atom_plddts: [95, 88, 65],
    pae: [
      [0, 1, 2],
      [1, 0, 2],
      [2, 1, 0],
    ],
  };
  assert.equal(
    parsePrediction({ structure: cif, confidence }).pae.predictedAlignedError
      .length,
    3,
  );
  assert.throws(
    () =>
      parsePrediction({
        structure: cif,
        confidence: { ...confidence, atom_chain_ids: ["AA", "B", "AA"] },
      }),
    { code: "INCONSISTENT_DATA" },
  );
  assert.throws(() => parsePrediction({ structure: cif, confidence: [78] }), {
    code: "INCONSISTENT_DATA",
  });
});

test("AFDB example retains all 1,077 atoms and matches the separately archived residue scores", () => {
  const read = (s) =>
    readFileSync(
      new URL("../examples/hemoglobin/AF-P69905-F1-" + s, import.meta.url),
      "utf8",
    );
  const result = parsePrediction({
    structure: read("model_v6.cif"),
    confidence: read("confidence_v6.json"),
    pae: read("predicted_aligned_error_v6.json"),
  });
  const s = result.structure;
  assert.equal(s.atoms.length, 1077);
  assert.equal(s.residues.length, 142);
  assert.equal(s.chains.length, 1);
  assert.equal(s.atoms[s.residues[141].caIndex].residueName, "ARG");
  assert.equal(
    summarizeStructure(s).residueConfidence.mean.toFixed(2),
    "98.06",
  );
  for (const [i, r] of s.residues.entries())
    assert.ok(
      Math.abs(r.meanPLDDT - result.residueConfidence.confidenceScore[i]) <
        1e-8,
    );
  assert.equal(result.pae.predictedAlignedError.length, 142);
});

test("structure metrics remove rotation and translation, retain reflection, and report partial matches", () => {
  const source = parseStructure(
    readFileSync(
      new URL(
        "../examples/hemoglobin/AF-P69905-F1-model_v6.cif",
        import.meta.url,
      ),
      "utf8",
    ),
  );
  const target = structuredClone(source);
  for (const a of target.atoms) [a.x, a.y, a.z] = [-a.z + 9, a.y - 5, a.x + 20];
  const same = compareStructures(source, target);
  assert.ok(same.rmsd < 1e-10);
  assert.equal(same.lddt.score, 1);
  for (const a of target.atoms) a.y *= -1;
  const mirror = compareStructures(source, target);
  assert.ok(mirror.rmsd > 5);
  assert.equal(mirror.lddt.score, 1);
  target.residues.shift();
  const partial = compareStructures(source, target);
  assert.equal(partial.matched, 141);
  assert.equal(partial.predictedCount, 142);
  assert.equal(partial.referenceCount, 141);
  assert.throws(() => compareStructures(source, parseStructure(cif)), {
    code: "MISSING_DATA",
  });
});

test("a reversed residue sequence cannot quietly reassign structure scores", () => {
  assert.throws(
    () =>
      parsePrediction({
        structure: cif,
        confidence: { residueNumber: [2, 1], confidenceScore: [85, 75] },
      }),
    { code: "INCONSISTENT_DATA" },
  );
});

test("unexpected top-level mmCIF tokens report a line number", () => {
  assert.throws(() => parseStructure("data_a\nstray"), /line 2/);
});
