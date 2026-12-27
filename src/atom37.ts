// Coordinate layout and PDB records adapted from AlphaFold 2.
// Copyright 2021 DeepMind Technologies Limited. Licensed under Apache 2.0.
import { check, integer, scalar } from "./validation.js";
import { selectedSites, type Structure } from "./structure.js";

export const ATOM37_NAMES = Object.freeze([
  "N",
  "CA",
  "C",
  "CB",
  "O",
  "CG",
  "CG1",
  "CG2",
  "OG",
  "OG1",
  "SG",
  "CD",
  "CD1",
  "CD2",
  "ND1",
  "ND2",
  "OD1",
  "OD2",
  "SD",
  "CE",
  "CE1",
  "CE2",
  "CE3",
  "NE",
  "NE1",
  "NE2",
  "OE1",
  "OE2",
  "CH2",
  "NH1",
  "NH2",
  "OH",
  "CZ",
  "CZ2",
  "CZ3",
  "NZ",
  "OXT",
] as const);
export const RESIDUE_NAMES = Object.freeze([
  "ALA",
  "ARG",
  "ASN",
  "ASP",
  "CYS",
  "GLN",
  "GLU",
  "GLY",
  "HIS",
  "ILE",
  "LEU",
  "LYS",
  "MET",
  "PHE",
  "PRO",
  "SER",
  "THR",
  "TRP",
  "TYR",
  "VAL",
  "UNK",
] as const);
const atoms = new Map<string, number>(ATOM37_NAMES.map((name, i) => [name, i]));
const aminoAcids = new Map<string, number>(
  RESIDUE_NAMES.map((name, i) => [name, i]),
);
const chainAlphabet =
  "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";

export interface Atom37 {
  /** Residue type, using the order in RESIDUE_NAMES. */
  aatype: Uint8Array;
  residueIndex: Int32Array;
  chainIndex: Int32Array;
  /** Flat arrays, with position [residue, atom, xyz] stored in row-major order. */
  atomPositions: Float64Array;
  atomMask: Uint8Array;
  bFactors: Float64Array;
}

/** Convert protein coordinates to AlphaFold 2's 37-site representation. */
export function toAtom37(structure: Structure, chainId?: string): Atom37 {
  const rows = [];
  for (const chain of structure.chains) {
    for (const index of chain.residueIndices) {
      const residue = structure.residues[index];
      const id = structure.atoms[residue.atomIndices[0]].authorChainId;
      if (chainId !== undefined && id !== chainId) continue;
      const sites = selectedSites(residue, structure.atoms);
      const known = [...sites].filter(([name]) => atoms.has(name));
      if (!known.length) continue;
      check(
        !residue.insertionCode,
        "atom37 requires residue numbers without insertion codes",
        "UNSUPPORTED_FORMAT",
      );
      check(
        residue.number >= -2147483648 && residue.number <= 2147483647,
        "Residue number exceeds int32",
      );
      rows.push({ id, residue, known });
    }
  }
  const n = rows.length;
  check(n > 0, "No matching atom37 sites", "MISSING_DATA");
  const ids = [...new Set(rows.map((r) => r.id))].sort();
  check(
    ids.length <= chainAlphabet.length,
    "PDB supports at most 62 chains",
    "UNSUPPORTED_FORMAT",
  );
  const result: Atom37 = {
    aatype: new Uint8Array(n),
    residueIndex: new Int32Array(n),
    chainIndex: new Int32Array(n),
    atomPositions: new Float64Array(n * 37 * 3),
    atomMask: new Uint8Array(n * 37),
    bFactors: new Float64Array(n * 37),
  };
  rows.forEach(({ id, residue, known }, i) => {
    result.aatype[i] = aminoAcids.get(residue.name) ?? 20;
    result.residueIndex[i] = residue.number;
    result.chainIndex[i] = ids.indexOf(id);
    for (const [name, index] of known) {
      const offset = i * 37 + atoms.get(name)!;
      const atom = structure.atoms[index];
      result.atomPositions.set([atom.x, atom.y, atom.z], offset * 3);
      result.atomMask[offset] = 1;
      result.bFactors[offset] = atom.bFactor ?? 0;
    }
  });
  return result;
}

function field(v: number, width: number, digits = 0) {
  const text = scalar(v, "PDB field").toFixed(digits);
  check(
    text.length <= width && !text.includes("e"),
    "PDB field exceeds " + width + " columns",
    "UNSUPPORTED_FORMAT",
  );
  return text.padStart(width);
}

/** Write the canonical AlphaFold 2 single-model PDB layout. */
export function atom37ToPdb(protein: Atom37): string {
  const {
    aatype,
    atomPositions,
    atomMask,
    bFactors,
    chainIndex,
    residueIndex,
  } = protein;
  const n = aatype.length;
  check(
    n > 0 &&
      atomPositions.length === n * 37 * 3 &&
      atomMask.length === n * 37 &&
      bFactors.length === n * 37 &&
      chainIndex.length === n &&
      residueIndex.length === n,
    "Inconsistent atom37 dimensions",
    "INCONSISTENT_DATA",
  );
  const lines = ["MODEL     1"];
  let serial = 1;
  for (let i = 0; i < n; i++) {
    const residue = RESIDUE_NAMES[integer(aatype[i], "aatype", 0)];
    const chain = chainAlphabet[integer(chainIndex[i], "chainIndex", 0)];
    check(residue && chain, "Invalid atom37 residue or chain index");
    const address =
      residue +
      " " +
      chain +
      field(integer(residueIndex[i], "residueIndex"), 4);
    for (let j = 0; j < 37; j++) {
      const site = i * 37 + j;
      check(
        atomMask[site] === 0 || atomMask[site] === 1,
        "atomMask requires 0 or 1",
      );
      if (!atomMask[site]) continue;
      const atom = ATOM37_NAMES[j];
      const xyz = [0, 1, 2]
        .map((k) => field(atomPositions[site * 3 + k], 8, 3))
        .join("");
      lines.push(
        "ATOM  " +
          field(serial++, 5) +
          "  " +
          atom.padEnd(3) +
          " " +
          address +
          "    " +
          xyz +
          "  1.00" +
          field(bFactors[site], 6, 2) +
          "          " +
          atom[0].padStart(2),
      );
    }
    if (i === n - 1 || chainIndex[i + 1] !== chainIndex[i])
      lines.push("TER   " + field(serial++, 5) + "      " + address);
  }
  lines.push("ENDMDL", "END");
  return lines.map((line) => line.padEnd(80)).join("\n") + "\n";
}
