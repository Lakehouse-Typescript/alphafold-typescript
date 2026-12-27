import { atomSites } from "./cif.js";
import { summarizePLDDT, type ConfidenceSummary } from "./confidence.js";
import { check, integer, label, scalar } from "./validation.js";

export type StructureFormat = "pdb" | "mmcif";
export interface Atom {
  record: "ATOM" | "HETATM";
  serial: number;
  name: string;
  element: string;
  altLoc: string;
  residueName: string;
  /** mmCIF label_asym_id, falling back to auth_asym_id. */
  chainId: string;
  authorChainId: string;
  residueNumber: number;
  labelResidueNumber: number | null;
  insertionCode: string;
  x: number;
  y: number;
  z: number;
  occupancy: number | null;
  bFactor: number | null;
}

export interface Residue {
  name: string;
  chainId: string;
  number: number;
  insertionCode: string;
  atomIndices: number[];
  /** Arithmetic mean of the selected atom B-field values on a 0–100 scale. */
  meanPLDDT: number | null;
  caIndex: number | null;
}

export interface Chain {
  id: string;
  residueIndices: number[];
  atomCount: number;
}

export interface Structure {
  format: StructureFormat;
  model: number;
  atoms: Atom[];
  residues: Residue[];
  chains: Chain[];
}

export interface StructureOptions {
  format?: StructureFormat;
  /** Defaults to the first model encountered. */
  model?: number;
}

function decimal(
  value: string | undefined | null,
  field: string,
  line: number,
) {
  const s = value?.trim();
  check(
    s && /^[+-]?(?:\d+\.?\d*|\.\d+)(?:\(\d+\))?(?:[eE][+-]?\d+)?$/.test(s),
    "Invalid " + field + " at line " + line,
  );
  return scalar(Number(s.replace(/\(\d+\)/, "")), field + " at line " + line);
}
function optional(
  value: string | undefined | null,
  field: string,
  line: number,
) {
  return value?.trim() ? decimal(value, field, line) : null;
}
function id(
  value: string | undefined | null,
  field: string,
  line: number,
  min?: number,
) {
  return integer(decimal(value, field, line), field + " at line " + line, min);
}

function readPdb(text: string, target?: number) {
  const atoms: Atom[] = [];
  let model = 1,
    chosen = target,
    explicit = false,
    active = true;
  let line = 0;
  for (const row of text.split(/\r\n?|\n/)) {
    line++;
    const record = row.slice(0, 6).trim();
    if (record === "END") break;
    if (record === "MODEL") {
      model = id(row.slice(6).trim(), "model", line, 1);
      active = explicit = true;
      continue;
    }
    if (record === "ENDMDL") {
      active = false;
      continue;
    }
    if ((record !== "ATOM" && record !== "HETATM") || (explicit && !active))
      continue;
    chosen ??= model;
    if (chosen !== model) continue;
    const chainId = row.slice(21, 22).trim(),
      name = label(row.slice(12, 16).trim(), "Atom name at line " + line);
    atoms.push({
      record,
      serial: id(row.slice(6, 11), "serial", line),
      name,
      altLoc: row.slice(16, 17).trim(),
      residueName: label(row.slice(17, 20).trim(), "Residue at line " + line),
      chainId,
      authorChainId: chainId,
      residueNumber: id(row.slice(22, 26), "residue number", line),
      labelResidueNumber: null,
      insertionCode: row.slice(26, 27).trim(),
      x: decimal(row.slice(30, 38), "x", line),
      y: decimal(row.slice(38, 46), "y", line),
      z: decimal(row.slice(46, 54), "z", line),
      occupancy: optional(row.slice(54, 60), "occupancy", line),
      bFactor: optional(row.slice(60, 66), "B factor", line),
      element: row.slice(76, 78).trim(),
    });
  }
  return { atoms, model: chosen ?? 1 };
}

function readCif(text: string, target?: number) {
  const atoms: Atom[] = [];
  let chosen = target;
  for (const { site: s, line } of atomSites(text)) {
    const model = id(s.pdbx_pdb_model_num ?? "1", "model", line, 1);
    chosen ??= model;
    if (model !== chosen) continue;
    const record = (s.group_pdb ?? "ATOM").toUpperCase();
    check(
      record === "ATOM" || record === "HETATM",
      "Invalid group_PDB at line " + line,
    );
    const chainId = label(
      s.label_asym_id ?? s.auth_asym_id,
      "Chain at line " + line,
    );
    const seq =
      s.label_seq_id == null ? null : id(s.label_seq_id, "label_seq_id", line);
    const residueNumber =
      s.auth_seq_id == null ? seq : id(s.auth_seq_id, "auth_seq_id", line);
    check(residueNumber !== null, "Missing residue number at line " + line);
    atoms.push({
      record,
      serial: id(s.id, "atom ID", line),
      name: label(
        s.label_atom_id ?? s.auth_atom_id,
        "Atom name at line " + line,
      ),
      element: s.type_symbol ?? "",
      altLoc: s.label_alt_id ?? "",
      residueName: label(
        s.label_comp_id ?? s.auth_comp_id,
        "Residue at line " + line,
      ),
      chainId,
      authorChainId: s.auth_asym_id ?? chainId,
      residueNumber,
      labelResidueNumber: seq,
      insertionCode: s.pdbx_pdb_ins_code ?? "",
      x: decimal(s.cartn_x, "Cartn_x", line),
      y: decimal(s.cartn_y, "Cartn_y", line),
      z: decimal(s.cartn_z, "Cartn_z", line),
      occupancy: optional(s.occupancy, "occupancy", line),
      bFactor: optional(s.b_iso_or_equiv, "B_iso_or_equiv", line),
    });
  }
  return { atoms, model: chosen ?? 1 };
}

function groupAtoms(atoms: Atom[]) {
  const residues: Residue[] = [];
  const byId = new Map<string, Residue>(),
    byChain = new Map<string, Chain>();
  for (let index = 0; index < atoms.length; index++) {
    const a = atoms[index];
    let chain = byChain.get(a.chainId);
    if (!chain) {
      chain = { id: a.chainId, residueIndices: [], atomCount: 0 };
      byChain.set(a.chainId, chain);
    }
    chain.atomCount++;
    const id = JSON.stringify([
      a.chainId,
      a.residueNumber,
      a.insertionCode,
      a.labelResidueNumber,
      a.residueName,
    ]);
    let r = byId.get(id);
    if (!r) {
      r = {
        name: a.residueName,
        chainId: a.chainId,
        number: a.residueNumber,
        insertionCode: a.insertionCode,
        atomIndices: [],
        meanPLDDT: null,
        caIndex: null,
      };
      byId.set(id, r);
      chain.residueIndices.push(residues.length);
      residues.push(r);
    }
    r.atomIndices.push(index);
  }
  for (const r of residues) {
    const sites = selectedSites(r, atoms);
    const ca = sites.get("CA");
    if (
      ca !== undefined &&
      (atoms[ca].element === "" || atoms[ca].element.toUpperCase() === "C")
    )
      r.caIndex = ca;
    let sum = 0,
      count = 0;
    for (const i of sites.values()) {
      const score = atoms[i].bFactor;
      if (score !== null && score >= 0 && score <= 100) {
        sum += score;
        count++;
      }
    }
    if (count === sites.size) r.meanPLDDT = sum / count;
  }
  return { residues, chains: [...byChain.values()] };
}

/** @internal */
export function selectedSites(r: Residue, atoms: Atom[]) {
  const sites = new Map<string, number>();
  for (const index of r.atomIndices) {
    const a = atoms[index],
      previous = sites.get(a.name);
    if (previous === undefined || preferred(a, atoms[previous]))
      sites.set(a.name, index);
  }
  return sites;
}

function preferred(a: Atom, b: Atom) {
  const diff = (a.occupancy ?? 1) - (b.occupancy ?? 1);
  return diff === 0 ? a.altLoc < b.altLoc : diff > 0;
}

export function parseStructure(
  text: string,
  options: StructureOptions = {},
): Structure {
  check(typeof text === "string" && text.trim(), "Expected PDB or mmCIF text");
  const content = text.replace(/^\uFEFF/, "");
  const format =
    options.format ??
    (/^(?:data_|_atom_site\.|loop_\s*$)/im.test(content) ? "mmcif" : "pdb");
  check(
    format === "pdb" || format === "mmcif",
    "Expected pdb or mmcif",
    "UNSUPPORTED_FORMAT",
  );
  if (options.model !== undefined) integer(options.model, "model", 1);
  const { atoms, model } =
    format === "pdb"
      ? readPdb(content, options.model)
      : readCif(content, options.model);
  check(
    atoms.length,
    "No atoms found in " + format + " model " + model,
    "MISSING_DATA",
  );
  return { format, model, atoms, ...groupAtoms(atoms) };
}

export interface StructureSummary {
  format: StructureFormat;
  model: number;
  atomCount: number;
  residueCount: number;
  chains: {
    id: string;
    atomCount: number;
    residueCount: number;
    residueConfidence: ConfidenceSummary | null;
  }[];
  residueConfidence: ConfidenceSummary | null;
}

/** Interprets the temperature-factor column as confidence for prediction files. */
export function summarizeStructure(s: Structure): StructureSummary {
  function confidence(rs: Residue[]) {
    const scores = rs.flatMap((r) =>
      r.meanPLDDT === null ? [] : [r.meanPLDDT],
    );
    return scores.length ? summarizePLDDT(scores) : null;
  }
  return {
    format: s.format,
    model: s.model,
    atomCount: s.atoms.length,
    residueCount: s.residues.length,
    chains: s.chains.map((c) => ({
      id: c.id,
      atomCount: c.atomCount,
      residueCount: c.residueIndices.length,
      residueConfidence: confidence(c.residueIndices.map((i) => s.residues[i])),
    })),
    residueConfidence: confidence(s.residues),
  };
}
