import {
  array,
  check,
  integer,
  label,
  object,
  parseJson,
  scalar,
  validateSquare,
} from "./validation.js";

export interface Af3Confidence {
  atomPlddts: number[];
  atomChainIds: string[];
  tokenChainIds: string[];
  tokenResIds?: number[];
  pae: number[][];
  contactProbs?: number[][];
}

function chains(raw: unknown, key: string, n?: number) {
  return Array.from(array(raw, key, n), (id) => label(id, key));
}

export function parseAf3Confidence(input: unknown): Af3Confidence {
  const data = object(parseJson(input), "AlphaFold 3 confidence");
  const atomPlddts = Array.from(array(data.atom_plddts, "atom_plddts"), (v) =>
    scalar(v, "atom_plddts", 0, 100),
  );
  const atomChainIds = chains(
    data.atom_chain_ids,
    "atom_chain_ids",
    atomPlddts.length,
  );
  const tokenChainIds = chains(data.token_chain_ids, "token_chain_ids");
  const n = tokenChainIds.length;
  const atomSet = new Set(atomChainIds),
    tokenSet = new Set(tokenChainIds);
  check(
    atomSet.size === tokenSet.size &&
      [...atomSet].every((id) => tokenSet.has(id)),
    "Atom and token chains disagree",
    "INCONSISTENT_DATA",
  );
  validateSquare(data.pae, "pae", Infinity, n);
  const result: Af3Confidence = {
    atomPlddts,
    atomChainIds,
    tokenChainIds,
    pae: data.pae.map((row) => Array.from(row)),
  };
  if (data.token_res_ids !== undefined)
    result.tokenResIds = Array.from(
      array(data.token_res_ids, "token_res_ids", n),
      (v) => integer(v, "token_res_ids"),
    );
  if (data.contact_probs !== undefined) {
    validateSquare(data.contact_probs, "contact_probs", 1, n);
    result.contactProbs = data.contact_probs.map((row) => Array.from(row));
  }
  return result;
}

type OptionalScore = number | null;
export interface Af3Summary {
  ptm: OptionalScore;
  iptm: OptionalScore;
  fractionDisordered: number;
  hasClash: boolean;
  rankingScore: number;
  chainIds?: string[];
  chainPtm?: OptionalScore[];
  chainIptm?: OptionalScore[];
  chainPairIptm?: OptionalScore[][];
  chainPairPaeMin?: OptionalScore[][];
  numRecycles?: number;
}

function score(v: unknown, key: string, max = 1) {
  return v === null ? null : scalar(v, key, 0, max);
}

/** Accepts null values for unavailable chain metrics and numeric clash flags. */
export function parseAf3Summary(input: unknown): Af3Summary {
  const data = object(parseJson(input), "AlphaFold 3 summary");
  const flag = data.has_clash;
  check(
    typeof flag === "boolean" || flag === 1 || flag === 0,
    "has_clash must be a boolean or 0/1",
  );
  const result: Af3Summary = {
    ptm: score(data.ptm, "ptm"),
    iptm: score(data.iptm === undefined ? null : data.iptm, "iptm"),
    fractionDisordered: scalar(
      data.fraction_disordered,
      "fraction_disordered",
      0,
      1,
    ),
    hasClash: Boolean(flag),
    rankingScore: scalar(data.ranking_score, "ranking_score", -100, 1.5),
  };
  if (data.num_recycles !== undefined)
    result.numRecycles = integer(data.num_recycles, "num_recycles", 0);
  let n: number | undefined;
  if (data.chain_ids !== undefined) {
    result.chainIds = chains(data.chain_ids, "chain_ids");
    n = result.chainIds.length;
    check(new Set(result.chainIds).size === n, "Duplicate chain_ids");
  }
  for (const [key, prop] of [
    ["chain_ptm", "chainPtm"],
    ["chain_iptm", "chainIptm"],
  ] as const) {
    if (data[key] === undefined) continue;
    const values = array(data[key], key, n);
    n = values.length;
    result[prop] = Array.from(values, (v) => score(v, key));
  }
  for (const [key, prop, max] of [
    ["chain_pair_iptm", "chainPairIptm", 1],
    ["chain_pair_pae_min", "chainPairPaeMin", Infinity],
  ] as const) {
    if (data[key] === undefined) continue;
    const rows = array(data[key], key, n);
    n = rows.length;
    result[prop] = Array.from(rows, (row) =>
      Array.from(array(row, key, n), (v) => score(v, key, max)),
    );
  }
  return result;
}
