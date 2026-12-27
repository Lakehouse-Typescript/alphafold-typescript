import {
  parseAf3Confidence,
  parseAf3Summary,
  type Af3Confidence,
  type Af3Summary,
} from "./af3.js";
import { summarizePLDDT, type ConfidenceSummary } from "./confidence.js";
import {
  parseConfidence,
  parsePae,
  summarizePae,
  type PaeData,
  type PaeSummary,
  type ResidueConfidence,
} from "./formats.js";
import {
  parseStructure,
  summarizeStructure,
  type Structure,
  type StructureSummary,
  type StructureOptions,
} from "./structure.js";
import { check, object, parseJson, scalar } from "./validation.js";

export interface PredictionInput {
  structure?: string;
  confidence?: unknown;
  pae?: unknown;
  summary?: unknown;
  structureOptions?: StructureOptions;
}

export interface Af2Scores {
  ptm?: number;
  iptm?: number;
  rankingConfidence?: number;
}

export interface Prediction {
  structure?: Structure;
  residueConfidence?: ResidueConfidence;
  atomConfidence?: Af3Confidence;
  pae?: PaeData;
  summary?: Af3Summary;
  af2Scores?: Af2Scores;
}

export interface PredictionSummary {
  structure?: StructureSummary;
  residueConfidence?: ConfidenceSummary;
  atomConfidence?: ConfidenceSummary;
  pae?: PaeSummary;
  summary?: Af3Summary;
  af2Scores?: Af2Scores;
}

function sameChains(a: string[], b: string[]) {
  const ids = new Set(a),
    other = new Set(b);
  return ids.size === other.size && [...ids].every((id) => other.has(id));
}

/** Combine complementary files while respecting AF3's independent atom and token axes. */
export function parsePrediction(input: PredictionInput): Prediction {
  const out: Prediction = {};
  if (input.structure !== undefined)
    out.structure = parseStructure(input.structure, input.structureOptions);
  if (input.summary !== undefined) out.summary = parseAf3Summary(input.summary);
  if (input.confidence !== undefined) {
    const raw = parseJson(input.confidence);
    if (raw && typeof raw === "object" && "atom_plddts" in raw) {
      const af3 = (out.atomConfidence = parseAf3Confidence(raw));
      out.pae = {
        predictedAlignedError: af3.pae,
        maxPredictedAlignedError: null,
      };
    } else {
      out.residueConfidence = parseConfidence(raw);
      if (raw && typeof raw === "object" && !Array.isArray(raw)) {
        const scores: Af2Scores = {};
        if ("ptm" in raw) scores.ptm = scalar(raw.ptm, "ptm", 0, 1);
        if ("iptm" in raw) scores.iptm = scalar(raw.iptm, "iptm", 0, 1);
        if ("ranking_confidence" in raw)
          scores.rankingConfidence = scalar(
            raw.ranking_confidence,
            "ranking_confidence",
            0,
            100,
          );
        if (Object.keys(scores).length) out.af2Scores = scores;
      }
      if (
        raw &&
        typeof raw === "object" &&
        ("pae" in raw || "predicted_aligned_error" in raw)
      )
        out.pae = parsePae(raw);
    }
  }
  if (input.pae !== undefined) {
    const parsed = parsePae(input.pae);
    if (out.pae) {
      const a = out.pae.predictedAlignedError,
        b = parsed.predictedAlignedError;
      check(
        a.length === b.length &&
          a.every((row, i) => row.every((v, j) => v === b[i][j])),
        "Conflicting PAE matrices",
        "INCONSISTENT_DATA",
      );
    }
    out.pae = parsed;
  }
  check(
    Object.keys(out).length,
    "Supply a structure or confidence data",
    "MISSING_DATA",
  );
  const {
    structure,
    atomConfidence: af3,
    summary,
    residueConfidence: af2,
    pae,
  } = out;
  if (af3 && structure) {
    check(
      af3.atomPlddts.length === structure.atoms.length,
      "Atom counts disagree",
      "INCONSISTENT_DATA",
    );
    check(
      structure.atoms.every((a, i) => a.chainId === af3.atomChainIds[i]),
      "Atom chain order disagrees with the structure",
      "INCONSISTENT_DATA",
    );
  }
  if (af2 && structure) {
    check(
      af2.confidenceScore.length === structure.residues.length,
      "Residue counts disagree",
      "INCONSISTENT_DATA",
    );
    check(
      af2.residueNumber.every(
        (number, i) => i === 0 || number > af2.residueNumber[i - 1],
      ),
      "Residue confidence must follow structure order",
      "INCONSISTENT_DATA",
    );
  }
  if (!af3 && !summary && pae) {
    const count = af2?.confidenceScore.length ?? structure?.residues.length;
    check(
      count === undefined || pae.predictedAlignedError.length === count,
      "PAE size disagrees with residue count",
      "INCONSISTENT_DATA",
    );
  }
  if (summary) {
    check(
      !af2,
      "AF3 summary requires AF3 confidence data when supplied",
      "INCONSISTENT_DATA",
    );
    const ids = af3?.tokenChainIds ?? structure?.chains.map((c) => c.id);
    if (ids) {
      if (summary.chainIds)
        check(
          sameChains(ids, summary.chainIds),
          "Summary chains disagree",
          "INCONSISTENT_DATA",
        );
      const n =
        summary.chainPtm?.length ??
        summary.chainIptm?.length ??
        summary.chainPairIptm?.length ??
        summary.chainPairPaeMin?.length;
      check(
        n === undefined || n === new Set(ids).size,
        "Summary chain count disagrees",
        "INCONSISTENT_DATA",
      );
    }
  }
  return out;
}

/** Detect one PDB, mmCIF, AF2/AF3 confidence, summary or PAE document. */
export function parseResult(
  text: string,
  options: StructureOptions = {},
): Prediction {
  const first = text.trimStart()[0];
  if (first !== "[" && first !== "{")
    return parsePrediction({ structure: text, structureOptions: options });
  check(
    options.model === undefined && options.format === undefined,
    "Coordinate options require a PDB or mmCIF file",
  );
  const raw = parseJson(text);
  if (Array.isArray(raw))
    return parsePrediction(
      typeof raw[0] === "number" ? { confidence: raw } : { pae: raw },
    );
  const record = object(raw, "result");
  if (
    "atom_plddts" in record ||
    "confidenceScore" in record ||
    "plddt" in record
  )
    return parsePrediction({ confidence: record });
  if ("ranking_score" in record) return parsePrediction({ summary: record });
  check(
    "pae" in record ||
      "predicted_aligned_error" in record ||
      "distance" in record,
    "Unknown prediction JSON format",
    "UNSUPPORTED_FORMAT",
  );
  return parsePrediction({ pae: record });
}

export function summarizePrediction(result: Prediction): PredictionSummary {
  const out: PredictionSummary = {};
  if (result.structure) out.structure = summarizeStructure(result.structure);
  if (result.residueConfidence) {
    const { confidenceScore, confidenceCategory } = result.residueConfidence;
    const local = summarizePLDDT(confidenceScore);
    // The archived category is assigned before pLDDT is rounded for JSON.
    local.categories = { D: 0, L: 0, M: 0, H: 0 };
    for (const category of confidenceCategory) local.categories[category]++;
    out.residueConfidence = local;
  }
  if (result.atomConfidence)
    out.atomConfidence = summarizePLDDT(result.atomConfidence.atomPlddts);
  if (result.pae) out.pae = summarizePae(result.pae.predictedAlignedError);
  if (result.summary) out.summary = result.summary;
  if (result.af2Scores) out.af2Scores = result.af2Scores;
  return out;
}
