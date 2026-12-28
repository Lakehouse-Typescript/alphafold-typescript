import { AlphaFoldError } from "alphafold-typescript";
import {
  AlphaFoldError as PublicError,
  type ErrorCode,
} from "alphafold-typescript/errors";
import { readPrediction, renderReport } from "alphafold-typescript/node";

const code: ErrorCode = "MISSING_DATA";
if (!(new AlphaFoldError(code, "example") instanceof PublicError))
  throw new Error("Expected the same error class at both entry points");
const example = "node_modules/alphafold-typescript/examples/hemoglobin";
const report: string = renderReport(await readPrediction(example));
if (!report.includes("A MET 1")) throw new Error("Expected the first label");
