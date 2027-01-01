// Run `npm run demo` from the repository root.

import { fileURLToPath } from "node:url";
import { summarizePrediction } from "alphafold-typescript";
import { readPrediction } from "alphafold-typescript/node";

const path = fileURLToPath(new URL("./hemoglobin", import.meta.url));
const prediction = await readPrediction(path);
const { structure, residueConfidence, pae } = summarizePrediction(prediction);
console.log("Human hemoglobin subunit alpha · AF-P69905-F1");
console.log(structure.residueCount, "residues ·", structure.atomCount, "atoms");
console.log("Mean pLDDT", residueConfidence.mean.toFixed(2));
console.log("Mean PAE", pae.mean.toFixed(2), "Å");
