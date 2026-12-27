import { writeFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { readPrediction, renderReport } from "alphafold-typescript/node";

const path = fileURLToPath(new URL("./hemoglobin", import.meta.url));
const data = await readPrediction(path);
const html = renderReport(data, {
  title: "Hemoglobin subunit alpha",
  credit:
    "AF-P69905-F1 v6 · AlphaFold DB, Google DeepMind & EMBL-EBI · CC BY 4.0",
});
const destination = process.argv[2] ?? "hemoglobin.html";
await writeFile(destination, html, { flag: "wx" });
console.log("Saved", destination);
