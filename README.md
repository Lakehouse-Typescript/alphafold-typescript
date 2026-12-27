# AlphaFold TypeScript — Prediction files and confidence reports

Read existing AlphaFold predictions, compute confidence metrics from exported logits, and compare protein structures in TypeScript. The core library runs in Node.js 20+ and modern browsers with zero runtime dependencies.

Node.js 20+ · [Quick start](#quick-start) · [Open a result](#open-an-alphafold-result) · [Features](FEATURES.md) · [Examples](#examples) · [Development](#development) · [License](#license)

## Quick start

Run the [inspection example](examples/inspect.mjs) from the project directory.
It reads the [bundled prediction](examples/hemoglobin) from disk.

```sh
npm ci
npm run demo
node examples/report.mjs
```

The demo reads the archived prediction for human hemoglobin subunit alpha. It prints 142 residues, 1,077 atoms, a mean pLDDT of 98.06, and a mean predicted aligned error of 2.06 Å.

Open `hemoglobin.html` to rotate the trace, inspect the confidence profile and explore the error matrix. Each report is a standalone HTML file. The coordinates, labels and scores stay on your device.

**Keyboard controls.** Press Tab to move between charts. The focus ring marks the active chart.
Use the arrow keys to explore it, and press + or − to zoom the 3D view. Browser shortcuts
such as Ctrl or ⌘ with + or − still zoom the whole page.

## Install in another project

Run `npm pack` here. In the consuming project, run `npm install /path/to/alphafold-typescript-0.1.0.tgz`. The package includes ES modules, TypeScript declarations, a command-line tool and the example data.

## Open an AlphaFold result

Use `readPrediction` with a file path or a directory containing an AlphaFold 2, AlphaFold 3, AlphaFold Server or AlphaFold Database result. The directory reader associates the chosen model with its matching confidence files.

```js
import { summarizePrediction } from "alphafold-typescript";
import { readPrediction, renderReport } from "alphafold-typescript/node";
import { writeFile } from "node:fs/promises";

const result = await readPrediction("examples/hemoglobin");
const summary = summarizePrediction(result);
console.log(summary.residueConfidence.mean.toFixed(2));

const html = renderReport(result, { title: "Hemoglobin subunit alpha" });
await writeFile("report.html", html, { flag: "wx" });
```

For a browser file picker, pass the selected file text to `parseResult(await file.text())`. Use `parsePrediction({ structure, confidence, pae, summary })` for several files. Each field receives its file contents.

## Look up a published model

```js
import { loadPrediction, summarizePrediction } from "alphafold-typescript";

const { entry, prediction } = await loadPrediction("P69905");
console.log(entry.entryId, summarizePrediction(prediction).pae.mean);
```

The database client follows the versioned file links in the [AlphaFold Database API](https://alphafold.ebi.ac.uk/api-docs). Use `listPredictions` to inspect fragments, then select a particular `entryId`. Set `includePae: false` for a smaller download.

## Compute confidence scores

```js
import { computePLDDT, summarizePLDDT } from "alphafold-typescript";

const scores = computePLDDT([[0, 0], [-500, 500]]);
console.log(scores);                       // [50, 75]
console.log(summarizePLDDT(scores).mean);  // 62.5
```

For exported AlphaFold 2 heads, pass the original field names to `computeConfidenceMetrics`. The library reuses a single softmax pass for PAE, pTM and ipTM. The CLI accepts the same JSON and writes scores that can be piped to `inspect`.

```sh
printf '%s' '{"predicted_lddt":{"logits":[[0,0],[-500,500]]}}' | node dist/cli.js score - | node dist/cli.js inspect -
```

The numerical functions start with existing model outputs. Use [AlphaFold 2](https://github.com/google-deepmind/alphafold) or [AlphaFold 3](https://github.com/google-deepmind/alphafold3) for sequence-to-structure inference. This package handles the resulting coordinates, confidence heads, scores and rankings.

## Command line

After `npm run build`, run the CLI directly from this checkout.

```sh
node dist/cli.js inspect examples/hemoglobin
node dist/cli.js inspect examples/hemoglobin --json
node dist/cli.js report examples/hemoglobin --out local.html
node dist/cli.js pdb examples/hemoglobin --out hemoglobin.pdb
node dist/cli.js db P69905 --list
node dist/cli.js --help
```

Installed projects can use `npx alphafold-ts` in place of `node dist/cli.js`. See the [API guide](FEATURES.md) for selecting models, comparing structures, reading rankings and exporting PDB files.

## Examples

[Confidence example](examples/confidence.ts) · [Offline report](examples/report.mjs) · [Reference checks](reference/README.md)

## Development

```sh
npm ci
npm run typecheck
npm test
node reference/browser.mjs
node reference/package.mjs
```

The test suite uses local fixtures. The [reference checks](reference/README.md) also cover numerical agreement with NumPy and JAX, a clean offline package install, and browser execution.

## License

This independent library uses the [Apache License 2.0](LICENSE). The [example data](https://alphafold.ebi.ac.uk/entry/P69905) comes from Google DeepMind and EMBL-EBI via AlphaFold DB under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [NOTICE](NOTICE) for provenance and citations.
