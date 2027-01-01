# API guide

[Project overview](README.md) · [Quick start](README.md#quick-start) · [CLI](README.md#command-line)

[Reading predictions](#reading-predictions) · [Files and command line](#files-and-command-line) · [Confidence calculations](#confidence-calculations) · [Structures](#structures) · [Database and errors](#database-and-errors)

Import the pure TypeScript functions from `alphafold-typescript`. The `alphafold-typescript/node` entry point adds local files and HTML reports.

## Reading predictions

| Function | Input | Result |
| --- | --- | --- |
| `parseResult(text, options?)` | One PDB, mmCIF, score, summary or PAE document | A `Prediction` with the available fields |
| `parsePrediction(input)` | A structure string and optional confidence, summary and PAE documents | A combined prediction with dimension and chain checks |
| `summarizePrediction(result)` | A parsed prediction | Counts, confidence distributions, PAE statistics and summary scores |
| `parseConfidence(data)` | AF2 confidence JSON, a pLDDT array, or a ColabFold score object | Residue numbers, scores and categories |
| `parsePae(data)` | AFDB records, AF3 or ColabFold PAE, square matrices or legacy indexed pairs | A square matrix and the declared maximum when available |
| `parseAf3Confidence(data)` | Full AF3 confidence JSON | Atom scores, atom and token chains, PAE, optional contact probabilities and token residue IDs |
| `parseAf3Summary(data)` | AF3 summary JSON | Global and per-chain scores, clash status and disorder fraction |
| `parseAf2Ranking(data)` | AF2 ranking debug JSON | Models in the recorded order |
| `parseAf3Ranking(csv)` | AF3 ranking scores CSV | Descending scores, with stable ties and exact seed strings |

JSON readers accept text or decoded data. Coordinates are in angstroms. JavaScript array offsets start at zero. Residue numbers in the source data retain their original values.

In [AlphaFold 3](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md), pLDDT is per atom, while PAE is per token. A token can represent a residue or an individual atom. The entry at row i and column j is the error for j after alignment on i. The two directions can differ. The library validates each dimension separately. A `null` summary score identifies a metric with an unspecified value.

## Files and command line

```sh
alphafold-ts inspect job-directory --rank 1 --json
alphafold-ts inspect model.cif --confidence confidences.json --summary summary_confidences.json
alphafold-ts inspect ranked_0.pdb.gz --pae pae.json
alphafold-ts compare predicted.cif reference.pdb
alphafold-ts score heads.json --multimer
alphafold-ts pdb job-directory --out protein.pdb
alphafold-ts rank ranking_debug.json
alphafold-ts rank ranking_scores.csv --json
alphafold-ts db P69905 --entry AF-P69905-F1
alphafold-ts report job-directory --out result.html --title "Model review"
```

`readPrediction(path, options)` accepts local paths, gzip files and `-` for uncompressed standard input. `readRanking(path)` accepts a CSV or JSON file, a directory or standard input. The default file limit is 256 MiB per decoded file. Set `maxBytes` for a different limit. `readText` provides the same size checks for an individual text file.

| Layout | How a directory is resolved |
| --- | --- |
| AlphaFold 2 | `ranked_N.cif` or `ranked_N.pdb`, with the original model name from `ranking_debug.json` selecting confidence and PAE |
| AlphaFold 3 | Top-level `*_model.cif` and matching JSON files by default. An explicit rank selects a seed and sample directory from the CSV |
| AlphaFold Server | `*_model_N.cif`, `*_full_data_N.json` and `*_summary_confidences_N.json` |
| AlphaFold DB | A shared entry ID and version across the structure, confidence and PAE documents |

`rank` is a zero-based result index. `model` is the coordinate model number inside a PDB or mmCIF file, typically 1. The default is the first encountered model. Explicit file paths for `confidence`, `pae` and `summary` override discovered paths. Automatic selection asks for a specific file when multiple entries match.

`renderReport(result, { title, credit })` returns a self-contained HTML string. The CLI writes a new file with exclusive creation. Choose a point, bar or matrix cell with a tap or mouse pointer.

| Focus | Keyboard controls |
| --- | --- |
| Structure trace | Arrow keys rotate, + and − zoom, and Shift with an arrow key selects a point. Home and End select the first and last points. |
| Confidence profile | Arrow keys move between positions. Home and End jump to either end. |
| Error matrix | Arrow keys move between cells. Home and End jump to the first and last columns of the current row. |

The normalized view uses one representative point per residue and a smooth guide through nearby backbone positions. Chain boundaries and coordinate gaps split the trace. The chart uses array positions along its horizontal axis and identifies the source residue in the readout. Large matrices use up to 1,536 display pixels per side, with original values in the readout.

## Confidence calculations

| Function | Semantics |
| --- | --- |
| `computeConfidenceMetrics(heads, options?)` | Compute pLDDT, available pair metrics and model ranking confidence from exported AF2 heads |
| `computePLDDT(logits)` | Stable softmax over the final bin axis of a residue-by-bin matrix. Returns scores from 0 to 100 |
| `computePredictedAlignedError(logits, breaks, options?)` | Expected error matrix and final bin center. Set `includeProbabilities` for the full probability tensor |
| `predictedTmScore(logits, breaks, options?)` | pTM by default. For ipTM supply `{ interface: true, asymId }` with one chain ID per residue |
| `confidenceCategory(score)` | D below 50, L from 50, M from 70, H from 90 through 100 |
| `summarizePLDDT(scores)` | Mean, range and category counts |
| `summarizePae(matrix)` | Size, mean and range across all directed pairs including the diagonal |
| `confidenceJson(scores)`, `paeJson(matrix, maxPae)` | AF2-compatible score JSON with reference rounding and indexing |

The combined function accepts `predicted_lddt.logits` and optional `predicted_aligned_error` with `logits` and `breaks`. Monomer ranking uses mean pLDDT. Pass `{ multimer: true }` and `predicted_aligned_error.asym_id` to compute ipTM and apply the [AlphaFold 2 multimer ranking rule](https://github.com/google-deepmind/alphafold/blob/c77e5d2a8961d1a353632c462914ff0a32a950f6/alphafold/model/model.py). The `score` CLI emits JSON using upstream snake-case fields. The result reader preserves pTM, ipTM and ranking confidence under `af2Scores`.

Pair logits use `[row][column][bin]` arrays or `{ size, data }` with flat row-major values. Each row accepts JavaScript numbers, `Float32Array` or `Float64Array`. The number of bins equals the length of `breaks` plus one. The first two breaks set the half-step and overflow spacing. Scores use double precision. Fractional residue weights in [0, 1] use the full matrix shape and a length scale based on the truncated weight sum. A zero-weight interface scores zero.

The [AlphaFold confidence functions](https://github.com/google-deepmind/alphafold/blob/c77e5d2a8961d1a353632c462914ff0a32a950f6/alphafold/common/confidence.py) define the calculations. pTM and ipTM take the full error logits. The expected PAE matrix alone retains only one mean per pair.

## Structures

`parseStructure(text, { format, model })` recognizes [PDB](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html) and a single [mmCIF data block](https://mmcif.wwpdb.org/docs/tutorials/mechanics/pdbx-mmcif-syntax.html) containing atom sites. It retains alternate locations and heteroatoms. The structure stores atoms once. Residues reference atom indices and chains reference residue indices. The mmCIF reader keeps the label chain ID, author chain ID, label sequence ID, author residue number and insertion code.

`summarizeStructure` interprets B fields as pLDDT for prediction files. For each atom name it selects the highest occupancy, using the alphabetically first alternate location for a tie. A residue mean requires values in [0, 100] at every selected site. Use this interpretation for predicted structures. In experimental structures the field usually represents a temperature factor.

`toAtom37(structure, authorChainId?)` packs protein coordinates in AlphaFold 2 atom order. The mask, B factors and positions are flat typed arrays. The site at residue offset i and atom offset j has index `37 * i + j`. Its coordinates start at three times that index. `ATOM37_NAMES` and `RESIDUE_NAMES` give the index order. Unknown residues become UNK and the representation keeps recognized sites. The original parsed structure retains all sites and insertion codes. The compact representation accepts numeric residue identifiers with blank insertion codes.

`atom37ToPdb(protein)` writes a single protein model with canonical chain names, occupancy 1.00 and 80-column records. Use the original mmCIF for full complex metadata.

`compareStructures(prediction, reference)` matches C-alpha atoms by author chain, residue number, insertion code and residue name. It reports both input counts and the intersection size. At least three matches are required. RMSD uses a [proper rotation and translation](https://people.csail.mit.edu/bkph/papers/Absolute_Orientation.pdf). Approximate lDDT uses reference distances below 15 Å and the AlphaFold 2 thresholds. `computeLddt(points, reference, { mask, cutoff })` takes corresponding rows of three coordinates. The global score weights eligible pairs. A point with zero neighbors receives the upstream convention of 1 and a count of 0. Use the counts when interpreting scores.

## Database and errors

`listPredictions(id, options)` reads the metadata for a UniProt accession or database entry. `loadPrediction(id, options)` returns `{ entry, prediction }`. The default format is mmCIF with PDB fallback. Set `format` to choose one, `entryId` for a fragment, or `includePae` and `includeConfidence` to select sidecars.

Each request accepts `signal`, a custom `fetch`, `timeoutMs` (30,000 by default) and `maxBytes` (128 MiB per response). The client follows published file paths on the AlphaFold Database origin. The deadline covers the response headers and body. A timeout raises `TimeoutError`, and caller cancellation preserves the signal’s reason. Import `AlphaFoldError` from `alphafold-typescript/errors` or the main package. Its `code` distinguishes validity, consistency, feature support, required inputs, ambiguity, size limits and HTTP errors. Use exit status 1 to detect errors and read the CLI diagnostics from standard error.
