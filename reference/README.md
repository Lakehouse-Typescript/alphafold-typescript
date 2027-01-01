# Reference checks

[Project overview](../README.md) · [Quick start](../README.md#quick-start) · [CLI](../README.md#command-line) · [Features](../FEATURES.md)

Run these commands from a source checkout after `npm ci` and `npm run build`.

| Command | Coverage |
| --- | --- |
| `npm test` | Offline unit and integration tests, the small numerical fixture, local files, database responses and CLI behavior |
| `npm run typecheck` | Strict TypeScript checks for library and example code |
| `npm run test:package` | Fresh npm archive, offline installation, documentation links, declarations, public errors, examples, installed CLI and report output |
| `npm run test:browser` | ES modules in headless Chrome, PDB round trip and interactive report controls. Set `CHROME` to choose the executable |
| `node dist/cli.js db P69905 --json` | Live metadata, coordinates, confidence and PAE from the AlphaFold Database |

## Numerical parity

The checks use [AlphaFold 2 revision c77e5d2](https://github.com/google-deepmind/alphafold/tree/c77e5d2a8961d1a353632c462914ff0a32a950f6). The numerical generators verify the source digest before importing it. The Python environment is for local comparisons. The runtime package uses TypeScript.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy jax biopython
ref=https://raw.githubusercontent.com/google-deepmind/alphafold/c77e5d2a8961d1a353632c462914ff0a32a950f6/alphafold
curl -fsSL "$ref/common/confidence.py" -o .venv/confidence.py
curl -fsSL "$ref/model/lddt.py" -o .venv/lddt.py
.venv/bin/python reference/generate.py .venv/confidence.py 100 | node reference/compare.mjs
.venv/bin/python reference/geometry.py .venv/lddt.py | node reference/geometry.mjs
```

The confidence comparison checks every pLDDT, aligned-error probability, expected error, maximum error, pTM, ipTM and combined ranking confidence against NumPy. It exercises nested and contiguous pair logits at four combinations of sizes and scales. A 100-case run compares 3,079,650 scalar values, counting each input representation separately. The geometry comparison checks masked global and per-point lDDT against JAX, and rigid RMSD against NumPy SVD on 100 coordinate pairs. Both use an absolute tolerance of 1e-10.

The small offline fixture is the first generated confidence case. To refresh it, run `.venv/bin/python reference/generate.py .venv/confidence.py 1 > test/fixtures/af2.json`. Larger verification runs stay local.

## Coordinate interoperability

Generate a reference PDB from the bundled mmCIF using the same upstream revision and compare the complete output with the TypeScript writer.

```sh
mkdir -p .venv/alphafold/common
for file in common/protein.py common/mmcif_metadata.py common/residue_constants.py version.py
do
  curl -fsSL "$ref/$file" -o ".venv/alphafold/$file"
done
PYTHONPATH=.venv .venv/bin/python - <<'PY'
from alphafold.common import protein
from pathlib import Path
source = Path("examples/hemoglobin/AF-P69905-F1-model_v6.cif")
p = protein.from_mmcif_string(source.read_text())
Path(".venv/reference.pdb").write_text(protein.to_pdb(p))
PY
node --input-type=module <<'JS'
import { readFileSync } from "node:fs";
import assert from "node:assert/strict";
import { atom37ToPdb, toAtom37 } from "alphafold-typescript";
import { readPrediction } from "alphafold-typescript/node";
const {structure} = await readPrediction("examples/hemoglobin");
assert.equal(atom37ToPdb(toAtom37(structure)), readFileSync(".venv/reference.pdb", "utf8"));
JS
```

The offline atom37 test uses the digest of this reference PDB. The [example](https://alphafold.ebi.ac.uk/entry/P69905) covers a single protein with 142 residues. The mmCIF fixture in the test directory separately exercises multiple models, alternate chain labels, nonpolymer atoms, quoting and multiline data.
