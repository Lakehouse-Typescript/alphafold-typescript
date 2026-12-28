# AlphaFold TypeScript — Prediction files and confidence reports

Explore existing AlphaFold predictions in Node.js and the browser. This independent TypeScript library reads structure and confidence files and turns them into an interactive HTML report.

## Quick start

Use Node.js 20+ in this checkout. The [inspection example](examples/inspect.mjs) reads the [bundled hemoglobin prediction](examples/hemoglobin) from disk.

```sh
npm ci
npm run demo
node examples/report.mjs
```

The demo reports 142 residues and 1,077 atoms. Open `hemoglobin.html` to rotate the trace and explore the confidence charts. The standalone report keeps the data on your device.

Use Tab to focus a chart, the arrow keys to explore it and + or − to zoom the 3D view.

## Install in another project

Run `npm pack` here. In the consuming project, run `npm install /path/to/alphafold-typescript-0.1.0.tgz`. The package includes ES modules, TypeScript declarations, a command-line tool and the example data.

## Explore the examples

- [Generate a report](examples/report.mjs) from local files.
- [Read the API guide](FEATURES.md) for supported formats and browser usage.
- [Check the reference results](reference/README.md) or run `npm test` with the local fixtures.

## License

This independent library uses the [Apache License 2.0](LICENSE). The [example data](https://alphafold.ebi.ac.uk/entry/P69905) comes from Google DeepMind and EMBL-EBI via AlphaFold DB under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [NOTICE](NOTICE) for provenance and citations.
