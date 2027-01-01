# AlphaFold TypeScript

Explore an existing AlphaFold prediction in Node.js or a browser. This independent TypeScript library turns structure and confidence files into a self-contained HTML report.

Node.js 20+ · [Quick start](#quick-start) · [Install from source](#install-from-source) · [CLI](#command-line) · [Features](https://github.com/Lakehouse-Typescript/alphafold-typescript/blob/main/FEATURES.md) · [Ecosystem](https://github.com/Lakehouse-Typescript/lakehouse-ecosystem-docs) · [Apache 2.0](LICENSE)

## Quick start

The [inspection example](examples/inspect.mjs) reads the [bundled hemoglobin prediction](examples/hemoglobin). Run it from the repository root, then generate the report.

```sh
npm ci
npm run demo
node examples/report.mjs
```

The terminal shows 142 residues and 1,077 atoms. Open `hemoglobin.html` to rotate the 3D trace and inspect the confidence scores offline. Your data stays on your device.

Press `Tab` to focus a chart. Use the arrow keys to explore it and `+` or `−` to zoom the 3D view.

<a id="install-in-another-project"></a>

## Install from source

### Run the local CLI

After `npm install` and `npm run build` in the repository root, use these commands to see the options and version for `alphafold-ts`.

```sh
npm run --silent cli -- --help
npm run --silent cli -- --version
```

### Test the npm archive

Pack the checkout and install the archive in a temporary project. The final command prints the version of `alphafold-ts` from that project.

```sh
npm install
app=$(mktemp -d)
npm pack --silent --pack-destination "$app"
npm --prefix "$app" install "$app"/*.tgz
"$app/node_modules/.bin/alphafold-ts" --version
```

The archive includes ES modules, TypeScript declarations, the CLI and the example data.

## Explore the examples

- [Generate a report](examples/report.mjs) from local files.
- [Read the API guide](FEATURES.md) for supported formats and browser usage.
- [Check the reference results](reference/README.md) or run `npm test` with the local fixtures.

## Command line

After `npm run build`, use `node dist/cli.js --help` for options or `node dist/cli.js --version` to check the version. The installed command is `alphafold-ts`.

For a text summary of the bundled prediction, run `node dist/cli.js inspect examples/hemoglobin`. Compare the 142 residues with the positions in the interactive report.

## License

This independent library uses the [Apache License 2.0](LICENSE). The [example data](https://alphafold.ebi.ac.uk/entry/P69905) comes from Google DeepMind and EMBL-EBI via AlphaFold DB under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [NOTICE](NOTICE) for provenance and citations.
