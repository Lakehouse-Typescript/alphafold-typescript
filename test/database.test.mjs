import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import {
  parseDatabaseEntries,
  listPredictions,
  loadPrediction,
  AlphaFoldError,
} from "alphafold-typescript";

const base = "https://alphafold.ebi.ac.uk";
const files = base + "/files/";
const entry = {
  modelEntityId: "AF-EXAMPLE-F1",
  latestVersion: 12,
  globalMetricValue: 88.5,
  sequenceStart: 1,
  sequenceEnd: 2,
  uniprotAccession: "EXAMPLE",
  cifUrl: files + "one.cif",
  paeDocUrl: files + "errors.json",
  plddtDocUrl: files + "scores.json",
};
const cif = readFileSync(
  new URL("fixtures/three.cif", import.meta.url),
  "utf8",
);

test("database records accept both generations of IDs and use the declared version", () => {
  const [current, old] = parseDatabaseEntries([
    entry,
    {
      entryId: "AF-EXAMPLE-F2",
      latestVersion: 3,
      uniprotStart: 23,
      uniprotEnd: 45,
    },
  ]);
  assert.equal(current.entryId, entry.modelEntityId);
  assert.equal(current.latestVersion, 12);
  assert.equal(old.sequenceStart, 23);
  assert.equal(old.sequenceEnd, 45);
  assert.deepEqual(parseDatabaseEntries("[]"), []);
  for (const bad of [
    { latestVersion: 0 },
    { cifUrl: "/file" },
    { cifUrl: "https://example.com/other.cif" },
    { uniprotAccession: 3 },
    { globalMetricValue: 120 },
    { sequenceEnd: -10 },
  ])
    assert.throws(
      () => parseDatabaseEntries([{ ...entry, ...bad }]),
      AlphaFoldError,
    );
});

test("versioned linked files and explicit metadata use the injected fetch transport", async () => {
  const calls = [];
  const fetch = async (url, init) => {
    calls.push(url);
    assert.equal(init.credentials, "omit");
    assert.equal(init.redirect, "error");
    if (url.endsWith("one.cif")) return new Response(cif);
    if (url.endsWith("scores.json"))
      return Response.json({ confidenceScore: [91.5, 65] });
    if (url.endsWith("errors.json"))
      return Response.json([
        {
          predicted_aligned_error: [
            [0, 1],
            [3, 0],
          ],
        },
      ]);
    return Response.json([entry]);
  };
  const { entry: e, prediction: p } = await loadPrediction("EXAMPLE", {
    fetch,
  });
  assert.equal(e.latestVersion, 12);
  assert.equal(p.structure.residues.length, 2);
  assert.equal(p.pae.predictedAlignedError[1][0], 3);
  assert.equal(p.residueConfidence.confidenceScore[0], 91.5);
  assert.deepEqual(calls, [
    base + "/api/prediction/EXAMPLE",
    entry.cifUrl,
    entry.plddtDocUrl,
    entry.paeDocUrl,
  ]);
  calls.length = 0;
  await loadPrediction("EXAMPLE", {
    fetch,
    includeConfidence: false,
    includePae: false,
  });
  assert.equal(calls.length, 2);
  await assert.rejects(loadPrediction("EXAMPLE", { fetch, format: "pdb" }), {
    code: "MISSING_DATA",
  });
});

test("multiple fragments require an explicit selection", async () => {
  const fetch = async (url) =>
    url.endsWith(".cif")
      ? new Response(cif)
      : Response.json([
          entry,
          {
            ...entry,
            modelEntityId: "AF-EXAMPLE-F2",
            plddtDocUrl: null,
            paeDocUrl: null,
          },
        ]);
  await assert.rejects(loadPrediction("EXAMPLE", { fetch }), {
    code: "AMBIGUOUS",
  });
  await assert.rejects(loadPrediction("EXAMPLE", { fetch, entryId: "F3" }), {
    code: "MISSING_DATA",
  });
  const result = await loadPrediction("EXAMPLE", {
    fetch,
    entryId: "AF-EXAMPLE-F2",
  });
  assert.equal(result.entry.entryId, "AF-EXAMPLE-F2");
});

test("size limits are enforced for both declared and streamed lengths", async () => {
  for (const response of [
    new Response("[]", { headers: { "content-length": "123" } }),
    new Response("12345"),
  ]) {
    await assert.rejects(
      listPredictions("TEST", { fetch: async () => response, maxBytes: 4 }),
      { code: "SIZE_LIMIT" },
    );
  }
});

test("HTTP status, invalid identifiers, caller cancellation and timeout stay distinguishable", async () => {
  for (const [status, code] of [
    [404, "MISSING_DATA"],
    [503, "HTTP_ERROR"],
  ]) {
    await assert.rejects(
      listPredictions("TEST", {
        fetch: async () => new Response("", { status }),
      }),
      { code },
    );
  }
  await assert.rejects(listPredictions("bad/id"), AlphaFoldError);
  const signal = AbortSignal.abort();
  await assert.rejects(listPredictions("TEST", { signal }), {
    name: "AbortError",
  });
  const fetch = (_, init) =>
    new Promise((_, reject) =>
      init.signal.addEventListener("abort", () => reject(init.signal.reason)),
    );
  await assert.rejects(listPredictions("TEST", { fetch, timeoutMs: 5 }), {
    name: "TimeoutError",
  });
  const controller = new AbortController();
  const pending = listPredictions("TEST", { fetch, signal: controller.signal });
  controller.abort();
  await assert.rejects(pending, { name: "AbortError" });
});

test(
  "a custom transport that ignores the deadline releases its late response",
  { timeout: 3000 },
  async () => {
    let finish;
    const response = new Promise((resolve) => {
      finish = resolve;
    });
    let notified = false;
    const request = listPredictions("TEST", {
      fetch: (_, { signal }) => {
        signal.onabort = () => {
          notified = true;
        };
        return response;
      },
      timeoutMs: 5,
    });
    await assert.rejects(request, { name: "TimeoutError" });
    assert.ok(notified);
    let cancelled = false;
    finish(
      new Response(
        new ReadableStream({
          cancel() {
            cancelled = true;
          },
        }),
      ),
    );
    await new Promise((resolve) => setImmediate(resolve));
    assert.equal(cancelled, true);
  },
);

test(
  "cancelling a pending body read preserves the caller's reason",
  { timeout: 3000 },
  async () => {
    const controller = new AbortController();
    const reason = new Error("Closed the view");
    let cancelled;
    const response = new Response(
      new ReadableStream(
        {
          pull() {
            if (response.body.locked) controller.abort(reason);
          },
          cancel(value) {
            cancelled = value;
          },
        },
        { highWaterMark: 0 },
      ),
    );
    await assert.rejects(
      listPredictions("TEST", {
        fetch: async () => response,
        signal: controller.signal,
      }),
      (error) => error === reason,
    );
    assert.equal(cancelled, reason);
    assert.equal(response.body.locked, false);
  },
);
