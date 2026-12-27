import {
  parsePrediction,
  type Prediction,
  type PredictionInput,
} from "./prediction.js";
import {
  AlphaFoldError,
  array,
  check,
  integer,
  label,
  object,
  parseJson,
  scalar,
} from "./validation.js";

const origin = "https://alphafold.ebi.ac.uk";

export interface DatabaseEntry {
  entryId: string;
  latestVersion: number;
  uniprotAccession?: string;
  uniprotDescription?: string;
  organismScientificName?: string;
  gene?: string;
  globalMetricValue?: number;
  sequenceStart?: number;
  sequenceEnd?: number;
  cifUrl?: string;
  pdbUrl?: string;
  paeDocUrl?: string;
  plddtDocUrl?: string;
}

export interface RequestOptions {
  fetch?: typeof globalThis.fetch;
  signal?: AbortSignal;
  /** Per response, including the decoded body when compression is used. */
  maxBytes?: number;
  timeoutMs?: number;
}

export interface LoadOptions extends RequestOptions {
  /** Required when several fragments match the lookup. */
  entryId?: string;
  format?: "pdb" | "mmcif";
  /** Fetch PAE and confidence JSON when linked by the archive. Default true. */
  includeConfidence?: boolean;
  includePae?: boolean;
}

function fileUrl(raw: unknown, key: string): string {
  const str = label(raw, key);
  let url: URL;
  try {
    url = new URL(str);
  } catch (cause) {
    throw new AlphaFoldError("INVALID_DATA", "Invalid " + key, { cause });
  }
  check(
    url.origin === origin &&
      !url.username &&
      !url.password &&
      url.pathname.startsWith("/files/"),
    "Expected an AlphaFold Database file URL for " + key,
  );
  return url.href;
}

/** Accepts both current modelEntityId and earlier entryId metadata. */
export function parseDatabaseEntries(input: unknown): DatabaseEntry[] {
  const parsed = parseJson(input);
  if (Array.isArray(parsed) && !parsed.length) return [];
  return Array.from(array(parsed, "entries"), (record) => {
    const data = object(record, "entry");
    const result: DatabaseEntry = {
      entryId: label(data.modelEntityId ?? data.entryId, "entryId"),
      latestVersion: integer(data.latestVersion, "latestVersion", 1),
    };
    for (const key of [
      "uniprotAccession",
      "uniprotDescription",
      "organismScientificName",
      "gene",
    ] as const) {
      if (data[key] != null) result[key] = label(data[key], key);
    }
    if (data.globalMetricValue != null)
      result.globalMetricValue = scalar(
        data.globalMetricValue,
        "globalMetricValue",
        0,
        100,
      );
    const start = data.sequenceStart ?? data.uniprotStart,
      end = data.sequenceEnd ?? data.uniprotEnd;
    if (start != null)
      result.sequenceStart = integer(start, "sequenceStart", 1);
    if (end != null)
      result.sequenceEnd = integer(
        end,
        "sequenceEnd",
        result.sequenceStart ?? 1,
      );
    for (const key of [
      "cifUrl",
      "pdbUrl",
      "paeDocUrl",
      "plddtDocUrl",
    ] as const) {
      if (data[key] != null && data[key] !== "")
        result[key] = fileUrl(data[key], key);
    }
    return result;
  });
}

async function download(url: string, options: RequestOptions, json: boolean) {
  const limit = integer(options.maxBytes ?? 128 * 1024 * 1024, "maxBytes", 1);
  const timeout = integer(options.timeoutMs ?? 30000, "timeoutMs", 1);
  check(timeout <= 2147483647, "timeoutMs must fit in a signed 32-bit integer");
  const controller = new AbortController();
  const cancel = () => controller.abort(options.signal?.reason);
  options.signal?.throwIfAborted();
  options.signal?.addEventListener("abort", cancel, { once: true });
  const timer = setTimeout(
    () =>
      controller.abort(new DOMException("Request timed out", "TimeoutError")),
    timeout,
  );
  const headers: Record<string, string> = {
    Accept: json ? "application/json" : "text/plain, */*",
  };
  if (typeof window === "undefined")
    headers["User-Agent"] = "alphafold-typescript/0.1.0";
  try {
    const fetch = options.fetch ?? globalThis.fetch;
    const response = await fetch(url, {
      signal: controller.signal,
      headers,
      redirect: "error",
      credentials: "omit",
    });
    if (!response.ok) {
      await response.body?.cancel();
      throw new AlphaFoldError(
        response.status === 404 ? "MISSING_DATA" : "HTTP_ERROR",
        "HTTP " + response.status + " for " + url,
      );
    }
    if (Number(response.headers.get("content-length")) > limit) {
      await response.body?.cancel();
      throw new AlphaFoldError(
        "SIZE_LIMIT",
        "Response exceeds " + limit + " bytes",
      );
    }
    check(response.body, "Empty response for " + url, "MISSING_DATA");
    const reader = response.body.getReader();
    const decoder = new TextDecoder("utf-8", { fatal: true });
    let count = 0,
      text = "";
    try {
      for (;;) {
        const { done, value } = await reader.read();
        if (done) break;
        count += value.byteLength;
        check(
          count <= limit,
          "Response exceeds " + limit + " bytes",
          "SIZE_LIMIT",
        );
        text += decoder.decode(value, { stream: true });
      }
      return text + decoder.decode();
    } finally {
      await reader.cancel().catch(() => {});
      reader.releaseLock();
    }
  } finally {
    clearTimeout(timer);
    options.signal?.removeEventListener("abort", cancel);
  }
}

export async function listPredictions(
  qualifier: string,
  options: RequestOptions = {},
): Promise<DatabaseEntry[]> {
  const key = label(qualifier, "qualifier").trim();
  check(
    /^[A-Za-z0-9][A-Za-z0-9_-]*$/.test(key),
    "Expected a UniProt accession or model ID",
  );
  const text = await download(origin + "/api/prediction/" + key, options, true);
  return parseDatabaseEntries(text);
}

/** Fetch a model and the selected sidecars from the URLs published for its version. */
export async function loadPrediction(
  qualifier: string,
  options: LoadOptions = {},
): Promise<{ entry: DatabaseEntry; prediction: Prediction }> {
  let entries = await listPredictions(qualifier, options);
  if (options.entryId !== undefined)
    entries = entries.filter((e) => e.entryId === options.entryId);
  check(entries.length, "No matching prediction found", "MISSING_DATA");
  check(
    entries.length === 1,
    "Choose entryId from " + entries.map((e) => e.entryId).join(", "),
    "AMBIGUOUS",
  );
  const entry = entries[0];
  const format = options.format ?? (entry.cifUrl ? "mmcif" : "pdb");
  const url = format === "mmcif" ? entry.cifUrl : entry.pdbUrl;
  check(
    url,
    "Missing " + format + " file for " + entry.entryId,
    "MISSING_DATA",
  );
  const input: PredictionInput = {
    structure: await download(url, options, false),
    structureOptions: { format },
  };
  if (options.includeConfidence !== false && entry.plddtDocUrl)
    input.confidence = await download(entry.plddtDocUrl, options, true);
  if (options.includePae !== false && entry.paeDocUrl)
    input.pae = await download(entry.paeDocUrl, options, true);
  return { entry, prediction: parsePrediction(input) };
}
