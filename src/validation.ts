export type ErrorCode =
  | "INVALID_DATA"
  | "INCONSISTENT_DATA"
  | "UNSUPPORTED_FORMAT"
  | "MISSING_DATA"
  | "AMBIGUOUS"
  | "HTTP_ERROR"
  | "SIZE_LIMIT";

export class AlphaFoldError extends Error {
  override readonly name = "AlphaFoldError";
  constructor(
    readonly code: ErrorCode,
    message: string,
    options?: ErrorOptions,
  ) {
    super(message, options);
  }
}

export function check(
  ok: unknown,
  message: string,
  code: ErrorCode = "INVALID_DATA",
): asserts ok {
  if (!ok) throw new AlphaFoldError(code, message);
}

export function parseJson(data: unknown): unknown {
  if (typeof data !== "string") return data;
  try {
    return JSON.parse(data.replace(/^\uFEFF/, ""));
  } catch (cause) {
    throw new AlphaFoldError("INVALID_DATA", "Invalid JSON", { cause });
  }
}

export function object(data: unknown, name: string): Record<string, unknown> {
  check(
    data && typeof data === "object" && !Array.isArray(data),
    name + " must be an object",
  );
  return data as Record<string, unknown>;
}

export function array(data: unknown, name: string, length?: number): unknown[] {
  check(
    Array.isArray(data) && data.length > 0,
    name + " must be a nonempty array",
  );
  check(
    length === undefined || data.length === length,
    name + " must have length " + length,
    "INCONSISTENT_DATA",
  );
  return data;
}

export function scalar(
  v: unknown,
  name: string,
  min = -Infinity,
  max = Infinity,
): number {
  if (typeof v !== "number" || !Number.isFinite(v) || v < min || v > max) {
    throw new AlphaFoldError(
      "INVALID_DATA",
      name + " must be finite and in [" + min + ", " + max + "]",
    );
  }
  return v;
}

export function integer(
  v: unknown,
  name: string,
  min = Number.MIN_SAFE_INTEGER,
): number {
  check(
    Number.isSafeInteger(v) && (v as number) >= min,
    name + " must be an integer >= " + min,
  );
  return v as number;
}

export function label(value: unknown, name: string): string {
  check(
    typeof value === "string" && value.trim().length > 0,
    name + " must be a nonempty string",
  );
  return value;
}

export type Vector = readonly number[] | Float32Array | Float64Array;
export type Matrix = readonly Vector[];

export function vector(
  values: unknown,
  name: string,
  length?: number,
): asserts values is Vector {
  check(
    (Array.isArray(values) ||
      values instanceof Float32Array ||
      values instanceof Float64Array) &&
      values.length > 0,
    name + " must be a nonempty vector",
  );
  check(
    length === undefined || values.length === length,
    name + " must have length " + length,
    "INCONSISTENT_DATA",
  );
}

export function validateSquare(
  rows: unknown,
  name: string,
  max = Infinity,
  length?: number,
): asserts rows is Matrix {
  const matrix = array(rows, name, length);
  for (let i = 0; i < matrix.length; i++) {
    const row = matrix[i];
    vector(row, name + "[" + i + "]", matrix.length);
    for (let j = 0; j < row.length; j++) {
      const x = row[j];
      if (!Number.isFinite(x) || x < 0 || x > max)
        scalar(x, name + "[" + i + "][" + j + "]", 0, max);
    }
  }
}
