import { AlphaFoldError, check } from "./validation.js";

interface Token {
  value: string;
  bare: boolean;
  line: number;
}

function* tokenize(text: string): Generator<Token> {
  let line = 1,
    i = 0;
  while (i < text.length) {
    const c = text[i];
    if (c === "\n") {
      line++;
      i++;
      continue;
    }
    if (/\s/.test(c)) {
      i++;
      continue;
    }
    if (c === "#") {
      while (i < text.length && text[i] !== "\n") i++;
      continue;
    }
    const start = i,
      at = line;
    if (c === ";" && (i === 0 || text[i - 1] === "\n")) {
      const end = text.indexOf("\n;", i + 1);
      check(end >= 0, "Unclosed multiline value at line " + line);
      i = end + 2;
      for (let k = start; k < i; k++) if (text[k] === "\n") line++;
      yield { value: text.slice(start + 1, end), bare: false, line: at };
    } else if (c === "'" || c === '"') {
      i++;
      while (
        i < text.length &&
        text[i] !== "\n" &&
        !(text[i] === c && (i + 1 === text.length || /\s/.test(text[i + 1])))
      )
        i++;
      check(text[i] === c, "Unclosed quotation at line " + line);
      yield { value: text.slice(start + 1, i++), bare: false, line };
    } else {
      while (i < text.length && !/\s/.test(text[i])) i++;
      yield { value: text.slice(start, i), bare: true, line };
    }
  }
}

function boundary(t: Token) {
  return (
    t.bare &&
    (/^(?:_|data_|save_)/i.test(t.value) ||
      /^(?:loop_|stop_|global_)$/i.test(t.value))
  );
}
function value(t: Token) {
  return t.bare && (t.value === "?" || t.value === ".") ? null : t.value;
}
export type Site = Record<string, string | null>;
const prefix = "_atom_site.";

/** Consume rows in order. Other categories never materialize as tables. */
export function* atomSites(
  input: string,
): Generator<{ site: Site; line: number }> {
  const it = tokenize(input.replace(/^\uFEFF/, "").replace(/\r\n?/g, "\n"));
  const next = (): Token | undefined => it.next().value;
  let t = next();
  let blocks = 0,
    atomLoop = false;
  const singles: Site = Object.create(null);
  let singleLine = 0;
  while (t) {
    if (t.bare && /^data_/i.test(t.value)) {
      check(
        ++blocks === 1,
        "Expected a single mmCIF data block",
        "UNSUPPORTED_FORMAT",
      );
      t = next();
      continue;
    }
    if (t.bare && /^loop_$/i.test(t.value)) {
      const headerLine = t.line;
      const cols: string[] = [];
      t = next();
      while (t?.bare && t.value.startsWith("_")) {
        cols.push(t.value.toLowerCase());
        t = next();
      }
      check(
        cols.length > 0 && new Set(cols).size === cols.length,
        "Invalid loop columns at line " + headerLine,
      );
      const atom = cols.some((col) => col.startsWith(prefix));
      if (atom) {
        check(
          cols.every((col) => col.startsWith(prefix)),
          "Mixed atom_site and other categories",
        );
        check(!atomLoop && !singleLine, "Multiple atom_site tables");
        atomLoop = true;
      }
      let count = 0;
      while (t && !boundary(t)) {
        const line = t.line;
        const site: Site = Object.create(null);
        for (const col of cols) {
          if (!t || boundary(t))
            throw new AlphaFoldError(
              "INVALID_DATA",
              "Incomplete mmCIF loop row at line " + line,
            );
          if (atom) site[col.slice(prefix.length)] = value(t);
          t = next();
        }
        if (atom) yield { site, line };
        count++;
      }
      check(count > 0, "Empty mmCIF loop at line " + headerLine);
      if (t?.bare && /^stop_$/i.test(t.value)) t = next();
      continue;
    }
    if (t.bare && t.value.startsWith("_")) {
      const key = t.value.toLowerCase(),
        line = t.line;
      t = next();
      check(t && !boundary(t), "Missing value for " + key + " at line " + line);
      if (key.startsWith(prefix)) {
        const col = key.slice(prefix.length);
        check(
          !atomLoop && !Object.hasOwn(singles, col),
          "Duplicate atom_site field " + key,
        );
        singleLine ||= line;
        singles[col] = value(t);
      }
      t = next();
      continue;
    }
    throw new AlphaFoldError(
      "INVALID_DATA",
      "Unexpected mmCIF token at line " + t.line,
    );
  }
  if (singleLine) yield { site: singles, line: singleLine };
}
