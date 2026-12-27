import { computeLddt, type LddtResult } from "./confidence.js";
import type { Structure } from "./structure.js";
import { check } from "./validation.js";

// Jacobi diagonalization of Horn's symmetric quaternion matrix. The largest
// algebraic eigenvalue selects a proper rotation even for reflected inputs.
function rotation(matrix: number[][]) {
  const vectors: number[][] = Array.from({ length: 4 }, (_, r) =>
    Array.from({ length: 4 }, (_, c) => +(r === c)),
  );
  const scale = Math.max(...matrix.flat().map(Math.abs));
  for (let iter = 0; iter < 80; iter++) {
    let p = 0,
      q = 1;
    for (let r = 0; r < 4; r++)
      for (let c = r + 1; c < 4; c++) {
        if (Math.abs(matrix[r][c]) > Math.abs(matrix[p][q])) {
          p = r;
          q = c;
        }
      }
    if (Math.abs(matrix[p][q]) <= scale * 1e-15) break;
    const theta =
      0.5 * Math.atan2(2 * matrix[p][q], matrix[q][q] - matrix[p][p]);
    const c = Math.cos(theta),
      s = Math.sin(theta);
    for (const row of matrix) {
      const a = row[p],
        b = row[q];
      row[p] = a * c - b * s;
      row[q] = a * s + b * c;
    }
    for (let k = 0; k < 4; k++) {
      const a = matrix[p][k],
        b = matrix[q][k];
      matrix[p][k] = a * c - b * s;
      matrix[q][k] = a * s + b * c;
      const u = vectors[k][p],
        v = vectors[k][q];
      vectors[k][p] = u * c - v * s;
      vectors[k][q] = u * s + v * c;
    }
    matrix[p][q] = matrix[q][p] = 0;
  }
  const diag = matrix.map((row, i) => row[i]);
  const column = diag.indexOf(Math.max(...diag));
  const [w, x, y, z] = vectors.map((row) => row[column]);
  return [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
  ];
}

function centered(points: number[][]) {
  const mean = [0, 1, 2].map(
    (k) => points.reduce((sum, p) => sum + p[k], 0) / points.length,
  );
  return points.map((p) => p.map((v, k) => v - mean[k]));
}

function rmsd(a: number[][], b: number[][]) {
  const u = centered(a),
    v = centered(b);
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = [0, 1, 2].map((i) =>
    [0, 1, 2].map((j) => u.reduce((sum, p, k) => sum + p[i] * v[k][j], 0)),
  );
  const r = rotation([
    [xx + yy + zz, yz - zy, zx - xz, xy - yx],
    [yz - zy, xx - yy - zz, xy + yx, zx + xz],
    [zx - xz, xy + yx, yy - xx - zz, yz + zy],
    [xy - yx, zx + xz, yz + zy, zz - xx - yy],
  ]);
  let sum = 0;
  for (let k = 0; k < u.length; k++) {
    const [x, y, z] = u[k];
    for (let i = 0; i < 3; i++)
      sum += (r[i][0] * x + r[i][1] * y + r[i][2] * z - v[k][i]) ** 2;
  }
  return Math.sqrt(sum / u.length);
}

function alphaCarbons(s: Structure) {
  const points = new Map<string, number[]>();
  for (const r of s.residues) {
    if (r.caIndex === null) continue;
    const a = s.atoms[r.caIndex];
    const key = JSON.stringify([
      a.authorChainId,
      r.number,
      r.insertionCode,
      r.name,
    ]);
    check(!points.has(key), "Duplicate alpha carbon for " + key, "AMBIGUOUS");
    points.set(key, [a.x, a.y, a.z]);
  }
  return points;
}

export interface StructureComparison {
  matched: number;
  predictedCount: number;
  referenceCount: number;
  rmsd: number;
  lddt: LddtResult;
}

/** Match C-alpha atoms by author chain, number, insertion code and residue name. */
export function compareStructures(
  predicted: Structure,
  reference: Structure,
): StructureComparison {
  const a = alphaCarbons(predicted),
    b = alphaCarbons(reference);
  const p: number[][] = [],
    q: number[][] = [];
  for (const [key, point] of a) {
    const other = b.get(key);
    if (other) {
      p.push(point);
      q.push(other);
    }
  }
  check(
    p.length >= 3,
    "At least three corresponding alpha carbons are required",
    "MISSING_DATA",
  );
  return {
    matched: p.length,
    predictedCount: a.size,
    referenceCount: b.size,
    rmsd: rmsd(p, q),
    lddt: computeLddt(p, q),
  };
}
