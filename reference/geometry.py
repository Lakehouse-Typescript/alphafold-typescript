"""Numerical checks with the original lDDT code and NumPy's SVD."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import jax
import numpy as np

jax.config.update("jax_enable_x64", True)
path = Path(sys.argv[1])
digest = "2a3bb36fed58cff0beb92da0af40ca74c5b9892947f01ab825e7547691d99d96"
if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
    raise ValueError("Use the revision in reference/README.md")
spec = importlib.util.spec_from_file_location("lddt", path)
lddt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lddt)

rng = np.random.default_rng(11)
for n in [3, 10, 45, 128]:
    a = rng.normal(size=(25, n, 3)) * 8
    b = a + rng.normal(size=a.shape) * 2
    b[::2, :, 1] *= -1
    mask = (rng.random((len(a), n, 1)) < .85).astype(float)
    global_scores = lddt.lddt(a, b, mask)
    local_scores = lddt.lddt(a, b, mask, per_residue=True)
    for i in range(len(a)):
        p, q = a[i], b[i]
        u = p - p.mean(axis=0)
        v = q - q.mean(axis=0)
        left, _, right = np.linalg.svd(u.T @ v)
        left[:, -1] *= np.sign(np.linalg.det(left @ right))
        rmsd = np.sqrt(np.mean(np.sum((u @ left @ right - v)**2, axis=1)))
        print(json.dumps(dict(
            a=p.tolist(), b=q.tolist(), mask=mask[i, :, 0].tolist(),
            score=float(global_scores[i]), perResidue=local_scores[i].tolist(),
            rmsd=float(rmsd),
        )))
