"""Run a local, pinned copy of the AlphaFold 2 confidence reference."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

source = Path(sys.argv[1])
digest = "d2658440514c0009b8889e054b2b2d66b64d383c8c5ff6de2a957814a2cd10de"
if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
    raise ValueError("Use the revision in reference/README.md")
spec = importlib.util.spec_from_file_location("confidence", source)
af = importlib.util.module_from_spec(spec)
spec.loader.exec_module(af)

for seed in range(int(sys.argv[2])):
    rng = np.random.default_rng(seed)
    n, bins = [(3, 5), (12, 8), (22, 64), (47, 12)][seed % 4]
    scale = [1, 1e3, 4, 0.05][seed % 4]
    local = rng.normal(size=(n, 7 if seed == 0 else 50)) * scale
    logits = rng.normal(size=(n, n, bins)) * scale
    edges = np.linspace(0, 31, bins - 1)
    chains = np.arange(n) % 3
    scores = af.compute_plddt(local)
    error = af.compute_predicted_aligned_error(logits, edges)
    result = dict(
        local=local.tolist(), logits=logits.tolist(), breaks=edges.tolist(),
        chains=chains.tolist(), scores=scores.tolist(),
        ptm=af.predicted_tm_score(logits, edges).item(),
        iptm=af.predicted_tm_score(logits, edges, asym_id=chains, interface=True).item(),
        confidence=json.loads(af.confidence_json(scores)),
        pae=json.loads(af.pae_json(error["predicted_aligned_error"],
                                   error["max_predicted_aligned_error"].item())),
        **{key: value.tolist() for key, value in error.items()},
    )
    print(json.dumps(result, separators=(",", ":")))
