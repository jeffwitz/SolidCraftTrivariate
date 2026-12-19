from material_intervals import inputs, axes
from bulk import system
from scipy import sparse
import numpy as np
import json
import sys
from pathlib import Path

if __name__ == "__main__":
    d, j = inputs()
    for q in map(int, sys.argv[1:]):
        K, F, s = system(d, list(axes(d)), j["material"], q)
        print(
            "assembled",
            q,
            K.shape,
            K.nnz,
            K.diagonal().min(),
            np.linalg.norm(K @ np.ones(K.shape[1])),
            F.sum(),
            flush=True,
        )
        sparse.save_npz(f"K{q}", K, compressed=False)
        np.save(f"f{q}", F)
        Path(f"sizes{q}.json").write_text(json.dumps(s))
