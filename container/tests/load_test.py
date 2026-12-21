# Load test of the image's Python: version, the packages of pipeline_py/ and explorer/ at their pinned versions, a CellMapper
# label transfer on a toy embedding, and no user site on the path.
import site, sys
assert sys.version_info[:2] == (3, 12), sys.version
assert not site.ENABLE_USER_SITE, "the user site is enabled"
import importlib.metadata as md
import numpy as np, pandas as pd, anndata as ad
want = {"anndata": "0.13.4", "h5py": "3.16.0", "numpy": "2.5.4", "pandas": "3.1.0", "scipy": "1.18.1", "openpyxl": "3.1.5",
        "scanpy": "1.12.4", "fsspec": "2026.9.0", "requests": "2.34.2",
        "scvi-tools": "1.5.1", "torch": "2.14.1", "celltypist": "1.7.1", "decoupler": "2.2.0", "pydeseq2": "0.5.4",
        "pertpy": "1.4.0", "scib-metrics": "0.6.1", "rpy2": "3.6.8", "jax": "0.12.0.1", "cellmapper": "0.2.6"}
got = {p: md.version(p) for p in want}
assert got == want, f"versions {got}, expected {want}"
import scvi, celltypist, decoupler, pydeseq2, pertpy, scib_metrics, rpy2.robjects, scanpy, fsspec, requests, openpyxl  # noqa: F401
from cellmapper import CellMapper
assert not any(p.startswith(("/home", "/mnt")) for p in sys.path if p), f"a host path is on sys.path: {sys.path}"

# label transfer: two separated groups in a toy embedding
rng = np.random.default_rng(0)
ref = ad.AnnData(np.vstack([rng.normal(0, 1, (100, 5)), rng.normal(8, 1, (100, 5))]).astype(np.float32),
                 obs=pd.DataFrame({"cell_type": ["A"] * 100 + ["B"] * 100}, index=[f"r{i}" for i in range(200)]))
qry = ad.AnnData(np.vstack([rng.normal(0, 1, (20, 5)), rng.normal(8, 1, (20, 5))]).astype(np.float32),
                 obs=pd.DataFrame(index=[f"q{i}" for i in range(40)]))
cm = CellMapper(query=qry, reference=ref)
cm.compute_neighbors(use_rep="X", n_neighbors=15)
cm.compute_mapping_matrix(kernel_method="scarches")
cm.map_obs(key="cell_type", prediction_postfix="_pred", confidence_postfix="_conf")
assert (qry.obs["cell_type_pred"].astype(str).values == np.array(["A"] * 20 + ["B"] * 20)).all(), "CellMapper transfer"
print("load test passed:", ", ".join(f"{k} {v}" for k, v in got.items()))
