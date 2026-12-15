"""Analysis steps. Each takes (project, adata, params) and returns (adata, info)."""
from .core import run_data, run_qc, run_doublets, run_normalize, run_reduce, run_cellcycle
from .integrate import run_integrate
from .cluster import run_cluster, run_markers

RUN = dict(data=run_data, qc=run_qc, doublets=run_doublets, normalize=run_normalize, reduce=run_reduce, cellcycle=run_cellcycle,
           integrate=run_integrate, cluster=run_cluster, markers=run_markers)
