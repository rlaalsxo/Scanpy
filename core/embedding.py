"""
FloDR 임베딩

UMAP과 함께 쓰는 보조 2D 지도. FloDR는 입력 특징으로 자체 kNN 그래프를 만들기 때문에
BBKNN이 보정한 그래프를 반영하지 못한다. 그래서 배치가 여럿이면 Harmony로 보정한 PCA를 입력으로 쓴다.
"""
import time

import numpy as np
import scanpy as sc

from config.defaults import FLODR

FLODR_KEY = "X_flodr"


def prepare_flodr_input(adata, batch_key: str) -> str:
    """FloDR 입력 표현의 obsm 키를 반환. 배치가 둘 이상이면 adata.obsm["X_pca_harmony"]를 만든다"""
    if batch_key in adata.obs and adata.obs[batch_key].nunique() > 1:
        print("[Embedding] Multiple batches: Harmony-corrected PCA as FloDR input")
        sc.external.pp.harmony_integrate(adata, key=batch_key, basis="X_pca", adjusted_basis="X_pca_harmony")
        return "X_pca_harmony"
    return "X_pca"


def compute_flodr(adata, use_rep: str) -> bool:
    """adata.obsm[use_rep]로 FloDR를 fit해 adata.obsm["X_flodr"]에 저장

    GPU가 없거나(allow_cpu=False일 때) 재시도 후에도 좌표가 유한하지 않으면 저장하지 않고 False를 반환한다
    (UMAP 결과는 그대로 사용).
    """
    from flodr import FloDR, default_device  # torch 로딩이 무거워 실제로 쓸 때만 import

    device = default_device()
    if device != "cuda" and not FLODR["allow_cpu"]:
        print("[Embedding] WARNING: GPU not available; skipping FloDR (UMAP only)")
        return False

    X = np.ascontiguousarray(adata.obsm[use_rep], dtype=np.float32)
    use_fast = adata.n_obs >= FLODR["fast_min_cells"]
    print(f"[Embedding] Fitting FloDR on {use_rep} ({adata.n_obs} cells, device={device}, fast={use_fast})...")

    for attempt in range(1, FLODR["max_fit_attempts"] + 1):
        started = time.perf_counter()
        model = FloDR(
            n_components=2,
            density=False,  # score_samples/certificate를 쓰지 않으므로 밀도 학습 생략
            fast=use_fast,
            random_state=FLODR["random_state"],
            verbose=False,
        )
        embedding = model.fit(X).embedding_
        print(f"[Embedding] FloDR fit took {time.perf_counter() - started:.0f}s")
        if np.isfinite(embedding).all():
            adata.obsm[FLODR_KEY] = np.asarray(embedding, dtype=np.float32)
            adata.uns["flodr"] = {"use_rep": use_rep, "fast": use_fast, "random_state": FLODR["random_state"]}
            return True
        print(f"[Embedding] WARNING: FloDR returned non-finite coordinates (attempt {attempt})")

    print("[Embedding] WARNING: FloDR failed; continuing with UMAP only")
    return False
