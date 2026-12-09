"""
기본 파라미터 설정

모든 하드코딩 값을 한 곳에서 관리
"""

# PCA 설정
PCA = {
    "n_comps": 50,
    "svd_solver": "arpack",
}

# Neighbors 설정
NEIGHBORS = {
    "n_neighbors": 15,
    "n_pcs": 40,
}

# Highly Variable Genes 설정
HVG = {
    "n_top_genes": 2000,
}

# BBKNN 설정 (세포 수 기반 자동 조정)
BBKNN_NEIGHBORS_WITHIN_BATCH = {
    100_000: 20,  # >100k cells
    50_000: 15,   # >50k cells
    10_000: 10,   # >10k cells
    0: 3,         # default
}

# FloDR 임베딩 설정 (UMAP과 함께 쓰는 보조 2D 지도)
FLODR = {
    "random_state": 0,
    "fast_min_cells": 100_000,  # 이 이상이면 fast=True (약 4배 빠름, 국소 이웃 보존은 조금 낮음)
    "max_fit_attempts": 2,      # CUDA fit이 non-finite 좌표를 내면 다시 fit (flodr 문서 권고)
    "allow_cpu": False,         # CPU fit은 7천 세포에 약 70분(실측)이라 GPU가 없으면 건너뛴다
}

# Trajectory 분석 설정
TRAJECTORY = {
    "n_dcs": 15,
    "paga_threshold": 0.05,
}

# DEG 분석 설정
DEG = {
    "top_n": 20,
    "padj_threshold": 0.05,
    "method": "wilcoxon",
}

# Cell Communication 설정
CELL_COMMUNICATION = {
    "n_perms": 1000,
    "pvalue_threshold": 0.05,
    "top_n_interactions": 50,
}

# Pathway enrichment (ORA) 설정
PATHWAY_ENRICHMENT = {
    "padj_threshold": 0.05,
    "top_n_pathways": 10,
}

# Pseudotime Gene Expression 설정
PSEUDOTIME_EXPRESSION = {
    "n_bins": 50,
    "top_n_genes": 30,
}

# Cell Proportion 설정
CELL_PROPORTION = {
    "top_n_celltypes": 20,
}

# Marker Feature Plot 설정
MARKER_FEATURE = {
    "top_n_genes": 5,
    "ncols": 4,
}

# 시각화 설정
PLOTTING = {
    "dpi": 300,
    "genes_per_fig": 40,
}
