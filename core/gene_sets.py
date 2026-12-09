"""
Enrichr 유전자 세트 라이브러리 (오프라인)

input/gene_sets/에 포함된 GMT로 over-representation 검정(Fisher/초기하)을 로컬에서 계산한다.
실행 중 외부 서버에 접속하지 않고 사용자 유전자 목록도 밖으로 보내지 않는다.
GMT는 scripts/fetch_gene_sets.py로 받는다.
"""
import os

import gseapy
import pandas as pd
from gseapy.parser import read_gmt

GENE_SET_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "input", "gene_sets")


def gene_set_path(library_name: str) -> str:
    return os.path.join(GENE_SET_DIR, f"{library_name}.gmt")


def load_gene_set_libraries(library_names: list[str]) -> dict[str, dict[str, list[str]]]:
    """라이브러리 이름 → {term: genes}. GMT가 하나라도 없으면 FileNotFoundError (설치 오류)"""
    missing = [name for name in library_names if not os.path.isfile(gene_set_path(name))]
    if missing:
        raise FileNotFoundError(
            f"Gene set GMT not found in {GENE_SET_DIR}: {missing}. Run scripts/fetch_gene_sets.py."
        )
    return {name: read_gmt(gene_set_path(name)) for name in library_names}


def run_enrichr(
    gene_list: list[str],
    libraries: dict[str, dict[str, list[str]]],
    background: list[str],
) -> pd.DataFrame | None:
    """라이브러리별 ORA 결과를 합친 표. Adjusted P-value는 라이브러리마다 따로 보정된다. 결과가 없으면 None"""
    frames = []
    for library_name, gene_sets in libraries.items():
        enr = gseapy.enrichr(
            gene_list=gene_list,
            gene_sets=gene_sets,
            background=background,
            cutoff=1.0,
            no_plot=True,
            outdir=None,
            verbose=False,
        )
        result = enr.results
        if len(result) == 0:  # 겹치는 유전자가 없으면 gseapy는 빈 list를 둔다
            continue
        result = result.copy()
        result["Gene_set"] = library_name  # dict 입력이면 gseapy가 "gs_ind_0"으로 채운다
        frames.append(result)
    if not frames:
        return None
    return pd.concat(frames, ignore_index=True)
