"""
config/species.py에 등록된 Enrichr 라이브러리를 input/gene_sets/<이름>.gmt로 내려받는다

라이브러리를 추가하거나 바꿀 때만 실행한다 (분석 실행 시에는 네트워크를 쓰지 않는다).
사용: python scripts/fetch_gene_sets.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gseapy.parser import download_library  # noqa: E402

from config.species import SPECIES_CONFIG  # noqa: E402
from core.gene_sets import GENE_SET_DIR, gene_set_path  # noqa: E402


def configured_library_names() -> list[str]:
    names = set()
    for config in SPECIES_CONFIG.values():
        names.update(config["enrichr_libs"])
        names.update(config["pathway_gene_sets"])
    return sorted(names)


def main():
    os.makedirs(GENE_SET_DIR, exist_ok=True)
    for name in configured_library_names():
        # human/mouse 라이브러리 모두 같은 Enrichr 서버에 있다
        gene_sets = download_library(name, organism="human", filename=gene_set_path(name))
        print(f"{name}: {len(gene_sets)} terms")


if __name__ == "__main__":
    main()
