# Scanpy

## 유전자 세트 (input/gene_sets)

Cell type 예측(Step 4)과 pathway ORA(Step 7)는 `input/gene_sets/*.gmt`로 로컬에서 계산한다. 실행 중 Enrichr 서버에 접속하지 않는다.

- 출처: Enrichr 라이브러리. 사용하는 목록은 `config/species.py`의 `enrichr_libs`와 `pathway_gene_sets`.
- 라이브러리를 바꾸면 `python scripts/fetch_gene_sets.py`로 GMT를 다시 받고 함께 커밋한다.
- KEGG 라이브러리는 상업적으로 이용하려면 KEGG 라이선스 조건을 확인해야 한다.
