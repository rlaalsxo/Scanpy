"""
파일 I/O 유틸리티

10x / BD Rhapsody 데이터 로딩, 파일명 표준화, h5ad 저장
"""
import os
import re
import uuid
import glob
import gzip
import shutil
import tempfile
import tarfile
import zipfile
from typing import NamedTuple

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix


def _gzip_file(src: str, dst: str):
    with open(src, 'rb') as f_in:
        with gzip.open(dst, 'wb') as f_out:
            shutil.copyfileobj(f_in, f_out)


def standardize_filenames(data_dir: str):
    """
    10x 파일명 표준화

    다양한 파일명 형식을 scanpy가 인식하는 형식으로 변환
    비압축 파일(.tsv, .mtx)은 .gz로 압축
    """
    files = os.listdir(data_dir)

    # barcodes.tsv.gz
    bc = os.path.join(data_dir, "barcodes.tsv.gz")
    if not os.path.exists(bc):
        cands = [f for f in files if "barcodes.tsv.gz" in f]
        if cands:
            shutil.copy(os.path.join(data_dir, cands[0]), bc)
        else:
            cands = [f for f in files if "barcodes.tsv" in f and not f.endswith(".gz")]
            if cands:
                _gzip_file(os.path.join(data_dir, cands[0]), bc)

    # features.tsv.gz / genes.tsv.gz
    feats = os.path.join(data_dir, "features.tsv.gz")
    genes = os.path.join(data_dir, "genes.tsv.gz")

    if not os.path.exists(genes):
        cands = [f for f in files if "genes.tsv.gz" in f]
        if cands:
            shutil.copy(os.path.join(data_dir, cands[0]), genes)
        else:
            cands = [f for f in files if "genes.tsv" in f and not f.endswith(".gz")]
            if cands:
                _gzip_file(os.path.join(data_dir, cands[0]), genes)

    if not os.path.exists(feats):
        cands = [f for f in files if "features.tsv.gz" in f]
        if cands:
            shutil.copy(os.path.join(data_dir, cands[0]), feats)
        else:
            cands = [f for f in files if "features.tsv" in f and not f.endswith(".gz")]
            if cands:
                _gzip_file(os.path.join(data_dir, cands[0]), feats)
            elif os.path.exists(genes):
                shutil.copy(genes, feats)

    if not os.path.exists(feats) and os.path.exists(genes):
        shutil.copy(genes, feats)

    # features.tsv.gz 컬럼 수정 (2열 -> 3열)
    _fix_features_file(data_dir)

    # matrix.mtx.gz
    mtx = os.path.join(data_dir, "matrix.mtx.gz")
    if not os.path.exists(mtx):
        cands = [f for f in files if "matrix.mtx" in f]
        if cands:
            src = os.path.join(data_dir, cands[0])
            if cands[0].endswith(".gz"):
                shutil.copy(src, mtx)
            else:
                _gzip_file(src, mtx)

    # BD Rhapsody MTX: 정수 바코드 → 문자열 변환
    _fix_integer_barcodes(data_dir)


def _fix_features_file(data_dir: str):
    """features.tsv.gz가 2열이면 3열로 수정"""
    path = os.path.join(data_dir, "features.tsv.gz")
    if not os.path.exists(path):
        return

    with gzip.open(path, 'rt') as f:
        df = pd.read_csv(f, sep='\t', header=None)

    if df.shape[1] == 2:
        df[2] = "Gene Expression"
        tmp = os.path.join(data_dir, "features_fixed.tsv.gz")
        df.to_csv(tmp, sep='\t', header=False, index=False, compression="gzip")
        shutil.move(path, path + ".bak")
        shutil.move(tmp, path)


def _fix_integer_barcodes(data_dir: str):
    """BD MTX의 정수 바코드를 문자열로 변환 (sc.read_10x_mtx 호환)"""
    bc_path = os.path.join(data_dir, "barcodes.tsv.gz")
    if not os.path.exists(bc_path):
        return

    with gzip.open(bc_path, 'rt') as f:
        barcodes = f.read().strip().split('\n')

    if barcodes and barcodes[0].strip().isdigit():
        with gzip.open(bc_path, 'wt') as f:
            for bc in barcodes:
                f.write(f"cell_{bc.strip()}\n")
        print(f"[IO] Converted {len(barcodes)} integer barcodes to string format")


def _extract_tar(path: str) -> str:
    """tar/tar.gz 파일 추출 (중첩 tar 포함). 추출된 디렉토리 반환"""
    tmp = tempfile.mkdtemp()
    with tarfile.open(path, "r:*") as tar:
        tar.extractall(path=tmp)
    for f in os.listdir(tmp):
        p = os.path.join(tmp, f)
        if os.path.isfile(p) and tarfile.is_tarfile(p):
            out = os.path.join(tmp, "nested_" + os.path.splitext(f)[0])
            os.makedirs(out, exist_ok=True)
            with tarfile.open(p, "r:*") as t:
                t.extractall(path=out)
    return tmp


MAX_NESTED_ZIP_DEPTH = 5


def _extract_zip(path: str) -> str:
    """zip 파일 추출 (최상위의 중첩 zip은 풀고 삭제해 같은 위치에 평탄화). 추출된 디렉토리 반환"""
    dest = tempfile.mkdtemp()
    with zipfile.ZipFile(path) as zf:
        zf.extractall(path=dest)

    # 풀린 중첩 zip을 남겨 두면 다음 탐색에서 다시 잡히므로 풀자마자 삭제한다
    for _ in range(MAX_NESTED_ZIP_DEPTH):
        nested = [
            p for p in (os.path.join(dest, f) for f in sorted(os.listdir(dest)))
            if os.path.isfile(p) and zipfile.is_zipfile(p)
        ]
        if not nested:
            return dest
        for p in nested:
            with zipfile.ZipFile(p) as zf:
                zf.extractall(path=dest)
            os.remove(p)

    raise ValueError(f"중첩 zip 깊이가 {MAX_NESTED_ZIP_DEPTH}을 넘습니다: {path}")


BD_SUBSET_NAME_MARKERS = ("unfiltered", "multiplet", "undetermined", "sampletag")


def _is_bd_subset_file(path: str) -> bool:
    """메인 표와 같은 세포를 다시 담은 BD 서브셋 출력(Unfiltered, 태그별, Multiplet 등)인지 판별"""
    # BD는 "Sample_Tag01"처럼 밑줄을 넣어 명명하므로 밑줄을 지우고 비교한다
    name = os.path.basename(path).lower().replace("_", "")
    return any(marker in name for marker in BD_SUBSET_NAME_MARKERS)


def _find_main_bd_zip(root: str) -> str:
    """BD Rhapsody Seven Bridges 번들에서 메인(filtered) RSEC_MolsPerCell_MEX.zip 하나를 선택"""
    candidates = glob.glob(os.path.join(root, "**", "*RSEC_MolsPerCell_MEX.zip"), recursive=True)
    main = sorted(c for c in candidates if not _is_bd_subset_file(c))
    if not main:
        return None
    if len(main) > 1:
        ignored = ", ".join(os.path.basename(c) for c in main[1:])
        print(f"[IO] WARNING: 메인 MEX zip이 {len(main)}개입니다. "
              f"{os.path.basename(main[0])}만 로드하고 나머지는 무시합니다: {ignored}")
    return main[0]


def _get_obs_name(style: str, sample_id: str, barcode: str) -> str:
    """obs_name 생성"""
    if style == "folder_barcode":
        return f"{sample_id}_{barcode}"
    if style == "uuid":
        return f"{barcode}_{uuid.uuid4().hex[:6]}"
    if style == "barcode_only":
        return barcode
    raise ValueError(f"Invalid obs_name_style: {style}")


class _TenxSource(NamedTuple):
    """탐색된 10x 샘플 하나"""
    sample_id: str
    kind: str              # "mex_dir" | "mex_prefixed" | "h5"
    path: str              # mex_*: 디렉토리, h5: 파일
    files: tuple = ()      # mex_prefixed: 이 샘플에 속한 파일명


# 파일명 앞에 샘플 접두사가 붙을 수 있다 (GEO: "GSM123_S1_barcodes.tsv.gz")
_MEX_FILE_RE = re.compile(
    r"^(?P<prefix>.*?)[._-]?(?P<kind>barcodes|features|genes|matrix)\.(?:tsv|mtx)(?:\.gz)?$"
)
# 샘플 이름이 아닌 Cell Ranger 출력 구조 폴더 (v2: filtered_gene_bc_matrices/<genome>/)
_CELLRANGER_LAYOUT_DIRS = {
    "outs", "per_sample_outs", "count",
    "filtered_feature_bc_matrix", "sample_filtered_feature_bc_matrix", "filtered_gene_bc_matrices",
}
_FILTERED_H5_SUFFIX_RE = re.compile(
    r"[._-]?(?:sample_)?filtered_(?:feature_bc_matrix|gene_bc_matrices(?:_h5)?)$"
)
# raw 행렬은 빈 droplet까지 포함하므로 filtered와 함께 있어도 읽지 않는다
_RAW_MATRIX_MARKERS = ("raw_feature_bc_matrix", "raw_gene_bc_matrices")


def _is_ignored_entry(name: str) -> bool:
    """macOS tar 부산물(__MACOSX, ._*)과 숨김 파일"""
    return name.startswith(".") or name == "__MACOSX"


def _is_raw_matrix(name: str) -> bool:
    lower = name.lower()
    return any(marker in lower for marker in _RAW_MATRIX_MARKERS)


def _is_10x_h5(path: str) -> bool:
    """10x 카운트 행렬 HDF5인지 구조로 판별 (molecule_info.h5 등 제외)"""
    import h5py

    try:
        with h5py.File(path, "r") as f:
            if "matrix" in f:  # Cell Ranger v3+
                return True
            # Cell Ranger v2: 게놈별 그룹
            return any(
                isinstance(group, h5py.Group) and {"barcodes", "genes", "data"} <= set(group.keys())
                for group in f.values()
            )
    except OSError:  # HDF5가 아닌 파일
        return False


def _has_sibling_mex_dir(h5_path: str) -> bool:
    """outs/filtered_feature_bc_matrix.h5 옆에 같은 행렬의 MEX 폴더가 있는지 (중복 로딩 방지)"""
    stem = os.path.splitext(h5_path)[0]
    candidates = {stem, re.sub(r"_h5$", "", stem)}
    return any(os.path.isdir(c) for c in candidates)


def _sample_id_from_path(path: str, root: str) -> str:
    """Cell Ranger 구조 폴더를 건너뛰고 데이터에 가장 가까운 폴더/파일 이름을 샘플 ID로 사용"""
    rel = os.path.relpath(path, root)
    parts = [] if rel == "." else rel.split(os.sep)
    if parts and os.path.isfile(path):
        parts[-1] = _FILTERED_H5_SUFFIX_RE.sub("", os.path.splitext(parts[-1])[0])

    kept = [
        part for i, part in enumerate(parts)
        if part
        and part not in _CELLRANGER_LAYOUT_DIRS
        and not (i > 0 and parts[i - 1] == "filtered_gene_bc_matrices")
    ]
    return kept[-1] if kept else os.path.basename(os.path.normpath(root))


def _mex_sources_in_dir(dirpath: str, filenames: list, root: str) -> list:
    """한 디렉토리의 MEX 파일을 접두사별로 묶어 샘플 목록으로 반환"""
    groups = {}
    for name in filenames:
        m = _MEX_FILE_RE.match(name)
        if m:
            groups.setdefault(m.group("prefix"), []).append((m.group("kind"), name))

    sources = []
    for prefix, members in sorted(groups.items()):
        kinds = {kind for kind, _ in members}
        if not ({"matrix", "barcodes"} <= kinds and kinds & {"features", "genes"}):
            continue
        if prefix:
            sources.append(_TenxSource(prefix, "mex_prefixed", dirpath, tuple(n for _, n in members)))
        else:
            sources.append(_TenxSource(_sample_id_from_path(dirpath, root), "mex_dir", dirpath))
    return sources


def _discover_10x_sources(root: str) -> tuple:
    """root 아래를 재귀 탐색해 (filtered 10x 샘플 목록, 건너뛴 raw 행렬 경로 목록)을 반환

    지원: MEX 폴더(Cell Ranger outs 중첩 포함), 접두사 붙은 MEX 파일(GEO), 10x .h5.
    """
    sources, skipped_raw = [], []
    for dirpath, dirnames, filenames in os.walk(root):
        skipped_raw += [os.path.join(dirpath, d) for d in dirnames if _is_raw_matrix(d)]
        dirnames[:] = sorted(d for d in dirnames if not _is_ignored_entry(d) and not _is_raw_matrix(d))
        names = sorted(f for f in filenames if not _is_ignored_entry(f))

        sources += _mex_sources_in_dir(dirpath, names, root)

        for name in names:
            if not name.lower().endswith(".h5"):
                continue
            path = os.path.join(dirpath, name)
            if _is_raw_matrix(name):
                skipped_raw.append(path)
            elif _has_sibling_mex_dir(path):
                continue
            elif _is_10x_h5(path):
                sources.append(_TenxSource(_sample_id_from_path(path, root), "h5", path))
            else:
                print(f"[IO] Skipping non-10x HDF5 file: {name}")
    return sources, skipped_raw


def _read_10x_source(source: _TenxSource, staging_dir: str) -> sc.AnnData:
    """탐색된 10x 샘플 하나를 AnnData로 읽는다"""
    if source.kind == "h5":
        adata = sc.read_10x_h5(source.path)
        adata.var_names_make_unique()
        return adata

    mex_dir = source.path
    if source.kind == "mex_prefixed":
        # 접두사 파일을 표준 이름으로 바꾸기 위해 샘플별 폴더로 복사한다
        mex_dir = tempfile.mkdtemp(dir=staging_dir)
        for name in source.files:
            shutil.copy(os.path.join(source.path, name), os.path.join(mex_dir, name))

    standardize_filenames(mex_dir)
    return sc.read_10x_mtx(mex_dir, var_names="gene_symbols")


def _merge_samples(data_list: list) -> sc.AnnData:
    """샘플별 AnnData 병합

    anndata 0.12에서 제거된 AnnData.concatenate의 기본 동작(inner join, "batch" 컬럼,
    obs_names에 "-<batch>" 접미사)을 그대로 따른다.
    """
    if len(data_list) == 1:
        return data_list[0]
    keys = [str(i) for i in range(len(data_list))]
    return anndata.concat(data_list, join="inner", label="batch", keys=keys, index_unique="-", merge="same")


def load_10x_data(
    parent_dir: str,
    sample_names: list = None,
    obs_name_style: str = "folder_barcode",
) -> sc.AnnData:
    """
    10x Genomics 데이터 로딩

    Parameters
    ----------
    parent_dir : str
        데이터 디렉토리 또는 tar 파일 경로. 하위 폴더를 재귀 탐색하며
        MEX 폴더(Cell Ranger outs 구조 포함), 접두사 붙은 MEX 파일(GEO), 10x .h5를 읽는다.
        raw 행렬은 건너뛴다.
    sample_names : list, optional
        샘플 이름 리스트 (경로 정렬 순서와 대응, 없으면 인덱스 사용)
    obs_name_style : str
        obs_names 생성 방식 ("folder_barcode", "uuid", "barcode_only")

    Returns
    -------
    AnnData
        합쳐진 AnnData 객체
    """
    # tar 파일 처리
    if parent_dir.endswith(".tar") or parent_dir.endswith(".tar.gz"):
        parent_dir = _extract_tar(parent_dir)

    sources, skipped_raw = _discover_10x_sources(parent_dir)
    if not sources:
        raw_note = f" (raw 행렬 {len(skipped_raw)}개는 사용하지 않음)" if skipped_raw else ""
        raise FileNotFoundError(
            f"10x filtered 데이터를 찾을 수 없습니다: {parent_dir}{raw_note}\n"
            "Expected: barcodes/features(genes)/matrix MEX 파일 또는 filtered_feature_bc_matrix.h5"
        )
    print(f"[IO] Found {len(sources)} 10x sample(s)")

    staging_dir = tempfile.mkdtemp()
    data_list = []
    for idx, source in enumerate(sources):
        print(f"[IO] Loading {source.sample_id} ({source.kind}): {source.path}")
        ad = _read_10x_source(source, staging_dir)
        ad.obs_names = [_get_obs_name(obs_name_style, source.sample_id, bc) for bc in ad.obs_names]
        ad.obs["sample"] = sample_names[idx] if sample_names else str(idx)
        data_list.append(ad)

    # 합치기
    adata = _merge_samples(data_list)

    return adata


def _find_bd_csv(parent_dir: str) -> list:
    """BD Rhapsody 발현 매트릭스 CSV 파일 탐색 (재귀, 압축/비압축 모두)

    RSEC 표만 사용한다. DBEC 표와 서브셋 표는 같은 세포를 다시 담고 있어 함께 읽으면 세포가 중복된다.
    RSEC 표가 없을 때만 RSEC/DBEC 표기가 없는 *_MolsPerCell 표를 사용한다.
    """
    for ext in ["csv", "csv.gz"]:
        found = glob.glob(os.path.join(parent_dir, "**", f"*_MolsPerCell.{ext}"), recursive=True)
        found = [
            f for f in found
            if not _is_bd_subset_file(f) and "dbec_molspercell" not in os.path.basename(f).lower()
        ]
        rsec = [f for f in found if "rsec_molspercell" in os.path.basename(f).lower()]
        if found:
            return sorted(rsec or found)
    return []


def _has_mtx_files(directory: str) -> bool:
    """디렉토리에 MTX 형식 파일이 있는지 확인 (재귀)"""
    for pat in ["*matrix.mtx*", "*barcodes.tsv*", "*features.tsv*", "*genes.tsv*"]:
        if glob.glob(os.path.join(directory, "**", pat), recursive=True):
            return True
        if glob.glob(os.path.join(directory, pat)):
            return True
    return False


def _detect_bd_csv_params(csv_path: str) -> tuple:
    """BD CSV 메타데이터 헤더 행 수 + 구분자 자동 감지"""
    opener = gzip.open if csv_path.endswith(".gz") else open
    skip = 0
    sep = ","
    with opener(csv_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                skip += 1
            else:
                sep = "\t" if "\t" in line else ","
                break
    return skip, sep


def _is_abseq_column(col: str) -> bool:
    """AbSeq(단백질) 컬럼 여부 판별"""
    return bool(re.search(r"[:|]", col))


def _apply_sample_tag_filter(adata: sc.AnnData, parent_dir: str, cell_index_prefix: str) -> sc.AnnData:
    """Sample_Tag_Calls.csv를 찾아 샘플별 라벨링 + Multiplet/Undetermined 제거를 적용

    adata.obs_names는 f"{cell_index_prefix}{cell_index}" 형식이어야 한다.
    Sample_Tag_Calls.csv가 없거나 매칭되는 세포가 없으면 adata를 그대로 반환한다.
    """
    tag_files = []
    for ext in ["*.csv", "*.csv.gz"]:
        tag_files = sorted(glob.glob(os.path.join(parent_dir, "**", f"*Sample_Tag_Calls{ext}"), recursive=True))
        if tag_files:
            break

    if not tag_files:
        return adata
    if len(tag_files) > 1:
        print(f"[IO] WARNING: Sample_Tag_Calls 파일이 {len(tag_files)}개입니다. "
              f"{os.path.basename(tag_files[0])}만 사용합니다")

    skip, sep = _detect_bd_csv_params(tag_files[0])
    tags = pd.read_csv(tag_files[0], index_col=0, compression="infer", skiprows=skip, sep=sep)

    tag_col = None
    for col in ["Sample_Tag", "Sample_Name"]:
        if col in tags.columns:
            tag_col = col
            break

    if not tag_col:
        return adata

    tag_obs_names = pd.Index([f"{cell_index_prefix}{i}" for i in tags.index.astype(str)])
    is_excluded = tags[tag_col].isin(["Multiplet", "Undetermined"]).to_numpy()
    common_idx = adata.obs.index.intersection(tag_obs_names[~is_excluded])
    if len(common_idx) == 0:
        return adata

    filtered = adata[common_idx].copy()
    tag_map = dict(zip(tag_obs_names, tags[tag_col]))
    filtered.obs["sample"] = [tag_map[ci] for ci in filtered.obs_names]

    n_excluded = int(adata.obs_names.isin(tag_obs_names[is_excluded]).sum())
    n_unmatched = int((~adata.obs_names.isin(tag_obs_names)).sum())
    if n_excluded > 0:
        print(f"[IO] Removed {n_excluded} Multiplet/Undetermined cells")
    if n_unmatched > 0:
        print(f"[IO] WARNING: Removed {n_unmatched}/{adata.n_obs} cells missing from "
              f"{os.path.basename(tag_files[0])} (다른 런의 태그 파일일 수 있음)")

    # Sample Tag 기반 obs_names 재생성
    filtered.obs_names = [
        f"{sample}_{ci[len(cell_index_prefix):]}"
        for ci, sample in zip(filtered.obs_names, filtered.obs["sample"])
    ]
    return filtered


def load_bd_data(
    parent_dir: str,
    sample_names: list = None,
) -> sc.AnnData:
    """
    BD Rhapsody 데이터 로딩

    tar/tar.gz, 중첩 폴더 구조 모두 지원 (10x 로더와 동일)

    Parameters
    ----------
    parent_dir : str
        BD Rhapsody CSV 파일이 있는 디렉토리 또는 tar 파일 경로
    sample_names : list, optional
        샘플 이름 리스트

    Returns
    -------
    AnnData
    """
    # tar 파일 처리
    if parent_dir.endswith(".tar") or parent_dir.endswith(".tar.gz"):
        parent_dir = _extract_tar(parent_dir)

    csv_files = _find_bd_csv(parent_dir)

    if not csv_files:
        main_zip = _find_main_bd_zip(parent_dir)
        if main_zip:
            print(f"[IO] BD CSV not found, extracting Seven Bridges bundle: {os.path.basename(main_zip)}")
            mex_dir = _extract_zip(main_zip)
            standardize_filenames(mex_dir)
            adata = sc.read_10x_mtx(mex_dir, var_names="gene_symbols")
            adata.var_names_make_unique()
            adata.obs["sample"] = sample_names[0] if sample_names else "0"
            adata = _apply_sample_tag_filter(adata, parent_dir, cell_index_prefix="cell_")
            print(f"[IO] BD data loaded: {adata.n_obs} cells x {adata.n_vars} genes")
            return adata
        if _has_mtx_files(parent_dir):
            print("[IO] BD CSV not found, falling back to MTX format")
            return load_10x_data(parent_dir, sample_names)
        raise FileNotFoundError(
            f"BD Rhapsody 데이터를 찾을 수 없습니다: {parent_dir}\n"
            "Expected: *_RSEC_MolsPerCell.csv(.gz), *_RSEC_MolsPerCell_MEX.zip 또는 "
            "MTX 파일 (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz). DBEC 표는 사용하지 않습니다."
        )

    print(f"[IO] Found {len(csv_files)} BD CSV file(s)")

    data_list = []
    for idx, csv_path in enumerate(csv_files):
        print(f"[IO] Loading: {os.path.basename(csv_path)}")
        skip, sep = _detect_bd_csv_params(csv_path)
        if skip > 0:
            print(f"[IO] Skipping {skip} metadata header lines")
        df = pd.read_csv(csv_path, index_col=0, compression="infer", skiprows=skip, sep=sep)

        # AbSeq(단백질) 컬럼 분리
        abseq_cols = [c for c in df.columns if _is_abseq_column(c)]
        mrna_cols = [c for c in df.columns if not _is_abseq_column(c)]

        if abseq_cols:
            print(f"[IO] AbSeq columns detected: {len(abseq_cols)} (separated to obsm['protein'])")

        mrna_df = df[mrna_cols]
        cell_indices = mrna_df.index.astype(str)

        ad = sc.AnnData(
            X=csr_matrix(mrna_df.values.astype(np.float32)),
            obs=pd.DataFrame(index=[f"BD_{ci}" for ci in cell_indices]),
            var=pd.DataFrame(index=mrna_df.columns),
        )
        ad.var_names_make_unique()

        if abseq_cols:
            ad.obsm["protein"] = df[abseq_cols].values.astype(np.float32)

        ad.obs["sample"] = sample_names[idx] if sample_names else str(idx)
        data_list.append(ad)

    # Sample Tag 처리 (단일 CSV 매트릭스인 경우에만 적용)
    if len(data_list) == 1:
        data_list = [_apply_sample_tag_filter(data_list[0], parent_dir, cell_index_prefix="BD_")]

    adata = _merge_samples(data_list)

    print(f"[IO] BD data loaded: {adata.n_obs} cells x {adata.n_vars} genes")
    return adata


def save_adata(adata, save_path: str, filename: str = "adata.h5ad"):
    """
    AnnData 저장

    Parameters
    ----------
    adata : AnnData
    save_path : str
    filename : str
    """
    os.makedirs(save_path, exist_ok=True)
    adata.write_h5ad(os.path.join(save_path, filename), compression="gzip")
    print(f"[IO] Saved: {os.path.join(save_path, filename)}")
