"""Read the selected count matrix and metadata from a bounded AnnData H5AD."""

import re


MAX_UPLOAD_BYTES = 16 * 1024 * 1024
MAX_SPATIAL_UPLOAD_BYTES = 32 * 1024 * 1024
MAX_CELLS = 10_000
MAX_GENES = 40_000
MAX_SAMPLES = 20
MAX_SPARSE_ENTRIES = 8_000_000
MAX_SPATIAL_SPARSE_ENTRIES = 30_000_000
MAX_DENSE_ENTRIES = 4_000_000
MAX_CHUNK_BYTES = 16 * 1024 * 1024
MAX_COUNT = 100_000_000
COLUMN = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,63}")
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,39}")


class SingleCellError(ValueError):
    """An invalid H5AD input or QC setting."""


def _member(group, name):
    import h5py

    if not isinstance(group, h5py.Group) or not isinstance(group.get(name, getlink=True), h5py.HardLink):
        raise SingleCellError("缺少指定的 H5AD 矩阵或注释列，或对象使用了外部引用。")
    return group[name]


def _dataset(node, shape):
    import h5py
    from math import prod

    if not isinstance(node, h5py.Dataset) or node.shape != shape or node.is_virtual or node.external:
        raise SingleCellError("H5AD 的矩阵或注释数组尺寸或存储方式不受支持。")
    props = node.id.get_create_plist()
    allowed = {1, 2, 3, 32000}  # gzip, shuffle, Fletcher32 and LZF
    if (any(props.get_filter(i)[0] not in allowed for i in range(props.get_nfilters()))
            or node.chunks and prod(node.chunks) * node.dtype.itemsize > MAX_CHUNK_BYTES):
        raise SingleCellError("H5AD 使用了不受支持的压缩方式或数据块尺寸。")
    return node


def _index_array(node, shape, upper, *, lower=0):
    import numpy as np

    ds = _dataset(node, shape)
    if ds.dtype.kind not in "iu":
        raise SingleCellError("H5AD 的稀疏索引或分类编码须为整数。")
    values = ds[...]
    if np.any(values < lower) or np.any(values >= upper):
        raise SingleCellError("H5AD 含越界索引或缺失的样本标签。")
    return values.astype(np.int64, copy=False)


def _counts(node, shape):
    import numpy as np

    ds = _dataset(node, shape)
    if ds.dtype.kind not in "iuf":
        raise SingleCellError("表达矩阵须包含数值计数。")
    values = ds[...]
    if (not np.isfinite(values).all() or np.any(values < 0) or np.any(values > MAX_COUNT)
            or ds.dtype.kind == "f" and np.any(values != np.floor(values))):
        raise SingleCellError("所选表达矩阵须为原始非负整数计数，请检查 X 或 layers/counts。")
    return values.astype(np.float64, copy=False)


def _matrix(node, max_sparse_entries):
    import h5py
    import numpy as np
    from scipy import sparse

    if isinstance(node, h5py.Dataset):
        shape = node.shape
        encoding = "dense"
    else:
        encoding = node.attrs.get("encoding-type")
        if not isinstance(encoding, str) or encoding not in ("csr_matrix", "csc_matrix"):
            raise SingleCellError("H5AD 支持稠密矩阵及 AnnData 的 CSR、CSC 稀疏矩阵。")
        shape = node.attrs.get("shape", ())
    if (not isinstance(shape, (tuple, np.ndarray)) or len(shape) != 2
            or not all(isinstance(n, (int, np.integer)) for n in shape)):
        raise SingleCellError("H5AD 的表达矩阵须为二维细胞 × 基因矩阵。")
    cells, genes = map(int, shape)
    if not 1 <= cells <= MAX_CELLS or not 1 <= genes <= MAX_GENES:
        raise SingleCellError(f"H5AD 支持 1 至 {MAX_CELLS} 个细胞及 1 至 {MAX_GENES} 个基因。")
    if encoding == "dense":
        if cells * genes > MAX_DENSE_ENTRIES:
            raise SingleCellError("稠密矩阵超过读取上限，请保存为 CSR 或 CSC 后重试。")
        return sparse.csr_matrix(_counts(node, (cells, genes)))

    data = _member(node, "data")
    if not isinstance(data, h5py.Dataset) or data.ndim != 1 or data.size > max_sparse_entries:
        raise SingleCellError(f"稀疏计数数组无效或超过 {max_sparse_entries:,} 个存储值。")
    total = data.size
    major, minor = (cells, genes) if encoding == "csr_matrix" else (genes, cells)
    ptr = _index_array(_member(node, "indptr"), (major + 1,), total + 1)
    if ptr[0] != 0 or ptr[-1] != total or np.any(np.diff(ptr) < 0):
        raise SingleCellError("H5AD 的稀疏矩阵指针无效。")
    indices = _index_array(_member(node, "indices"), (total,), minor)
    matrix_type = sparse.csr_matrix if encoding == "csr_matrix" else sparse.csc_matrix
    matrix = matrix_type((_counts(data, (total,)), indices, ptr), shape=(cells, genes)).tocsr()
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    return matrix


def _string_array(node, n):
    import h5py

    ds = _dataset(node, (n,))
    if h5py.check_string_dtype(ds.dtype) is None or ds.dtype.itemsize > 512:
        raise SingleCellError("样本标签和基因符号须为字符串。")
    values = ds.asstr()[...]
    if any(len(value) > 256 for value in values):
        raise SingleCellError("样本标签或基因符号超过允许长度。")
    return values


def _nullable_labels(node, n, *, allow_missing):
    values = _string_array(_member(node, "values"), n)
    mask = _dataset(_member(node, "mask"), (n,))
    if mask.dtype.kind != "b":
        raise SingleCellError("H5AD 的可空字符串列须使用布尔缺失掩码。")
    missing = mask[...]
    if missing.any():
        if not allow_missing:
            raise SingleCellError("H5AD 的样本标签或基因编号存在缺失。")
        values[missing] = ""
    return values


def _labels(node, n, *, allow_missing=False):
    import h5py

    if isinstance(node, h5py.Dataset):
        return _string_array(node, n)
    encoding = node.attrs.get("encoding-type")
    if isinstance(encoding, str) and encoding == "nullable-string-array":
        return _nullable_labels(node, n, allow_missing=allow_missing)
    if not isinstance(encoding, str) or encoding != "categorical":
        raise SingleCellError("H5AD 的注释列支持字符串数组、可空字符串或字符串分类列。")
    categories = _member(node, "categories")
    category_encoding = categories.attrs.get("encoding-type") if isinstance(categories, h5py.Group) else None
    nullable = isinstance(category_encoding, str) and category_encoding == "nullable-string-array"
    array = _member(categories, "values") if nullable else categories
    if not isinstance(array, h5py.Dataset) or array.ndim != 1 or not 0 <= array.size <= n:
        raise SingleCellError("H5AD 的分类注释列无效。")
    codes = _index_array(_member(node, "codes"), (n,), array.size, lower=-1 if allow_missing else 0)
    values = (_nullable_labels(categories, array.size, allow_missing=False) if nullable
              else _string_array(categories, array.size))
    if allow_missing:
        import numpy as np

        labels = np.full(n, "", dtype=object)
        present = codes >= 0
        labels[present] = values[codes[present]]
        return labels
    return values[codes]


def read_h5ad(path, options, *, spatial=False, with_genes=False, population_column=None):
    import h5py
    import numpy as np

    try:
        limit = MAX_SPATIAL_UPLOAD_BYTES if spatial else MAX_UPLOAD_BYTES
        if not 0 < path.stat().st_size <= limit:
            raise SingleCellError(f"H5AD 文件必须非空且不超过 {limit // (1024 * 1024)} MiB。")
        with h5py.File(path, "r") as handle:
            group = _member(handle, "layers") if options["counts_source"] == "layers/counts" else handle
            max_entries = MAX_SPATIAL_SPARSE_ENTRIES if spatial else MAX_SPARSE_ENTRIES
            counts = _matrix(_member(group, options["counts_source"].rsplit("/", 1)[-1]), max_entries)
            cells, genes = counts.shape
            obs = _member(handle, "obs")
            samples = _labels(_member(obs, options["sample_column"]), cells)
            if len(set(samples)) > MAX_SAMPLES or any(not SAMPLE.fullmatch(label) for label in samples):
                raise SingleCellError("请用 1 至 20 个去标识的样本编码，每个编码至多 40 位英文字母、数字、点、横线或下划线。")
            var = _member(handle, "var")
            field = options["gene_symbols"] or var.attrs.get("_index", "_index")
            if not isinstance(field, str) or not COLUMN.fullmatch(field):
                raise SingleCellError("H5AD 的基因符号列或 var 索引无效。")
            symbols = _labels(_member(var, field), genes, allow_missing=bool(options["gene_symbols"]))
            if with_genes or population_column is not None:
                gene_index = var.attrs.get("_index", "_index")
                if not isinstance(gene_index, str) or not COLUMN.fullmatch(gene_index):
                    raise SingleCellError("H5AD 的 var 索引无效。")
                gene_ids = symbols if gene_index == field else _labels(_member(var, gene_index), genes)
                if any(not gene.strip() for gene in gene_ids):
                    raise SingleCellError("H5AD 的基因编号存在缺失。")
            if population_column is not None:
                populations = _labels(_member(obs, population_column), cells, allow_missing=True)
            if spatial:
                dataset = _dataset(_member(_member(handle, "obsm"), "spatial"), (cells, 2))
                if dataset.dtype.kind not in "iuf":
                    raise SingleCellError("obsm/spatial 须为数值型点位 × 2 数组。")
                xy = dataset[...].astype(np.float64)
                if not np.isfinite(xy).all() or np.any(np.abs(xy) > 1e9):
                    raise SingleCellError("空间坐标须为有限数值，绝对值不得超过 10 亿。")
                if len(set(zip(samples, xy[:, 0], xy[:, 1]))) != cells:
                    raise SingleCellError("同一切片有点位共享坐标，请核对样本列和 obsm/spatial。")
    except (OSError, UnicodeError, TypeError, OverflowError, KeyError) as error:
        raise SingleCellError("无法从 H5AD 读取所选计数或注释。请检查 H5AD 文件。") from error
    mt = np.array([label.upper().startswith("MT-") for label in symbols])
    if spatial:
        if population_column is not None:
            return counts, samples, mt, xy, gene_ids, symbols, populations
        if with_genes:
            return counts, samples, mt, xy, gene_ids, symbols
        return counts, samples, mt, xy
    if population_column is not None:
        return counts, samples, mt, gene_ids, symbols, populations
    if with_genes:
        return counts, samples, mt, gene_ids, symbols
    return counts, samples, mt
