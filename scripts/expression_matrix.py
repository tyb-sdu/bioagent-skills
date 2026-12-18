"""Read bounded gene-by-sample abundance tables and compare paired observations."""

from math import isfinite
import re

if __package__:
    from .table_input import delimited_rows
else:
    from table_input import delimited_rows


MAX_TABLE_BYTES, MAX_MCP_BYTES = 4 * 1024 * 1024, 512 * 1024
MAX_SAMPLES, MAX_GENES, MAX_VALUES = 128, 20_000, 500_000
MIN_PAIRED = 5
GENE_HEADERS = ("gene_id", "gene_symbol", "feature_id", "protein_id")
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}")
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def read_samples(rows, label, *, error):
    first = next(rows, [])
    samples = first[1:]
    if (not first or first[0] not in GENE_HEADERS or not 1 <= len(samples) <= MAX_SAMPLES
            or len(set(samples)) != len(samples) or any(not SAMPLE.fullmatch(name) for name in samples)):
        raise error(f"{label}首列须为基因标识列，随后是 1 至 {MAX_SAMPLES} 个唯一的样本编码。")
    return samples


def _value(raw, label, lineno, zero_is_missing, error):
    token = raw.strip()
    if token.upper() in ("", "NA", "NAN"):
        return float("nan")
    if len(token) <= 48 and NUMBER.fullmatch(token):
        value = float(token)
        if isfinite(value) and abs(value) <= 1e100:
            if value or not any(char in "123456789" for char in token.lower().split("e")[0]):
                return float("nan") if zero_is_missing and value == 0 else value
    raise error(f"{label}第 {lineno} 行含无效丰度。请使用有限数字，缺失值可用空白或 NA。")


def read_matrix(raw, label, *, error, zero_is_missing=False):
    import numpy as np

    rows = delimited_rows(raw, MAX_TABLE_BYTES, error=error)
    samples = read_samples(rows, label, error=error)
    genes, values = {}, []
    limit = min(MAX_GENES, MAX_VALUES // len(samples))
    for lineno, row in enumerate(rows, 2):
        if len(values) >= limit:
            raise error(f"{label}超过 {MAX_GENES:,} 个基因或 {MAX_VALUES:,} 个数值。")
        if len(row) != len(samples) + 1 or not GENE.fullmatch(row[0]) or row[0] in genes:
            raise error(f"{label}第 {lineno} 行列数或基因标识无效。每个基因须有唯一一行。")
        genes[row[0]] = len(values)
        values.append([_value(cell, label, lineno, zero_is_missing, error) for cell in row[1:]])
    if not values:
        raise error(f"{label}没有基因丰度数据。")
    return samples, genes, np.asarray(values)


def paired_spearman(first, second):
    import numpy as np
    from scipy.stats import rankdata

    keep = np.isfinite(first) & np.isfinite(second)
    count = int(keep.sum())
    if count < MIN_PAIRED:
        return count, None, "insufficient_pairs"
    values = np.vstack((first[keep], second[keep]))
    if (np.ptp(values, axis=1) == 0).any():
        return count, None, "constant_input"
    ranks = rankdata(values, method="average", axis=1)
    a, b = ranks - ranks.mean(axis=1, keepdims=True)
    rho = float(np.clip(np.dot(a, b) / np.sqrt(np.dot(a, a) * np.dot(b, b)), -1, 1))
    return count, rho, "correlated"
