"""Complete-case limma primary model or independent-sample TREAT sensitivity analysis."""
import csv
from pathlib import Path
import shutil
import subprocess
import tempfile

if __package__:
    from .expression import ExpressionError
    from .figure_export import BLUE, ORANGE, save_figure
    from . import proteomics, intensity_statistics
else:
    from expression import ExpressionError
    from figure_export import BLUE, ORANGE, save_figure
    import proteomics
    import intensity_statistics

MIN_ROWS = 100
FILES = ("protein-treat.csv", "protein-treat.png", "protein-treat.svg")
ALPHA = intensity_statistics.ALPHA


def validate(enabled, contrast, demo, *, primary=False):
    if type(enabled) is not bool or type(primary) is not bool:
        raise ExpressionError("请明确选择蛋白组分析方法。")
    if primary and (demo or enabled):
        raise ExpressionError("limma 主分析仅用于上传数据，不能与 TREAT 补充复核同时选择。")
    if enabled and (demo or contrast["model"] != "welch" or contrast["min_abs_log2fc"] <= 0):
        raise ExpressionError("limma TREAT 仅用于上传的两组独立样本，须预先指定大于零的 log₂ 变化阈值。")


def fit(matrix, nref, margin, *, paired=False, primary=False):
    """Return p, q and version information. Reference samples occupy the first nref columns."""
    import numpy as np
    from scipy.stats import false_discovery_control

    if len(matrix) < MIN_ROWS:
        raise ExpressionError(f"可检验且无缺失的蛋白少于 {MIN_ROWS} 个，无法执行本工具的 limma 分析。")
    executable = shutil.which("Rscript")
    if executable is None:
        raise ExpressionError("计算主机缺少 Rscript。请安装 R、limma 与 statmod 后重试。")
    try:
        with tempfile.TemporaryDirectory() as folder:
            src, dst = Path(folder)/"values.tsv", Path(folder)/"fit.csv"
            np.savetxt(src, matrix, delimiter="\t", fmt="%.17g")
            result = subprocess.run([executable, "--vanilla", str(Path(__file__).with_suffix(".R")),
                                     str(src), str(dst), str(nref), str(float(margin)),
                                     "paired" if paired else "independent"],
                                    capture_output=True, text=True, encoding="utf-8", errors="replace",
                                    timeout=120, check=True)
            versions = dict(zip(("R", "limma", "statmod"), result.stdout.strip().split("\t"), strict=True))
            with dst.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
        if [int(r["row_id"]) for r in rows] != list(range(1, len(matrix)+1)):
            raise ValueError("row order")
        effect, p, q = (np.asarray([float(r[k]) for r in rows]) for k in ("effect", "p", "q"))
        difference = matrix[:, nref:].mean(axis=1) - matrix[:, :nref].mean(axis=1)
        if (not np.allclose(difference, effect, rtol=1e-10, atol=1e-10)
                or not all(np.all((v >= 0) & (v <= 1)) for v in (p, q))
                or not np.allclose(q, false_discovery_control(p), rtol=1e-10, atol=1e-14)):
            raise ValueError("contrast or BH mismatch")
        if primary:
            low, high = (np.asarray([float(r[k]) for r in rows]) for k in ("low", "high"))
            if (not np.all(np.isfinite([low, high])) or not np.all((low <= effect) & (effect <= high))
                    or not np.allclose((low + high)/2, difference, rtol=1e-10, atol=1e-10)):
                raise ValueError("invalid moderated intervals")
            return p, q, versions, low, high
    except subprocess.TimeoutExpired as error:
        raise ExpressionError("limma 超过 120 秒，当前任务未完成。") from error
    except (OSError, subprocess.SubprocessError, ValueError, KeyError, TypeError, csv.Error) as error:
        raise ExpressionError("limma 拟合或结果校验失败。请核对输入及计算主机的 limma、statmod 安装。") from error
    return p, q, versions


def primary_fit(rows, values, comparison, reference, margin, paired):
    """Both column groups are in identical pair_id order for paired data."""
    indices = [i for i, row in enumerate(rows) if row["status"] == "tested"]
    p, _, versions, low, high = fit(values[indices][:, reference + comparison], len(reference), margin,
                                    paired=paired, primary=True)
    for i, raw, lo, hi in zip(indices, p, low, high, strict=True):
        rows[i].update(p_value=float(raw), ci95_lower=float(lo), ci95_upper=float(hi))
    return versions


def complete_fit(rows, values, comparison, reference, margin):
    """Keep row identity, including when the Welch and TREAT test families differ."""
    import numpy as np

    indices = [i for i, row in enumerate(rows) if row["status"] == "tested" and np.isfinite(values[i]).all()]
    eligible = [rows[i] for i in indices]
    p, q, versions = fit(values[indices][:, reference+comparison], len(reference), margin)
    return eligible, p, q, versions


def export(directory, eligible, p, q, versions, adjusted, margin):
    import numpy as np
    from scipy.stats import false_discovery_control
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    welch = false_discovery_control([r["p_value"] for r in eligible])
    primary = np.asarray([r["p_holm"] for r in eligible])
    effect = np.array([r["log2_fold_change"] for r in eligible])
    first, second = welch <= ALPHA, q <= ALPHA
    calls = np.select([first & second, first, second], ["both", "welch_only", "treat_only"], default="neither")
    proteomics._csv(directory / FILES[0],
                    ("protein_id", "log2_fold_change", "min_abs_log2fc", "welch_p", "welch_bh_complete",
                     "treat_p", "treat_bh_complete", "comparison", "welch_holm_joint", "treat_holm_joint"),
                    ((r["protein_id"], effect[i], margin, r["p_value"], welch[i], p[i], q[i], calls[i],
                      primary[i], adjusted[i])
                     for i, r in enumerate(eligible)))
    figure = Figure(figsize=(7.2, 3.55), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(1, 2, sharex=True, sharey=True)
    for ax, scores, strict, label in zip(axes, (welch, q), (primary, adjusted), ("Welch", "limma TREAT")):
        selected = scores <= ALPHA
        passed = strict <= ALPHA
        for mask, color in ((~selected, "#a3b4c1"), (selected & (effect < 0), BLUE), (selected & (effect > 0), ORANGE)):
            ax.scatter(effect[mask], -np.log10(np.maximum(1e-300, scores[mask])), color=color, s=9,
                       alpha=.85 if color != "#a3b4c1" else .55, linewidths=0, rasterized=len(q) > 3000)
        ax.scatter(effect[passed], -np.log10(np.maximum(1e-300, scores[passed])), s=30,
                   facecolors="none", edgecolors="#132943", linewidths=.65, zorder=4)
        ax.axhline(-np.log10(ALPHA), ls="--", lw=.8, color="#506271")
        for boundary in (-margin, margin):
            ax.axvline(boundary, ls=":", lw=.8, color="#506271")
        ax.set(title=f"{label} · {selected.sum():,} BH / {passed.sum():,} Holm", xlabel="log₂ fold change")
    axes[0].set_ylabel("−log₁₀ BH-adjusted P")
    save_figure(figure, directory / FILES[1], directory / FILES[2])
    return {"tested": len(eligible), "both": int((first & second).sum()),
            "welch_only": int((first & ~second).sum()), "treat_only": int((second & ~first).sum()),
            "trend": True, "robust": True, "min_abs_log2fc": margin, "versions": versions,
            "family": "complete, Welch-testable proteins", "primary_changed": False}
