"""Compare the two archived Vina rank-1 poses against 3MXF in a shared crystal frame."""

import csv
from math import isclose
import os
from pathlib import Path

from audit_panel_alignment import require_matplotlib_panel_alignment
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
import numpy as np
import pymupdf
from rdkit import Chem
from rdkit.Chem import rdMolAlign

from scripts.figure_export import BLUE, INK, ORANGE, PAPER_WIDTH, _typefaces


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/docking-validation/jq1"
GREY = "#768497"


def read_poses(path, reference, writer):
    poses = list(Chem.SDMolSupplier(str(path)))
    assert len(poses) == 9
    scores = [p.GetDoubleProp("VinaScore_kcal_mol") for p in poses]
    assert scores == sorted(scores)
    for rank, pose in enumerate(poses, 1):
        assert pose.GetProp("_Name") == f"3MXF_JQ1_{rank}"
        assert Chem.MolToSmiles(pose) == Chem.MolToSmiles(reference)
        rmsd = rdMolAlign.CalcRMS(pose, reference)
        assert isclose(rmsd, pose.GetDoubleProp("CrystalHeavyAtomRMSD_A"), abs_tol=.0002)
        writer.writerow([path.stem, rank, scores[rank-1], rmsd])
    return poses[0]


def render(out):
    from matplotlib import rcParams

    ref = Chem.MolFromMolFile(str(ROOT / "scripts/docking_data/crystal-jq1.sdf"))
    assert ref.GetNumHeavyAtoms() == 31
    with (out / "jq1-source.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["start", "vina_rank", "score_kcal_mol", "rmsd_angstrom"])
        poses = [read_poses(DATA / name, ref, writer) for name in ("ccd.sdf", "relaxed.sdf")]
    with (DATA / "comparison.csv").open(encoding="utf-8", newline="") as f:
        paired = next(row for row in csv.DictReader(f) if row["case_id"] == "3MXF_JQ1")
    for pose, key in zip(poses, ("prior", "current"), strict=True):
        assert isclose(rdMolAlign.CalcRMS(pose, ref), float(paired[key + "_top_rmsd_angstrom"]), abs_tol=.0002)

    # One orthographic camera determined only by the crystal ligand. No pose
    # is translated or rotated independently. Distances are always measured in 3D.
    coords = ref.GetConformer().GetPositions()
    origin = coords.mean(axis=0)
    _, _, axes = np.linalg.svd(coords - origin, full_matrices=False)
    camera = axes[:2].T
    for column in camera.T:
        if column[np.argmax(abs(column))] < 0:
            column *= -1
    points = [(mol.GetConformer().GetPositions() - origin) @ camera for mol in [ref, *poses]]
    low, high = np.min(points, axis=(0, 1)), np.max(points, axis=(0, 1))
    x, y = (low + high) / 2
    extent = max((high[0] - low[0]) / 2 + .9, (high[1] - low[1]) / 2 + 1.1)
    regular, strong = _typefaces()
    rcParams.update({"pdf.fonttype": 42, "svg.fonttype": "none", "font.family": regular,
                     "font.size": 7.5, "text.color": INK, "svg.hashsalt": "bioagent-jq1"})
    fig = Figure(figsize=(PAPER_WIDTH, 3.72), facecolor="white")
    FigureCanvasAgg(fig)
    left, right = fig.subplots(1, 2)
    fig.subplots_adjust(left=.03, right=.97, bottom=.14, top=.86, wspace=.09)
    for i, (ax, pose, header, color) in enumerate(zip(
            (left, right), poses, ("CCD ideal start", "ETKDGv3 + MMFF94s start"), (ORANGE, BLUE), strict=True)):
        ax.set(xlim=(x-extent, x+extent), ylim=(y-extent, y+extent), aspect="equal")
        ax.set_axis_off()
        ax.text(.0, 1.097, "ab"[i], fontfamily=strong, fontsize=10, transform=ax.transAxes)
        ax.text(.075, 1.097, header, fontfamily=strong, fontsize=9, transform=ax.transAxes)
        error = rdMolAlign.CalcRMS(pose, ref)
        ax.text(.075, 1.02, f"Rank 1 RMSD   {error:.3f} Å", fontfamily=strong,
                color=color, fontsize=8.5, transform=ax.transAxes)
        for mol, xy, tint, width, size, fill, z in (
                (ref, points[0], GREY, 2.3, 22, "white", 2),
                (pose, points[i+1], color, 1.65, 12, color, 4)):
            bonds = [[xy[b.GetBeginAtomIdx()], xy[b.GetEndAtomIdx()]] for b in mol.GetBonds()]
            ax.add_collection(LineCollection(bonds, colors=tint, linewidths=width, zorder=z))
            ax.scatter(*xy.T, s=size, edgecolor=tint, facecolor=fill, lw=1, zorder=z+1)
        x0, y0 = x-extent+.17, y-extent+.1
        ax.plot([x0, x0+2], [y0, y0], lw=1.1, color=INK, solid_capstyle="butt")
        ax.text(x0+1, y0+.27, "2 Å", ha="center", va="bottom", fontsize=7)
    handles = [Line2D([], [], marker="o", ms=4, lw=1.5, mfc=face, color=c, label=label)
               for c, face, label in ((GREY, "white", "Crystal JQ1 (3MXF)"),
                                      (ORANGE, ORANGE, "Original prediction"),
                                      (BLUE, BLUE, "Revised prediction"))]
    fig.legend(handles=handles, loc="lower center", ncols=3, frameon=False,
               bbox_to_anchor=(.5, .014), columnspacing=2.4, fontsize=7.5)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, axes=[left, right], panel_ids=["a", "b"],
                                       json_out=out / "alignment.json", strict=True)
    fig.savefig(out / "jq1.pdf", metadata={"CreationDate": None})
    fig.savefig(out / "jq1.svg", metadata={"Date": None})
    fig.savefig(out / "jq1.png", dpi=450)
    with pymupdf.open(out / "jq1.pdf") as pdf:
        assert abs(pdf[0].rect.width * 25.4 / 72 - 183) < .1
        pdf[0].get_pixmap(dpi=160).save(out / "jq1-preview.png")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run with the docking preparation review on GitHub Actions.")
    directory = Path(os.environ["RUNNER_TEMP"]) / "jq1-artwork"
    directory.mkdir()
    render(directory)
