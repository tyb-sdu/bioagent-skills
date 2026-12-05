"""Exercise real calculations on disposable CI or an explicitly designated compute host."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Event
import time
import traceback

from bioagent_skills.jobs import JobStore


class SmokeJobStore(JobStore):
    """Wait for child handles to close before deleting the disposable job directory."""

    def __init__(self, root):
        super().__init__(root)
        self.worker_exited = {}

    def _launch(self, job_id):
        self.worker_exited[job_id] = Event()
        try:
            super()._launch(job_id)
        except OSError:
            self.worker_exited[job_id].set()
            raise

    def _watch_process(self, job_id, process):
        try:
            super()._watch_process(job_id, process)
        finally:
            self.worker_exited[job_id].set()


def run_and_inspect(store, plan, *, expected_frames, expected_atoms):
    assert plan["status"] == "pending", plan
    record = store.submit(plan["id"])
    deadline = time.monotonic() + 90
    while record["status"] in {"queued", "running"} and time.monotonic() < deadline:
        time.sleep(0.2)
        record = store.get(plan["id"])
    if record["status"] != "completed":
        log = store.root / plan["id"] / "worker.log"
        if log.exists():
            with log.open(encoding="utf-8", errors="replace") as stream:
                details = stream.read(1800)
            raise AssertionError(f"Worker did not complete ({record['status']}): {record['message']}\n{details}")
    assert store.worker_exited[plan["id"]].wait(15), "Background worker did not exit"
    assert record["status"] == "completed", record
    assert record["progress"] == 100, record
    assert set(record["artifacts"]) == {"report.html", "plot.png", "metrics.csv", "run.json"}, record
    with store.artifact(plan["id"], "metrics.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == expected_frames, rows
    assert abs(float(rows[0]["rmsd_angstrom"])) < 1e-6, rows[0]
    assert store.artifact(plan["id"], "plot.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert "轨迹几何分析报告" in store.artifact(plan["id"], "report.html").read_text(encoding="utf-8")
    metadata = json.loads(store.artifact(plan["id"], "run.json").read_text(encoding="utf-8"))
    assert metadata["frames"] == expected_frames and metadata["atoms"] == expected_atoms, metadata
    return rows, metadata


def check_demo(store):
    rows, _ = run_and_inspect(store, store.create("分析这条教学轨迹"), expected_frames=60, expected_atoms=6)
    assert 0.05 < max(float(row["rmsd_angstrom"]) for row in rows) < 1.0
    assert float(rows[-1]["rmsd_angstrom"]) < 1e-6


def check_pdb_dcd(store, root):
    import MDAnalysis as mda
    import numpy as np

    topology = root / "test.pdb"
    trajectory = root / "test.dcd"
    topology.write_text(
        "ATOM      1  C1  UNK A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  C2  UNK A   1       1.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C3  UNK A   1       0.000   1.000   0.000  1.00  0.00           C\n"
        "END\n", encoding="ascii",
    )
    universe = mda.Universe(str(topology))
    with universe.trajectory:
        coordinates = universe.atoms.positions.copy()
        universe.dimensions = np.array([15., 15., 15., 90., 90., 90.])
        with mda.Writer(str(trajectory), n_atoms=3) as writer:
            writer.write(universe.atoms)
            universe.atoms.positions = coordinates + [3, 2, 1]
            writer.write(universe.atoms)
            universe.atoms.positions = coordinates * 2
            writer.write(universe.atoms)
    pdb, dcd = topology.read_bytes(), trajectory.read_bytes()
    plan = store.create("分析这条已有轨迹", topology=pdb, trajectory=dcd)
    rows, metadata = run_and_inspect(store, plan, expected_frames=3, expected_atoms=3)
    assert abs(float(rows[1]["rmsd_angstrom"])) < 1e-6, rows[1]
    assert abs(float(rows[2]["rmsd_angstrom"]) - 2 / 3) < 1e-6, rows[2]
    assert abs(float(rows[2]["geometric_radius_angstrom"]) - 4 / 3) < 1e-6, rows[2]
    assert metadata["input_sha256"] == {"pdb": hashlib.sha256(pdb).hexdigest(), "dcd": hashlib.sha256(dcd).hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compute-host", required=True, action="store_true")
    parser.parse_args()
    with TemporaryDirectory(prefix="bioagent-trajectory-check-") as directory:
        root = Path(directory)
        store = SmokeJobStore(root / "jobs")
        check_demo(store)
        check_pdb_dcd(store, root)
    print("Trajectory jobs passed: demo and synthetic PDB/DCD, with verified reports and data.")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        if os.environ.get("GITHUB_ACTIONS") == "true":
            diagnostic = traceback.format_exc().strip()[-2600:]
            diagnostic = diagnostic.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
            print(f"::error title=Trajectory smoke test::{diagnostic}", flush=True)
        raise
