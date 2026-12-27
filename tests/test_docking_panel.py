"""Non-computing checks for the public panel boundary, cancellation and MCP summary."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import Mock, patch

from scripts import docking_benchmark as panel, mcp_server


def mock_record():
    rows = []
    # The first pose of case 1 misses despite passing geometry. Its second pose qualifies.
    # Case 2 meets the distance threshold but fails geometry for both poses.
    for i, case in enumerate(panel.CASES):
        rows.append({"case_id": case.case_id, "pdb": case.pdb, "ligand": case.ligand, "poses": 2,
                     "best_pose_rank": 2 if i == 0 else 1, "valid_pose_count": 0 if i == 1 else 2,
                     "top_rmsd_angstrom": 3.1 if i == 0 else 2., "best_rmsd_angstrom": 2.,
                     "top1_valid": i != 1, "top1_success": i >= 2, "best_pose_success": i != 1,
                     "debug": "private paths must stay out of the summary"})
    return {"workflow": panel.WORKFLOW_ID, "input_mode": "demo", "compute_host": "runner",
            "cases": rows, "summary": panel.summarize(rows)}


class DockingPanelTests(unittest.TestCase):
    def summary(self, record):
        with tempfile.TemporaryDirectory() as temp:
            store = Mock()
            path = Path(temp) / "run.json"
            store.artifact.return_value = path
            path.write_text(json.dumps(record), encoding="utf-8")
            return mcp_server.read_job_summary(store, "0" * 32, panel.WORKFLOW_ID, "demo")

    def test_threshold_ties_geometry_flags_and_shortlist(self):
        result = self.summary(mock_record())
        self.assertEqual(result["cases"], 4)
        self.assertEqual(len(result["case_results"]), 4)
        self.assertEqual(result["top1_success"], 2)
        self.assertEqual(result["best_pose_success"], 3)
        self.assertEqual(result["top1_within_2a"], 3)
        self.assertEqual(result["best_within_2a"], 4)
        self.assertNotIn("debug", str(result))

    def test_no_partial_or_inconsistent_summary(self):
        record = mock_record()
        for change in ({"case_id": "unregistered"}, {"top_rmsd_angstrom": float("nan")},
                       {"best_rmsd_angstrom": 4.2}, {"valid_pose_count": -1},
                       {"best_pose_rank": 3}, {"top1_success": True}, {"poses": True}):
            with self.subTest(change=change):
                bad = deepcopy(record)
                bad["cases"][0].update(change)
                self.assertIsNone(self.summary(bad))
        bad = deepcopy(record)
        bad["summary"]["best_pose_success"] = 4
        self.assertIsNone(self.summary(bad))
        record["cases"].pop()
        record["summary"] = panel.summarize(record["cases"])
        self.assertIsNone(self.summary(record))

    def test_cancel_during_native_search_reaps_the_case_worker(self):
        with tempfile.TemporaryDirectory() as temp, patch.object(panel.subprocess, "Popen") as start:
            child = start.return_value.__enter__.return_value
            child.wait.side_effect = [subprocess.TimeoutExpired("worker", 5), -9]
            child.poll.return_value = None
            update = Mock(side_effect=[None, InterruptedError("cancelled")])
            with self.assertRaises(InterruptedError):
                panel._execute(Path(temp) / "case", 0, update)
            child.kill.assert_called_once_with()
            self.assertEqual(child.wait.call_count, 2)
            self.assertEqual(update.call_count, 2)
