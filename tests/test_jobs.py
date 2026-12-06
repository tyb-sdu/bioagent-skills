import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier
from unittest.mock import patch

from scripts import jobs


class JobStoreTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="bioagent-jobs-test-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.store = jobs.JobStore(self.root)

    def test_only_one_concurrent_submit_claims_a_preview(self):
        preview = self.store.create("分析示例轨迹")
        ready = Barrier(2, timeout=5)

        def submit(store):
            try:
                return store.submit(preview["id"])["status"]
            except jobs.JobError:
                return "rejected"

        second = jobs.JobStore(self.root)
        with patch.object(jobs.analysis, "require_analysis_dependencies", side_effect=ready.wait):
            with patch.object(jobs.JobStore, "_launch", autospec=True) as launch:
                with ThreadPoolExecutor(max_workers=2) as pool:
                    results = list(pool.map(submit, (self.store, second)))
                self.assertCountEqual(results, ["queued", "rejected"])
                launch.assert_called_once()
        self.assertEqual(second.get(preview["id"])["status"], "queued")

    def test_completed_results_are_fixed_and_persist_across_instances(self):
        preview = self.store.create("分析示例轨迹")
        with patch.object(jobs.analysis, "require_analysis_dependencies"):
            with patch.object(self.store, "_launch"):
                self.store.submit(preview["id"])

        def analyze(directory, mode, progress):
            self.assertEqual(mode, "demo")
            progress(50, "reviewed test")
            for name in jobs.analysis.OUTPUTS:
                (directory / name).write_text("test artifact", encoding="utf-8")
            return list(jobs.analysis.OUTPUTS)

        with patch.object(jobs.analysis, "run_analysis", side_effect=analyze):
            self.store._run_worker(preview["id"])
        reopened = jobs.JobStore(self.root)
        self.assertEqual(reopened.get(preview["id"])["status"], "completed")
        self.assertEqual(reopened.list()[0]["progress"], 100)
        self.assertEqual(reopened.artifact(preview["id"], "report.html").read_text(), "test artifact")
        for name in ("../jobs.sqlite3", "input.pdb", "worker.log"):
            with self.subTest(name=name), self.assertRaises(jobs.JobError):
                reopened.artifact(preview["id"], name)

    def test_existing_simulation_trajectory_can_be_analyzed_but_new_simulation_is_rejected(self):
        plan = self.store.create("分析我的分子动力学模拟轨迹", topology=b"PDB", trajectory=b"DCD")
        self.assertEqual(plan["plan"]["input_mode"], "pdb-dcd")
        with self.assertRaises(jobs.JobError):
            self.store.create("启动分子动力学模拟，再分析轨迹")

    def test_compute_host_admits_one_active_job(self):
        first = self.store.create("分析示例轨迹")
        second = self.store.create("分析示例轨迹")
        with patch.object(jobs.analysis, "require_analysis_dependencies"), patch.object(self.store, "_launch") as launch:
            self.store.submit(first["id"])
            with self.assertRaisesRegex(jobs.JobError, "已有任务运行"):
                self.store.submit(second["id"])
            launch.assert_called_once()
        self.assertEqual(self.store.get(second["id"])["status"], "pending")

    def test_running_cancel_stops_on_progress_and_hides_partial_outputs(self):
        preview = self.store.create("分析示例轨迹")
        job_id = preview["id"]
        with patch.object(jobs.analysis, "require_analysis_dependencies"):
            with patch.object(self.store, "_launch"):
                self.store.submit(job_id)

        def analyze(directory, mode, progress):
            (directory / "report.html").write_text("partial", encoding="utf-8")
            other = jobs.JobStore(self.root)
            self.assertEqual(other.cancel(job_id)["status"], "cancelling")
            progress(25, "This progress update should interrupt the worker.")
            self.fail("Progress accepted a job with a pending cancellation")

        with patch.object(jobs.analysis, "run_analysis", side_effect=analyze):
            self.store._run_worker(job_id)
        self.assertEqual(self.store.get(job_id)["status"], "cancelled")
        with self.assertRaises(jobs.JobError):
            self.store.artifact(job_id, "report.html")

    def test_stale_worker_status_is_reconciled_after_restart(self):
        preview = self.store.create("分析示例轨迹")
        with patch.object(jobs.analysis, "require_analysis_dependencies"):
            with patch.object(self.store, "_launch"):
                self.store.submit(preview["id"])
        later = time.time() + jobs.STALE_AFTER_SECONDS + 5
        with patch.object(jobs.time, "time", return_value=later):
            store = jobs.JobStore(self.root)
            self.assertEqual(store.get(preview["id"])["status"], "failed")


if __name__ == "__main__":
    unittest.main()
