"""Method scope and independent count-model checks, with no scientific dependencies."""
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import differential, jobs, methods


class MethodSelectionTests(unittest.TestCase):
    def test_registered_methods_are_explicit_and_evidence_is_linked(self):
        self.assertEqual(set(jobs.WORKFLOWS), set(methods.METHODS))
        self.assertEqual(set(methods.PRIMARY), {k for k, m in methods.METHODS.items() if m.role == "primary"})
        for key, info in methods.METHODS.items():
            self.assertIn(info.role, methods.ROLES)
            self.assertTrue(info.unit and info.boundary)
            if key in methods.PRIMARY:
                evidence = methods.PRIMARY[key]
                self.assertTrue(evidence["source"].startswith("https://doi.org/"))
                self.assertTrue(evidence["validation"] and evidence["checks"])
                for filename in evidence["checks"]:
                    self.assertTrue(Path(__file__).with_name(filename).is_file())
                entry = jobs.WORKFLOWS[key].describe_workflows()[0]
                self.assertTrue(set(evidence["modes"]) <= set(entry["input_modes"]))
                self.assertNotIn("demo", evidence["modes"])
        with patch.dict(jobs.WORKFLOWS, {"unreviewed": object()}):
            with self.assertRaises(jobs.JobError):
                jobs.workflow_for("unreviewed")

    def test_neither_demo_nor_same_data_cluster_is_primary(self):
        for key in methods.METHODS:
            self.assertEqual(methods.guidance(key, "demo")["role"], "demo")
        for mode in ("cluster-job", "future-input"):
            info = methods.guidance("human-singlecell-pseudobulk", mode)
            self.assertEqual(info["role"], "exploratory")

    def test_recomputed_bh_requires_all_available_tests(self):
        correct = [{"pvalue": p, "padj": q} for p, q in
                   ((.10, .10), (.02, .03), (.02, .03), (None, None))]
        self.assertEqual(differential._verify_bh(correct), 3)
        for p, q in ((None, 1.), (.02, None), (.10, .09), (float("nan"), .1), (-.5, .5), (.1, 1.1)):
            with self.assertRaises(differential.DifferentialError):
                differential._verify_bh([*correct[1:], {"pvalue": p, "padj": q}])
