import unittest

from scripts.differential import DifferentialError, demo_inputs, prepare_plan, read_inputs


class DifferentialInputTests(unittest.TestCase):
    def setUp(self):
        self.matrix, self.groups = demo_inputs(human_ids=True)

    def test_reorders_metadata_and_preserves_requested_direction(self):
        header, *records = self.groups.splitlines()
        shuffled = b"\n".join([header, *reversed(records)])
        inputs = read_inputs(self.matrix, shuffled, "control", "treatment")
        self.assertEqual(inputs.groups, ["control"] * 4 + ["treatment"] * 4)
        self.assertEqual(inputs.contrast, {"comparison": "control", "reference": "treatment", "n_comparison": 4, "n_reference": 4})

    def test_rejects_invalid_or_unsupported_sample_designs(self):
        for groups in (
            self.groups.replace(b"S1\t", b"Other\t"),
            self.groups.replace(b"S1\t", b"S2\t"),
            self.groups.replace(b"S1\tcontrol", b"S1\ttreatment").replace(b"S2\tcontrol", b"S2\ttreatment"),
            b"\xef\xbb\xbf",
        ):
            with self.subTest(groups=groups), self.assertRaises(DifferentialError):
                read_inputs(self.matrix, groups, "treatment", "control")
        with self.assertRaises(DifferentialError):
            read_inputs(self.matrix, self.groups, "control", "control")

    def test_demo_wont_replace_custom_inputs_and_checks_human_id_format(self):
        with self.assertRaises(DifferentialError):
            prepare_plan("分析我的 RNA-seq 差异表达")
        with self.assertRaises(DifferentialError):
            prepare_plan("进行差异表达", files=demo_inputs(), comparison="treatment", reference="control")
