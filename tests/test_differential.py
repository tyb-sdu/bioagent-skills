import unittest
import inspect

from scripts.differential import DifferentialError, demo_inputs, fit_model, prepare_plan, read_inputs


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

    def test_production_defaults_enable_power_and_effect_size_stabilization(self):
        defaults = inspect.signature(fit_model).parameters
        self.assertTrue(defaults["independent_filter"].default)

    def _with_design(self, **columns):
        header, *rows = self.groups.decode().splitlines()
        records = ["\t".join([row, *extra]) for row, extra in zip(rows, zip(*columns.values()))]
        return "\n".join(["\t".join([header, *columns]), *records]).encode()

    def test_paired_and_crossed_batch_design_preserve_sample_order_and_direction(self):
        pairs = ["D1", "D2", "D3", "D4"] * 2
        batches = ["B1", "B2", "B1", "B2", "B2", "B1", "B1", "B2"]
        for fields, params in (({"pair_id": pairs}, 5), ({"batch": batches}, 3),
                               ({"batch": batches, "pair_id": pairs}, 6)):
            with self.subTest(fields=tuple(fields)):
                header, *rows = self._with_design(**fields).splitlines()
                shuffled = b"\n".join([header, *reversed(rows)])
                inputs = read_inputs(self.matrix, shuffled, "control", "treatment")
                design = inputs.design
                self.assertEqual(design.summary["rank"], params)
                self.assertEqual(design.summary["residual_df"], 8 - params)
                self.assertEqual(design.columns[-1], "condition[control]")
                self.assertEqual([row[-1] for row in design.values], [1] * 4 + [0] * 4)
                self.assertEqual(design.covariates, fields)

    def test_rejects_missing_pairs_aliased_batches_and_saturated_models(self):
        pairs = ["D1", "D2", "D3", "D4"] * 2
        cross = ["B1", "B1", "B2", "B2", "B1", "B2", "B1", "B2"]
        for fields, error in [
            ({"pair_id": pairs[:-1] + ["D1"]}, "恰好"),
            ({"batch": ["B1"] * 4 + ["B2"] * 4}, "完全混杂"),
            ({"pair_id": pairs, "batch": ["B1", "B1", "B2", "B2"] * 2}, "每对内恒定"),
            ({"pair_id": ["D1", "D2", "D3", "D4", "D1", "D3", "D2", "D4"],
              "batch": ["B1", "B2", "B3", "B4", "B2", "B3", "B4", "B1"]}, "满秩"),
            ({"batch": ["B0", "B1", "B2", "B3", "B0", "B4", "B5", "B6"]}, "没有剩余自由度"),
            ({"pair_id": pairs, "batch": cross[:-1] + [""]}, "完整填写"),
        ]:
            with self.subTest(fields=fields), self.assertRaisesRegex(DifferentialError, error):
                read_inputs(self.matrix, self._with_design(**fields), "treatment", "control")
