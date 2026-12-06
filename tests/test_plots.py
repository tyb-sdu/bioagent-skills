import unittest

from scripts import plots


class TablePlotTests(unittest.TestCase):
    def test_csv_preserves_quoted_headers_and_reports_explicit_missing_rows(self):
        table = '\ufeffTime,"Signal, raw",Group\r\n1,5,A\r\n2,NA,A\r\n3,8,B\r\n'.encode("utf-8")
        options = {"format": "csv", "x": "Time", "y": "Signal, raw", "group": "Group"}
        with self.assertRaisesRegex(plots.PlotError, "缺失"):
            plots.prepare_plan("Plot CSV", table=table, options=options)

        plan = plots.prepare_plan("Plot CSV", table=table, options={**options, "missing": "skip"})
        data = plots.read_table(table, plan["plot"])
        self.assertEqual(data.groups, {"A": [(1.0, 5.0)], "B": [(3.0, 8.0)]})
        self.assertEqual((data.plotted, data.skipped), (2, 1))

    def test_line_rejects_missing_policy_or_duplicate_positions_in_one_series(self):
        table = b"Time,Signal\n1,5\n1,8\n"
        options = {"format": "csv", "chart": "line", "x": "Time", "y": "Signal"}
        with self.assertRaisesRegex(plots.PlotError, "完整观测"):
            plots.prepare_plan("Plot line", table=table, options={**options, "missing": "skip"})
        with self.assertRaisesRegex(plots.PlotError, "X 值须唯一"):
            plots.prepare_plan("Plot line", table=table, options=options)

    def test_unreviewed_options_and_nonfinite_data_are_rejected(self):
        with self.assertRaisesRegex(plots.PlotError, "未知参数"):
            plots.prepare_plan("Plot demo", options={"chart": "line", "title": "Private sample"})
        with self.assertRaisesRegex(plots.PlotError, "有限数"):
            plots.prepare_plan("Plot values", table=b"Value\n1\ninf\n", options={
                "format": "csv", "chart": "histogram", "x": "Value", "missing": "skip",
            })
