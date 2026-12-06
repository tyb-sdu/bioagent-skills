import unittest

from scripts import expression


class InputTests(unittest.TestCase):
    def test_reads_utf8_bom_and_crlf(self):
        header = b"\xef\xbb\xbffeature_id\tSample_1\tSample_2\r\n"
        labels, values = expression.read_counts(header + b"Gene.1\t0\t8\r\nGene.2\t3\t2\r\n")
        self.assertEqual(labels, ["Sample_1", "Sample_2"])
        self.assertEqual(values, [[0, 8], [3, 2]])

    def test_rejects_non_counts_or_ambiguous_identifiers(self):
        header = b"feature_id\tA\tB\n"
        for matrix in (
            header + b"X\t1.2\t2\nY\t0\t1\n",
            header + b"X\t-1\t2\nY\t0\t1\n",
            header + b"X\t1\t\nY\t0\t1\n",
            header + b"X\t1\t1\nX\t0\t1\n",
            b"feature_id\tA\t=1+1\nX\t1\t1\nY\t0\t1\n",
            b"feature_id\tA\tA\nX\t1\t1\nY\t0\t1\n",
        ):
            with self.subTest(matrix=matrix), self.assertRaises(expression.ExpressionError):
                expression.read_counts(matrix)

    def test_explicit_data_source_and_task(self):
        with self.assertRaises(expression.ExpressionError):
            expression.prepare_plan("帮我质控我的表达计数矩阵")
        with self.assertRaises(expression.ExpressionError):
            expression.prepare_plan("质控计数矩阵并做差异表达分析")
        self.assertEqual(expression.prepare_plan("QC my sample count matrix", custom=True)["input_mode"], "counts-tsv")
