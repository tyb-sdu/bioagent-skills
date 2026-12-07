import csv
import gzip
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import geo_import, geo_study, study_enrichment
from scripts.public_source import SourceError


class GeoStudyTests(unittest.TestCase):
    def setUp(self):
        self.samples = [f"GSM{i}" for i in range(1, 7)]
        self.source = {"accession": "GSE123", "features": 21, "rna_seq": True,
                       "samples": [{"id": name} for name in self.samples]}
        self.selection = {"mode": "raw-counts", "reference": self.samples[:3], "comparison": self.samples[3:],
                          "independent": True}

    def test_requires_known_disjoint_samples_and_independent_count_design(self):
        for data in ({**self.selection, "comparison": self.samples[2:5]},
                     {**self.selection, "reference": ["GSM999", "GSM1", "GSM2"]},
                     {**self.selection, "independent": False}):
            with self.assertRaises(SourceError):
                geo_study.prepare_plan("Study", parent_id="demo", source=self.source, selection=data)
        plan = geo_study.prepare_plan("Study", parent_id="demo", source=self.source, selection=self.selection)
        self.assertEqual(plan["study"]["reference"], self.samples[:3])
        self.assertEqual(plan["study"]["comparison"], self.samples[3:])

    def test_empty_human_series_matrix_is_usable_as_opt_in_preview(self):
        matrix = (geo_import.DEMO.replace(b'!Sample_title', b'!Series_type\t"Expression profiling by high throughput sequencing"\n!Sample_title')
                  .split(b'"probe_01"', maxsplit=1)[0] + b'!series_matrix_table_end\n')
        with TemporaryDirectory() as name:
            root = Path(name)
            result = geo_import.import_matrix(BytesIO(matrix), root, "GSE999999999", "", lambda *_: None,
                                              allow_metadata_only=True)
            self.assertTrue(result["rna_seq"])
            self.assertEqual(result["features"], 0)
            with self.assertRaises(SourceError):
                geo_import.import_matrix(BytesIO(matrix), root, "GSE999999999", "", lambda *_: None)

    def test_count_selection_preserves_sample_order_and_accounts_for_mappings(self):
        samples = self.samples[::-1]
        mapping = {str(i): (f"ENSG{i:011d}", f"G{i}", f"HGNC:{i}") for i in range(1, 22)}
        payload = ["\t".join(["GeneID", *samples])]
        payload.extend("\t".join([str(i), "100", "80", "20", "14", "13", "12"]) for i in range(1, 21))
        payload += ["21\t0\t1\t2\t3\t4\t5", "22\t15\t16\t20\t25\t30\t35"]
        table = gzip.compress(("\n".join(payload) + "\n").encode())
        with TemporaryDirectory() as name:
            file = Path(name) / "selected.tsv"
            keep, metrics = geo_study._prepare_counts(table, mapping, geo_study._selection(self.selection), file)
            self.assertEqual(len(keep), 20)
            self.assertEqual(metrics, {"raw_features": 22, "excluded_without_unique_mapping": 1, "excluded_low_count": 1})
            with file.open(encoding="utf-8", newline="") as stream:
                data = csv.reader(stream, delimiter="\t")
                self.assertEqual(next(data), ["feature_id", *samples])
                self.assertEqual(next(data), ["ENSG00000000001", "100", "80", "20", "14", "13", "12"])

    def test_enrichment_skips_empty_foregrounds_and_preserves_stats_on_reference_error(self):
        with TemporaryDirectory() as name:
            root = Path(name)
            statistics = root / "statistics.csv"
            statistics.write_text("entrez_id,status\n1,not_significant\n2,unavailable\n", encoding="utf-8")
            with patch.object(study_enrichment, "download", side_effect=AssertionError("Unexpected fetch")):
                record, files = study_enrichment.create_enrichment(root)
            self.assertEqual((record["status"], record["n_with_valid_differential_results"], files),
                             ("no_differential_genes", 1, []))

            source = "entrez_id,status\n1,up\n2,not_significant\n"
            statistics.write_text(source, encoding="utf-8")
            with patch.object(study_enrichment, "download", return_value=b"unexpected reference"):
                record, files = study_enrichment.create_enrichment(root)
            self.assertEqual((record["status"], files), ("reference_unavailable", []))
            self.assertIn("校验值", record["message"])
            self.assertEqual(statistics.read_text(encoding="utf-8"), source)
