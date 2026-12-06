import csv
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import gene_annotation, geo_import
from scripts.public_source import SourceError


class GeoImportTests(unittest.TestCase):
    def test_download_url_is_derived_only_from_validated_identifiers(self):
        with self.assertRaises(SourceError):
            geo_import.prepare_plan("Import", options={"accession": "GSE2034/../../unknown"})
        plan = geo_import.prepare_plan("Import", options={"accession": "gse2034", "platform": "GPL96"})
        self.assertEqual(plan["geo"]["url"], "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2034/matrix/GSE2034-GPL96_series_matrix.txt.gz")

    def test_mixed_species_rejected_before_matrix_is_written(self):
        content = geo_import.DEMO.replace(b"Homo sapiens", b"Mus musculus", 1)
        with TemporaryDirectory() as target:
            directory = Path(target)
            with self.assertRaisesRegex(SourceError, "Homo sapiens"):
                geo_import.import_matrix(BytesIO(content), directory, "GSE999999999", "", lambda *_: None)
            self.assertFalse((directory / "expression.tsv").exists())

    def test_matrix_values_and_sample_order_are_preserved(self):
        with TemporaryDirectory() as target:
            directory = Path(target)
            geo_import.run_analysis(directory, "demo", lambda *_: None, source=None)
            report = (directory / "expression.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(report[0], "feature_id\tGSM999999991\tGSM999999992\tGSM999999993")
            self.assertEqual(report[2], "probe_02\t-1.25\tNA\t0.3")
            groups = (directory / "groups.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(groups[1:], [f"GSM99999999{suffix}\t" for suffix in (1, 2, 3)])


class AnnotationTests(unittest.TestCase):
    def test_csv_matches_versioned_ids_and_keeps_all_hits_by_input_row(self):
        with TemporaryDirectory() as target, patch.object(gene_annotation, "download", return_value=gene_annotation.DEMO_REFERENCE):
            directory = Path(target)
            inputs = b"feature_id,padj\nENSG00000000002.4,0.1\nENSG00000000003,NA\nENSG00000000002.4,0.1\n"
            (directory / gene_annotation.INPUT_NAME).write_bytes(inputs)
            gene_annotation.run_analysis(directory, "table", lambda *_: None, file_format="csv")
            with (directory / "annotations.tsv").open(encoding="utf-8", newline="") as table:
                rows = list(csv.DictReader(table, delimiter="\t"))
            self.assertEqual([row["input_row"] for row in rows], ["1", "1", "2", "3", "3"])
            self.assertEqual([row["gene_symbol"] for row in rows], ["DEMOB", "DEMOC", "", "DEMOB", "DEMOC"])
            self.assertEqual(rows[0]["feature_id"], "ENSG00000000002.4")
            self.assertEqual(rows[2]["status"], "unmatched")
