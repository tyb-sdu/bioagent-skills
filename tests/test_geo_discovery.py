import json
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

from scripts import geo_discovery


OPTIONS = {"topic": "exercise", "assay": "rna-seq", "min_samples": 6, "max_samples": 32}


class GeoDiscoveryTests(unittest.TestCase):
    def test_only_verified_series_in_range_are_offered(self):
        search = {"esearchresult": {"count": "7", "idlist": ["11", "12", "13", "14", "not-a-uid"]}}
        hits = {"result": {
            "11": {"accession": "GSE321", "taxon": "Homo sapiens", "n_samples": 12, "gpl": "97,GPL98",
                   "title": "Human exercise", "gdstype": "Expression profiling by high throughput sequencing",
                   "pubmedids": ["38830107", "38830107", "invalid"]},
            "12": {"accession": "GSE322", "taxon": "Mus musculus", "n_samples": 9},
            "13": {"accession": "GSE323", "taxon": "Homo sapiens", "n_samples": 33},
            "14": {"accession": "GSM100", "taxon": "Homo sapiens", "n_samples": 8},
        }}
        with patch.object(geo_discovery, "download", side_effect=[json.dumps(search).encode(), json.dumps(hits).encode()]) as download:
            result = geo_discovery.search_studies(OPTIONS)
        self.assertEqual(result["ncbi_matches"], 7)
        self.assertEqual(result["checked"], 4)
        self.assertEqual([row["accession"] for row in result["studies"]], ["GSE321"])
        self.assertEqual(result["studies"][0]["platforms"], ["GPL97", "GPL98"])
        self.assertEqual(result["studies"][0]["pubmed_ids"], ["38830107"])
        query = parse_qs(urlsplit(download.call_args_list[0].args[0]).query)
        self.assertIn('"Homo sapiens"[Organism]', query["term"][0])
        self.assertIn('6:32[Number of Samples]', query["term"][0])
        self.assertEqual(parse_qs(urlsplit(download.call_args_list[1].args[0]).query)["id"], ["11,12,13,14"])

    def test_invalid_requests_do_not_contact_upstream(self):
        with patch.object(geo_discovery, "download") as download:
            for invalid in ({**OPTIONS, "topic": "GSE999[Accession] OR *"}, {**OPTIONS, "min_samples": True},
                            {**OPTIONS, "assay": ["array"]}, {**OPTIONS, "min_samples": 36}):
                with self.subTest(invalid=invalid), self.assertRaises(geo_discovery.QueryError):
                    geo_discovery.search_studies(invalid)
            download.assert_not_called()
