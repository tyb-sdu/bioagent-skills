"""Compare the public 1000 Genomes mitochondrial slice with HTSlib on CI."""

import csv
from hashlib import sha256
from importlib.metadata import version
import json
import os
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile

from pysam import VariantFile

from bioagent_skills.public_source import download
from bioagent_skills.vcf_overview import WORKFLOW_ID

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


REVISION = "250c88b3c9e110c04a6b132cbc956c9cd8799464"
SOURCE = f"https://raw.githubusercontent.com/sgkit-dev/bio2zarr/{REVISION}/tests/data/vcf/1kg_2020_chrM.vcf.gz"
COLLECTION = "https://www.internationalgenome.org/announcements/3202-samples-at-high-coverage-from-NYGC/"


def main(output):
    raw = download(SOURCE, 128 * 1024)
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        path = directory / "1kg_chrM.vcf.gz"
        path.write_bytes(raw)
        with VariantFile(path) as source:
            sample, = source.header.samples
            expected = [(record.pos, record.ref, ",".join(record.alts), record.samples[sample].get("GT"))
                        for record in source]
        assert len(expected) == 23 and expected[0][0] == 26 and expected[-1][0] == 66

        store = SmokeJobStore(directory / "jobs")
        job = store.create("Overview of the public 1000 Genomes chrM VCF subset", workflow_id=WORKFLOW_ID, vcf=raw)
        wait_for_completed(store, store.submit(job["id"]))
        archive_path = store.artifact(job["id"], "vcf-overview.zip")
        with ZipFile(archive_path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            assert record["source_sha256"] == sha256(raw).hexdigest()
            assert record["summary"]["records"] == record["summary"]["variants"] == record["summary"]["selected"] == 23
            assert record["chromosomes"] == {"MT": {"variants": 23, "selected": 23}}
            assert sum(values["variants"] for values in record["variant_types"].values()) == len(expected)
            rows = list(csv.DictReader(archive.read("filtered-variants.tsv").decode().splitlines(), delimiter="\t"))
            assert [(int(row["position_1based"]), row["ref"], row["alt"]) for row in rows] == [row[:3] for row in expected]
            sample_row, = csv.DictReader(archive.read("variant-samples.csv").decode().splitlines())
            calls = [genotype for _, _, _, genotype in expected if genotype is not None]
            missing = sum(None in call for call in calls)
            assert int(sample_row["gt_records"]) == len(calls)
            assert int(sample_row["missing_genotypes"]) == missing
            assert int(sample_row["called_genotypes"]) == len(calls) - missing
        output.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(archive_path, output / archive_path.name)

    provenance = {"source": SOURCE, "collection": COLLECTION, "sha256": sha256(raw).hexdigest(),
                  "records_checked": len(expected), "gt_records_checked": len(calls), "missing_genotypes": missing,
                  "reference_parser": f"pysam {version('pysam')}"}
    (output / "source.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(provenance, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "vcf-overview-benchmark")
