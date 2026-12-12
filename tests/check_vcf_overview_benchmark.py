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
        expected, positions = [], []
        with VariantFile(str(path)) as source:
            samples = list(source.header.samples)
            for record in source:
                positions.append(record.pos)
                if "*" in record.alts:
                    continue
                genotypes = [record.samples[sample].get("GT") for sample in samples]
                expected.append((record.pos, record.ref, ",".join(record.alts), genotypes))
        assert len(samples) == 3 and len(positions) == 23 and len(expected) == 19
        assert positions[0] == 26 and positions[-1] == 66

        store = SmokeJobStore(directory / "jobs")
        job = store.create("Overview of the public 1000 Genomes chrM VCF subset", workflow_id=WORKFLOW_ID, vcf=raw)
        wait_for_completed(store, store.submit(job["id"]))
        archive_path = store.artifact(job["id"], "vcf-overview.zip")
        with ZipFile(archive_path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            assert record["source_sha256"] == sha256(raw).hexdigest()
            assert record["summary"]["records"] == len(positions)
            assert record["summary"]["variants"] == record["summary"]["selected"] == len(expected)
            assert record["summary"]["non_sequence_records"] == len(positions) - len(expected)
            assert record["chromosomes"] == {"MT": {"variants": len(expected), "selected": len(expected)}}
            assert sum(values["variants"] for values in record["variant_types"].values()) == len(expected)
            rows = list(csv.DictReader(archive.read("filtered-variants.tsv").decode().splitlines(), delimiter="\t"))
            assert [(int(row["position_1based"]), row["ref"], row["alt"]) for row in rows] == [row[:3] for row in expected]
            sample_rows = list(csv.DictReader(archive.read("variant-samples.csv").decode().splitlines()))
            assert [row["sample_id"] for row in sample_rows] == samples
            for i, row in enumerate(sample_rows):
                calls = [genotypes[i] for *_, genotypes in expected if genotypes[i] is not None]
                missing = sum(None in call for call in calls)
                assert int(row["gt_records"]) == len(calls)
                assert int(row["missing_genotypes"]) == missing
                assert int(row["called_genotypes"]) == len(calls) - missing
        output.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(archive_path, output / archive_path.name)

    provenance = {"source": SOURCE, "collection": COLLECTION, "sha256": sha256(raw).hexdigest(),
                  "input_records": len(positions), "sequence_records_checked": len(expected), "samples_checked": len(samples),
                  "reference_parser": f"pysam {version('pysam')}"}
    (output / "source.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(provenance, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "vcf-overview-benchmark")
