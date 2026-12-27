import asyncio
from importlib.util import find_spec
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch


@unittest.skipUnless(find_spec("mcp"), "the MCP extra is not installed")
class MCPAdapterTests(unittest.IsolatedAsyncioTestCase):
    async def test_opted_in_connector_submits_only_teaching_input_and_returns_summary(self):
        from mcp import Client
        from scripts import jobs, mcp_server

        with tempfile.TemporaryDirectory() as directory:
            store = jobs.JobStore(Path(directory))
            custom = store.create("分析我的已有轨迹", topology=b"PDB", trajectory=b"DCD")
            async with Client(mcp_server.build_server(store, allow_teaching_submit=True)) as client:
                self.assertIn("submit_teaching_analysis", {tool.name for tool in (await client.list_tools()).tools})
                catalog = (await client.call_tool("list_workflows")).structured_content["workflows"]
                shortlist = (await client.call_tool("list_workflows", {"scope": "primary"})).structured_content
                self.assertEqual(len(shortlist["workflows"]), 3)
                self.assertTrue(all(entry["primary_input_modes"] == [] for entry in shortlist["workflows"]))
                modes = {item["id"]: item["connector_input_modes"] for item in catalog}
                self.assertEqual(modes["hsp90-structure-case"], ["demo"])
                self.assertEqual(modes["protein-ligand-docking-benchmark"], ["demo"])
                self.assertEqual(modes["human-hsp90-ligand-docking"], [])
                denied = await client.call_tool("submit_teaching_analysis", {"job_id": custom["id"]})
                self.assertTrue(denied.is_error)
                self.assertTrue((await client.call_tool("get_job", {"job_id": custom["id"]})).is_error)
                self.assertEqual((await client.call_tool("list_jobs")).structured_content["jobs"], [])
                job = (await client.call_tool("prepare_trajectory_analysis")).structured_content
                args = {"job_id": job["id"]}
                with patch.object(jobs.analysis, "require_analysis_dependencies"), patch.object(store, "_launch") as launch:
                    first = await client.call_tool("submit_teaching_analysis", args)
                    repeated = await client.call_tool("submit_teaching_analysis", args)
                    self.assertEqual(first.structured_content["status"], "queued")
                    self.assertEqual(repeated.structured_content["status"], "queued")
                    launch.assert_called_once_with(job["id"])

                expected = {"mean_rmsd_angstrom": 0.2, "max_rmsd_angstrom": 0.3, "mean_geometric_radius_angstrom": 1.4}

                def analyze(job_dir, mode, progress):
                    self.assertEqual(mode, "demo")
                    for artifact in jobs.analysis.OUTPUTS:
                        (job_dir / artifact).touch()
                    (job_dir / "run.json").write_text(json.dumps({
                        "workflow": "trajectory-geometry", "input_mode": "demo", "compute_host": "5090",
                        "frames": 60, "atoms": 6, "summary": expected,
                    }), encoding="utf-8")
                    return list(jobs.analysis.OUTPUTS)

                with patch.object(jobs.analysis, "run_analysis", side_effect=analyze):
                    store._run_worker(job["id"])
                completed = await client.call_tool("get_job", args)
                self.assertEqual(completed.structured_content["summary"], {"frames": 60, "atoms": 6, "compute_host": "5090", **expected})
                self.assertEqual(store.get(custom["id"])["status"], "pending")

    async def test_stdio_creates_plan_without_launching_analysis(self):
        from mcp import Client, StdioServerParameters

        script = Path(__file__).resolve().parents[1] / "scripts" / "mcp_server.py"
        for mode in ("auto", "legacy"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                connection = StdioServerParameters(
                    command=sys.executable,
                    args=[str(script), "--web-port", "8876"],
                    env={"BIOAGENT_JOBS_DIR": directory},
                )
                await asyncio.wait_for(self._exercise(Client(connection, mode=mode), Path(directory)), timeout=30)

    async def _exercise(self, connection, storage):
        async with connection as client:
            listing = await client.list_tools()
            self.assertEqual({tool.name for tool in listing.tools}, {
                "list_workflows", "prepare_trajectory_analysis", "prepare_hsp90_case", "prepare_docking_benchmark", "prepare_hsp90_ligand_docking", "prepare_expression_qc",
                "prepare_bulk_differential_expression", "prepare_table_plot", "find_transcriptomics_tools", "list_jobs", "get_job",
                "prepare_geo_import_demo", "prepare_gene_annotation_demo", "prepare_geo_reproduction_demo",
                "prepare_singlecell_qc_demo", "prepare_spatial_qc_demo", "prepare_proteomics_qc_demo", "prepare_metabolomics_qc_demo",
                "prepare_methylation_qc_demo", "prepare_splicing_qc_demo", "prepare_scatac_qc_demo", "prepare_pathway_enrichment",
                "prepare_singlecell_clustering", "prepare_singlecell_pseudobulk", "prepare_spatial_expression",
                "prepare_spatial_region_comparison", "prepare_proteomics_differential", "prepare_vcf_overview",
                "prepare_peak_annotation", "prepare_metabolomics_differential", "prepare_microbiome_overview",
                "prepare_multiomics_overview", "prepare_survival_analysis", "prepare_interval_overlap", "prepare_gwas_overview",
                "prepare_cnv_overview", "prepare_coexpression", "prepare_fastq_qc", "prepare_fastq_cleaning", "prepare_read_alignment", "prepare_bam_coverage", "prepare_germline_variants", "prepare_rna_gene_counts", "prepare_rna_count_matrix", "prepare_chipseq_peaks", "prepare_bulk_atac_peaks", "prepare_atac_consensus", "prepare_atac_differential", "prepare_sequencing_batch", "prepare_failed_batch_retry",
            })
            shortlist = (await client.call_tool("list_workflows", {"scope": "primary"})).structured_content
            primary = {entry["id"]: entry["primary_input_modes"] for entry in shortlist["workflows"]}
            self.assertEqual(primary, {"bulk-rnaseq-de": ["bulk-tsv"], "human-singlecell-pseudobulk": ["h5ad"],
                                       "survival-overview": ["follow-up-tables"]})
            workflow = await client.call_tool("list_workflows")
            self.assertEqual(workflow.structured_content["workflows"][0]["id"], "trajectory-geometry")
            self.assertEqual(workflow.structured_content["workflows"][1]["id"], "expression-matrix-qc")
            self.assertEqual(workflow.structured_content["workflows"][2]["id"], "bulk-rnaseq-de")
            self.assertEqual(workflow.structured_content["workflows"][3]["id"], "scientific-table-plot")
            self.assertEqual([item["id"] for item in workflow.structured_content["workflows"][4:]],
                             ["geo-expression-import", "human-gene-annotation", "geo-study-report", "human-singlecell-qc",
                              "human-spatial-qc", "human-proteomics-qc", "metabolomics-peak-qc", "human-methylation-qc",
                              "bulk-splicing-qc", "human-scatac-qc", "human-pathway-enrichment", "human-singlecell-clustering",
                              "human-singlecell-pseudobulk", "human-spatial-expression", "human-spatial-region-comparison",
                              "human-proteomics-differential", "human-vcf-overview", "human-peak-annotation",
                              "metabolomics-peak-differential", "microbiome-community-overview",
                              "transcriptome-proteome-overview", "survival-overview", "genomic-interval-overlap",
                              "human-gwas-overview", "human-cnv-overview", "target-gene-coexpression", "fastq-read-qc", "fastq-read-cleaning",
                              "short-read-alignment", "bam-coverage-qc", "germline-small-variants", "bulk-rnaseq-gene-counts", "bulk-rnaseq-count-matrix", "chipseq-narrow-peaks", "bulk-atac-narrow-peaks", "bulk-atac-consensus", "bulk-atac-differential", "sequencing-manifest-batch", "protein-ligand-docking-benchmark", "hsp90-structure-case", "human-hsp90-ligand-docking"])
            guidance = await client.call_tool("find_transcriptomics_tools", {"software_id": "DESeq2"})
            self.assertFalse(guidance.structured_content["software"][0]["recipe"]["automatic"])
            self.assertTrue((await client.call_tool("find_transcriptomics_tools", {"software_id": "not-a-reviewed-entry"})).is_error)
            result = await client.call_tool("prepare_trajectory_analysis", {"request": "分析这条教学轨迹"})
            job = result.structured_content
            self.assertEqual(job["status"], "pending")
            self.assertEqual(job["method_scope"]["role"], "demo")
            self.assertEqual(job["review_url"], f"http://127.0.0.1:8876/#job={job['id']}")
            self.assertEqual(job["artifacts"], [])
            self.assertFalse((storage / job["id"] / "worker.log").exists())
            status = await client.call_tool("get_job", {"job_id": job["id"]})
            self.assertEqual(status.structured_content, job)
            recent = await client.call_tool("list_jobs")
            self.assertEqual(recent.structured_content["jobs"], [job])
            invalid = await client.call_tool("get_job", {"job_id": "not-an-id"})
            self.assertTrue(invalid.is_error)
            self.assertIn("任务编号无效", invalid.content[0].text)
            actual_table = "gene_id\tscore\nTP53\t2\nMYC\t-1\n"
            prepared = await client.call_tool("prepare_pathway_enrichment", {"analysis": "prerank", "table": actual_table})
            self.assertFalse(prepared.is_error, prepared)
            uploaded = prepared.structured_content
            self.assertEqual(uploaded["status"], "pending")
            self.assertEqual(uploaded["plan"]["input_mode"], "ranked-table")
            self.assertNotIn("TP53", str(uploaded))
            self.assertFalse((storage / uploaded["id"] / "worker.log").exists())
