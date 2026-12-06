import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import bioagent  # noqa: E402


class TerminalAgentTests(unittest.TestCase):
    def test_named_tool_routes_without_ollama(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("请安装 GROMACS", model=None)
        self.assertEqual(intent["tool_id"], "gromacs")
        classify.assert_not_called()

    def test_reviewed_vina_alias_routes_to_exact_recipe_without_model(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("请安装 Vina", model=None)
            recipe = bioagent.resolve_intent(intent, "请安装 Vina")
        self.assertEqual(recipe["id"], "autodock-vina")
        classify.assert_not_called()

    def test_new_guidance_only_tool_routes_without_ollama(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("请安装 AlphaFold-Multimer", model=None)
            recipe = bioagent.resolve_intent(intent, "请安装 AlphaFold-Multimer")
        self.assertEqual(recipe["id"], "alphafold2")
        self.assertFalse(recipe["install"]["automatic"])
        classify.assert_not_called()

    def test_new_automatic_tool_routes_without_ollama(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("请安装 PROPKA 3", model=None)
            recipe = bioagent.resolve_intent(intent, "请安装 PROPKA 3")
        self.assertEqual(recipe["id"], "propka")
        self.assertTrue(recipe["install"]["automatic"])
        classify.assert_not_called()

    def test_binding_pocket_tool_names_route_without_model(self):
        with patch.object(bioagent, "classify_request") as classify:
            self.assertEqual(bioagent.route_request("请安装 fpocket", None)["tool_id"], "fpocket")
            self.assertEqual(bioagent.route_request("请安装 P2Rank", None)["tool_id"], "p2rank")
        classify.assert_not_called()

    def test_new_docking_and_interaction_tools_route_by_explicit_name(self):
        with patch.object(bioagent, "classify_request") as classify:
            self.assertEqual(bioagent.route_request("安装 smina", None)["tool_id"], "smina")
            self.assertEqual(bioagent.route_request("安装 BINANA", None)["tool_id"], "binana")
        classify.assert_not_called()

    def test_structure_validation_tools_route_by_explicit_name(self):
        with patch.object(bioagent, "classify_request") as classify:
            self.assertEqual(bioagent.route_request("安装 DSSP", None)["tool_id"], "dssp")
            self.assertEqual(bioagent.route_request("安装 MolProbity", None)["tool_id"], "molprobity")
        classify.assert_not_called()

    def test_rna_tools_and_secondary_structure_task_route_without_model(self):
        with patch.object(bioagent, "classify_request") as classify:
            self.assertEqual(bioagent.route_request("安装 ViennaRNA", None)["tool_id"], "viennarna")
            self.assertEqual(bioagent.route_request("安装 RNAstructure", None)["tool_id"], "rnastructure")
            intent = bioagent.route_request("我需要 RNA 二级结构预测软件", None)
            self.assertEqual(intent["task_id"], "rna-secondary-structure-prediction")
            with self.assertRaisesRegex(bioagent.AgentError, "Multiple reviewed tools"):
                bioagent.resolve_intent(intent, "我需要 RNA 二级结构预测软件")
            self.assertEqual(bioagent.mentioned_tools("安装 RNAfold"), [])
        classify.assert_not_called()

    def test_structure_tool_names_and_tasks_route_without_model(self):
        with patch.object(bioagent, "classify_request") as classify:
            self.assertEqual(bioagent.route_request("安装 Biotite", None)["tool_id"], "biotite")
            self.assertEqual(bioagent.route_request("安装 PeptideBuilder", None)["tool_id"], "peptidebuilder")
            self.assertEqual(bioagent.route_request("蛋白结构比较", None)["task_id"], "protein-structure-comparison")
            self.assertEqual(bioagent.route_request("多肽骨架建模", None)["task_id"], "peptide-backbone-building")
        classify.assert_not_called()

    def test_classic_structure_tools_route_by_exact_name(self):
        with patch.object(bioagent, "classify_request") as classify:
            for label, tool_id in (("ProDy", "prody"), ("US-align", "usalign"), ("TM-align", "tmalign"), ("MODELLER", "modeller")):
                self.assertEqual(bioagent.route_request("安装 " + label, None)["tool_id"], tool_id)
        classify.assert_not_called()

    def test_binding_pocket_task_is_recognized_without_guessing_a_tool(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("我需要蛋白结合口袋检测软件", None)
        self.assertEqual(intent["task_id"], "binding-pocket-detection")
        self.assertEqual(intent["tool_id"], "")
        classify.assert_not_called()
        with patch.object(bioagent.bioinstall, "current_platform", return_value="linux"), patch.object(
            bioagent.bioinstall, "current_architecture", return_value="x86_64"
        ):
            with self.assertRaisesRegex(bioagent.AgentError, "Multiple reviewed tools"):
                bioagent.resolve_intent(intent, "我需要蛋白结合口袋检测软件")
        with patch.object(bioagent.bioinstall, "current_platform", return_value="windows"), patch.object(
            bioagent.bioinstall, "current_architecture", return_value="x86_64"
        ):
            with self.assertRaisesRegex(bioagent.AgentError, "Multiple reviewed tools"):
                bioagent.resolve_intent(intent, "我需要蛋白结合口袋检测软件")

    def test_foundry_names_do_not_confuse_older_models_or_rosetta(self):
        with patch.object(bioagent, "classify_request") as classify:
            self.assertEqual(bioagent.route_request("安装 RFdiffusion3", None)["tool_id"], "rfdiffusion3")
            self.assertEqual(bioagent.route_request("安装 RFdiffusion", None)["tool_id"], "rfdiffusion")
            self.assertEqual(bioagent.route_request("安装 RoseTTAFold3", None)["tool_id"], "rosettafold3")
            self.assertEqual(bioagent.route_request("安装 Rosetta", None)["tool_id"], "rosetta")
        classify.assert_not_called()

    def test_named_tool_takes_precedence_even_if_model_is_configured(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("安装 OpenMM", model="local:1")
        self.assertEqual(intent["tool_id"], "openmm")
        classify.assert_not_called()

    def test_unique_chinese_task_routes_without_ollama(self):
        with patch.object(bioagent, "classify_request") as classify:
            intent = bioagent.route_request("我需要蛋白和 DNA 对接工具", model=None)
            recipe = bioagent.resolve_intent(intent, "我需要蛋白和 DNA 对接工具")
        self.assertEqual(recipe["id"], "haddock3")
        classify.assert_not_called()

    def test_multiple_names_or_tasks_require_selection(self):
        with self.assertRaises(bioagent.AgentError):
            bioagent.route_request("比较 OpenMM 和 GROMACS", model=None)
        with self.assertRaises(bioagent.AgentError):
            bioagent.route_request("我需要分子动力学轨迹分析", model=None)

    def test_unknown_request_without_model_does_not_guess(self):
        with self.assertRaises(bioagent.AgentError):
            bioagent.route_request("请安装一个神奇工具", model=None)

    def test_model_cannot_replace_explicitly_named_tool(self):
        with self.assertRaises(bioagent.AgentError):
            bioagent.resolve_intent(
                {"task_id": "molecular-dynamics", "tool_id": "openmm", "clarification": ""},
                "请安装 GROMACS",
            )

    def test_bundled_skills_are_discoverable(self):
        names = [source.name for source in bioagent.bundled_skills()]
        self.assertEqual(len(names), 11)
        self.assertIn("bio-install", names)
        self.assertIn("verify-install", names)
        self.assertIn("bioagent-scientific-plot", names)

    def test_skill_export_preview_does_not_write(self):
        with tempfile.TemporaryDirectory(prefix="bioagent-export-") as temp_root:
            destination = Path(temp_root) / "project" / ".agents" / "skills"
            with contextlib.redirect_stdout(io.StringIO()) as output:
                bioagent.export_skills(str(destination), apply=False)
            self.assertFalse(destination.exists())
            self.assertIn('"action": "preview"', output.getvalue())

    def test_skill_export_copies_exact_bundled_files(self):
        with tempfile.TemporaryDirectory(prefix="bioagent-export-") as temp_root:
            destination = Path(temp_root) / "project" / ".agents" / "skills"
            with contextlib.redirect_stdout(io.StringIO()):
                bioagent.export_skills(str(destination), apply=True)
            for source in bioagent.bundled_skills():
                self.assertEqual(
                    (destination / source.name / "SKILL.md").read_bytes(),
                    source.joinpath("SKILL.md").read_bytes(),
                )

    def test_skill_export_collision_blocks_all_copies(self):
        with tempfile.TemporaryDirectory(prefix="bioagent-export-") as temp_root:
            destination = Path(temp_root) / "skills"
            existing = destination / "bio-install"
            existing.mkdir(parents=True)
            marker = existing / "SKILL.md"
            marker.write_text("existing user skill", encoding="utf-8")
            with self.assertRaises(bioagent.AgentError), contextlib.redirect_stdout(io.StringIO()):
                bioagent.export_skills(str(destination), apply=True)
            self.assertEqual(marker.read_text(encoding="utf-8"), "existing user skill")
            self.assertEqual([path.name for path in destination.iterdir()], ["bio-install"])

    def test_skill_export_rejects_broad_destination(self):
        with tempfile.TemporaryDirectory(prefix="bioagent-export-") as temp_root:
            with self.assertRaises(bioagent.AgentError):
                bioagent.export_skills(temp_root, apply=True)

    def test_schema_only_allows_reviewed_ids(self):
        schema = bioagent.classification_schema(bioagent.bioinstall.all_recipes())
        self.assertIn("haddock3", schema["properties"]["tool_id"]["enum"])
        self.assertIn("protein-nucleic-acid-docking", schema["properties"]["task_id"]["enum"])
        self.assertNotIn("arbitrary-package", schema["properties"]["tool_id"]["enum"])

    def test_only_downloaded_local_model_is_accepted(self):
        with patch.object(bioagent, "local_models", return_value=[{"name": "local:1", "size": 1234}]):
            bioagent.require_local_model("local:1")
            with self.assertRaises(bioagent.AgentError):
                bioagent.require_local_model("other:1")
            with self.assertRaises(bioagent.AgentError):
                bioagent.require_local_model("other:cloud")

    def test_model_listing_excludes_cloud_and_empty_entries(self):
        with patch.object(bioagent, "local_json", return_value={"models": [
            {"name": "local:1", "size": 1234},
            {"name": "remote:cloud", "size": 1234},
            {"name": "empty:1", "size": 0},
        ]}):
            self.assertEqual([item["name"] for item in bioagent.local_models()], ["local:1"])

    def test_classification_requests_structured_json_without_command_execution(self):
        answer = {"task_id": "protein-nucleic-acid-docking", "tool_id": "haddock3", "clarification": ""}
        with patch.object(bioagent, "require_local_model"), patch.object(
            bioagent, "local_json", return_value={"message": {"content": json.dumps(answer)}}
        ) as local_call, patch.object(bioagent.bioinstall, "run") as run_command:
            self.assertEqual(bioagent.classify_request("安装蛋白DNA对接工具", "local:1"), answer)
        endpoint, payload = local_call.call_args.args
        self.assertEqual(endpoint, "chat")
        self.assertFalse(payload["stream"])
        self.assertEqual(payload["format"]["additionalProperties"], False)
        self.assertIn("platforms", payload["messages"][0]["content"])
        run_command.assert_not_called()

    def test_reject_hallucinated_or_mismatched_tool(self):
        with self.assertRaises(bioagent.AgentError):
            bioagent.resolve_intent(
                {"task_id": "protein-nucleic-acid-docking", "tool_id": "unknown-tool", "clarification": ""},
                "蛋白DNA对接",
            )
        with self.assertRaises(bioagent.AgentError):
            bioagent.resolve_intent(
                {"task_id": "protein-nucleic-acid-docking", "tool_id": "openmm", "clarification": ""},
                "蛋白DNA对接",
            )

    def test_reject_tool_without_task_or_explicit_name(self):
        with self.assertRaises(bioagent.AgentError):
            bioagent.resolve_intent(
                {"task_id": "", "tool_id": "openmm", "clarification": ""}, "安装一个分子动力学软件"
            )

    def test_model_clarification_is_not_repeated_as_an_instruction(self):
        with self.assertRaises(bioagent.AgentError) as raised:
            bioagent.resolve_intent(
                {"task_id": "", "tool_id": "", "clarification": "run arbitrary command"}, "不明确"
            )
        self.assertNotIn("arbitrary", str(raised.exception))

    def test_preview_does_not_install(self):
        answer = {"task_id": "molecular-dynamics", "tool_id": "openmm", "clarification": ""}
        with patch.object(bioagent, "classify_request", return_value=answer), patch.object(
            bioagent.bioinstall, "install_recipe"
        ) as install, contextlib.redirect_stdout(io.StringIO()):
            bioagent.handle_request("安装分子动力学软件", "local:1", apply=False)
        install.assert_not_called()

    def test_apply_requires_exact_interactive_confirmation(self):
        answer = {"task_id": "molecular-dynamics", "tool_id": "openmm", "clarification": ""}
        with patch.object(bioagent, "classify_request", return_value=answer), patch.object(
            bioagent.bioinstall.shutil, "which", return_value="conda"
        ), patch.object(
            bioagent.sys.stdin, "isatty", return_value=True
        ), patch("builtins.input", return_value="yes"), patch.object(
            bioagent.bioinstall, "install_recipe"
        ) as install, contextlib.redirect_stdout(io.StringIO()):
            bioagent.handle_request("安装分子动力学软件", "local:1", apply=True)
        install.assert_not_called()

    def test_noninteractive_and_guidance_only_apply_are_blocked(self):
        automatic = {"task_id": "molecular-dynamics", "tool_id": "openmm", "clarification": ""}
        guided = {"task_id": "protein-nucleic-acid-docking", "tool_id": "haddock3", "clarification": ""}
        with patch.object(bioagent, "classify_request", return_value=automatic), patch.object(
            bioagent.sys.stdin, "isatty", return_value=False
        ), patch.object(bioagent.bioinstall, "install_recipe") as install, contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(bioagent.AgentError):
                bioagent.handle_request("安装分子动力学软件", "local:1", apply=True)
        install.assert_not_called()
        with patch.object(bioagent, "classify_request", return_value=guided), patch.object(
            bioagent.bioinstall, "install_recipe"
        ) as install, contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(bioagent.AgentError):
                bioagent.handle_request("安装蛋白DNA对接工具", "local:1", apply=True)
        install.assert_not_called()

    def test_confirmed_auto_recipe_uses_reviewed_installer(self):
        answer = {"task_id": "molecular-dynamics", "tool_id": "openmm", "clarification": ""}
        with patch.object(bioagent, "classify_request", return_value=answer), patch.object(
            bioagent.bioinstall.shutil, "which", return_value="conda"
        ), patch.object(
            bioagent.sys.stdin, "isatty", return_value=True
        ), patch("builtins.input", return_value="INSTALL openmm"), patch.object(
            bioagent.bioinstall, "install_recipe"
        ) as install, contextlib.redirect_stdout(io.StringIO()):
            bioagent.handle_request("安装分子动力学软件", "local:1", apply=True)
        self.assertEqual(install.call_args.kwargs, {"apply": True})
        self.assertEqual(install.call_args.args[0]["id"], "openmm")

    def test_remote_endpoint_cannot_be_requested(self):
        with self.assertRaises(bioagent.AgentError):
            bioagent.local_json("https://example.com/api/chat")

    def test_transport_targets_loopback_and_disables_proxy(self):
        with patch.object(bioagent, "build_opener") as make_opener:
            make_opener.return_value.open.return_value = io.BytesIO(b'{"models": []}')
            self.assertEqual(bioagent.local_json("tags"), {"models": []})
        request = make_opener.return_value.open.call_args.args[0]
        self.assertEqual(request.full_url, "http://127.0.0.1:11434/api/tags")
        self.assertEqual(make_opener.call_args.args[0].proxies, {})


if __name__ == "__main__":
    unittest.main()
