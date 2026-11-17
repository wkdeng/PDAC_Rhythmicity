import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


MODULE = Path(__file__).parents[1] / "scripts" / "stage_pdac150_inputs.py"
SPEC = importlib.util.spec_from_file_location("stage", MODULE)
stage = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(stage)


class StagePdac150InputsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.source = self.root / "source"
        self.project = self.root / "project"
        (self.source / "raw").mkdir(parents=True)
        (self.source / "raw/sample.tsv").write_text("x\n")
        (self.project / "config").mkdir(parents=True)
        (self.project / "config/input_requirements.json").write_text(json.dumps({
            "items": [{"name": "raw", "patterns": ["raw/sample.tsv"], "required": True}],
            "upstream_rna_requirements": ["raw/sample.tsv", "raw/missing.tsv"],
            "external_requirements": [],
            "forbidden_destination_prefixes": ["Merged", "AS/TCGA/rhythmic_results", "publication"],
            "allowed_destination_paths": []
        }))

    def tearDown(self):
        self.tmp.cleanup()

    def test_stages_only_whitelisted_raw_input_and_keeps_output_real(self):
        (self.source / "Merged").mkdir(); (self.source / "Merged/baseline.tsv").write_text("derived\n")
        (self.project / "data/publication").mkdir(parents=True)
        self.assertEqual(stage.stage(self.project, self.source, "symlink", False, False), 0)
        self.assertTrue((self.project / "data/raw/sample.tsv").is_symlink())
        self.assertFalse((self.project / "data/Merged/baseline.tsv").exists())
        self.assertFalse((self.project / "data/publication").is_symlink())
        provenance = json.loads((self.project / "data/pdac150_preparation/staged_inputs.json").read_text())
        self.assertEqual(provenance["inputs"][0]["source_path"], "raw/sample.tsv")

    def test_dry_run_does_not_modify_destination(self):
        self.assertEqual(stage.stage(self.project, self.source, "copy", False, True), 0)
        self.assertFalse((self.project / "data/raw/sample.tsv").exists())

    def test_build_plan_is_relative_and_reports_each_upstream_requirement(self):
        plan = stage.build_plan(self.project, self.source)
        self.assertEqual(json.loads(json.dumps(plan))["staged_files"][0]["source_path"], "raw/sample.tsv")
        self.assertNotIn(str(self.source), json.dumps(plan))
        self.assertEqual([x["exists"] for x in plan["upstream_rna_preflight"]], [True, False])

    def test_required_external_input_makes_check_fail_but_not_stage(self):
        requirements = json.loads((self.project / "config/input_requirements.json").read_text())
        requirements["external_requirements"] = [{"name": "CMO", "default_path": "../missing-cmo", "required": True,
                                                     "required_paths": ["inputs/a.tsv"], "note": "external"}]
        (self.project / "config/input_requirements.json").write_text(json.dumps(requirements))
        self.assertEqual(stage.stage(self.project, self.source, "symlink", True, False), 1)
        self.assertEqual(stage.stage(self.project, self.source, "symlink", False, False), 0)


if __name__ == "__main__":
    unittest.main()
