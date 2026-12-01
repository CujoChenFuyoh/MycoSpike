"""Unit tests for installation/dispatch. No external analyses or real PBS jobs."""
import contextlib
import io
import json
import os
from pathlib import Path
import shlex
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from mycospike_cli import cli


class CLITests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mycospike-cli-test-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.out = io.StringIO()
        self.addCleanup(self.out.close)

    def call(self, *args):
        with contextlib.redirect_stdout(self.out), contextlib.redirect_stderr(self.out):
            return cli.main(list(map(str, args)))

    def test_core_allowlist_is_complete_and_excludes_private_data(self):
        source = cli.core_root()
        names = cli.core_names()
        self.assertEqual(len(names), len(set(names)))
        self.assertNotIn("mycospike_config.sh", names)
        self.assertIn("scripts/mycospike_run_local.sh", names)
        for p in (source / "scripts").glob("mycospike_*"):
            if p.suffix in (".sh", ".pbs", ".py", ".R", ".ps1") and p.name != "mycospike_config.sh":
                self.assertIn(p.relative_to(source).as_posix(), names)
        self.assertIn("runbook.sh", names)
        self.assertIn("RUNBOOK_FIGURES_README.txt", names)
        self.assertEqual((source / "VERSION").read_text().strip(), cli.__version__)

    def test_export_preserves_original_core_bytes(self):
        # Root sources (including R and extensionless metadata) stay portable
        # even when checked out with Windows Git's core.autocrlf=true.
        for name in cli.core_names():
            self.assertNotIn(b"\r\n", (cli.core_root() / name).read_bytes(), name)
        target = self.root / "export"
        self.assertEqual(self.call("export", target), 0)
        expected = cli.inventory(cli.core_root())
        self.assertEqual(cli.inventory(target), expected)
        self.assertEqual(json.loads((target / "mycospike_core_manifest.json").read_text())["sha256"], expected)
        self.assertFalse((target / "mycospike_config.sh").exists())

    def test_export_never_merges_existing_directory(self):
        target = self.root / "export"
        target.mkdir()
        marker = target / "keep.txt"
        marker.write_text("keep")
        self.assertEqual(self.call("export", target), 1)
        self.assertEqual(marker.read_text(), "keep")
        self.assertEqual(len(list(target.iterdir())), 1)

    def test_init_keeps_input_plan_results_and_config(self):
        wd = self.root / "existing project"
        p = wd / "input/mycospike/mycospike_permutation_plan.tsv"
        p.parent.mkdir(parents=True)
        p.write_text("original plan\n")
        with patch.object(cli, "detected_settings", return_value={"MYCOSPIKE_CONDA_ENV": "fungamr_meta"}):
            self.assertEqual(self.call("init", "--workdir", wd), 0)
            config = wd / "mycospike_config.sh"
            before = config.read_bytes()
            self.assertEqual(self.call("init", "--workdir", wd), 1)
        self.assertEqual(config.read_bytes(), before)
        self.assertEqual(p.read_text(), "original plan\n")
        self.assertFalse((wd / "temp").exists())
        self.assertFalse((wd / "result").exists())
        self.assertTrue((wd / ".mycospike" / ("core-" + cli.__version__) / "scripts/mycospike_run_local.sh").is_file())

    def test_init_can_bind_existing_original_checkout(self):
        wd = self.root / "work"
        with patch.object(cli, "detected_settings", return_value={}):
            self.assertEqual(self.call("init", "--workdir", wd, "--pipeline-dir", cli.core_root()), 0)
        self.assertFalse((wd / ".mycospike").exists())
        text = (wd / "mycospike_config.sh").read_text()
        self.assertIn("PIPELINE_DIR=" + shlex.quote(str(cli.core_root())), text)

    def test_init_quotes_spaces_and_shell_metacharacters(self):
        wd = self.root / "a b's;$literal"
        with patch.object(cli, "detected_settings", return_value={}):
            self.assertEqual(self.call("init", "--workdir", wd, "--pipeline-dir", cli.core_root()), 0)
        line = next(s for s in (wd / "mycospike_config.sh").read_text().splitlines() if s.startswith("WD="))
        self.assertEqual(shlex.split(line), ["WD=" + str(wd.resolve())])

    def test_default_tool_paths_use_runtime_environment(self):
        args = cli.parser().parse_args(["init", "--workdir", str(self.root)])
        with patch.dict(os.environ, {}, clear=True), patch.object(cli.shutil, "which", return_value=None):
            settings = cli.detected_settings(args)
        self.assertEqual(settings["CONDA_SH"], "")
        self.assertEqual(settings["JAVA_BIN"], "")
        self.assertEqual(settings["RANDOMREADSMG_SH"], "")
        self.assertEqual(settings["RANDOMREADS_SH"], "")

    def test_explicit_tool_paths_are_retained(self):
        args = cli.parser().parse_args(["init", "--workdir", str(self.root), "--conda-sh", str(self.root / "conda.sh"),
                                        "--randomreadsmg", str(self.root / "bbmap/randomreadsmg.sh"),
                                        "--randomreads", str(self.root / "bbmap/randomreads.sh"),
                                        "--java-bin", str(self.root / "java/bin/java")])
        settings = cli.detected_settings(args)
        self.assertEqual(settings["BBMAP_DIR"], str((self.root / "bbmap").resolve()))
        self.assertEqual(settings["RANDOMREADS_SH"], str((self.root / "bbmap/randomreads.sh").resolve()))
        self.assertEqual(settings["JAVA_HOME"], str((self.root / "java").resolve()))

    def test_run_dispatches_original_runner_without_qsub(self):
        config = self.root / "site config.sh"
        config.write_text("# test\n")
        with patch.object(cli.sys, "platform", "linux"), patch.object(cli.shutil, "which", return_value="/bin/bash"), \
             patch.object(cli.os, "execvpe") as run:
            self.assertEqual(self.call("step2", "451-480", "-t", "1", "-m", "8", "--jobs", "1", "--dry-run", "--config", config), 0)
        name, argv, env = run.call_args.args
        self.assertEqual(name, "bash")
        self.assertEqual(argv[4:], [str(config.resolve()), "scripts/mycospike_run_local.sh", "step2", "451-480", "--threads", "1", "--memory", "8", "--jobs", "1", "--dry-run"])
        self.assertEqual(env["MYCOSPIKE_CONFIG"], str(config.resolve()))
        self.assertNotIn("qsub", argv)
        self.assertNotIn("--force", argv)

    def test_force_is_never_implicit(self):
        args = cli.parser().parse_args(["run", "step3", "1"])
        self.assertFalse(args.force)
        self.assertTrue(cli.parser().parse_args(["run", "step3", "1", "--force"]).force)

    def test_init_preserves_pbs_java_exports_by_default(self):
        wd = self.root / "project"
        with patch.object(cli, "detected_settings", return_value={"JAVA_BIN": "", "JAVA_HOME": ""}):
            self.assertEqual(self.call("init", "--workdir", wd), 0)
        text = (wd / "mycospike_config.sh").read_text()
        self.assertIn('JAVA_BIN="${JAVA_BIN:-}"', text)
        self.assertIn('JAVA_HOME="${JAVA_HOME:-}"', text)

    def test_step4_and_step5_are_available(self):
        for step in ("step4", "step5", "step45"):
            self.assertEqual(cli.parser().parse_args(["run", step, "1"]).step, step)

    def test_config_priority_is_explicit_then_env_then_workdir(self):
        first, second = self.root / "first.sh", self.root / "second.sh"
        first.write_text("first")
        second.write_text("second")
        args = cli.parser().parse_args(["run", "step3", "1", "--config", str(first)])
        with patch.dict(os.environ, {"MYCOSPIKE_CONFIG": str(second)}):
            self.assertEqual(cli.config_path(args), first.resolve())
            args.config = None
            self.assertEqual(cli.config_path(args), second.resolve())
        args.workdir = self.root
        (self.root / "mycospike_config.sh").write_text("local")
        with patch.dict(os.environ, {}, clear=True):
            self.assertEqual(cli.config_path(args), self.root / "mycospike_config.sh")

    def test_invalid_selection_fails_before_launch(self):
        config = self.root / "config.sh"
        config.write_text("# test")
        with patch.object(cli.sys, "platform", "linux"), patch.object(cli.shutil, "which", return_value="bash"), \
             patch.object(cli.os, "execvpe") as execute:
            self.assertEqual(self.call("run", "step3", "1,2", "--config", config), 1)
            self.assertEqual(self.call("run", "step3", "1", "--jobs", "0", "--config", config), 1)
            self.assertEqual(self.call("run", "step3", "1", "--threads", "0", "--config", config), 1)
            self.assertEqual(self.call("run", "step3", "1", "--memory", "0", "--config", config), 1)
            self.assertEqual(self.call("run", "step5", "1", "--memory", "8", "--config", config), 1)
        execute.assert_not_called()

    def test_script_arguments_and_failure_status_are_preserved(self):
        with patch.object(cli.subprocess, "call", return_value=7) as call:
            self.assertEqual(self.call("script", "mycospike_make_plan.py", "--", "--manifest", "a b.tsv"), 7)
        self.assertEqual(call.call_args.args[0][-2:], ["--manifest", "a b.tsv"])

    def test_script_cannot_escape_allowlist(self):
        with patch.object(cli.subprocess, "call") as call:
            self.assertEqual(self.call("script", "../../foreign.py"), 1)
        call.assert_not_called()

    def test_named_utilities_forward_arguments_and_exit_code(self):
        for alias, file in (("--makeplan", "mycospike_make_plan.py"),
                            ("collect", "mycospike_collect_figure_data.sh")):
            with patch.object(cli.subprocess, "call", return_value=7) as call:
                self.assertEqual(self.call(alias, "--example", "a b.tsv"), 7)
            _, path, *arguments = call.call_args.args[0]
            self.assertEqual(Path(path), cli.core_root() / "scripts" / file)
            self.assertEqual(arguments, ["--example", "a b.tsv"])

    def test_core_lookup_reports_broken_installation(self):
        with patch.object(cli, "core_names", return_value=["NOT_A_REAL_CORE_FILE"]):
            with self.assertRaises(ValueError):
                cli.core_root()

    def test_doctor_dispatches_original_preflight(self):
        config = self.root / "site.sh"
        config.write_text("# test")
        with patch.object(cli.sys, "platform", "linux"), patch.object(cli.shutil, "which", return_value="bash"), \
             patch.object(cli.os, "execvpe") as execute:
            self.assertEqual(self.call("doctor", "--config", config), 0)
        self.assertEqual(execute.call_args.args[1][-1], "scripts/mycospike_preflight.sh")


if __name__ == "__main__":
    unittest.main()
