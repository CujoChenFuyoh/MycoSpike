"""Install a built wheel in an isolated environment and exercise its real CLI.

Uses temporary test data only. Run from repository root:
  python tests/check_installed_wheel.py dist/mycospike-*.whl
All platforms exercise the real Python collectors with missing inputs and
two-row synthetic fixtures. Linux also checks the original runner with mock
stage wrappers and the combined shell collector. No scheduler is called.
Requires pip >=22.3 on the interpreter running this test.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import venv
import zipfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel", type=Path)
    args = parser.parse_args()
    wheel = args.wheel.resolve()
    with zipfile.ZipFile(wheel) as z:
        names = z.namelist()
        assert not any(n.startswith("rrmg_cli/") for n in names), "Obsolete package leaked from build cache"
        assert any(n.endswith("_workflow/scripts/mycospike_run_local.sh") for n in names)
        assert any(n.endswith("_workflow/docs/INSTALL.zh-CN.md") for n in names)
        figure_assets = ("README.zh-CN.md", "runbook.sh", "RUNBOOK_FIGURES_README.txt", "mycospike_windows_r.sh",
                         "mycospike_plot_all_windows.ps1", "mycospike_collect_figure_data.py",
                         "mycospike_collect_figure_data.sh",
                         "mycospike_plot_common.R", "mycospike_plot_preview.R", "mycospike_plot_alignment.R",
                         "mycospike_prepare_alignment_inputs.py", "mycospike_gene_evidence.py",
                         "mycospike_pileup_base_counts.py", "mycospike_backfill_cyp51a_evidence.sh",
                         "mycospike_genome_coverage.py", "docs/STEP5_GENOME_COVERAGE.zh-CN.md",
                         "docs/BASE_EVIDENCE.md")
        figure_assets = tuple("scripts/" + a if a.startswith("mycospike_") else a for a in figure_assets)
        for asset in figure_assets:
            assert "mycospike_cli/_workflow/" + asset in names, "Missing figure asset: " + asset
        assert "mycospike_cli/_workflow/scripts/mycospike_mix_paired_fastq.py" in names
        assert not any(n.endswith("/mycospike_config.sh") for n in names)
        assert not any("/_workflow/temp/" in n or "/_workflow/input/" in n for n in names)
        expected = z.read("mycospike_cli/_workflow/VERSION").decode().strip()
    with tempfile.TemporaryDirectory(prefix="mycospike-wheel-test-") as tmp:
        root = Path(tmp).resolve()
        envdir = root / "env"
        # Install through the caller's pip so Debian/Ubuntu Python without
        # ensurepip can also test a genuinely isolated, pip-free environment.
        venv.EnvBuilder(with_pip=False).create(envdir)
        bindir = envdir / ("Scripts" if os.name == "nt" else "bin")
        python = bindir / ("python.exe" if os.name == "nt" else "python")
        env = dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1")
        env.pop("MYCOSPIKE_CONFIG", None)
        subprocess.run([sys.executable, "-m", "pip", "--python", str(python),
                        "install", "--no-index", "--no-deps", str(wheel)], check=True, env=env, cwd=root)
        exe = bindir / ("mycospike.exe" if os.name == "nt" else "mycospike")
        def run(*parts, ok=True, error=None):
            result = subprocess.run([str(exe), *map(str, parts)], cwd=root, env=env, text=True, capture_output=True)
            if ok:
                assert result.returncode == 0, result.stdout + result.stderr
            else:
                assert result.returncode != 0, "Expected refusal"
            if error is not None:
                assert error in result.stdout + result.stderr, result.stdout + result.stderr
            return result.stdout
        assert run("--version").strip() == "mycospike " + expected
        installed = Path(run("path").strip())
        assert envdir in installed.parents, installed
        export = root / "exported core"
        run("export", export)
        for asset in figure_assets:
            assert (export / asset).is_file(), "Missing exported figure asset: " + asset
        runbook = (export / "runbook.sh").read_text(encoding="utf-8")
        assert "RUNBOOK_DIR" not in runbook
        assert 'mycospike collect' in runbook
        assert 'mycospike_plot_all_windows.ps1' in runbook
        assert '--out "$WD/figure_data"' in runbook
        manifest = json.loads((export / "mycospike_core_manifest.json").read_text())
        for name, digest in manifest["sha256"].items():
            assert hashlib.sha256((export / name).read_bytes()).hexdigest() == digest
        run("export", export, ok=False)
        wd = root / "existing data"
        wd.mkdir()
        marker = wd / "original_result.tsv"
        marker.write_text("preserve\n")
        run("init", "--workdir", wd, "--pipeline-dir", export)
        before = (wd / "mycospike_config.sh").read_bytes()
        run("init", "--workdir", wd, ok=False)
        assert (wd / "mycospike_config.sh").read_bytes() == before
        assert marker.read_text() == "preserve\n"
        run("init", "--workdir", root / "snapshot project")
        assert (root / "snapshot project/.mycospike" / ("core-" + expected) / "mycospike_core_manifest.json").is_file()
        assert "usage" in run("script", "mycospike_make_plan.py", "--", "--help").lower()
        assert "usage" in run("--makeplan", "--help").lower()
        toy = root / "toy reference.fa"
        toy.write_text(">toy\nACGTACGTACGT\n")
        input_manifest = root / "toy manifest.tsv"
        input_manifest.write_text(
            "genome_ID\tname\ttaxid\trel_abund\tfasta\trole\n"
            f"B\tbackground\t1\t1\t{toy}\tbackground\n"
            f"T\ttarget\t2\t0\t{toy}\ttarget\n"
        )
        toy_plan = root / "toy plan.tsv"
        run("--makeplan", "--manifest", input_manifest, "--out", toy_plan,
            "--sample-prefix", "Toy", "--target-name", "target", "--target-taxid", "2",
            "--target-genome-id", "T", "--target-fasta", toy,
            "--target-abundances", "0.01", "--total-pairs", "10000", "--seeds", "1-2")
        with toy_plan.open(newline="") as handle:
            assert [r["run_index"] for r in csv.DictReader(handle, delimiter="\t")] == ["1", "2"]
        assert "--read-set" in run("script", "mycospike_genome_coverage.py", "--", "--help")
        if os.name != "nt":
            assert "--read-set" in run("script", "mycospike_step5_afum_target_reads_genome_cov.sh", "--", "--help")
        # Collectors must reject missing results, not produce an empty success.
        # Test this on Windows as well, rather than hiding it in the Linux branch.
        run_root = wd / "temp/mycospike_permutation"
        collectors = [
            ("mycospike_collect_reads_to_gene_depth.py", [],
             "readmap/reads_to_GENE.coverage_summary.tsv",
             "mycospike_reads_to_gene_depth_summary.tsv", "No reads_to_GENE.coverage_summary.tsv files",
             [{"RunID": "run1", "RowIndex": "1", "MeanDepth": "2.500000"},
              {"RunID": "run2", "RowIndex": "2", "MeanDepth": "0.000000"}]),
            ("mycospike_collect_reads_to_gene_depth.py",
             ["--input-name", "target_only_reads_to_GENE.coverage_summary.tsv"],
             "readmap/target_only_reads_to_GENE.coverage_summary.tsv",
             "mycospike_target_only_reads_to_gene_depth_summary.tsv",
             "No target_only_reads_to_GENE.coverage_summary.tsv files",
             [{"RunID": "run1", "RowIndex": "1", "MeanDepth": "3.500000"},
              {"RunID": "run2", "RowIndex": "2", "MeanDepth": "1.000000"}]),
            ("mycospike_collect_afum_genome_cov.py", [],
             "target_readmap/afum_target_reads_to_genome.summary.tsv",
             "mycospike_afum_target_reads_genome_coverage_summary.tsv", "No target_readmap summaries",
             [{"RunID": "run1", "RowIndex": "1", "ObservedMeanDepth": "1.250000"},
              {"RunID": "run2", "RowIndex": "2", "ObservedMeanDepth": "0.000000"}]),
        ]
        def assert_table(path, expected_rows):
            with path.open(newline="") as fh:
                assert list(csv.DictReader(fh, delimiter="\t")) == expected_rows, path
        for script, extra, relative, output_name, error, records in collectors:
            out = root / "python collector outputs" / output_name
            run("script", script, "--", "--root", run_root, "--out", out, *extra,
                ok=False, error=error)
            assert not out.exists(), "Missing-input test must not create a success output"
            # Only tiny synthetic TSVs, never project/HPC data.
            for record in records:
                path = run_root / record["RunID"] / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                with path.open("w", newline="") as fh:
                    writer = csv.DictWriter(fh, fieldnames=list(record), delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                    writer.writerow(record)
            run("script", script, "--", "--root", run_root, "--out", out, *extra)
            assert_table(out, records)
        print("[OK] Installed Python collectors reject missing inputs and preserve two fixture rows")
        if os.name != "nt":
            pipeline = root / "mock pipeline"
            (pipeline / "scripts").mkdir(parents=True)
            (pipeline / "scripts/mycospike_run_local.sh").write_bytes((export / "scripts/mycospike_run_local.sh").read_bytes())
            wrapper = pipeline / "scripts/mycospike_run_one.sh"
            wrapper.write_text('#!/bin/bash\nprintf "%s\\n" "$MYCOSPIKE_ROW_INDEX" >> "$TEST_CALLS"\n')
            plan = wd / "plan.tsv"
            plan.write_text("run_index\trun_id\n1\trun1\n2\trun2\n3\trun3\n")
            config = root / "mock.sh"
            config.write_text("PIPELINE_DIR=" + shlex.quote(str(pipeline)) + "\nWD=" + shlex.quote(str(wd)) +
                              "\nPLAN=" + shlex.quote(str(plan)) + "\nLOCAL_JOBS=1\n")
            env["TEST_CALLS"] = str(root / "calls.txt")
            run("step2", "2-3", "--config", config, "--jobs", "1")
            assert (root / "calls.txt").read_text().splitlines() == ["2", "3"]
            run("run", "step2", "4", "--config", config, ok=False)
            wrapper.write_text("#!/bin/bash\nexit 9\n")
            run("run", "step2", "1", "--config", config, ok=False)
            env["PATH"] = str(bindir) + os.pathsep + env.get("PATH", "")
            empty_wd = root / "empty project"
            empty_wd.mkdir()
            run("script", "mycospike_collect_supplementary_downstream.sh", "--", empty_wd,
                ok=False, error="No reads_to_GENE.coverage_summary.tsv files")
            assert not (empty_wd / "result/mycospike_reads_to_gene_depth_summary.tsv").exists()
            run("script", "mycospike_collect_supplementary_downstream.sh", "--", wd)
            for _, _, _, output_name, _, records in collectors:
                assert_table(wd / "result" / output_name, records)
            # Also exercise the explicit absolute ROOT argument, with spaces.
            run("script", "mycospike_collect_supplementary_downstream.sh", "--", wd, run_root)
            for _, _, _, output_name, _, records in collectors:
                assert_table(wd / "result" / output_name, records)
            print("[OK] Linux original-runner row/failure dispatch and separate-directory collectors")
        else:
            print("[NOTE] Linux execution tests skipped on Windows; covered by Linux CI configuration")
        print("[OK] Installed wheel CLI, bundled assets, export hashes, init, no overwrite, Python utility")


if __name__ == "__main__":
    main()
