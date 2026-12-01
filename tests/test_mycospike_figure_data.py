"""Portable figure-data collector tests using two tiny synthetic runs."""

import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts/mycospike_collect_figure_data.py"
SHELL_COLLECTOR = REPO / "scripts/mycospike_collect_figure_data.sh"


def write_tsv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class FigureDataTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.wd = Path(self.temp.name)
        (self.wd / "ref").mkdir()
        self.gene = self.wd / "ref/gene.fasta"
        self.gene.write_text(">toy\nATGAAACCC\n")
        plan_rows = [
            {"run_index": str(index), "run_id": f"run{index}", "seed": str(index),
             "target_abundance": "0.01", "total_pairs": "1000"}
            for index in (1, 2)
        ]
        write_tsv(self.wd / "input/mycospike/mycospike_permutation_plan.tsv", plan_rows)
        summary_rows = [{"RunID": f"run{index}", "RowIndex": str(index)} for index in (1, 2)]
        write_tsv(self.wd / "result/mycospike_target_gene_map_merged.tsv", summary_rows)
        write_tsv(self.wd / "result/mycospike_reads_to_gene_depth_summary.tsv", summary_rows)
        write_tsv(self.wd / "result/mycospike_target_only_reads_to_gene_depth_summary.tsv", summary_rows)
        write_tsv(self.wd / "result/mycospike_afum_target_reads_genome_coverage_summary.tsv", summary_rows)
        paf = "q\t9\t0\t9\t+\ttoy\t9\t0\t9\t9\t9\t60\n"
        depth = "".join(f"toy\t{position}\t1\n" for position in range(1, 10))
        for index in (1, 2):
            run = self.wd / f"temp/mycospike_permutation/run{index}"
            (run / "asm").mkdir(parents=True)
            (run / "readmap").mkdir()
            (run / "target_readmap").mkdir()
            (run / "map").mkdir()
            (run / "asm/contigs.fasta.to_GENE.paf").write_text(paf)
            for prefix in ("reads_to_GENE", "target_only_reads_to_GENE"):
                (run / f"readmap/{prefix}.depth.tsv").write_text(depth)
                with gzip.open(run / f"readmap/{prefix}.paf.gz", "wt") as handle:
                    handle.write(paf)
                write_tsv(
                    run / f"readmap/{prefix}.coverage_summary.tsv",
                    [{"RunID": f"run{index}", "RowIndex": str(index), "MeanDepth": "1.0"}],
                )
            write_tsv(
                run / "map/target_call_summary.tsv",
                [{"SampleID": f"sample{index}", "TargetType": "GENE", "TargetFA": str(self.gene),
                  "ContigsFA": str(run / "asm/contigs.fasta"), "HasHit": "Y", "BestAlnLen": "9",
                  "BestIdentity": "100", "TargetBreadthPct": "100", "TargetCoveredBp": "9",
                  "VCF": "", "VarN": "0"}],
            )
            write_tsv(
                run / "target_readmap/afum_target_reads_to_genome.summary.tsv",
                [{"RunID": f"run{index}", "RowIndex": str(index), "ObservedMeanDepth": "1.0"}],
            )
            (run / "target_readmap/afum_target_reads_to_genome.bins.tsv").write_text(
                "contig\tstart0\tend\tbin_len\tdepth_sum\tmean_depth\nchr1\t0\t9\t9\t9\t1\n"
            )
        write_tsv(
            self.wd / "result/mycospike_split_pipeline_summary.tsv",
            [{"RunDir": str(self.wd / f"temp/mycospike_permutation/run{index}"),
              "Seed": str(index), "Sample": f"sample{index}",
              "TargetAbundance": "0.01", "TotalPairs": "1000"}
             for index in (1, 2)],
        )

    def run_collector(self, ok=True, extra=()):
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "--wd", str(self.wd), "--gene", str(self.gene), *extra],
            capture_output=True, text=True,
        )
        if ok:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def test_complete_bundle_and_managed_rerun(self):
        self.run_collector()
        out = self.wd / "figure_data"
        complete = json.loads((out / "COMPLETE.json").read_text())
        self.assertEqual(complete["sample_count"], 2)
        self.assertEqual(complete["alignment_sample_count"], 2)
        self.assertTrue((out / "metadata/selected_plan.tsv").is_file())
        self.assertTrue((out / "CYP51A_alignment/row_00002/target_only_reads_to_GENE.paf.gz").is_file())
        self.assertTrue((out / "target_genome/row_00001/afum_target_reads_to_genome.bins.tsv").is_file())
        self.run_collector()
        (out / "manual.txt").write_text("preserve\n")
        self.run_collector(ok=False)
        self.assertEqual((out / "manual.txt").read_text(), "preserve\n")

    def test_missing_sample_fails_without_partial_output(self):
        (self.wd / "temp/mycospike_permutation/run2/readmap/target_only_reads_to_GENE.depth.tsv").unlink()
        self.run_collector(ok=False)
        self.assertFalse((self.wd / "figure_data").exists())

    def test_partial_independent_outputs_logs_and_no_hit(self):
        self.run_collector()
        complete = self.wd / "figure_data/COMPLETE.json"
        before = complete.read_bytes()
        custom = self.wd / "other_complete"
        self.run_collector(extra=("--out", str(custom)))
        custom_before = (custom / "COMPLETE.json").read_bytes()
        root = self.wd / "temp/mycospike_permutation"
        run1, run2 = root / "run1", root / "run2"
        gene_map = run1 / "map/target_call_summary.tsv"
        rows = list(csv.DictReader(gene_map.read_text().splitlines(), delimiter="\t"))
        rows[0].update(HasHit="N", TargetCoveredBp="0", TargetBreadthPct="0")
        write_tsv(gene_map, rows)
        (run1 / "asm/contigs.fasta.to_GENE.paf").write_bytes(b"")
        (run2 / "readmap/target_only_reads_to_GENE.depth.tsv").unlink()
        (run2 / "readmap/target_only_reads_to_GENE.paf.gz").write_bytes(b"invalid gzip")
        (run2 / "map/target_call_summary.tsv").unlink()
        (run2 / "target_readmap/afum_target_reads_to_genome.bins.tsv").write_bytes(b"")
        result = self.run_collector(extra=("--allow-partial",))
        self.assertIn("missing_required=1", result.stdout)
        self.assertEqual(complete.read_bytes(), before)
        out = self.wd / "figure_data_partial"
        report = json.loads((out / "PARTIAL.json").read_text())
        self.assertEqual(report["planned_runs"], 2)
        self.assertEqual(report["runs_missing_required"], 1)
        self.assertFalse((out / "COMPLETE.json").exists())
        self.assertEqual((out / "runs/row_00001/asm/contigs.fasta.to_GENE.paf").stat().st_size, 0)
        summary = list(csv.DictReader((out / "summaries/contig_gene_mapping.tsv").read_text().splitlines(), delimiter="\t"))
        self.assertEqual([(row["RunID"], row["HasHit"]) for row in summary], [("run1", "N")])
        audit = list(csv.DictReader((out / "missing_results.tsv").read_text().splitlines(), delimiter="\t"))
        statuses = {(row["RunID"], row["Component"]): row["Status"] for row in audit}
        self.assertEqual(statuses["run2", "step4_target_only_gene_depth"], "MISSING")
        self.assertEqual(statuses["run2", "step4_target_only_gene_paf"], "INVALID")
        self.assertEqual(statuses["run2", "step5_target_genome_bins"], "EMPTY")
        self.assertIn("[INVALID] run=run2", (out / "collection.log").read_text())
        self.assertTrue((out / "runs/row_00002/readmap/reads_to_GENE.depth.tsv").is_file())
        self.run_collector(ok=False, extra=("--allow-partial", "--out", str(self.wd / "figure_data")))
        self.assertEqual(complete.read_bytes(), before)
        self.run_collector(ok=False, extra=("--allow-partial", "--out", str(custom)))
        self.assertEqual((custom / "COMPLETE.json").read_bytes(), custom_before)
        self.run_collector(extra=("--allow-partial",))

    def test_partial_rejects_bad_mixed_genome_but_collects_good_run(self):
        root = self.wd / "temp/mycospike_permutation"
        for rid in ("run1", "run2"):
            run = root / rid
            path = run / "mixed_readmap/afum_mixed_reads_to_genome.summary.tsv"
            write_tsv(path, [{"RunID": rid, "ObservedMeanDepth": "0.75"}])
            write_tsv(run / "design/read_mix_audit.tsv", [{"key": "mix_generation_id", "value": "a"*32}])
            path.with_name("afum_mixed_reads_to_genome.complete.json").write_text(json.dumps({
                "signature": {"branch": "mixed", "generation": "a"*32 if rid == "run1" else "b"*32},
                "outputs": {".summary.tsv": hashlib.sha256(path.read_bytes()).hexdigest()}}))
        self.run_collector(extra=("--allow-partial",))
        out = self.wd / "figure_data_partial"
        report = json.loads((out / "PARTIAL.json").read_text())
        self.assertEqual(report["summary_rows"]["mycospike_afum_mixed_reads_genome_coverage_summary.tsv"], 1)
        self.assertIn("Stale mixed-genome generation", (out / "missing_results.tsv").read_text())
        self.assertTrue((out / "runs/row_00001/mixed_readmap/afum_mixed_reads_to_genome.complete.json").exists())

    @unittest.skipUnless(os.name != "nt", "Bash collector orchestration is tested on Linux")
    def test_shell_partial_works_when_whole_output_branches_are_absent(self):
        root = self.wd / "missing_permutation"
        master = self.wd / "result/mycospike_split_pipeline_summary.tsv"
        master.unlink()
        result = subprocess.run(
            ["bash", str(SHELL_COLLECTOR), "--wd", str(self.wd), "--gene", str(self.gene),
             "--root", str(root), "--allow-partial", "--require-base-evidence"],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertFalse(master.exists())
        out = self.wd / "figure_data_partial"
        report = json.loads((out / "PARTIAL.json").read_text())
        self.assertEqual(report["runs_with_available_files"], 0)
        self.assertEqual(report["runs_missing_required"], 2)
        self.assertIn("NOT_OBSERVED", (out / "collection_status.tsv").read_text())
        self.assertIn("base_evidence\tY", (out / "missing_results.tsv").read_text())
        self.assertFalse((self.wd / "figure_data").exists())

    def test_mixed_genome_is_collected_separately(self):
        data = [{"RunID": f"run{i}", "ObservedMeanDepth": "0.75"} for i in (1, 2)]
        write_tsv(self.wd / "result/mycospike_afum_mixed_reads_genome_coverage_summary.tsv", data)
        for row in data:
            run = self.wd / "temp/mycospike_permutation" / row["RunID"]
            path = run / "mixed_readmap/afum_mixed_reads_to_genome.summary.tsv"
            write_tsv(path, [row])
            write_tsv(run / "design/read_mix_audit.tsv", [{"key": "mix_generation_id", "value": "a"*32}])
            path.with_name("afum_mixed_reads_to_genome.complete.json").write_text(json.dumps({
                "signature": {"branch": "mixed", "generation": "a"*32},
                "outputs": {".summary.tsv": hashlib.sha256(path.read_bytes()).hexdigest()}}))
        self.run_collector()
        out = self.wd / "figure_data"
        self.assertTrue((out / "mixed_genome/mycospike_afum_mixed_reads_genome_coverage_summary.tsv").is_file())
        self.assertEqual(json.loads((out / "COMPLETE.json").read_text())["mixed_genome_sample_count"], 2)

    def test_partial_mixed_genome_is_not_zero_filled(self):
        write_tsv(self.wd / "temp/mycospike_permutation/run1/mixed_readmap/afum_mixed_reads_to_genome.summary.tsv",
                  [{"RunID": "run1", "ObservedMeanDepth": "0.75"}])
        result = self.run_collector(ok=False)
        self.assertIn("Incomplete mixed-QC genome mapping", result.stderr)
        self.assertFalse((self.wd / "figure_data").exists())

    @unittest.skipUnless(os.name != "nt", "Bash collector orchestration is tested on Linux")
    def test_shell_collector_rebuilds_all_four_summaries_then_bundles(self):
        for name in (
            "mycospike_target_gene_map_merged.tsv",
            "mycospike_reads_to_gene_depth_summary.tsv",
            "mycospike_target_only_reads_to_gene_depth_summary.tsv",
            "mycospike_afum_target_reads_genome_coverage_summary.tsv",
        ):
            (self.wd / "result" / name).unlink()
        result = subprocess.run(
            ["bash", str(SHELL_COLLECTOR), "--wd", str(self.wd), "--gene", str(self.gene)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue((self.wd / "figure_data/COMPLETE.json").is_file())
        target_summary = self.wd / "figure_data/read_to_gene/mycospike_target_only_reads_to_gene_depth_summary.tsv"
        with target_summary.open(newline="") as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 2)


if __name__ == "__main__":
    unittest.main()
