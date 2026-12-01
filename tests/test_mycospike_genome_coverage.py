"""Step5 regression tests; real-tool cases use tiny random-sequence fixtures.

Run: python -m unittest discover -s tests -p 'test_mycospike_genome_coverage.py' -v
The integration cases require minimap2/samtools on PATH and never use project data.
"""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import mycospike_genome_coverage as genome


def rows(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    genome.write_table(path, data)


def keyvalues(path, values):
    rows(path, [dict(key=k, value=v) for k, v in values.items()])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class UtilityTests(unittest.TestCase):
    def test_fasta_lf_crlf_and_whitespace(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"reference.fa"
            path.write_bytes(b">one\r\nAC GT\r\n>two desc\r\nG\tC\r\n")
            self.assertEqual(genome.fasta_inventory(path), {"one": 4, "two": 2})

    def test_invalid_count(self):
        for value in ("-1", "1.5", "NA"):
            with self.assertRaises(ValueError):
                genome.integer(value)


@unittest.skipUnless(os.name != "nt" and shutil.which("minimap2") and shutil.which("samtools"),
                     "Real minimap2/samtools integration runs in Linux")
class RealToolTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mycospike-step5-test-")
        self.addCleanup(self.temp.cleanup)
        self.wd = Path(self.temp.name)
        self.run_dir = self.wd/"temp/mycospike_permutation/run1"
        for folder in ("reads", "qc", "design"):
            (self.run_dir/folder).mkdir(parents=True)
        self.reference = self.wd/"reference.fa"
        rng = random.Random(321)
        self.sequence = "".join(rng.choices("ACGT", k=12000))
        self.reference.write_text(">chr1\n"+self.sequence+"\n")
        self.plan = self.wd/"plan.tsv"
        rows(self.plan, [dict(run_index="1", run_id="run1", sample="Pilot", seed="1",
                             target_abundance="0.3", total_pairs="200", readlen="150",
                             target_fasta=str(self.reference), target_genome_id="Afum")])
        keyvalues(self.run_dir/"design/merge_design.tsv", dict(target_pairs=60, total_pairs=200,
                  target_abundance=0.3, readlen=150, target_fasta=self.reference, target_genome_id="Afum"))
        keyvalues(self.run_dir/"design/read_mix_audit.tsv", dict(total_pairs_written=200,
                  background_pairs_written=140, target_pairs_written=60,
                  gzip_members_per_output=1, mix_generation_id="a"*32))
        self.target = [self.pair(i, True) for i in range(60)]
        background = [self.pair(i+60, False) for i in range(110)]
        self.fastq(self.run_dir/"reads/Afum.Seed1.target", self.target)
        self.fastq(self.run_dir/"qc/Pilot.Seed1", self.target[:50]+background)
        (self.run_dir/"qc/Pilot.Seed1.mix_generation.txt").write_text("a"*32+"\n")
        (self.run_dir/"qc/Pilot.Seed1.fastp.json").write_text(json.dumps(dict(summary=dict(
            before_filtering=dict(total_reads=400), after_filtering=dict(total_reads=320)))))
        self.calls = self.wd/"minimap.calls"
        self.mapper = self.wd/"minimap-wrapper"
        self.mapper.write_text(
            "#!/usr/bin/env python3\nimport os,sys\n"
            "if '--version' not in sys.argv:\n"
            f"    with open({str(self.calls)!r},'a') as h: h.write('mapping\\n')\n"
            "    if os.environ.get('TEST_MAPPER_FAIL'): sys.exit(17)\n"
            f"os.execv({shutil.which('minimap2')!r}, ['minimap2']+sys.argv[1:])\n")
        self.mapper.chmod(0o755)

    def pair(self, index, target):
        if target:
            start = 100 + index*101
            fragment = self.sequence[start:start+400]
        else:
            rng = random.Random(10000+index)
            fragment = "".join(rng.choices("ACGT", k=400))
        reverse = fragment[-150:].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        return f"read{index}", fragment[:150], reverse

    def fastq(self, prefix, pairs):
        for mate in (1, 2):
            with gzip.open(str(prefix)+f"_{mate}.fastq.gz", "wt") as handle:
                for name, first, second in pairs:
                    sequence = first if mate == 1 else second
                    handle.write(f"@{name}/{mate}\n{sequence}\n+\n{'I'*150}\n")

    def invoke(self, *extra, ok=True, fail_mapper=False):
        env = os.environ.copy()
        if fail_mapper:
            env["TEST_MAPPER_FAIL"] = "1"
        result = subprocess.run(["bash", str(REPO/"scripts/mycospike_step5_afum_target_reads_genome_cov.sh"),
            str(self.plan), "1", "-w", str(self.wd), "--target-genome", str(self.reference),
            "--threads", "2", "--minimap2", str(self.mapper), *extra],
            capture_output=True, text=True, env=env)
        if ok:
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout)
        return result

    def count(self):
        return len(self.calls.read_text().splitlines()) if self.calls.exists() else 0

    def prefix(self, branch):
        folder, stem = genome.PREFIXES[branch]
        return self.run_dir/folder/stem

    def test_both_populations_and_identical_resume(self):
        self.invoke("--make-bins")
        self.assertEqual(self.count(), 2)
        prefixes = [self.prefix(b) for b in ("mixed", "target-only")]
        before = {p: (digest(Path(str(p)+".summary.tsv")), Path(str(p)+".bam").stat().st_mtime_ns) for p in prefixes}
        target, = genome.table(str(self.prefix("target-only"))+".summary.tsv")
        mixed, = genome.table(str(self.prefix("mixed"))+".summary.tsv")
        self.assertEqual(int(target["TargetPairsFastq"]), 60)
        self.assertAlmostEqual(float(target["ObservedMeanDepth"]), 1.5, places=4)
        self.assertAlmostEqual(float(mixed["ObservedMeanDepth"]), 1.25, places=4)
        self.assertEqual(int(mixed["InputPairsFastq"]), 160)
        self.assertNotIn("TargetPairsFastq", mixed)
        self.assertNotIn("TargetCovFromFastq", mixed)
        result = self.invoke("--make-bins", "--threads", "3")
        self.assertIn("[SKIP-MIXED]", result.stdout)
        self.assertIn("[SKIP-TARGET-ONLY]", result.stdout)
        self.assertEqual(self.count(), 2)
        self.assertEqual(before, {p: (digest(Path(str(p)+".summary.tsv")), Path(str(p)+".bam").stat().st_mtime_ns) for p in prefixes})

    def test_legacy_target_preserved_even_without_target_fastq(self):
        self.invoke("--read-set", "target-only", "--make-bins")
        prefix = self.prefix("target-only")
        Path(str(prefix)+".complete.json").unlink()
        before = {p.name: digest(p) for p in prefix.parent.iterdir()}
        for p in (self.run_dir/"reads").glob("*.fastq.gz"):
            p.unlink()
        result = self.invoke("--make-bins")
        self.assertIn("[REUSE-LEGACY-TARGET]", result.stdout)
        self.assertEqual(self.count(), 2)  # one target run + one new mixed run
        self.assertEqual(before, {p.name: digest(p) for p in prefix.parent.iterdir()})

    def test_stale_reference_does_not_repeat_or_replace(self):
        self.invoke("--read-set", "mixed")
        prefix = self.prefix("mixed")
        old = digest(Path(str(prefix)+".summary.tsv"))
        self.reference.write_text(">chr1\n"+"T"+self.sequence[1:]+"\n")
        result = self.invoke("--read-set", "mixed", ok=False)
        self.assertIn("Stale mixed result", result.stderr)
        self.assertEqual(self.count(), 1)
        self.assertEqual(old, digest(Path(str(prefix)+".summary.tsv")))

    def test_corrupt_output_not_accepted_as_complete(self):
        self.invoke("--read-set", "mixed")
        Path(str(self.prefix("mixed"))+".coverage.tsv").write_text("broken\n")
        self.invoke("--read-set", "mixed", ok=False)
        self.assertEqual(self.count(), 1)

    def test_qc_generation_mismatch_fails(self):
        (self.run_dir/"qc/Pilot.Seed1.mix_generation.txt").write_text("b"*32+"\n")
        self.invoke("--read-set", "mixed", ok=False)
        self.assertEqual(self.count(), 0)

    def test_bam_removal_does_not_cause_remapping(self):
        self.invoke("--read-set", "mixed", "--remove-bam")
        self.assertFalse(Path(str(self.prefix("mixed"))+".bam").exists())
        self.invoke("--read-set", "mixed")
        self.assertEqual(self.count(), 1)

    def test_force_failure_preserves_previous_success(self):
        self.invoke("--read-set", "mixed")
        prefix = self.prefix("mixed")
        before = {p.name: digest(p) for p in prefix.parent.iterdir()}
        self.invoke("--read-set", "mixed", "--force", fail_mapper=True, ok=False)
        after = {p.name: digest(p) for p in prefix.parent.iterdir() if not p.name.endswith(".last_failure.log")}
        self.assertEqual(before, after)

    def test_successful_force_without_bins_removes_stale_bins(self):
        self.invoke("--read-set", "mixed", "--make-bins")
        self.invoke("--read-set", "mixed", "--force")
        self.assertFalse(Path(str(self.prefix("mixed"))+".bins.tsv").exists())
        self.assertEqual(self.count(), 2)

    def test_lock_prevents_duplicate_mapping(self):
        prefix = self.prefix("mixed")
        prefix.parent.mkdir()
        Path(str(prefix)+".lock").write_text("active test\n")
        self.invoke("--read-set", "mixed", ok=False)
        self.assertEqual(self.count(), 0)

    def test_absent_index_does_not_fall_back_to_line_number(self):
        plan = genome.table(self.plan)
        plan[0]["run_index"] = "300"
        rows(self.plan, plan)
        self.invoke("--read-set", "mixed", ok=False)
        self.assertEqual(self.count(), 0)

    def test_zero_target_is_explicit_zero_not_missing(self):
        values = genome.kv(self.run_dir/"design/merge_design.tsv")
        values["target_pairs"] = "0"
        keyvalues(self.run_dir/"design/merge_design.tsv", values)
        values = genome.kv(self.run_dir/"design/read_mix_audit.tsv")
        values.update(target_pairs_written="0", background_pairs_written="200")
        keyvalues(self.run_dir/"design/read_mix_audit.tsv", values)
        self.invoke("--read-set", "target-only")
        result, = genome.table(str(self.prefix("target-only"))+".summary.tsv")
        self.assertEqual(float(result["ObservedMeanDepth"]), 0)
        self.assertEqual(self.count(), 0)

    def test_mixed_collector_checks_generation_and_hash(self):
        self.invoke("--read-set", "mixed")
        command = [sys.executable, str(REPO/"scripts/mycospike_collect_afum_genome_cov.py"),
                   "--root", str(self.run_dir.parent), "--read-set", "mixed", "--out", str(self.wd/"merged.tsv")]
        good = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(good.returncode, 0, good.stderr)
        merged, = genome.table(self.wd/"merged.tsv")
        self.assertEqual(merged["ReadPopulation"], "mixed_metagenome_qc")
        path = Path(str(self.prefix("mixed"))+".summary.tsv")
        path.write_text(path.read_text()+"\n")
        bad = subprocess.run(command, capture_output=True, text=True)
        self.assertNotEqual(bad.returncode, 0)

    def test_changed_qc_file_not_silently_reused(self):
        self.invoke("--read-set", "mixed")
        r1 = self.run_dir/"qc/Pilot.Seed1_1.fastq.gz"
        os.utime(r1, ns=(r1.stat().st_atime_ns, r1.stat().st_mtime_ns+1000000))
        self.invoke("--read-set", "mixed", ok=False)
        self.assertEqual(self.count(), 1)

    def test_twelve_runs_four_groups_native_dispatch_and_resume(self):
        plan = []
        for index in range(1, 13):
            target_count = (30, 40, 50, 60)[(index-1)//3]
            rid = f"group{(index-1)//3}_seed{index}"
            run_dir = self.run_dir.parent/rid
            shutil.copytree(self.run_dir, run_dir)
            generation = f"{index:032x}"
            self.fastq(run_dir/"reads/Afum.Seed1.target", self.target[:target_count])
            mixed = self.target[:target_count-5]+[self.pair(i+60, False) for i in range(110)]
            self.fastq(run_dir/"qc/Pilot.Seed1", mixed)
            (run_dir/"qc/Pilot.Seed1.mix_generation.txt").write_text(generation+"\n")
            (run_dir/"qc/Pilot.Seed1.fastp.json").write_text(json.dumps(dict(summary=dict(
                before_filtering=dict(total_reads=400), after_filtering=dict(total_reads=2*len(mixed))))))
            design = genome.kv(run_dir/"design/merge_design.tsv")
            design.update(target_pairs=target_count, target_abundance=target_count/200)
            keyvalues(run_dir/"design/merge_design.tsv", design)
            audit = genome.kv(run_dir/"design/read_mix_audit.tsv")
            audit.update(target_pairs_written=target_count, background_pairs_written=200-target_count,
                         mix_generation_id=generation)
            keyvalues(run_dir/"design/read_mix_audit.tsv", audit)
            plan.append(dict(run_index=str(index), run_id=rid, sample="Pilot", seed=str(index),
                             target_abundance=str(target_count/200), total_pairs="200", readlen="150",
                             target_fasta=str(self.reference), target_genome_id="Afum"))
        rows(self.plan, plan)
        config = self.wd/"mycospike_config.sh"
        import shlex
        values = dict(WD=self.wd, PIPELINE_DIR=REPO, PLAN=self.plan, TARGET_GENOME=self.reference,
                      MINIMAP2_BIN=self.mapper, STEP45_MAKE_BINS=1)
        config.write_text("".join(f"{k}={shlex.quote(str(v))}\n" for k,v in values.items()))
        command = ["bash", str(REPO/"scripts/mycospike_submit.sh"), "step5", "-t", "2", "--jobs", "2"]
        for attempt in (1, 2):
            result = subprocess.run(command, capture_output=True, text=True,
                                    env=dict(os.environ, MYCOSPIKE_CONFIG=str(config)))
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            self.assertEqual(self.count(), 24, f"Unexpected mapping count on attempt {attempt}")
        for row in plan:
            prefix = self.run_dir.parent/row["run_id"]/"mixed_readmap/afum_mixed_reads_to_genome"
            observed, = genome.table(str(prefix)+".summary.tsv")
            target_count = int(round(float(row["target_abundance"])*200))
            self.assertAlmostEqual(float(observed["ObservedMeanDepth"]), (target_count-5)*300/12000, places=4)


if __name__ == "__main__":
    unittest.main()
