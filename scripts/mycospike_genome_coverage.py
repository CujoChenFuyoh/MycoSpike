#!/usr/bin/env python3
"""Step5 whole-genome audit for synthetic target-only and mixed QC paired reads.

Inputs: plan, merge design, mix audit, reference FASTA and existing Step3 QC.
Outputs: unchanged target_readmap/* plus independent mixed_readmap/*.
Tools: minimap2, samtools. No simulation, QC, assembly or gene mapping is rerun.
Branches are independently locked, staged, and fingerprinted for safe resume.
"""
import argparse
from contextlib import contextmanager
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from mycospike_mix_paired_fastq import count_pairs, validate_mix_audit, validate_fastp

PREFIXES = {"target-only": ("target_readmap", "afum_target_reads_to_genome"),
            "mixed": ("mixed_readmap", "afum_mixed_reads_to_genome")}


def sha(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def table(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def kv(path):
    return {row["key"]: row["value"] for row in table(path)}


def write_table(path, rows):
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def integer(value):
    number = float(value)
    if not number.is_integer() or number < 0:
        raise ValueError("Invalid nonnegative integer: " + str(value))
    return int(number)


def fasta_inventory(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    refs, name = {}, None
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in refs:
                    raise ValueError("Duplicate FASTA name: " + name)
                refs[name] = 0
            elif line.strip():
                if name is None:
                    raise ValueError("FASTA sequence before header")
                refs[name] += len("".join(line.split()))
    if not refs or any(n <= 0 for n in refs.values()):
        raise ValueError("Empty/invalid reference FASTA")
    return refs


def identity(path):
    stat = path.stat()
    return dict(path=str(path.resolve()), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def tool_version(binary):
    result = subprocess.run([binary, "--version"], check=True, capture_output=True)
    return result.stdout.decode("utf-8", errors="replace").splitlines()[0]


def run(cmd, output=None):
    subprocess.run([str(x) for x in cmd], check=True, stdout=output)


def read_context(args):
    wd = args.wd.resolve()
    resolve = lambda p: (Path(p) if Path(p).is_absolute() else wd / p).resolve()
    selected = [r for r in table(resolve(args.plan)) if r.get("run_index") == str(args.row)]
    if len(selected) != 1:
        raise ValueError("Expected one exact run_index in plan: " + str(args.row))
    row = selected[0]
    root = resolve(args.root)
    run_dir = (root / row["run_id"]).resolve()
    if run_dir.parent != root or not run_dir.is_dir():
        raise ValueError("Missing/unsafe run directory: " + str(run_dir))
    design = kv(run_dir / "design/merge_design.tsv")
    total = integer(row.get("total_pairs") or row.get("computed_total_pairs"))
    target = integer(design["target_pairs"])
    if target > total or integer(design.get("total_pairs", total)) != total:
        raise ValueError("Plan/design pair counts disagree")
    if design.get("target_abundance") and float(design["target_abundance"]) != float(row["target_abundance"]):
        raise ValueError("Plan/design target abundance disagrees")
    audit = run_dir / "design/read_mix_audit.tsv"
    validate_mix_audit(audit, total, expected_background_pairs=total-target, expected_target_pairs=target)
    reference = resolve(args.target_genome or design.get("target_fasta") or row["target_fasta"])
    refs = fasta_inventory(reference)
    return dict(row=row, run=run_dir, design=design, total=total, target=target,
                generation=kv(audit)["mix_generation_id"], reference=reference, refs=refs,
                reference_sha256=sha(reference), genome_bp=sum(refs.values()),
                readlen=integer(design.get("readlen") or row.get("readlen") or args.readlen))


def select_pair(folder, pattern):
    candidates = sorted(folder.glob(pattern))
    if len(candidates) != 1:
        raise ValueError(f"Expected one FASTQ pair in {folder}, found {len(candidates)} R1 files")
    r1 = candidates[0]
    r2 = r1.with_name(r1.name.replace("_1.fastq.gz", "_2.fastq.gz"))
    if not r2.is_file() or min(r1.stat().st_size, r2.stat().st_size) == 0:
        raise ValueError(f"Missing/empty paired FASTQ: {r1} / {r2}")
    return r1, r2


def inputs(context, branch):
    if branch == "target-only":
        if context["target"] == 0:
            return None, None, 0, {}
        r1, r2 = select_pair(context["run"] / "reads", "*target_1.fastq.gz")
        return r1, r2, context["target"], {}
    r1, r2 = select_pair(context["run"] / "qc", "*_1.fastq.gz")
    prefix = r1.with_name(r1.name.removesuffix("_1.fastq.gz"))
    marker = Path(str(prefix) + ".mix_generation.txt")
    report = Path(str(prefix) + ".fastp.json")
    if marker.read_text().strip() != context["generation"]:
        raise ValueError("QC belongs to an older/unaudited Step2 mix; rerun QC, not Step5")
    validate_fastp(report, context["total"])
    observed = integer(json.loads(report.read_text())["summary"]["after_filtering"]["total_reads"])
    if observed % 2 or observed > 2 * context["total"]:
        raise ValueError("Invalid paired fastp after_filtering read count")
    return r1, r2, observed // 2, dict(fastp_sha256=sha(report), qc_generation_sha256=sha(marker))


def legacy_target_valid(context, prefix, args):
    """Preserve compatible old target output, without inventing a reference hash."""
    try:
        row, = table(str(prefix) + ".summary.tsv")
        if Path(str(prefix) + ".mix_generation.txt").read_text().strip() != context["generation"]:
            return False
        expected = dict(RunID=context["run"].name, TargetGenomeBp=str(context["genome_bp"]),
                        TargetPairsFastq=str(context["target"]), TargetPairsDesign=str(context["target"]))
        if any(str(row.get(k)) != v for k, v in expected.items()):
            return False
        if Path(row["TargetGenomeFA"]).resolve() != context["reference"]:
            return False
        dictionary = {}
        for line in Path(str(prefix) + ".idxstats.tsv").read_text().splitlines():
            p = line.split("\t")
            if p[0] != "*":
                dictionary[p[0]] = int(p[1])
        if dictionary != context["refs"]:
            return False
        if any(not Path(str(prefix)+s).is_file() or not Path(str(prefix)+s).stat().st_size
               for s in (".summary.tsv", ".coverage.tsv", ".flagstat.txt")):
            return False
        if args.make_bins:
            bins = table(str(prefix) + ".bins.tsv")
            expected_bins = [(name, start, min(start+args.bin_size, n))
                             for name, n in context["refs"].items() for start in range(0, n, args.bin_size)]
            if [(r["contig"], int(r["start0"]), int(r["end"])) for r in bins] != expected_bins:
                return False
        return True
    except (OSError, ValueError, KeyError):
        return False


@contextmanager
def locked(prefix):
    lock = Path(str(prefix) + ".lock")
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    except FileExistsError:
        raise ValueError("Branch is locked; check active jobs before removing stale lock: " + str(lock)) from None
    with os.fdopen(fd, "w") as handle:
        handle.write(str(os.getpid()) + "\n")
    try:
        yield
    finally:
        lock.unlink()


def map_reads(args, context, r1, r2, destination, pairs):
    bam = Path(str(destination) + ".bam")
    log = Path(str(destination) + ".minimap2.log")
    with log.open("wb") as error_log:
        if pairs:
            cmd = [args.minimap2, "-t", str(args.threads), "-ax", "sr", "--secondary=no",
                   str(context["reference"]), str(r1), str(r2)]
            mapper = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=error_log)
            try:
                sorter = subprocess.run([args.samtools, "sort", "-@", str(args.threads),
                                         "-o", str(bam), "-"], stdin=mapper.stdout)
            finally:
                mapper.stdout.close()
                mapper_rc = mapper.wait()
            if mapper_rc or sorter.returncode:
                raise ValueError(f"Mapping/sorting failed ({mapper_rc}/{sorter.returncode}); see {log}")
        else:
            header = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(
                f"@SQ\tSN:{name}\tLN:{n}\n" for name, n in context["refs"].items())
            subprocess.run([args.samtools, "view", "-b", "-o", str(bam), "-"],
                           input=header.encode(), check=True)
    run([args.samtools, "quickcheck", "-v", bam])
    run([args.samtools, "index", bam])
    for command, suffix in (("flagstat", ".flagstat.txt"), ("idxstats", ".idxstats.tsv"), ("coverage", ".coverage.tsv")):
        with Path(str(destination)+suffix).open("wb") as out:
            run([args.samtools, command, bam], out)
    observed = int(subprocess.check_output([args.samtools, "view", "-c", "-F", "2304", str(bam)]))
    if observed != 2 * pairs:
        raise ValueError(f"BAM/input count mismatch: {observed} primary reads vs {pairs} pairs")


def make_bins(args, context, prefix):
    windows = Path(str(prefix) + f".windows.{args.bin_size}.bed")
    with windows.open("w", newline="") as handle:
        for name, n in context["refs"].items():
            for start in range(0, n, args.bin_size):
                handle.write(f"{name}\t{start}\t{min(start+args.bin_size, n)}\n")
    with tempfile.TemporaryFile() as raw:
        run([args.samtools, "bedcov", windows, str(prefix)+".bam"], raw)
        raw.seek(0)
        with Path(str(prefix)+".bins.tsv").open("w", newline="") as out:
            out.write("contig\tstart0\tend\tbin_len\tdepth_sum\tmean_depth\n")
            for line in raw:
                name, start, end, total = line.decode().rstrip().split("\t")
                size = int(end)-int(start)
                out.write(f"{name}\t{start}\t{end}\t{size}\t{total}\t{int(total)/size}\n")


def summary(context, branch, prefix, destination, r1, r2, pairs, bins):
    with Path(str(prefix)+".coverage.tsv").open() as handle:
        cov = list(csv.DictReader((line.lstrip("#") for line in handle), delimiter="\t"))
    dictionary = {r["rname"]: int(r["endpos"])-int(r["startpos"])+1 for r in cov}
    if dictionary != context["refs"]:
        raise ValueError("Coverage/reference dictionary mismatch; missing contigs cannot become zero")
    n = context["genome_bp"]
    bases = sum(int(r["covbases"]) for r in cov)
    depth = sum(float(r["meandepth"])*dictionary[r["rname"]] for r in cov)/n
    weighted = sum(float(r["coverage"])*dictionary[r["rname"]] for r in cov)/n
    idx = [line.split("\t") for line in Path(str(prefix)+".idxstats.tsv").read_text().splitlines()]
    readlen = context["readlen"]
    expected = context["target"]*readlen*2/n
    row = context["row"]
    result = dict(RunID=context["run"].name, RowIndex=row["run_index"], Sample=row.get("sample", ""),
        Seed=row.get("seed", ""), TargetGenomeID=context["design"].get("target_genome_id") or row.get("target_genome_id", "Afum"),
        TargetAbundanceDesign=row.get("target_abundance", ""), TotalPairs=context["total"],
        TargetGenomeFA=str(context["reference"]), TargetGenomeBp=n, ReadLen=readlen, TargetPairsDesign=context["target"])
    if branch == "target-only":
        result["TargetPairsFastq"] = pairs
    result.update(TargetCovDesign=context["design"].get("target_cov") or expected, TargetCovFromDesignPairs=expected)
    if branch == "target-only":
        result["TargetCovFromFastq"] = f"{pairs*readlen*2/n:.10f}"
    else:
        # All input pairs are metagenomic, NOT all Afum: keep this denominator explicit.
        result.update(ReadPopulation="mixed_metagenome_qc", InputPairsFastq=pairs,
                      InputNominalBasesOverGenome=f"{pairs*readlen*2/n:.10f}")
    result.update(ObservedMeanDepth=f"{depth:.10f}", ObservedBreadthPct=f"{100*bases/n:.6f}",
        ObservedCoveredBp=bases, SamtoolsCoverageWeightedPct=f"{weighted:.6f}",
        SamtoolsCoverageNumReads=sum(int(r["numreads"]) for r in cov),
        IdxstatsMappedAlignments=sum(int(r[2]) for r in idx if r[0] != "*"),
        IdxstatsUnmappedAlignments=sum(int(r[3]) for r in idx if r[0] != "*"),
        R1=str(r1 or ""), R2=str(r2 or ""), BAM=str(destination)+".bam",
        CoverageTSV=str(destination)+".coverage.tsv", IdxstatsTSV=str(destination)+".idxstats.tsv",
        FlagstatTXT=str(destination)+".flagstat.txt", BinsTSV=str(destination)+".bins.tsv" if bins else "")
    return result


def process(args, context, branch, versions):
    folder, name = PREFIXES[branch]
    out = context["run"] / folder
    out.mkdir(exist_ok=True)
    prefix = out / name
    marker = Path(str(prefix)+".complete.json")
    with locked(prefix):
        if not args.force and not marker.exists() and branch == "target-only" and legacy_target_valid(context, prefix, args):
            print(f"[REUSE-LEGACY-TARGET] {prefix}.summary.tsv (generation checked; historical reference hash unavailable)")
            return
        r1, r2, pairs, qc_audit = inputs(context, branch)
        signature = dict(schema=1, branch=branch, generation=context["generation"],
            reference_sha256=context["reference_sha256"], reference_dictionary=context["refs"],
            inputs=[identity(p) for p in (r1, r2) if p], input_pairs=pairs,
            target_pairs=context["target"], total_pairs=context["total"], readlen=context["readlen"],
            target_abundance=context["row"].get("target_abundance", ""),
            mapping=["-ax", "sr", "--secondary=no"], coverage="samtools coverage defaults", **qc_audit, **versions)
        if not args.force and marker.exists():
            saved = json.loads(marker.read_text())
            if saved["signature"] != signature:
                raise ValueError(f"Stale {branch} result: inputs/reference/options changed; preserve or use --force: {prefix}")
            for suffix, checksum in saved["outputs"].items():
                if not Path(str(prefix)+suffix).is_file() or sha(str(prefix)+suffix) != checksum:
                    raise ValueError(f"Missing/changed {branch} output {suffix}; use --force to rebuild this branch")
            if args.make_bins and saved.get("bin_size") != args.bin_size:
                raise ValueError(f"Requested bins differ/missing for {branch}; use --force or original bin settings")
            if saved["keep_bam"]:
                bam = Path(str(prefix)+".bam")
                if identity(bam) != saved["bam_identity"] or not Path(str(bam)+".bai").is_file():
                    raise ValueError("Missing/changed retained BAM; use --force: " + str(bam))
                run([args.samtools, "quickcheck", "-v", bam])
            elif args.keep_bam:
                print(f"[NOTE] BAM intentionally removed; keeping completed {branch} summary")
            print(f"[SKIP-{branch.upper()}] fingerprint-verified complete output: {prefix}.summary.tsv")
            return
        if not args.force and Path(str(prefix)+".summary.tsv").exists():
            raise ValueError(f"Unverified/incomplete existing {branch} summary; preserve or use --force: {prefix}")
        if branch == "target-only" and pairs and count_pairs(r1, r2) != pairs:
            raise ValueError("Target-only FASTQ pair count differs from design; rerun Step2")
        print(f"[MAP-{branch.upper()}] pairs={pairs} reference={context['reference']}", flush=True)
        with tempfile.TemporaryDirectory(prefix="."+name+"-", dir=out) as temporary:
            stage = Path(temporary) / name
            try:
                map_reads(args, context, r1, r2, stage, pairs)
                if args.make_bins:
                    make_bins(args, context, stage)
                write_table(str(stage)+".summary.tsv", [summary(context, branch, stage, prefix, r1, r2, pairs, args.make_bins)])
            except Exception:
                log = Path(str(stage)+".minimap2.log")
                if log.exists():
                    shutil.copy2(log, str(prefix)+".last_failure.log")
                raise
            for p in Path(temporary).iterdir():
                os.replace(p, out / p.name)
        if not args.make_bins:
            # A forced no-bin rebuild must not leave an older generation's bins.
            Path(str(prefix)+".bins.tsv").unlink(missing_ok=True)
            for previous in out.glob(name+".windows.*.bed"):
                previous.unlink()
        if not args.keep_bam:
            Path(str(prefix)+".bam").unlink()
            Path(str(prefix)+".bam.bai").unlink()
        suffixes = [".summary.tsv", ".coverage.tsv", ".idxstats.tsv", ".flagstat.txt"]
        if args.make_bins:
            suffixes.append(".bins.tsv")
        complete = dict(signature=signature, outputs={s: sha(str(prefix)+s) for s in suffixes},
                        bin_size=args.bin_size if args.make_bins else None, keep_bam=args.keep_bam,
                        bam_identity=identity(Path(str(prefix)+".bam")) if args.keep_bam else None)
        tmp = Path(str(marker)+f".tmp.{os.getpid()}")
        tmp.write_text(json.dumps(complete, indent=2)+"\n")
        os.replace(tmp, marker)
        Path(str(prefix)+".mix_generation.txt").write_text(context["generation"]+"\n")
        print(f"[DONE-{branch.upper()}] {prefix}.summary.tsv", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan")
    parser.add_argument("row", type=int)
    parser.add_argument("-w", "--wd", required=True, type=Path)
    parser.add_argument("--target-genome")
    parser.add_argument("--root", default="temp/mycospike_permutation")
    parser.add_argument("--read-set", choices=("both", "mixed", "target-only"), default=os.getenv("STEP5_READ_SET", "both"))
    parser.add_argument("--make-bins", action="store_true")
    parser.add_argument("--bin-size", type=int, default=10000)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--readlen", type=int, default=150)
    parser.add_argument("--keep-bam", dest="keep_bam", action="store_true", default=True)
    parser.add_argument("--remove-bam", dest="keep_bam", action="store_false")
    parser.add_argument("--threads", "-t", type=int, default=int(os.getenv("THREADS", "8")))
    parser.add_argument("--minimap2", default=os.getenv("MINIMAP2_BIN", "minimap2"))
    parser.add_argument("--samtools", default=os.getenv("SAMTOOLS_BIN", "samtools"))
    args = parser.parse_args()
    if min(args.row, args.threads, args.bin_size, args.readlen) <= 0 or args.read_set not in ("both", "mixed", "target-only"):
        parser.error("Row, threads, readlen and bin size must be positive; check STEP5_READ_SET")
    try:
        context = read_context(args)
        versions = dict(minimap2=tool_version(args.minimap2), samtools=tool_version(args.samtools))
        branches = ("target-only", "mixed") if args.read_set == "both" else (args.read_set,)
        for branch in branches:
            process(args, context, branch, versions)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, "[ERROR] " + str(error) + "\n")


if __name__ == "__main__":
    main()
