#!/usr/bin/env python3
"""Collect a complete figure bundle or an audited partial export of Step3–5 outputs."""

import argparse
from contextlib import contextmanager
from collections import Counter
import csv
import hashlib
import json
import re
import shutil
import tempfile
import uuid
import zlib
from pathlib import Path

from mycospike_prepare_alignment_inputs import (
    build_alignment_bundle, depth_stats, fasta, input_file, paf_stats, validated_sites,
)
from mycospike_collect_afum_genome_cov import validated_mixed_row
from mycospike_gene_evidence import marker_path, mix_generation, validate_base_table, validated_evidence


OUTPUT_MARKER = ".mycospike_figure_data.json"
COMPLETE_KIND = "mycospike_figure_data"
PARTIAL_KIND = "mycospike_partial_figure_data"


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def inventory(path):
    result = {}
    for item in sorted(Path(path).rglob("*")):
        if item.is_symlink():
            raise ValueError("Output symlinks are not supported: " + str(item))
        if item.is_file() and item.name != OUTPUT_MARKER:
            result[item.relative_to(path).as_posix()] = digest(item)
    return result


def check_output(path, kind=COMPLETE_KIND):
    path = Path(path)
    if path.is_symlink():
        raise ValueError("Output directory cannot be a symlink: " + str(path))
    if not path.exists():
        return
    marker = path / OUTPUT_MARKER
    if not marker.is_file():
        raise ValueError("Existing figure_data is unmanaged; preserve/move it aside first: " + str(path))
    saved = json.loads(marker.read_text(encoding="utf-8"))
    if saved.get("kind") != kind:
        raise ValueError("Existing output belongs to a different collection mode: " + str(path))
    if saved.get("sha256") != inventory(path):
        raise ValueError("figure_data contains added, changed or missing files; preserve/move it aside first: " + str(path))


@contextmanager
def managed_output(path, kind=COMPLETE_KIND):
    path = Path(path).absolute()
    path.parent.mkdir(parents=True, exist_ok=True)
    lock = path.with_name(path.name + ".lock")
    try:
        lock.mkdir()
    except FileExistsError:
        raise ValueError("Output is locked: " + str(lock)) from None
    try:
        check_output(path, kind)
        with tempfile.TemporaryDirectory(prefix="." + path.name + "-stage-", dir=path.parent) as tmp:
            stage = Path(tmp) / "output"
            stage.mkdir()
            yield stage
            (stage / OUTPUT_MARKER).write_text(
                json.dumps({"kind": kind, "sha256": inventory(stage)}, indent=2) + "\n",
                encoding="utf-8",
            )
            check_output(path, kind)
            backup = path.with_name("." + path.name + "-previous-" + uuid.uuid4().hex)
            had_old = path.exists()
            if had_old:
                path.rename(backup)
            try:
                stage.rename(path)
            except OSError:
                if had_old:
                    backup.rename(path)
                raise
            if had_old:
                shutil.rmtree(backup)
    finally:
        lock.rmdir()


def read_tsv(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError("Missing/empty table: " + str(path))
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def exact_summary(path, expected_ids):
    rows = read_tsv(path)
    if not rows or "RunID" not in rows[0]:
        raise ValueError("Summary lacks RunID: " + str(path))
    ids = [row["RunID"] for row in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate RunID in summary: " + str(path))
    missing = sorted(set(expected_ids) - set(ids))
    extra = sorted(set(ids) - set(expected_ids))
    if missing or extra or len(ids) != len(expected_ids):
        raise ValueError(f"Incomplete summary {path}: missing={missing}; extra={extra}")
    order = {value: index for index, value in enumerate(expected_ids)}
    return sorted(rows, key=lambda row: order[row["RunID"]])


def build_manifest(root):
    rows = []
    for path in sorted(Path(root).rglob("*")):
        if path.is_file() and path.name not in {OUTPUT_MARKER, "FILE_MANIFEST.tsv", "COMPLETE.json"}:
            rows.append({
                "relative_path": path.relative_to(root).as_posix(),
                "bytes": path.stat().st_size,
                "sha256": digest(path),
            })
    return rows


def collect_partial(stage, wd, root, plan_path, plan, args):
    """Collect each available input independently and report absent/invalid files.

    Inputs are current-plan rows and per-run pipeline outputs (not older merged
    tables). Raw evidence keeps its relative path within each run. No synthetic
    summary rows, plot manifest or full-cohort COMPLETE.json are produced.
    """
    header, sequence = fasta(args.gene)
    ref, size = header.split()[0], len(sequence)
    ref_sha = hashlib.sha256(sequence.encode()).hexdigest()
    metadata = stage / "metadata"
    metadata.mkdir()
    shutil.copy2(plan_path, metadata / "selected_plan.tsv")
    shutil.copy2(args.gene, metadata / "target_gene.fasta")
    version = (Path(__file__).resolve().parents[1] / "VERSION")
    if version.is_file():
        shutil.copy2(version, metadata / "pipeline_VERSION")
    if args.sites:
        sites, audit = validated_sites(args.gene, args.sites, args.catalogue)
        write_tsv(metadata / "site_annotation_audit.tsv", audit, ["label", "status", "reason"])
        if sites:
            write_tsv(metadata / "CYP51A_FungAMR_sites.tsv", sites, list(sites[0]))
        shutil.copy2(args.sites, metadata / "source_sites.tsv")
        shutil.copy2(args.catalogue, metadata / "source_catalogue.tsv")

    audit = []
    tables = {
        "contig_gene_mapping.tsv": [],
        "mycospike_reads_to_gene_depth_summary.tsv": [],
        "mycospike_target_only_reads_to_gene_depth_summary.tsv": [],
        "mycospike_afum_target_reads_genome_coverage_summary.tsv": [],
        "mycospike_afum_mixed_reads_genome_coverage_summary.tsv": [],
    }
    mixed_stem = "mixed_readmap/afum_mixed_reads_to_genome"
    # Mixed genome coverage was not present in all historical workflows.
    # Once it appears in a selected run, audit it across the entire plan.
    mixed_expected = any(any((root / row["run_id"] / mixed_stem).parent.glob(
        "afum_mixed_reads_to_genome.*")) for row in plan)

    def copy(source, destination):
        if destination.exists():
            raise ValueError("Duplicate partial output: " + str(destination))
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)

    for entry in plan:
        rid = entry["run_id"]
        run = root / rid
        run_output = stage / "runs" / f"row_{int(entry['run_index']):05d}"

        def include(component, relative, verify, required=True, allow_empty=False, sidecar=None):
            path = run / relative
            row = dict(RunIndex=entry["run_index"], RunID=rid, Component=component,
                       Required="Y" if required else "N", SourcePath=str(path), BundlePath="NA", Detail="")
            value = None
            try:
                if not path.exists():
                    row["Status"] = "MISSING" if required else "NOT_OBSERVED"
                elif not path.is_file():
                    raise ValueError("Expected a regular file")
                elif not path.stat().st_size and not allow_empty:
                    row["Status"] = "EMPTY"
                else:
                    value = verify(path)
                    row["Status"] = "COLLECTED"
            except FileNotFoundError as error:
                # An evidence or completion sidecar can be missing even though
                # its data file exists. Record the exact dependency in Detail.
                row.update(Status="MISSING", Detail=str(error))
            except (ValueError, OSError, KeyError, TypeError, EOFError, zlib.error) as error:
                row.update(Status="INVALID", Detail=str(error))
            if row["Status"] == "COLLECTED":
                destination = run_output / relative
                copy(path, destination)
                if sidecar:
                    extra = sidecar(path)
                    copy(extra, destination.with_name(extra.name))
                row["BundlePath"] = destination.relative_to(stage).as_posix()
            audit.append(row)
            return value if row["Status"] == "COLLECTED" else None

        def one_summary(path, read=read_tsv):
            rows = read(path)
            if len(rows) != 1 or rows[0].get("RunID") != rid or None in rows[0] or any(v is None for v in rows[0].values()):
                raise ValueError("Expected a single well-formed summary for " + rid)
            return rows[0]

        def add_summary(name, row):
            if row is not None:
                tables[name].append(dict(row, RunID=rid, RunIndex=entry["run_index"]))

        def gene_summary(path):
            rows = [r for r in read_tsv(path) if r.get("TargetType") == "GENE"]
            if len(rows) != 1 or rows[0].get("HasHit") not in {"Y", "N"} or None in rows[0] or any(v is None for v in rows[0].values()):
                raise ValueError("Expected one well-formed GENE row with HasHit=Y/N")
            return rows[0]

        gene = include("step3_gene_summary", "map/target_call_summary.tsv", gene_summary)
        add_summary("contig_gene_mapping.tsv", gene)

        def contig_paf(path):
            if path.stat().st_size == 0 and (gene is None or gene["HasHit"] != "N"):
                raise ValueError("Empty contig PAF without a matching HasHit=N summary")
            paf_stats(path, ref, size, min_mapq=20)

        include("step3_contig_paf", "asm/contigs.fasta.to_GENE.paf", contig_paf, allow_empty=True)
        for component, prefix in (("step4_mixed_gene", "reads_to_GENE"),
                                  ("step4_target_only_gene", "target_only_reads_to_GENE")):
            stem = "readmap/" + prefix
            target = "target_only_" if prefix.startswith("target_only_") else ""
            add_summary(f"mycospike_{target}reads_to_gene_depth_summary.tsv",
                        include(component + "_summary", stem + ".coverage_summary.tsv", one_summary))
            include(component + "_depth", stem + ".depth.tsv", lambda p: depth_stats(p, ref, size))
            include(component + "_paf", stem + ".paf.gz", lambda p: paf_stats(p, ref, size))

        target_stem = "target_readmap/afum_target_reads_to_genome"
        add_summary("mycospike_afum_target_reads_genome_coverage_summary.tsv",
                    include("step5_target_genome_summary", target_stem + ".summary.tsv", one_summary))
        include("step5_target_genome_bins", target_stem + ".bins.tsv", lambda p: None)

        mixed = include("step5_mixed_genome_summary", mixed_stem + ".summary.tsv",
                        lambda p: one_summary(p, lambda p: [validated_mixed_row(p)]),
                        required=mixed_expected,
                        sidecar=lambda p: p.with_name("afum_mixed_reads_to_genome.complete.json"))
        add_summary("mycospike_afum_mixed_reads_genome_coverage_summary.tsv", mixed)
        if mixed is not None:
            for suffix in (".bins.tsv", ".coverage.tsv"):
                include("step5_mixed_genome" + suffix.removesuffix(".tsv").replace(".", "_"),
                        mixed_stem + suffix, lambda p: None, required=False)

        def check_evidence(path):
            signature = validated_evidence(path, ref_sha, ref)
            generation = mix_generation(run)
            if generation and signature.get("generation") and signature["generation"] != generation:
                raise ValueError("Base-evidence generation disagrees with the current mix")
            if path.name.endswith(".paf"):
                paf_stats(path, ref, size)
            else:
                validate_base_table(path, ref, sequence, signature)

        evidence = ["asm/contigs.fasta.to_GENE.cs.paf"]
        evidence.extend(f"readmap/{prefix}.base_counts.{level}.tsv.gz"
                        for prefix in ("reads_to_GENE", "target_only_reads_to_GENE")
                        for level in ("raw", "q20"))
        for relative in evidence:
            include("base_evidence", relative, check_evidence, required=args.require_base_evidence,
                    allow_empty=relative.endswith(".paf"), sidecar=marker_path)

    summaries = stage / "summaries"
    summaries.mkdir()
    for name, rows in tables.items():
        # Keep the native fields while allowing legacy and new columns to coexist.
        if rows:
            fields = list(dict.fromkeys(key for row in rows for key in row))
            write_tsv(summaries / name, rows, fields)
    missing = [row for row in audit if row["Status"] in {"MISSING", "EMPTY", "INVALID"}]
    fields = list(audit[0])
    write_tsv(stage / "collection_status.tsv", audit, fields)
    write_tsv(stage / "missing_results.tsv", missing, fields)
    counts = dict(Counter(row["Status"] for row in audit))
    blocked = {row["RunID"] for row in missing if row["Required"] == "Y"}
    with (stage / "collection.log").open("w", encoding="utf-8", newline="\n") as log:
        print(f"[PARTIAL] planned={len(plan)} runs_missing_required={len(blocked)} {counts}", file=log)
        for row in missing:
            print(f"[{row['Status']}] run={row['RunID']} component={row['Component']} "
                  f"path={row['SourcePath']} {row['Detail']}", file=log)
    files = build_manifest(stage)
    write_tsv(stage / "FILE_MANIFEST.tsv", files, ["relative_path", "bytes", "sha256"])
    report = dict(kind=PARTIAL_KIND, planned_runs=len(plan),
                  runs_with_available_files=len({r["RunID"] for r in audit if r["Status"] == "COLLECTED"}),
                  runs_missing_required=len(blocked), mixed_genome_expected=mixed_expected,
                  summary_rows={name: len(rows) for name, rows in tables.items()}, status_counts=counts,
                  source_workdir=str(wd), plan=str(plan_path),
                  file_manifest_sha256=digest(stage / "FILE_MANIFEST.tsv"))
    (stage / "PARTIAL.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wd", required=True, type=Path)
    parser.add_argument("--plan", default="input/mycospike/mycospike_permutation_plan.tsv")
    parser.add_argument("--root", default="temp/mycospike_permutation")
    parser.add_argument("--gene", required=True, type=input_file)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--sites", type=input_file)
    parser.add_argument("--catalogue", type=input_file)
    parser.add_argument("--require-base-evidence", action="store_true")
    parser.add_argument("--allow-partial", action="store_true",
                        help="Audit and export available per-run files to figure_data_partial by default")
    args = parser.parse_args()
    if bool(args.sites) != bool(args.catalogue):
        parser.error("Use --sites and --catalogue together")

    wd = args.wd.resolve()
    plan_path = Path(args.plan)
    if not plan_path.is_absolute():
        plan_path = wd / plan_path
    root = Path(args.root)
    if not root.is_absolute():
        root = wd / root
    default_out = wd / ("figure_data_partial" if args.allow_partial else "figure_data")
    out = args.out.absolute() if args.out else default_out
    plan = read_tsv(plan_path)
    expected_ids = [row.get("run_id", "") for row in plan]
    indices = [row.get("run_index", "") for row in plan]
    if not plan or any(not value for value in expected_ids + indices):
        parser.error("Plan requires non-empty run_id and run_index")
    if len(expected_ids) != len(set(expected_ids)) or len(indices) != len(set(indices)):
        parser.error("Duplicate plan run_id/run_index")

    if args.allow_partial:
        if (any(not re.fullmatch(r"[A-Za-z0-9_.-]+", rid) or rid in {".", ".."} for rid in expected_ids)
            or any(not re.fullmatch(r"[1-9][0-9]*", value) for value in indices)):
            parser.error("Invalid plan run_id/run_index")
        if out.resolve() == (wd / "figure_data").resolve():
            parser.error("Use a separate output directory for --allow-partial")
        sources = [root, wd / "result", plan_path, args.gene, args.sites, args.catalogue]
        if any(path and (Path(path).resolve().is_relative_to(out.resolve()) or
                         out.resolve().is_relative_to(Path(path).resolve())) for path in sources):
            parser.error("Partial output must not overlap inputs or the source result directory")
        try:
            with managed_output(out, PARTIAL_KIND) as stage:
                report = collect_partial(stage, wd, root, plan_path, plan, args)
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
        print(f"[PARTIAL] planned={len(plan)} with_files={report['runs_with_available_files']} "
              f"missing_required={report['runs_missing_required']} {report['status_counts']}")
        print(f"[PARTIAL] Missing/invalid: {out / 'missing_results.tsv'}; log: {out / 'collection.log'}")
        return

    summaries = {
        "contig_mapping/mycospike_target_gene_map_merged.tsv": wd / "result/mycospike_target_gene_map_merged.tsv",
        "read_to_gene/mycospike_reads_to_gene_depth_summary.tsv": wd / "result/mycospike_reads_to_gene_depth_summary.tsv",
        "read_to_gene/mycospike_target_only_reads_to_gene_depth_summary.tsv": wd / "result/mycospike_target_only_reads_to_gene_depth_summary.tsv",
        "target_genome/mycospike_afum_target_reads_genome_coverage_summary.tsv": wd / "result/mycospike_afum_target_reads_genome_coverage_summary.tsv",
    }
    mixed_summary = wd / "result/mycospike_afum_mixed_reads_genome_coverage_summary.tsv"
    mixed_sources = list(root.glob("*/mixed_readmap/afum_mixed_reads_to_genome.summary.tsv"))
    if mixed_sources or mixed_summary.is_file():
        # Keep old bundles collectable, but do not accept an incomplete new cohort.
        expected_mixed = {root / r["run_id"] / "mixed_readmap/afum_mixed_reads_to_genome.summary.tsv"
                          for r in plan}
        if not expected_mixed.issubset(set(mixed_sources)):
            parser.error("Incomplete mixed-QC genome mapping; finish Step5 for the selected plan first")
        summaries["mixed_genome/mycospike_afum_mixed_reads_genome_coverage_summary.tsv"] = mixed_summary
    checked = {relative: exact_summary(path, expected_ids) for relative, path in summaries.items()}
    if mixed_sources:
        try:
            per_run = {r["run_id"]: validated_mixed_row(root / r["run_id"] /
                       "mixed_readmap/afum_mixed_reads_to_genome.summary.tsv") for r in plan}
            for row in checked["mixed_genome/mycospike_afum_mixed_reads_genome_coverage_summary.tsv"]:
                if row != per_run[row["RunID"]]:
                    parser.error("Mixed genome merged table is stale; rerun mycospike_collect_supplementary_downstream.sh")
        except (ValueError, OSError, KeyError) as exc:
            parser.error(str(exc))

    try:
        check_output(out)
        with managed_output(out) as stage:
            (stage / "metadata").mkdir()
            shutil.copy2(plan_path, stage / "metadata/selected_plan.tsv")
            version_file = (Path(__file__).resolve().parents[1] / "VERSION")
            if version_file.is_file():
                shutil.copy2(version_file, stage / "metadata/pipeline_VERSION")
            for relative, source in summaries.items():
                destination = stage / relative
                destination.parent.mkdir(parents=True, exist_ok=True)
                write_tsv(destination, checked[relative], list(checked[relative][0]))

            alignment_out = stage / "CYP51A_alignment"
            run_count, site_count = build_alignment_bundle(
                wd, args.gene, alignment_out, "all", args.sites, args.catalogue, plan_path,
                require_base_evidence=args.require_base_evidence, root_path=root
            )

            for row in plan:
                plot_id = "row_" + str(int(row["run_index"])).zfill(5)
                source = root / row["run_id"] / "target_readmap/afum_target_reads_to_genome.bins.tsv"
                if not source.is_file() or source.stat().st_size == 0:
                    raise ValueError("Missing/empty target-genome bins: " + str(source))
                destination = stage / "target_genome" / plot_id / source.name
                destination.parent.mkdir(parents=True)
                shutil.copy2(source, destination)

            if mixed_sources:
                for row in plan:
                    plot_id = "row_" + str(int(row["run_index"])).zfill(5)
                    directory = root / row["run_id"] / "mixed_readmap"
                    # Summary is mandatory; bins are optional when --make-bins was not requested.
                    for suffix in ("bins.tsv", "complete.json", "coverage.tsv"):
                        source = directory / ("afum_mixed_reads_to_genome." + suffix)
                        if source.is_file():
                            destination = stage / "mixed_genome" / plot_id / source.name
                            destination.parent.mkdir(parents=True, exist_ok=True)
                            shutil.copy2(source, destination)

            files = build_manifest(stage)
            write_tsv(stage / "FILE_MANIFEST.tsv", files, ["relative_path", "bytes", "sha256"])
            manifest_sha256 = digest(stage / "FILE_MANIFEST.tsv")
            complete = {
                "kind": "mycospike_figure_data",
                "sample_count": len(plan),
                "mixed_genome_sample_count": len(plan) if mixed_sources else 0,
                "alignment_sample_count": run_count,
                "base_evidence_complete": json.loads((alignment_out / "COMPLETE.json").read_text())["base_evidence_complete"],
                "validated_site_count": site_count,
                "source_workdir": str(wd),
                "plan": str(plan_path),
                "gene": str(Path(args.gene).resolve()),
                "file_manifest_sha256": manifest_sha256,
            }
            (stage / "COMPLETE.json").write_text(json.dumps(complete, indent=2) + "\n", encoding="utf-8")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))

    print(f"[DONE] complete portable figure data: {out}")
    print(f"[DONE] samples={len(plan)} files={len(files)}")


if __name__ == "__main__":
    main()
