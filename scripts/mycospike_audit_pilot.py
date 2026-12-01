"""Read-only checks of the plan and outputs from the example runbook."""
import argparse
import csv
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wd", type=Path, required=True, help="Pilot work directory")
    wd = parser.parse_args().wd
    def rows(path):
        with path.open(newline='') as fh:
            return list(csv.DictReader(fh, delimiter='\t'))

    plan = rows(wd / 'input/mycospike/mycospike_permutation_plan.tsv')
    expected = {r['run_id'] for r in plan}
    assert len(expected) == len(plan), 'Duplicate run_id in plan'
    print('Expected samples:', len(expected))
    required = ['design/read_mix_audit.tsv', 'asm/contigs.fasta', 'map/target_call_summary.tsv',
                'readmap/reads_to_GENE.coverage_summary.tsv', 'readmap/reads_to_GENE.depth.tsv',
                'readmap/reads_to_GENE.paf.gz',
                'readmap/target_only_reads_to_GENE.coverage_summary.tsv',
                'readmap/target_only_reads_to_GENE.depth.tsv',
                'readmap/target_only_reads_to_GENE.paf.gz',
                'readmap/reads_to_GENE.base_counts.raw.tsv.gz',
                'readmap/reads_to_GENE.base_counts.q20.tsv.gz',
                'readmap/target_only_reads_to_GENE.base_counts.raw.tsv.gz',
                'readmap/target_only_reads_to_GENE.base_counts.q20.tsv.gz',
                'target_readmap/afum_target_reads_to_genome.summary.tsv',
                'target_readmap/afum_target_reads_to_genome.bins.tsv']
    missing_files = []
    for relative in required:
        found = 0
        for run_id in sorted(expected):
            path = wd / 'temp/mycospike_permutation' / run_id / relative
            if path.is_file() and path.stat().st_size > 0:
                found += 1
            else:
                missing_files.append(str(path))
        print(f'{relative}: {found}/{len(expected)}')
    for name in ['mycospike_target_gene_map_merged.tsv', 'mycospike_reads_to_gene_depth_summary.tsv',
                 'mycospike_target_only_reads_to_gene_depth_summary.tsv',
                 'mycospike_afum_target_reads_genome_coverage_summary.tsv']:
        table = rows(wd / 'result' / name)
        ids = [r['RunID'] for r in table]
        print(f'{name}: {len(ids)} rows; missing={sorted(expected-set(ids))}; extra={sorted(set(ids)-expected)}')
        assert set(ids) == expected and len(ids) == len(expected), 'Incomplete/duplicate summary: ' + name
    assert not missing_files, 'Missing output files:\n' + '\n'.join(missing_files)
    # cs PAF可为空（没有命中），但完成侧录必须非空。
    for run_id in sorted(expected):
        cs = wd / 'temp/mycospike_permutation' / run_id / 'asm/contigs.fasta.to_GENE.cs.paf'
        assert cs.is_file() and Path(str(cs) + '.evidence.json').is_file(), 'Missing completed cs PAF: ' + str(cs)

    print('\nRunID\tTargetPairsDesign\tTargetPairsFastq\tActual/Design')
    for r in rows(wd / 'result/mycospike_afum_target_reads_genome_coverage_summary.tsv'):
        try:
            designed, actual = float(r['TargetPairsDesign']), float(r['TargetPairsFastq'])
            ratio = actual / designed if designed > 0 else float('nan')
            print(f"{r['RunID']}\t{designed:g}\t{actual:g}\t{ratio:.4f}")
            assert actual == designed, f"Target pair mismatch for {r['RunID']}: {actual} != {designed}"
        except (KeyError, ValueError, TypeError):
            print('[WARN] Missing/non-numeric target read counts:', r['RunID'])
            raise

    for plan_row in plan:
        run_id = plan_row['run_id']
        run_dir = wd / 'temp/mycospike_permutation' / run_id
        with (run_dir / 'design/read_mix_audit.tsv').open(newline='') as fh:
            audit = {r['key']: r['value'] for r in csv.DictReader(fh, delimiter='\t')}
        total = int(round(float(plan_row['total_pairs'])))
        background = int(audit['background_pairs_written'])
        target = int(audit['target_pairs_written'])
        assert int(audit['total_pairs_written']) == total
        assert background + target == total
        assert int(audit['gzip_members_per_output']) == 1
        assert len(audit['mix_generation_id']) == 32
        fastp_json = run_dir / 'qc' / f"{plan_row['sample']}.Seed{plan_row['seed']}.fastp.json"
        report = json.loads(fastp_json.read_text())
        observed_reads = int(report['summary']['before_filtering']['total_reads'])
        assert observed_reads == 2 * total, f'fastp input mismatch for {run_id}: {observed_reads} != {2 * total}'
    print('[OK] Planned sample IDs and required output files are present.')
    print('[OK] Every target FASTQ count, mixed-read audit and fastp input count matches the plan.')


if __name__ == "__main__":
    main()
