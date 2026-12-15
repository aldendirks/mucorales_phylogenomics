#!/usr/bin/env python3

import csv
from pathlib import Path

from Bio import SeqIO # type: ignore

STATS_PATH = Path('/home/dirksa/projects/mucorales/stats')
BUSCO_PATH = STATS_PATH / 'busco'
QUAST_PATH = STATS_PATH / 'quast'
SEQS_PATH = Path('/home/dirksa/projects/mucorales/seqs')
RAW_PATH = SEQS_PATH / 'raw'
FLYE_PATH = SEQS_PATH / 'flye'
MITO_PATH = SEQS_PATH / 'mito'
SCRATCH_PATH = Path('/scr1/users/dirksa/mucorales')
NCBI_FCS_PATH = SCRATCH_PATH / 'fcs'

FLYE_INFO_FILE = 'assembly_info.txt'
FLYE_LOG_FILE = 'flye.log'  # contains "Mean coverage" information
ASSEMBLY_FILE = 'assembly.fasta'
FILTERED_ASSEMBLY_FILE = 'assembly_filtered_sorted.fasta'
MITO_LOG_FILE = 'get_org.log.txt'

HEADERS = [
    'run',
    'reads',
    'og_length_mbp',
    'og_num_contigs',
    'og_gc_content',
    'og_flye_coverage',
    # 'quast_og_length',
    # 'quast_og_num_contigs',
    # 'quast_og_gc_content',
    'quast_og_n50',
    'og_busco_summary',
    'og_busco_complete',
    'og_busco_fragmented',
    'og_busco_duplicated',
    'og_busco_missing',
    'num_circular',
    'mt_status',
    'mito_length_mbp',
    'mito_gc_content',
    'mt_coverage',
    'adaptor_length',
    'contam_length',
    'contamination',
    'fil_length_mbp',
    'fil_num_contigs',
    'fil_gc_content',
    # 'quast_fil_length',
    # 'quast_fil_num_contigs',
    # 'quast_fil_gc_content',
    'quast_fil_n50',
    'fil_busco_summary',
    'fil_busco_complete',
    'fil_busco_fragmented',
    'fil_busco_duplicated',
    'fil_busco_missing',
]
SUMMARY_FILE = STATS_PATH / 'summary.tsv'


def get_total_fasta_length(fasta_file_path):
    total_len = 0
    total_gc = 0
    for seq_record in SeqIO.parse(fasta_file_path, "fasta"):
        seq = str(seq_record.seq).upper()
        total_len += len(seq)
        total_gc += seq.count('G') + seq.count('C')
    gc = round((total_gc / total_len) * 100, 2) if total_len else 0.0
    if total_len > 5000000:
        total_len = round(total_len / 1000000, 2)  # convert to Mbp if > 5 million bp
    return total_len, gc


def count_circular_contigs(log_file_path):
    num_circular = 0
    with open(log_file_path) as f:
        for line in f:
            cols = line.split('\t')
            if len(cols) >= 4 and cols[3].strip() == 'Y':
                num_circular += 1
    return num_circular


def parse_mito_summary(run):
    run_dir = MITO_PATH / run
    log_file = run_dir / MITO_LOG_FILE
    complete_fasta = run_dir / "fungus_mt.complete.graph1.1.path_sequence.fasta"
    scaffolds_fasta = run_dir / "fungus_mt.scaffolds.graph1.1.path_sequence.fasta"

    mt_status = 'NA'
    mt_coverage = 'NA'
    mito_length = 'NA'
    mito_gc = 'NA'
    saw_disentangling_failure = False

    if log_file.exists():
        with open(log_file) as f:
            for line in f:
                if 'Average fungus_mt coverage' in line:
                    mt_coverage = line.split()[-1]
                elif 'Result status of fungus_mt:' in line:
                    mt_status = line.split(':')[-1].strip()
                elif 'Disentangling unsuccessful:' in line:
                    saw_disentangling_failure = True

    if mt_status == 'NA' and saw_disentangling_failure:
        mt_status = 'disentangling failed'

    preferred_fastas = [complete_fasta, scaffolds_fasta] if mt_status == 'circular genome' else [scaffolds_fasta, complete_fasta]
    for mito_fasta in preferred_fastas:
        if mito_fasta.exists():
            mito_length, mito_gc = get_total_fasta_length(mito_fasta)
            if mt_status == 'NA':
                mt_status = 'circular genome (inferred)' if mito_fasta == complete_fasta else 'scaffolds (inferred)'
            break

    return mt_status, mito_length, mito_gc, mt_coverage
    

def get_adaptor_contam_length(run):
    adaptor_fasta = NCBI_FCS_PATH / run / 'contam_adaptors.fasta'
    contam_fasta = NCBI_FCS_PATH / run / 'contam_gx.fasta'
    if not adaptor_fasta.exists():
        return 'NA'
    adaptor_length = sum(len(record.seq) for record in SeqIO.parse(adaptor_fasta, "fasta"))
    contam_length = sum(len(record.seq) for record in SeqIO.parse(contam_fasta, "fasta"))
    return adaptor_length, contam_length


def parse_busco_summary(summary_dir, run):
    busco_stats = {
        'summary': 'NA',
        'complete': 'NA',
        'fragmented': 'NA',
        'duplicated': 'NA',
        'missing': 'NA',
    }

    busco_files = sorted(summary_dir.glob(f'short_summary*{run}.txt'))
    if not busco_files:
        return busco_stats

    with open(busco_files[0]) as f:
        for line in f:
            if 'C:' in line:
                busco_stats['summary'] = line.strip()
            elif 'Complete and single-copy BUSCOs (S)' in line:
                busco_stats['complete'] = line.split()[0]
            elif 'Complete and duplicated BUSCOs (D)' in line:
                busco_stats['duplicated'] = line.split()[0]
            elif 'Fragmented BUSCOs (F)' in line:
                busco_stats['fragmented'] = line.split()[0]
            elif 'Missing BUSCOs (M)' in line:
                busco_stats['missing'] = line.split()[0]
                break

    return busco_stats


def get_fcs_species_names(run):
    has_non_comment_lines = False
    species_names = set()
    report_file = next((NCBI_FCS_PATH / run).glob('*.fcs_gx_report.txt'), None)
    if report_file is None:
        return has_non_comment_lines, []

    with open(report_file) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            has_non_comment_lines = True
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 8 and cols[7].strip():
                species_names.add(cols[7].strip())
    return has_non_comment_lines, sorted(species_names)


def write_summary_tsv(summary_by_run, output_file):
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(HEADERS)
        for run in sorted(summary_by_run):
            row = []
            for header in HEADERS:
                if header == 'run':
                    value = run
                else:
                    value = summary_by_run[run].get(header, '')
                if isinstance(value, list):
                    value = ';'.join(str(v) for v in value)
                row.append(value)
            writer.writerow(row)


def main():
    print('Starting genome summary analysis...')
    print(f'Reading runs from: {FLYE_PATH}')

    runs = sorted(run_dir.name for run_dir in FLYE_PATH.glob('F0*'))
    print(f'Found {len(runs)} runs: {runs}')

    all_runs_summary = {}

    for run in runs:
        print(f'Processing run: {run}')
        
        reads = [f.name for f in RAW_PATH.glob(f'{run.removesuffix("-combined")}*fastq.gz')]

        # Original Flye assembly stats
        og_fasta_file = FLYE_PATH / run / ASSEMBLY_FILE
        og_length_mbp, og_gc_content = get_total_fasta_length(og_fasta_file)
        og_num_contigs = sum(1 for _ in SeqIO.parse(og_fasta_file, "fasta"))
        og_flye_coverage = 'NA'
        log_file = FLYE_PATH / run / FLYE_LOG_FILE
        with open(log_file) as f:
            for line in f:
                if 'Mean coverage' in line:
                    og_flye_coverage = line.split()[-1]
                    break
        info_file = FLYE_PATH / run / FLYE_INFO_FILE
        num_circular = count_circular_contigs(info_file)
        quast_file = QUAST_PATH / 'flye' / run / 'report.tsv'
        with open(quast_file) as f:
            for line in f:
                if 'Total length (>= 0 bp)' in line:
                    quast_og_length = line.split()[-1]
                if '# contigs' in line:
                    quast_og_num_contigs = line.split()[-1]
                if 'GC (%)' in line:
                    quast_og_gc_content = line.split()[-1]
                if 'N50' in line:
                    quast_og_n50 = line.split()[-1]

        # Original assembly BUSCO results
        og_busco_stats = parse_busco_summary(BUSCO_PATH / 'summaries_chop_flye', run)
        og_busco_summary = og_busco_stats['summary']
        og_busco_complete = og_busco_stats['complete']
        og_busco_duplicated = og_busco_stats['duplicated']
        og_busco_fragmented = og_busco_stats['fragmented']
        og_busco_missing = og_busco_stats['missing']

        # Mitochondrial assembly stats
        mt_status, mito_length_mbp, mito_gc_content, mt_coverage = parse_mito_summary(run)
        
        # NCBI FCS adaptors and contamination
        adaptor_length, contam_length = get_adaptor_contam_length(run)
        has_non_comment_lines, species_names = get_fcs_species_names(run)
        contamination = species_names if has_non_comment_lines else 'NA'

        # Filtered assembly stats
        fil_fasta_file = FLYE_PATH / run / FILTERED_ASSEMBLY_FILE
        fil_length_mbp, fil_gc_content = get_total_fasta_length(fil_fasta_file)
        fil_num_contigs = sum(1 for _ in SeqIO.parse(fil_fasta_file, "fasta"))
        quast_file = QUAST_PATH / 'filtered' / run / 'report.tsv'
        with open(quast_file) as f:
            for line in f:
                if 'Total length (>= 0 bp)' in line:
                    quast_fil_length = line.split()[-1]
                if '# contigs' in line:
                    quast_fil_num_contigs = line.split()[-1]
                if 'GC (%)' in line:
                    quast_fil_gc_content = line.split()[-1]
                if 'N50' in line:
                    quast_fil_n50 = line.split()[-1]
        
        # Filtered assembly BUSCO results
        fil_busco_stats = parse_busco_summary(BUSCO_PATH / 'summaries_chop_filtered', run)
        fil_busco_summary = fil_busco_stats['summary']
        fil_busco_complete = fil_busco_stats['complete']
        fil_busco_duplicated = fil_busco_stats['duplicated']
        fil_busco_fragmented = fil_busco_stats['fragmented']
        fil_busco_missing = fil_busco_stats['missing']

        # Compile summary for this run
        run_summary = {
            'reads': reads,
            'og_length_mbp': og_length_mbp,
            'og_num_contigs': og_num_contigs,
            'og_flye_coverage': og_flye_coverage,
            'og_gc_content': og_gc_content,
            'quast_og_length': quast_og_length,
            'quast_og_num_contigs': quast_og_num_contigs,
            'quast_og_gc_content': quast_og_gc_content,
            'quast_og_n50': quast_og_n50,
            'og_busco_summary': og_busco_summary,
            'og_busco_complete': og_busco_complete,
            'og_busco_duplicated': og_busco_duplicated,
            'og_busco_fragmented': og_busco_fragmented,
            'og_busco_missing': og_busco_missing,
            'num_circular': num_circular,
            'mt_status': mt_status,
            'mito_length_mbp': mito_length_mbp,
            'mito_gc_content': mito_gc_content,
            'mt_coverage': mt_coverage,
            'adaptor_length': adaptor_length,
            'contam_length': contam_length,
            'contamination': contamination,
            'fil_length_mbp': fil_length_mbp,
            'fil_num_contigs': fil_num_contigs,
            'fil_gc_content': fil_gc_content,
            'quast_fil_length': quast_fil_length,
            'quast_fil_num_contigs': quast_fil_num_contigs,
            'quast_fil_gc_content': quast_fil_gc_content,
            'quast_fil_n50': quast_fil_n50,
            'fil_busco_summary': fil_busco_summary,
            'fil_busco_complete': fil_busco_complete,
            'fil_busco_duplicated': fil_busco_duplicated,
            'fil_busco_fragmented': fil_busco_fragmented,
            'fil_busco_missing': fil_busco_missing,
        }
        all_runs_summary[run] = run_summary

    print(f'\nProcessed {len(all_runs_summary)} runs successfully.')
    print('Writing summary table...')
    write_summary_tsv(all_runs_summary, SUMMARY_FILE)
    print(f'Wrote summary table: {SUMMARY_FILE}')
    print('Done!')


if __name__ == '__main__':
    main()

