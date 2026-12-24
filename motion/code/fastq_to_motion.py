#!/usr/bin/env python3
"""FASTQ -> Q20/index consensus CSV -> unmodified v4 decoder -> four frames.

Default: use sample 123 in the NCBI directory next to the repository.
Run --help for explicit input/output paths. No paired-end merging, reference
base filling, external erasure correction, or game success/failure simulation.
"""
from pathlib import Path
from datetime import datetime
import argparse
import contextlib
import csv
import hashlib
import importlib.util
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'vendor'))
from fastq_preprocess import analyze_sample, F, R, NAMES, DNA

BONES = [[0, 1], [1, 4], [1, 2], [1, 3], [4, 5], [4, 6], [5, 7], [6, 8]]


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2,
        default=lambda x: x.item() if isinstance(x, np.generic) else str(x)) + '\n')


def draw_keyframes(result, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 4, figsize=(10, 10), layout='constrained')
    fig.suptitle(f"Sample {result['sample']}: NGS-decoded keyframes\n"
        f"Observed order: {result['observed_order']} | Raw v4 decoder coordinates", fontsize=15)
    for row, name in enumerate(NAMES):
        frames = np.array(result['motions'][name]['raw_decoder_frames'])
        for col, points in enumerate(frames):
            ax = axes[row, col]
            for a, b in BONES:
                ax.plot(points[[a, b], 0], points[[a, b], 1], color='#245baa', linewidth=2)
            ax.scatter(points[:, 0], points[:, 1], s=20, color='#d83b32', zorder=3)
            ax.set(xlim=(10, 80), ylim=(-10, 180), xticks=[20, 45, 70], yticks=[0, 50, 100, 150])
            ax.set_aspect('equal')
            ax.grid(alpha=.15)
            ax.set_title(f'{name} | Frame {col+1}', fontsize=10)
            if col == 0:
                ax.set_ylabel('Decoded y')
            if row == 2:
                ax.set_xlabel('Decoded x')
            ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(output, dpi=180, facecolor='white')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', default='123', help='Display label; observed order is determined from reads')
    parser.add_argument('--r1', type=Path, help='Explicit first FASTQ or FASTQ.gz')
    parser.add_argument('--r2', type=Path, help='Explicit second FASTQ or FASTQ.gz')
    parser.add_argument('--output', type=Path, help='New or empty output directory')
    parser.add_argument('--decoder', type=Path, default=HERE / 'dna_decode_100bp_v4.py')
    parser.add_argument('--reference', type=Path, default=HERE.parent / 'inputs/motion_info.json',
                        help='Only for validation AFTER decoding')
    parser.add_argument('--no-reference', action='store_true', help='Skip design-coordinate comparison')
    parser.add_argument('--no-plot', action='store_true', help='Skip PNG; only numpy is then required')
    parser.add_argument('--limit', type=int, default=0, help='Diagnostic prefix per file; 0 processes both full files')
    args = parser.parse_args()
    if args.limit < 0:
        parser.error('--limit must be >=0')
    if bool(args.r1) != bool(args.r2):
        parser.error('Specify --r1 and --r2 together')
    if args.r1:
        paths = [args.r1.expanduser().resolve(), args.r2.expanduser().resolve()]
    else:
        names = {'123': ['123_R1.fastq.gz', '123_R2.fastq.gz'],
                 '132': ['132_R1.fastq.gz', '132_R2.fastq.gz']}[args.sample]
        paths = [(HERE.parents[2] / 'NCBI' / name).resolve() for name in names]
    if paths[0] == paths[1]:
        parser.error('The two input files must be different')
    for path in paths + [args.decoder]:
        if not path.is_file():
            parser.error(f'File not found: {path}')
    reference = None
    if not args.no_reference:
        reference = json.loads(args.reference.read_text())
    output = (args.output or HERE / 'results' /
              f"sample_{args.sample}_{datetime.now():%Y%m%d_%H%M%S_%f}").expanduser().resolve()
    if output.exists() and any(output.iterdir()):
        parser.error(f'Output directory is not empty: {output}')
    output.mkdir(parents=True, exist_ok=True)
    consensus_dir, decoded_dir = output / 'consensus', output / 'decoded'
    consensus_dir.mkdir()
    decoded_dir.mkdir()
    initial_stats = [(p.stat().st_size, p.stat().st_mtime_ns) for p in paths]
    decoder_path = args.decoder.expanduser().resolve()
    decoder_hash = sha256(decoder_path)
    spec = importlib.util.spec_from_file_location('original_v4_decoder', decoder_path)
    decoder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(decoder)

    print('Processing full FASTQs.' if args.limit == 0 else f'DIAGNOSTIC: first {args.limit} records per file.', flush=True)
    extraction, votes = analyze_sample(args.sample, paths, args.limit, output)
    save_json(output / 'extraction.json', extraction)
    result = {'sample': args.sample, 'observed_order': extraction['dominant_observed_order'],
        'raw_read_observations': extraction['raw_reads'], 'extraction': extraction,
        'scope': 'full files' if args.limit == 0 else f'first {args.limit} records per file',
        'preprocessing': {'primer_matching': 'Exact six primers, both orientations; F1 at offsets 0..3',
            'block_lengths': 'Three nonoverlapping 100 nt blocks',
            'payload_filter': 'Each 60 nt payload independently: all Phred+33 Q>=20; A/C/G/T only',
            'oligo_index': 'Embedded 5-bit index, retain 1..28; group within observed order and motion',
            'consensus': 'Per-position majority; ties resolved deterministically in A,T,G,C order and counted',
            'external_erasure_or_xor_repair': False, 'paired_end_merge': False,
            'reference_bases_inserted': 0},
        'bones_zero_based': BONES, 'motions': {}, 'provenance': {
            'decoder_path': str(decoder_path), 'decoder_sha256': decoder_hash,
            'runner_sha256': sha256(Path(__file__)),
            'preprocessor_sha256': sha256(HERE / 'fastq_preprocess.py'),
            'reference_use': 'Validation only after decoding' if reference else 'No reference comparison',
            'input_files': []}}
    if reference:
        result['provenance']['reference_sha256'] = sha256(args.reference)
    diagnostics = []
    with (output / 'decoder_log.txt').open('w') as log:
        for i, name in enumerate(NAMES):
            counts = votes[i, 1:29]
            coverage = counts.sum(axis=2)
            if np.any(coverage == 0):
                missing = (np.where(coverage.min(axis=1) == 0)[0] + 1).tolist()
                raise ValueError(f'{name}: no observed bases at oligo indices {missing}; no bases invented')
            support = counts.max(axis=2) / coverage
            ties = (counts == counts.max(axis=2, keepdims=True)).sum(axis=2) > 1
            payloads = [DNA[row].tobytes().decode() for row in counts.argmax(axis=2)]
            sequences = [F[i].decode() + p + R[i].decode() for p in payloads]
            csv_path = consensus_dir / f'{name}.csv'
            csv_path.write_text('\n'.join(sequences) + '\n')
            for idx in range(28):
                diagnostics.append([name, idx+1, int(coverage[idx, 0]),
                                    float(support[idx].min()), int(ties[idx].sum())])
            with contextlib.redirect_stdout(log):
                print(f'\n=== {name} ===')
                p2, p3, connectivity, stats = decoder.decode_motion(str(csv_path), verbose=True)
            if p2.shape != (36, 2) or p3.shape != (36, 3):
                raise ValueError(f'{name}: unexpected decoded coordinate dimensions')
            if not np.all(np.isfinite(p3)) or not np.all(p3[:, 2] == p3[0, 2]):
                raise ValueError(f'{name}: invalid coordinates or nonconstant dummy-z column')
            shift = float(p3[0, 2])
            raw_frames = p2.reshape(4, 9, 2)
            frames = (p2 - shift).reshape(4, 9, 2)
            np.savez_compressed(decoded_dir / f'{name}.npz', points_2d=p2, points_3d=p3,
                connects=connectivity, raw_frames=raw_frames, frames=frames, coordinate_offset=shift)
            motion = {'input_csv': str(csv_path), 'decoder_stats': stats,
                'raw_decoder_frames': raw_frames.tolist(), 'offset_removed_frames': frames.tolist(),
                'constant_coordinate_offset': shift, 'frame_count': 4, 'joints_per_frame': 9,
                'coverage_per_index': coverage[:, 0].tolist(),
                'min_base_support_per_index': support.min(axis=1).tolist(),
                'tied_consensus_base_positions_per_index': ties.sum(axis=1).tolist()}
            if reference:
                truth = np.array(reference['motions'][name]['keyframe_points'])
                if truth.shape != frames.shape:
                    raise ValueError(f'{name}: reference shape mismatch')
                motion['max_abs_error_after_common_offset_removal'] = float(np.abs(frames-truth).max())
                motion['coordinate_rmse'] = float(np.sqrt(np.mean((frames-truth)**2)))
            result['motions'][name] = motion
            print(name, '4 frames x 9 joints; RS corrected symbols:', stats['rs_errors_corrected'],
                  '; RS failed rows before XOR:', stats['rs_failed_sequences'],
                  '; coordinate max error:', motion.get('max_abs_error_after_common_offset_removal', 'not compared'), flush=True)
    with (output / 'consensus_support.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['motion', 'oligo_index', 'read_observations', 'minimum_base_support', 'tied_base_positions'])
        writer.writerows(diagnostics)
    for p, initial in zip(paths, initial_stats):
        if initial != (p.stat().st_size, p.stat().st_mtime_ns):
            raise RuntimeError(f'Input changed during processing: {p}')
        result['provenance']['input_files'].append({'path': str(p), 'sha256': sha256(p), 'size_bytes': p.stat().st_size})
    if sha256(decoder_path) != decoder_hash:
        raise RuntimeError('Decoder source changed during execution')
    if reference:
        result['all_coordinates_match_reference'] = all(
            m['max_abs_error_after_common_offset_removal'] == 0 for m in result['motions'].values())
    save_json(output / 'analysis.json', result)
    if not args.no_plot:
        draw_keyframes(result, output / 'decoded_keyframes.png')
    print('Observed order:', result['observed_order'], '| read observations:', result['raw_read_observations'])
    print('Results:', output)
    if reference and not result['all_coordinates_match_reference']:
        raise SystemExit('Coordinates were decoded but do NOT match the supplied design. See analysis.json.')


if __name__ == '__main__':
    main()
