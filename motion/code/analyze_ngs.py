#!/usr/bin/env python3
"""NGS reads -> index consensus -> supplied 100 bp v4 decoder -> joint coordinates.

Full R1/R2 files are processed independently (not molecule or replicate counts).
Exact six-primer matching, either orientation, F1 at offsets 0..3, three
nonoverlapping 100 nt blocks; each 60 nt payload must have all Q >= 20.
Consensus uses the embedded 5-bit index. Uncertain rows are erased and recovered
from structural padding and the encoded half-split XOR relation. All confident
rows pass RS and index checks; conflicts or unresolved bits stop reconstruction.
Design bases never fill observations. References are only post-decode checks.
"""
from pathlib import Path
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import importlib.util
import json
import sys
import time
import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'code/vendor'))
F = [b'TTCGTTCGTCGTTGATTGGT', b'AAATCCTTTGTGCCTGCCAT', b'AATCATGGCCTTCAAACCGT']
R = [b'AAACGGAGCCATGAGTTTGT', b'AAACTCAAGGCCGACCAATT', b'AACGCTCCGAAAGTCTTGTT']
NAMES = ['Walk', 'Crouch', 'Jump']
RC = bytes.maketrans(b'ACGTN', b'TGCAN')
DNA = np.frombuffer(b'ATGC', dtype=np.uint8)
LUT = np.full(256, 255, dtype=np.uint8)
LUT[DNA] = np.arange(4)


def get_blocks(sequence, quality):
    for orientation in [1, -1]:
        s = sequence if orientation == 1 else sequence.translate(RC)[::-1]
        if not 0 <= s.find(F[0]) <= 3:
            continue
        blocks = []
        for idx in range(3):
            start = s.find(F[idx])
            end = s.find(R[idx], start + 20) if start >= 0 else -1
            if start < 0 or end < 0:
                break
            blocks.append((start, end + 20, idx))
        if len(blocks) != 3:
            continue
        blocks.sort()
        if any(a[1] > b[0] for a, b in zip(blocks, blocks[1:])):
            continue
        q = quality if orientation == 1 else quality[::-1]
        return s, q, blocks, orientation
    return None


def vote_batch(payloads, votes, raw_indices):
    if not payloads:
        return
    raw = np.frombuffer(b''.join(payloads), dtype=np.uint8).reshape(-1, 60)
    codes = LUT[raw]
    if np.any(codes > 3):
        raise ValueError('Non-ACGT entered vote_batch')
    indices = ((codes[:, 25] & 1) + (codes[:, 26] >> 1) * 2 +
               (codes[:, 26] & 1) * 4 + (codes[:, 27] >> 1) * 8 +
               (codes[:, 27] & 1) * 16).astype(np.int64)
    raw_indices += np.bincount(indices, minlength=32)
    valid = (indices >= 1) & (indices <= 28)
    bins = indices[valid, None] * 240 + np.arange(60)[None, :] * 4 + codes[valid]
    votes += np.bincount(bins.ravel(), minlength=29 * 60 * 4).reshape(29, 60, 4)
    payloads.clear()


def analyze_sample(sample, paths, limit):
    started = time.time()
    # Arrays are allocated per observed assembly order, without assuming sample label.
    votes = defaultdict(lambda: np.zeros((3, 29, 60, 4), dtype=np.int64))
    raw_indices = defaultdict(lambda: np.zeros((3, 32), dtype=np.int64))
    buffer = defaultdict(lambda: [[], [], []])
    report = {'sample': sample, 'raw_reads': 0, 'complete_exact_primer_orders': Counter(),
              'all_three_100nt_orders': Counter(), 'payloads_q20_acgt': Counter(),
              'files': [], 'orientation': Counter()}
    for path in paths:
        count = 0
        with gzip.open(path, 'rb') as stream:
            while limit == 0 or count < limit:
                header = stream.readline()
                if not header:
                    break
                sequence = stream.readline().strip()
                plus = stream.readline()
                quality = stream.readline().strip()
                if not header.startswith(b'@') or not plus.startswith(b'+') or len(sequence) != len(quality):
                    raise ValueError(f'Invalid FASTQ: {path}, record {count + 1}')
                count += 1
                report['raw_reads'] += 1
                found = get_blocks(sequence, quality)
                if found is not None:
                    s, q, blocks, orientation = found
                    order = ''.join(str(idx + 1) for _, _, idx in blocks)
                    report['complete_exact_primer_orders'][order] += 1
                    report['orientation'][str(orientation)] += 1
                    if all(end - start == 100 for start, end, _ in blocks):
                        report['all_three_100nt_orders'][order] += 1
                        for start, end, idx in blocks:
                            payload = s[start + 20:end - 20]
                            pq = q[start + 20:end - 20]
                            if min(pq) >= 53 and all(b in b'ACGT' for b in payload):
                                report['payloads_q20_acgt'][f'{order}:{idx+1}'] += 1
                                buffer[order][idx].append(payload)
                                if len(buffer[order][idx]) >= 10000:
                                    vote_batch(buffer[order][idx], votes[order][idx], raw_indices[order][idx])
                if count % 500000 == 0:
                    print(sample, path.name, f'{count:,} reads', flush=True)
        report['files'].append({'path': str(path), 'size_bytes': path.stat().st_size,
                                'records_examined': count, 'scope': 'full file' if limit == 0 else f'first {limit} records'})
    for order, lists in buffer.items():
        for idx in range(3):
            vote_batch(lists[idx], votes[order][idx], raw_indices[order][idx])
    dominant = report['all_three_100nt_orders'].most_common(1)[0][0]
    report['dominant_observed_order'] = dominant
    report['elapsed_seconds'] = time.time() - started
    report['raw_index_counts_for_dominant_order'] = raw_indices[dominant].tolist()
    np.savez_compressed(BASE / 'results' / f'{sample}_base_votes.npz',
                        **{f'order_{order}': v for order, v in votes.items()})
    return report, votes[dominant]


def load_decoder():
    path = BASE / 'code/dna_decode_100bp_v4.py'
    spec = importlib.util.spec_from_file_location('supplied_decoder', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def repair_ngs_consensus(v, decoder, minimum_fraction=0.75):
    """Validate RS/index, mark uncertain rows as erasures, solve A XOR B = C.

    Never inserts reference bases. Known even/null padding is structural data.
    Conflicts or underdetermined bits fail rather than produce a motion.
    """
    coverage = v.sum(axis=2)
    fractions = v.max(axis=2) / np.maximum(coverage, 1)
    payloads = [DNA[row].tobytes().decode() for row in v.argmax(axis=2)]
    bits = decoder._dna_to_binary_matrix(payloads)
    rx, errors = decoder._rs_decode_matrix(bits, 56, 8, 64)
    indices = decoder._bi2de(rx[:, 51:56])
    valid = ((coverage.min(axis=1) >= 100) & (fractions.min(axis=1) >= minimum_fraction) &
             (errors >= 0) & (errors <= 4) & np.all((rx == 0) | (rx == 1), axis=1) &
             (indices == np.arange(1, 29)))
    if not valid[-1]:
        raise ValueError('NGS metadata row not confidently recovered')
    meta = rx[-1].astype(np.int8)
    # Parse the same structural metadata as the supplied decoder.
    meta_dna = ''.join('ATGC'[2 * int(meta[i]) + int(meta[i+1])] for i in range(0, 56, 2))
    delimiter = meta_dna.find('AAAA')
    if delimiter <= 0:
        raise ValueError('Metadata delimiter absent')
    key = int(decoder._bi2de(meta[:delimiter * 2]))
    skey = str(key)
    if len(skey) != 5:
        raise ValueError('Unsupported structural metadata')
    sizes = [int(skey[0]), int(skey[1]), int(skey[2:4]), int(skey[4])]
    pos = len(decoder._de2bi(key))
    pos += 9 if pos % 2 else 8
    dims = []
    for size in sizes:
        dims.append(int(decoder._bi2de(meta[pos:pos + size])))
        pos += size
    npoints, point_bits, nconnects, connect_bits = dims
    total = 3 * npoints * point_bits + 3 * nconnects * connect_bits
    even = total + total % 2
    half = even // 2
    ndata = (even + 50) // 51
    nxor = (half + 50) // 51
    if ndata + nxor != 27 or int(decoder._bi2de(meta[-5:])) != 28:
        raise ValueError('Metadata disagrees with v4 format')
    work = np.full((27, 51), -1, dtype=np.int8)
    for i in range(27):
        if valid[i]:
            work[i] = rx[i, :51]
    data = work[:ndata].ravel().copy()
    parity = work[ndata:].ravel().copy()
    for array, start in [(data, total), (parity, half)]:
        if np.any(array[start:] > 0):
            raise ValueError('Nonzero structural padding')
        array[start:] = 0
    for j in range(half):
        vals = [int(data[j]), int(data[j + half]), int(parity[j])]
        missing = [k for k, val in enumerate(vals) if val < 0]
        if len(missing) > 1:
            raise ValueError(f'Unrecoverable XOR triplet at bit {j}')
        if missing:
            absent = missing[0]
            known = [value for k, value in enumerate(vals) if k != absent]
            recovered = known[0] ^ known[1]
            if absent == 0:
                data[j] = recovered
            elif absent == 1:
                data[j + half] = recovered
            else:
                parity[j] = recovered
        elif vals[0] ^ vals[1] != vals[2]:
            raise ValueError(f'Contradictory XOR triplet at bit {j}')
    repaired = np.vstack([data.reshape(ndata, 51), parity.reshape(nxor, 51)])
    messages = np.zeros((28, 56), dtype=np.int8)
    messages[:27, :51] = repaired
    for i in range(27):
        messages[i, 51:] = decoder._de2bi(i + 1, 5)
    messages[-1] = meta
    # Recompute RS parity from recovered NGS message bits, never from design.
    decoder._init_rs()
    reconstructed = []
    for message in messages:
        encoded = decoder._RS_CODEC.encode(bytes(191) + bytes(message.tolist()))
        parity_bits = np.concatenate([decoder._de2bi(byte, 8) for byte in encoded[-8:]])
        full_bits = np.concatenate([message, parity_bits])
        reconstructed.append(''.join('ATGC'[2*int(full_bits[j]) + int(full_bits[j+1])] for j in range(0, 120, 2)))
    return reconstructed, {
        'consensus_support_threshold': minimum_fraction,
        'rs_valid_confident_observed_indices': (np.flatnonzero(valid) + 1).tolist(),
        'erasure_reconstructed_indices': (np.flatnonzero(~valid) + 1).tolist(),
        'raw_consensus_min_support_per_index': fractions.min(axis=1).tolist(),
        'raw_consensus_coverage_per_index': coverage[:, 0].tolist(),
        'raw_consensus_rs_errors_per_index': errors.tolist(),
        'xor_triplets_verified_or_recovered': half,
        'metadata': dict(zip(['npoints', 'point_bits', 'nconnects', 'connect_bits'], dims)),
        'reference_bases_inserted': 0,
    }


def reconstruct(sample, votes, decoder, metadata):
    results = {}
    for idx, name in enumerate(NAMES):
        v = votes[idx, 1:29]
        coverage = v.sum(axis=2)
        fractions = v.max(axis=2) / coverage
        payloads, repair = repair_ngs_consensus(v, decoder)
        oligos = [F[idx].decode() + p + R[idx].decode() for p in payloads]
        out = BASE / 'results' / f'{sample}_{name}_ngs_consensus.csv'
        out.write_text('\n'.join(','.join(s) for s in oligos) + '\n')
        points_2d, points_3d, connects, stats = decoder.decode_motion(str(out), verbose=False)
        if stats['rs_failed_sequences'] != 0 or points_3d.shape != (36, 3):
            raise ValueError(f'{sample} {name}: decode did not validate: {stats}')
        # Encoder's dummy z=0 column retains its global translation. Recover it
        # from decoded z, without borrowing the reference frame coordinates.
        z = points_3d[:, 2]
        if not np.all(z == z[0]):
            raise ValueError('Decoded dummy z column is not constant')
        absolute = points_3d - z[0]
        frames = absolute[:, :2].reshape(4, 9, 2)
        original = np.array(metadata['motions'][name]['keyframe_points'])
        refseqs = decoder.load_csv(str(BASE / 'inputs' / f'{idx+1}_{name}.csv'))
        matches = sum(a == b for a, b in zip(oligos, refseqs))
        diff = frames - original
        np.savez_compressed(BASE / 'results' / f'{sample}_{name}_decoded.npz',
                            frames=frames, points_3d=absolute, connects=connects)
        results[name] = {'consensus_oligos': len(oligos), 'design_exact_matches': matches,
                         'ngs_consensus_and_erasure_repair': repair,
                         'coverage_per_index': coverage[:, 0].tolist(),
                         'minimum_base_consensus_fraction': float(fractions.min()),
                         'minimum_index_coverage': int(coverage.min()),
                         'rs_corrected_symbols': stats['rs_errors_corrected'],
                         'rs_failed_sequences': stats['rs_failed_sequences'],
                         'decoded_global_translation_from_dummy_z': float(z[0]),
                         'coordinate_rmse': float(np.sqrt(np.mean(diff**2))),
                         'coordinate_max_abs_error': float(np.abs(diff).max()),
                         'decode_stats': stats, 'frames': frames.tolist()}
        print(sample, name, 'coverage_min=', coverage.min(), 'consensus_min=', round(float(fractions.min()), 5),
              'exact_oligos=', matches, 'coordinate_max_error=', np.abs(diff).max(), flush=True)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ngs-dir', type=Path, default=BASE.parents[1] / 'NCBI')
    p.add_argument('--limit', type=int, default=0, help='0 = full files; otherwise first N records per file')
    p.add_argument('--sample', choices=['123', '132', 'both'], default='both')
    p.add_argument('--reuse-votes', action='store_true', help='Reuse a completed extraction report and vote arrays')
    args = p.parse_args()
    metadata = json.loads((BASE / 'inputs/motion_info.json').read_text())
    decoder = load_decoder()
    samples = ['123', '132'] if args.sample == 'both' else [args.sample]
    for sample in samples:
        paths = sorted(args.ngs_dir.glob(sample + '*.gz'))
        if len(paths) != 2:
            raise ValueError(f'Expected paired FASTQ files, got {paths}')
        extraction = BASE / 'results' / f'{sample}_extraction.json'
        if args.reuse_votes and extraction.exists():
            report = json.loads(extraction.read_text())
            votes = np.load(BASE / 'results' / f'{sample}_base_votes.npz')['order_' + report['dominant_observed_order']]
        else:
            report, votes = analyze_sample(sample, paths, args.limit)
            extraction.write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
        report['reconstruction'] = reconstruct(sample, votes, decoder, metadata)
        report['methods'] = __doc__
        report['reference_use'] = 'Known v4 format: 5-bit index, 28 oligos, 9 joints, 4 frames, dummy z=0. Design bases were not used for consensus; reference comparison only after decoding.'
        report['limitations'] = 'Pooled consensus reconstruction. R1/R2 read observations are correlated; no per-molecule motion success rate or biological replication is inferred.'
        (BASE / 'results' / f'{sample}_analysis.json').write_text(json.dumps(report, indent=2, ensure_ascii=False, default=lambda x: x.item() if isinstance(x, np.generic) else str(x)) + '\n')
        print('SAVED', sample, report['raw_reads'], report['dominant_observed_order'], flush=True)


if __name__ == '__main__':
    main()
