"""FASTQ extraction used for Figure 5: exact primers, Q20, per-index votes.

R1/R2 are independent read observations, not merged molecules. Each payload
is filtered independently. This module does not perform external RS/XOR repair.
"""
from collections import Counter, defaultdict
import gzip
import time
import numpy as np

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

def analyze_sample(sample, paths, limit, output_dir):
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
        with (gzip.open if path.suffix == '.gz' else open)(path, 'rb') as stream:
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
    if not report['all_three_100nt_orders']:
        raise ValueError('No reads contain the required three 100 nt primer-defined blocks.')
    dominant = report['all_three_100nt_orders'].most_common(1)[0][0]
    report['dominant_observed_order'] = dominant
    report['elapsed_seconds'] = time.time() - started
    report['raw_index_counts_for_dominant_order'] = raw_indices[dominant].tolist()
    np.savez_compressed(output_dir / 'base_votes.npz',
                        **{f'order_{order}': v for order, v in votes.items()})
    return report, votes[dominant]
