#!/usr/bin/env python3
"""
마리오 2D 모션 → DNA 인코딩 (100 bp, v4: 정수 양자화)
=============================================================================
v3과 파이프라인 프로세스 100% 동일, scale_factor만 변경:
  v3: scale_factor = 10^16  → 61 bits/value → 208 oligos
  v4: scale_factor = 1      →  ~9 bits/value → oligos 대폭 감소

프로세스 (원본과 동일):
  1. 포인트 양자화: shift(-min) → scale(×1) → int64 → de2bi(LSB-first)
  2. Connectivity 이진 변환 (dummy [[1,1,1]])
  3. genkey: 구조 메타정보 (key4dec + inf_key)
  4. 1D 결합: po2col + co2col → column_data
  5. Half-split XOR: A ⊕ B → 데이터 중복 보호
  6. cCal: k열로 reshape + null 패딩 + 인덱스 생성
  7. 메타데이터 행 구성 (key + inf_key + null counts + index length)
  8. Reed-Solomon 인코딩 (단축 RS)
  9. DNA 인코딩 (2 bits → ATGC) + 메타데이터 모듈레이션
  10. 프라이머 부착 (20bp F + 60bp payload + 20bp R = 100bp)
  11. CSV 저장

변경사항 (vs v3):
  - scale_factor: 10^16 → 1 (정수 좌표에 최적)
  - bits/value: 61 → ~9 (데이터 범위에 맞게 자동 결정)
  - oligo 수: 208 → 대폭 감소
  - 프로세스: 100% 동일 (파라미터만 변경)
"""

import os, json, time, math
import numpy as np

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dna_sequences_100bp_v4')

# ==============================================================================
# 파이프라인 파라미터 (100bp용, v3과 동일)
# ==============================================================================
OLIGO_LEN   = 100
PRIMER_LEN  = 20
PAYLOAD_BP  = 60
PAYLOAD_BITS = 120   # 60 bp × 2 bits/base
TARGET_K    = 56     # k_final: 56 + 8×8 = 120 bits = 60bp
RS_N_PARITY = 8      # RS parity symbols
INITIAL_K   = 42     # cCal 초기 열 수

# ==============================================================================
# v4 핵심 변경: scale_factor = 1 (정수 양자화)
# ==============================================================================
SCALE_FACTOR = 1

# ==============================================================================
# 관절 / 뼈대 / 프라이머 / 키프레임 (원본과 동일)
# ==============================================================================
JOINT_NAMES = ['Head','Shoulder','F_Hand','B_Hand','Hip','F_Knee','B_Knee','F_Foot','B_Foot']
BONES = [[0,1],[1,4],[1,2],[1,3],[4,5],[4,6],[5,7],[6,8]]

MOTION_PRIMERS = {
    'Walk':   {'key':'Jikji1','F':'TTCGTTCGTCGTTGATTGGT','R':'AAACGGAGCCATGAGTTTGT'},
    'Crouch': {'key':'Jikji2','F':'AAATCCTTTGTGCCTGCCAT','R':'AAACTCAAGGCCGACCAATT'},
    'Jump':   {'key':'Jikji3','F':'AATCATGGCCTTCAAACCGT','R':'AACGCTCCGAAAGTCTTGTT'},
}

STAND = np.array([[0,90],[0,68],[10,38],[-10,38],[0,0],
                  [5,-22],[-5,-22],[5,-45],[-5,-45]], dtype=np.float64)

MOTIONS = {
    'Walk': [
        STAND.copy(),
        np.array([[0,89],[0,68],[-5,42],[8,40],[0,0],[8,-18],[-6,-22],[5,-42],[-5,-46]], dtype=np.float64),
        np.array([[0,88],[0,68],[-12,35],[15,42],[0,0],[15,-18],[-12,-22],[18,-44],[-15,-46]], dtype=np.float64),
        np.array([[0,89],[0,68],[8,40],[-5,42],[0,0],[3,-20],[-3,-21],[6,-44],[-6,-45]], dtype=np.float64),
    ],
    'Crouch': [
        STAND.copy(),
        np.array([[0,75],[0,58],[12,35],[-12,35],[0,-5],[10,-18],[-10,-18],[7,-42],[-7,-42]], dtype=np.float64),
        np.array([[0,55],[0,42],[18,25],[-18,25],[0,-15],[15,-30],[-15,-30],[8,-45],[-8,-45]], dtype=np.float64),
        np.array([[0,70],[0,55],[15,30],[-15,30],[0,-8],[12,-15],[-12,-15],[6,-40],[-6,-40]], dtype=np.float64),
    ],
    'Jump': [
        STAND.copy(),
        np.array([[0,65],[0,52],[-15,35],[15,35],[0,-8],[10,-15],[-10,-15],[8,-35],[-8,-35]], dtype=np.float64),
        np.array([[0,120],[0,100],[22,108],[-22,108],[0,30],[15,18],[-15,18],[20,5],[-20,5]], dtype=np.float64),
        np.array([[0,72],[0,58],[20,48],[-20,48],[0,-5],[14,-16],[-14,-16],[16,-40],[-16,-40]], dtype=np.float64),
    ],
}


# ==============================================================================
# 유틸리티 함수 (python_pipeline/dna_utils.py 에서 발췌)
# ==============================================================================

def _de2bi(val, num_bits=None):
    """십진 → 이진 (LSB-first, MATLAB de2bi 호환)."""
    val = int(val)
    if val == 0:
        bits = [0]
    else:
        bits = []
        v = val
        while v > 0:
            bits.append(v % 2)
            v //= 2
    bits = np.array(bits, dtype=np.int8)
    if num_bits is not None and len(bits) < num_bits:
        bits = np.concatenate([bits, np.zeros(num_bits - len(bits), dtype=np.int8)])
    return bits


def _bi2de(bits):
    """이진 → 십진 (LSB-first, MATLAB bi2de 호환)."""
    bits = np.asarray(bits, dtype=np.int64)
    if bits.ndim == 1:
        return int(np.dot(bits, 2 ** np.arange(len(bits))))
    else:
        return (bits * (2 ** np.arange(bits.shape[1]))).sum(axis=1).astype(np.int64)


def to3d(pts_2d):
    """2D (x,y) → 3D (x,y,0)."""
    return np.column_stack([pts_2d, np.zeros(len(pts_2d))])


# ==============================================================================
# RS 코덱 (reedsolo, 단축 RS)
# ==============================================================================

_RS_CODEC = None

def _init_rs():
    global _RS_CODEC
    if _RS_CODEC is None:
        from reedsolo import RSCodec
        _RS_CODEC = RSCodec(RS_N_PARITY, fcr=1)


def _rs_encode_matrix(nrsin, k, m, n):
    """행렬 전체 RS 인코딩."""
    _init_rs()
    N = nrsin.shape[0]
    n_parity = n - k
    rs_pad = 255 - n

    bin_payload = nrsin.copy().astype(np.int8)
    bin_redun = np.zeros((N, m * n_parity), dtype=np.int8)

    pad = bytes(rs_pad)

    for i in range(N):
        data_bytes = bytes(nrsin[i].astype(np.uint8).tolist())
        padded = pad + data_bytes
        encoded = _RS_CODEC.encode(padded)
        parity_bytes = encoded[-n_parity:]

        for j in range(n_parity):
            bits = _de2bi(parity_bytes[j], m)
            bin_redun[i, j * m:(j + 1) * m] = bits

    return bin_payload, bin_redun


# ==============================================================================
# genkey: 구조 메타정보 (원본 동일)
# ==============================================================================

def _genkey(ncolpo, ncolco, nbitpo, nbitco):
    inf_cp = _de2bi(ncolpo)
    inf_bp = _de2bi(nbitpo)
    inf_cc = _de2bi(ncolco)
    inf_bc = _de2bi(nbitco)

    inf_key = np.concatenate([inf_cp, inf_bp, inf_cc, inf_bc])

    key4dec = (len(inf_cp) * 10**4 +
               len(inf_bp) * 10**3 +
               len(inf_cc) * 10 +
               len(inf_bc))

    return key4dec, inf_key


# ==============================================================================
# cCal: 데이터 reshape + 인덱싱 (원본 동일)
# ==============================================================================

def _cCal(column_data, xor_data, k):
    """column_data + xor_data를 k열로 reshape, null 패딩, 인덱스 생성."""
    cd = column_data.copy()
    Null_count = 0
    while len(cd) % k != 0:
        cd = np.append(cd, 0)
        Null_count += 1
    rd = cd.reshape(-1, k)

    xd = xor_data.copy()
    Null_xor_count = 0
    while len(xd) % k != 0:
        xd = np.append(xd, 0)
        Null_xor_count += 1
    rx = xd.reshape(-1, k)

    resh_data = np.vstack([rd, rx])
    oligo_num = resh_data.shape[0]

    max_idx = oligo_num
    idx_bits = len(_de2bi(max_idx))
    index = np.zeros((oligo_num, idx_bits), dtype=np.int8)
    for i in range(oligo_num):
        bits = _de2bi(i + 1, idx_bits)
        index[i, :] = bits

    return Null_count, Null_xor_count, resh_data, index


# ==============================================================================
# DNA 인코딩 (2 bits → 1 base)
# ==============================================================================

def _binary_to_dna(bin_seq):
    """이진 행렬 → DNA 시퀀스. 00→A, 01→T, 10→G, 11→C."""
    bases = 'ATGC'
    N, L = bin_seq.shape
    dna_list = []
    for r in range(N):
        dna = []
        for a in range(0, L, 2):
            idx = 2 * int(bin_seq[r, a]) + int(bin_seq[r, a + 1])
            dna.append(bases[idx])
        dna_list.append(''.join(dna))
    return dna_list


# ==============================================================================
# CSV/TXT 저장
# ==============================================================================

def save_csv(oligos, path):
    with open(path, 'w', encoding='utf-8') as f:
        for o in oligos:
            f.write(','.join(o) + '\n')


def save_txt(oligos, path, name, primer_F, primer_R, n_data, scale_factor):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'# {name} DNA Sequences (100bp v4, integer quantization)\n')
        f.write(f'# Oligos: {len(oligos)}, Length: {len(oligos[0])} bp\n')
        f.write(f'# Primer F: {primer_F}\n')
        f.write(f'# Primer R: {primer_R}\n')
        f.write(f'# Pipeline: shift×{scale_factor} → de2bi → XOR → cCal → RS(64,56) → DNA\n')
        f.write(f'# Index: oligo 1~{n_data} = data+xor, oligo {n_data+1} = metadata\n')
        f.write('#\n')
        for o in oligos:
            f.write(o + '\n')


# ==============================================================================
# 프라이머 선택
# ==============================================================================

_PRIMER_DB = {
    'Jikji1': ('TTCGTTCGTCGTTGATTGGT', 'AAACGGAGCCATGAGTTTGT'),
    'Jikji2': ('AAATCCTTTGTGCCTGCCAT', 'AAACTCAAGGCCGACCAATT'),
    'Jikji3': ('AATCATGGCCTTCAAACCGT', 'AACGCTCCGAAAGTCTTGTT'),
}

def _primer_select(filename):
    for key, (f, r) in _PRIMER_DB.items():
        if key.lower() in filename.lower():
            return f, r
    return _PRIMER_DB['Jikji1']


# ==============================================================================
# 메인 인코딩 파이프라인 (프로세스 동일, scale_factor=1)
# ==============================================================================

def encode_motion(frames_2d, csv_name):
    """키프레임 → DNA 올리고 인코딩. 프로세스는 v3과 100% 동일, scale만 변경."""
    t0 = time.time()

    # --- Step 1: 3D 패딩 ---
    pts_3d = np.vstack([to3d(f) for f in frames_2d]).astype(np.float64)
    ncolpo = pts_3d.shape[0]

    connects = np.array([[1, 1, 1]], dtype=np.int64)
    ncolco = connects.shape[0]

    # --- Step 2: 양자화 (v4: scale_factor = 1, 정수 양자화) ---
    shifted_points = pts_3d - pts_3d.min()
    data_range = shifted_points.max() + 1
    scale_factor = SCALE_FACTOR  # 1

    scaled_points = ((shifted_points + 1) * scale_factor).astype(np.int64)

    # Points → binary
    max_po_val = scaled_points.max()
    nbitpo = len(_de2bi(int(max_po_val))) if max_po_val > 0 else 1

    po_flat = scaled_points.flatten()
    bin_points = np.zeros((len(po_flat), nbitpo), dtype=np.int8)
    for i in range(len(po_flat)):
        bits = _de2bi(int(po_flat[i]), nbitpo)
        bin_points[i, :] = bits

    # Connectivity → binary
    max_co_val = connects.max()
    nbitco = len(_de2bi(int(max_co_val))) if max_co_val > 0 else 1

    co_flat = connects.flatten()
    bin_connects = np.zeros((len(co_flat), nbitco), dtype=np.int8)
    for i in range(len(co_flat)):
        bits = _de2bi(int(co_flat[i]), nbitco)
        bin_connects[i, :] = bits

    # --- Step 3: genkey ---
    key4dec, inf_key = _genkey(ncolpo, ncolco, nbitpo, nbitco)

    # --- Step 4: 1D 결합 ---
    po2col = bin_points.flatten()
    co2col = bin_connects.flatten()
    column_data = np.concatenate([po2col, co2col]).astype(np.int8)

    # --- Step 5: 짝수 패딩 ---
    if len(column_data) % 2 != 0:
        column_data = np.append(column_data, 0)

    # --- Step 6: XOR 암호화 (half-split) ---
    data_half = len(column_data) // 2
    xor_A = column_data[:data_half]
    xor_B = column_data[data_half:]
    xor_data = np.logical_xor(xor_A.astype(bool), xor_B.astype(bool)).astype(np.int8)

    # --- Step 7: cCal (reshape + indexing) ---
    k = INITIAL_K
    Null_col, Null_xor, resh_data, index = _cCal(column_data, xor_data, k)

    while index.shape[1] + k < TARGET_K:
        k += 1
        Null_col, Null_xor, resh_data, index = _cCal(column_data, xor_data, k)

    # --- Step 8: RS 파라미터 ---
    k = k + index.shape[1]
    n = k + RS_N_PARITY
    m = 8

    # --- Step 9: 메타데이터 행 구성 ---
    nrsin = np.hstack([resh_data, index])
    metadata_row = np.zeros((1, nrsin.shape[1]), dtype=np.int8)
    nrsin = np.vstack([nrsin, metadata_row])

    key2seq_in = _de2bi(key4dec)
    Lkeyseq = len(key2seq_in)
    nrsin[-1, :Lkeyseq] = key2seq_in

    if Lkeyseq % 2 != 0:
        inf_start = Lkeyseq + 9
    else:
        inf_start = Lkeyseq + 8
    inf_end = inf_start + len(inf_key)
    key_end = inf_end

    if inf_end <= nrsin.shape[1]:
        nrsin[-1, inf_start:inf_end] = inf_key

    idx_len_bits = _de2bi(resh_data.shape[0] + 1)
    idx_start = nrsin.shape[1] - index.shape[1]
    nrsin[-1, idx_start:idx_start + len(idx_len_bits)] = \
        idx_len_bits[:min(len(idx_len_bits), index.shape[1])]

    nNull = np.concatenate([_de2bi(Null_col), _de2bi(Null_xor)])
    null_start = key_end + 8
    null_end = null_start + len(nNull)
    if null_end <= nrsin.shape[1]:
        nrsin[-1, null_start:null_end] = nNull

    # --- Step 10: RS 인코딩 ---
    bin_payload, bin_redun = _rs_encode_matrix(nrsin, k, m, n)
    bin_seq = np.hstack([bin_payload, bin_redun])

    assert bin_seq.shape[1] == PAYLOAD_BITS, \
        f'bin_seq width {bin_seq.shape[1]} != expected {PAYLOAD_BITS}'

    # --- Step 11: DNA 인코딩 ---
    dna_sequences = _binary_to_dna(bin_seq)

    # 메타데이터 행 모듈레이션 (원본 동일)
    bases = 'ATGC'
    modulation = [bases[c % 4] for c in range(len(dna_sequences[0]))]
    mod_start = (key_end + 1) // 2 + 14
    mod_end = len(dna_sequences[-1]) - (bin_redun.shape[1] // 2 + index.shape[1])

    if mod_start < mod_end and mod_end <= len(dna_sequences[-1]):
        last_seq = list(dna_sequences[-1])
        for c in range(mod_start, mod_end):
            if c < len(last_seq):
                last_seq[c] = modulation[c]
        dna_sequences[-1] = ''.join(last_seq)

    # --- Step 12: 프라이머 부착 ---
    F_primer, R_primer = _primer_select(csv_name)
    dna_library = [F_primer + seq + R_primer for seq in dna_sequences]

    assert len(dna_library[0]) == OLIGO_LEN, \
        f'oligo length {len(dna_library[0])} != expected {OLIGO_LEN}'

    elapsed = time.time() - t0

    stats = {
        'ncolpo': ncolpo, 'ncolco': ncolco,
        'nbitpo': nbitpo, 'nbitco': nbitco,
        'scale_factor': scale_factor,
        'column_data_len': len(column_data),
        'xor_data_len': len(xor_data),
        'k_final': k, 'n': n, 'm': m,
        'rs_scheme': f'RS({n},{k})',
        'rs_pad': 255 - n,
        'resh_data_shape': list(resh_data.shape),
        'index_bits': index.shape[1],
        'Null_col': Null_col, 'Null_xor': Null_xor,
        'key4dec': key4dec,
        'n_oligos': len(dna_library),
        'n_data_oligos': len(dna_library) - 1,
        'oligo_length': len(dna_library[0]),
        'elapsed': elapsed,
    }

    return dna_library, stats


# ==============================================================================
# 전체 인코딩
# ==============================================================================

def encode_all():
    os.makedirs(OUT_DIR, exist_ok=True)

    print('=' * 72)
    print(f'  Mario 2D Motion → DNA Encoding (100 bp v4: integer quantization)')
    print(f'  Layout : {PRIMER_LEN} F + {PAYLOAD_BP} payload + {PRIMER_LEN} R = {OLIGO_LEN} bp')
    print(f'  Process: shift×{SCALE_FACTOR} → de2bi → XOR → cCal → RS → DNA')
    print(f'  Key change: scale_factor = {SCALE_FACTOR} (was 10^16 in v3)')
    print(f'  Target k={TARGET_K}, RS parity={RS_N_PARITY} symbols')
    print('=' * 72)

    meta = {
        'version': 'v4',
        'style': 'integer quantization (scale_factor=1)',
        'oligo_length': OLIGO_LEN,
        'payload_bp': PAYLOAD_BP,
        'payload_bits': PAYLOAD_BITS,
        'primer_length': PRIMER_LEN,
        'target_k': TARGET_K,
        'rs_n_parity': RS_N_PARITY,
        'scale_factor': SCALE_FACTOR,
        'process': f'shift×{SCALE_FACTOR} → de2bi(LSB-first) → XOR(half-split) → cCal → RS(shortened) → DNA(2bit→ATGC) → primers',
        'joints': JOINT_NAMES,
        'bones': BONES,
        'motions': {},
    }

    results = []
    for idx, (name, frames) in enumerate(MOTIONS.items(), 1):
        primer = MOTION_PRIMERS[name]
        csv_name = f'{idx}_{name}_{primer["key"]}'

        print(f'\n--- ({idx}) {name} [{primer["key"]}] ---')
        print(f'  Primer F: {primer["F"]}')
        print(f'  Primer R: {primer["R"]}')

        oligos, stats = encode_motion(frames, csv_name)

        base = f'{idx}_{name}'
        csv_path = os.path.join(OUT_DIR, f'{base}.csv')
        txt_path = os.path.join(OUT_DIR, f'{base}.txt')
        save_csv(oligos, csv_path)
        save_txt(oligos, txt_path, base, primer['F'], primer['R'],
                 stats['n_data_oligos'], SCALE_FACTOR)

        print(f'  Points  : {stats["ncolpo"]} × {stats["nbitpo"]} bits/value (scale={stats["scale_factor"]})')
        print(f'  Binary  : column_data={stats["column_data_len"]}, xor={stats["xor_data_len"]}')
        print(f'  Reshape : {stats["resh_data_shape"]} → +index({stats["index_bits"]}b) → k={stats["k_final"]}')
        print(f'  RS      : {stats["rs_scheme"]}, m={stats["m"]}, pad={stats["rs_pad"]}')
        print(f'  Oligos  : {stats["n_oligos"]} × {stats["oligo_length"]} bp  '
              f'(data+xor {stats["n_data_oligos"]} + metadata 1)')
        print(f'  Null    : col={stats["Null_col"]}, xor={stats["Null_xor"]}')
        print(f'  CSV     : {os.path.basename(csv_path)}')
        print(f'  First   : {oligos[0]}')
        print(f'  Meta    : {oligos[-1]}')

        meta['motions'][name] = {
            'index': idx,
            'primer_key': primer['key'],
            'primer_F': primer['F'],
            'primer_R': primer['R'],
            'original_shape': [len(frames), len(frames[0]), 2],
            'n_keyframes': len(frames),
            'n_oligos': stats['n_oligos'],
            'n_data_oligos': stats['n_data_oligos'],
            'oligo_length': stats['oligo_length'],
            'csv_file': os.path.basename(csv_path),
            'txt_file': os.path.basename(txt_path),
            'keyframe_points': [f.tolist() for f in frames],
            'pipeline_stats': stats,
        }
        results.append((name, stats['n_oligos'], stats['oligo_length'], stats['n_data_oligos']))

    # keyframes.npz
    npz = {}
    for name, frames in MOTIONS.items():
        for fi, f in enumerate(frames):
            npz[f'{name}_f{fi+1}'] = f
    npz['STAND'] = STAND
    npz['joint_names'] = np.array(JOINT_NAMES)
    npz['bones'] = np.array(BONES)
    np.savez_compressed(os.path.join(OUT_DIR, 'keyframes.npz'), **npz)

    with open(os.path.join(OUT_DIR, 'motion_info.json'), 'w', encoding='utf-8') as f:
        json.dump(meta, f, indent=2, ensure_ascii=False, default=str)

    print(f'\n{"=" * 72}')
    print(f'  Encoding Summary (100bp v4, integer quantization, scale={SCALE_FACTOR})')
    print(f'{"=" * 72}')
    print(f'  {"Motion":<10}{"Oligos":>8}{"Data":>8}{"Meta":>6}{"bp/oli":>8}{"Primer":>10}')
    print(f'  {"-"*50}')
    total_oligos = 0
    for name, n, sl, nd in results:
        pk = MOTION_PRIMERS[name]['key']
        print(f'  {name:<10}{n:>8}{nd:>8}{1:>6}{sl:>8}{pk:>10}')
        total_oligos += n
    print(f'  {"-"*50}')
    print(f'  {"TOTAL":<10}{total_oligos:>8}')
    print(f'\n  Output: {OUT_DIR}/')

    # v3 vs v4 비교
    print(f'\n  === v3 vs v4 비교 ===')
    print(f'  v3: scale=10^16, ~61 bits/value, ~208 oligos/motion')
    print(f'  v4: scale={SCALE_FACTOR}, ~{results[0][1]-1} data oligos/motion → 총 {total_oligos} oligos')


if __name__ == '__main__':
    encode_all()
