#!/usr/bin/env python3
"""
마리오 2D 모션 DNA 디코딩 (100 bp, v4: 정수 양자화)
=============================================================================
dna_encode_100bp_v4.py 의 정확한 역과정.
v3 디코더와 프로세스 100% 동일, scale_factor 감지 로직만 변경.

디코딩 파이프라인:
  1. CSV 로드 → DNA 시퀀스
  2. 프라이머 제거 (20bp F, 20bp R → payload 60bp)
  3. DNA → 이진 변환 (A→00, T→01, G→10, C→11)
  4. Reed-Solomon 디코딩 (단축 RS(64,56))
  5. 메타데이터 추출 (RAW binary에서 key, inf_key, null counts, index length)
  6. Null 시퀀스 처리 & XOR 역연산
  7. Points / Connectivity 복원 (이진 → 십진)
  8. 역양자화: ÷ scale_factor - 1.0
  9. 3D → 2D (z열 제거)
  10. 라운드트립 검증

변경사항 (vs v3):
  - scale_factor 감지: 정수 양자화(scale=1) 자동 감지
"""

import os, json, time, math
import numpy as np

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'decoded_100bp_v4')
SEQ_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dna_sequences_100bp_v4')

# ==============================================================================
# 파이프라인 파라미터 (100bp용, 인코더와 동일)
# ==============================================================================
OLIGO_LEN    = 100
PRIMER_LEN   = 20
PAYLOAD_BP   = 60
PAYLOAD_BITS = 120
TARGET_K     = 56
RS_N_PARITY  = 8
INITIAL_K    = 42

# ==============================================================================
# 유틸리티 함수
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


# ==============================================================================
# DNA → 이진 변환
# ==============================================================================

_BASE_TO_BITS = {'A': [0, 0], 'T': [0, 1], 'G': [1, 0], 'C': [1, 1], 'N': [0, 0]}

def _dna_to_binary(dna_seq):
    bits = []
    for ch in dna_seq:
        bits.extend(_BASE_TO_BITS.get(ch, [0, 0]))
    return np.array(bits, dtype=np.int8)


def _dna_to_binary_matrix(dna_sequences):
    N = len(dna_sequences)
    L = len(dna_sequences[0]) * 2
    mat = np.zeros((N, L), dtype=np.int8)
    for i, seq in enumerate(dna_sequences):
        mat[i, :] = _dna_to_binary(seq)
    return mat


# ==============================================================================
# CSV 로드
# ==============================================================================

def load_csv(csv_path):
    sequences = []
    with open(csv_path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            if ',' in line:
                bases = line.split(',')
                seq = ''.join(b.strip() for b in bases if b.strip())
            else:
                seq = line
            if seq:
                sequences.append(seq)
    return sequences


# ==============================================================================
# RS 디코딩
# ==============================================================================

_RS_CODEC = None

def _init_rs():
    global _RS_CODEC
    if _RS_CODEC is None:
        from reedsolo import RSCodec
        _RS_CODEC = RSCodec(RS_N_PARITY, fcr=1)


def _rs_decode_matrix(SeqtoBin, k, m, n):
    _init_rs()
    N = SeqtoBin.shape[0]
    rs_pad = 255 - n

    bP = SeqtoBin[:, :k]
    bR = SeqtoBin[:, k:]

    n_parity = n - k
    dR = np.zeros((N, n_parity), dtype=np.int64)
    for j in range(n_parity):
        dR[:, j] = _bi2de(bR[:, j * m:(j + 1) * m])

    rx = np.zeros((N, k), dtype=np.float64)
    err = np.zeros(N, dtype=np.int64)

    pad = bytes(rs_pad)

    for i in range(N):
        cw_short = bytes(bP[i].astype(np.uint8).tolist()) + bytes(dR[i].astype(np.uint8).tolist())
        cw_full = pad + cw_short
        try:
            decoded_msg, _, errata_pos = _RS_CODEC.decode(cw_full)
            rx[i, :] = np.array(list(decoded_msg[rs_pad:rs_pad + k]), dtype=np.float64)
            err[i] = len(errata_pos)
        except Exception:
            rx[i, :] = bP[i].astype(np.float64)
            err[i] = -1

    return rx, err


# ==============================================================================
# 메인 디코딩 파이프라인
# ==============================================================================

def decode_motion(csv_path, verbose=True):
    t0 = time.time()
    stats = {'input_file': csv_path}

    # ====== Step 1: CSV 로드 ======
    if verbose:
        print(f'  [1/9] CSV 로드: {os.path.basename(csv_path)}')

    sequences = load_csv(csv_path)
    if not sequences:
        raise ValueError(f'시퀀스 로드 실패: {csv_path}')

    num_seq = len(sequences)
    seq_len = len(sequences[0])
    stats['num_sequences'] = num_seq
    stats['seq_length'] = seq_len

    if verbose:
        print(f'        {num_seq} oligos × {seq_len} bp')

    # ====== Step 2: 프라이머 제거 ======
    if verbose:
        print(f'  [2/9] 프라이머 제거 ({PRIMER_LEN}bp F + {PRIMER_LEN}bp R)')

    dna_data = [seq[PRIMER_LEN:-PRIMER_LEN] for seq in sequences]
    payload_len = len(dna_data[0])

    assert payload_len == PAYLOAD_BP, \
        f'payload length {payload_len} != expected {PAYLOAD_BP}'

    # ====== Step 3: DNA → 이진 변환 ======
    if verbose:
        print(f'  [3/9] DNA → 이진 변환')

    SeqtoBin = _dna_to_binary_matrix(dna_data)

    if verbose:
        print(f'        이진 행렬: {SeqtoBin.shape}')

    # ====== Step 4: RS 디코딩 ======
    if verbose:
        print(f'  [4/9] Reed-Solomon 디코딩')

    k = TARGET_K
    n = k + RS_N_PARITY
    m = 8

    rx, err = _rs_decode_matrix(SeqtoBin, k, m, n)

    rs_corrected = int(np.sum(err[err >= 0]))
    rs_failed = int(np.sum(err < 0))
    stats['rs_errors_corrected'] = rs_corrected
    stats['rs_failed_sequences'] = rs_failed

    if verbose:
        print(f'        RS({n},{k}), m={m}, pad={255-n}')
        print(f'        교정: {rs_corrected}, 실패: {rs_failed}')

    rsECC = rx.copy()
    rsECC[err < 0, :] = 0
    rsECC[err > 4, :] = 0
    for a in range(rsECC.shape[0]):
        if np.any(rsECC[a, :] > 1):
            rsECC[a, :] = 0

    # ====== Step 5: 메타데이터 추출 (RAW binary에서) ======
    if verbose:
        print(f'  [5/9] 메타데이터 추출')

    keyline = SeqtoBin[-1, :k].astype(np.int8)

    metadata_dna = dna_data[-1]
    key_end_pos = 0
    for b in range(len(metadata_dna) - 3):
        if metadata_dna[b:b + 4] == 'AAAA':
            key_end_pos = b
            break

    if key_end_pos > 0:
        KeyMaptemp = metadata_dna[:key_end_pos]
        temp_bits = []
        for ch in KeyMaptemp:
            temp_bits.extend(_BASE_TO_BITS.get(ch, [0, 0]))
        KeyMap = _bi2de(np.array(temp_bits, dtype=np.int8))
    else:
        KeyMap = 0

    strkey = str(int(KeyMap))
    if len(strkey) == 5:
        ncolposz, nbitposz = int(strkey[0]), int(strkey[1])
        ncolcosz, nbitcosz = int(strkey[2:4]), int(strkey[4])
    elif len(strkey) == 6:
        ncolposz, nbitposz = int(strkey[:2]), int(strkey[2])
        ncolcosz, nbitcosz = int(strkey[3:5]), int(strkey[5])
    elif len(strkey) >= 7:
        ncolposz, nbitposz = int(strkey[:2]), int(strkey[2])
        ncolcosz, nbitcosz = int(strkey[3:5]), int(strkey[5])
    else:
        ncolposz, nbitposz, ncolcosz, nbitcosz = 2, 2, 2, 1

    keysz = ncolposz + nbitposz + ncolcosz + nbitcosz

    Lkeyseq = len(_de2bi(int(KeyMap)))
    if Lkeyseq % 2 != 0:
        inf_start = Lkeyseq + 9
    else:
        inf_start = Lkeyseq + 8

    binkloc = keyline[inf_start:inf_start + keysz + 1]

    pos = 0
    ncolpo = int(_bi2de(binkloc[pos:pos + ncolposz])); pos += ncolposz
    nbitpo = int(_bi2de(binkloc[pos:pos + nbitposz])); pos += nbitposz
    ncolco = int(_bi2de(binkloc[pos:pos + ncolcosz])); pos += ncolcosz
    nbitco = int(_bi2de(binkloc[pos:pos + nbitcosz]))

    nfile = 3 * ncolpo * nbitpo + 3 * ncolco * nbitco
    tidx = INITIAL_K
    while tidx + len(_de2bi(int(math.ceil(nfile / tidx * 1.5)))) < k:
        tidx += 1
    idxlen = k - tidx

    OligoLen = int(_bi2de(keyline[-idxlen:]))

    stats.update({
        'KeyMap': int(KeyMap), 'ncolpo': ncolpo, 'nbitpo': nbitpo,
        'ncolco': ncolco, 'nbitco': nbitco, 'OligoLen': OligoLen,
        'idxlen': idxlen,
    })

    if verbose:
        print(f'        KeyMap={int(KeyMap)}, Points={ncolpo}×{nbitpo}bits, '
              f'Connects={ncolco}×{nbitco}bits')
        print(f'        OligoLen={OligoLen}, idxlen={idxlen}')

    # ====== Step 6: payload 추출 + Null/XOR 역연산 ======
    if verbose:
        print(f'  [6/9] XOR 역연산 + Null 복구')

    payload = rsECC[:, :k - idxlen]
    Temp_mat = payload[:-1, :]

    s = Temp_mat.shape[1]

    total_data = ncolpo * 3 * nbitpo + ncolco * 3 * nbitco
    Nullkey_1 = total_data + 1 if total_data % 2 == 1 else total_data
    Nullkey_2 = Nullkey_1 // 2

    Null_count = 0
    nk1 = Nullkey_1
    while nk1 % s != 0:
        nk1 += 1
        Null_count += 1

    Null_xor_count = 0
    nk2 = Nullkey_2
    while nk2 % s != 0:
        nk2 += 1
        Null_xor_count += 1

    total_elements = Temp_mat.size
    tri_rows = int(total_elements * 2 / 3 / s)
    tri_part = Temp_mat[:tri_rows, :].copy()
    xor_part = Temp_mat[tri_rows:, :]

    row_tri_part = tri_part.flatten()
    if Null_count > 0:
        row_tri_part = row_tri_part[:-Null_count]
    if total_data % 2 != 0:
        row_tri_part = row_tri_part[:-1]

    XOR_ECC_C = xor_part.flatten()
    if Null_xor_count > 0:
        XOR_ECC_C = XOR_ECC_C[:-Null_xor_count]

    half_len = math.ceil(len(row_tri_part) / 2)
    XOR_ECC_A = row_tri_part[:half_len]
    XOR_ECC_B = row_tri_part[half_len:]
    if len(row_tri_part) % 2 != 0:
        XOR_ECC_B = np.append(XOR_ECC_B, 0)

    xor_b_c = np.logical_xor(XOR_ECC_B.astype(bool), XOR_ECC_C.astype(bool)).astype(np.float64)
    xor_a_c = np.logical_xor(XOR_ECC_A.astype(bool), XOR_ECC_C.astype(bool)).astype(np.float64)
    XOR_ECC_matrix = np.concatenate([xor_b_c, xor_a_c])

    ECC_example = np.concatenate([XOR_ECC_matrix, np.zeros(Null_count)])
    ECC_ex_matrix = ECC_example.reshape(-1, s)

    missing_data = np.where(tri_part.sum(axis=1) == 0)[0]
    for idx in missing_data:
        if idx < ECC_ex_matrix.shape[0]:
            tri_part[idx, :] = ECC_ex_matrix[idx, :]

    if verbose:
        print(f'        Null: data={Null_count}, xor={Null_xor_count}, 복구={len(missing_data)}행')

    # ====== Step 7: Points / Connectivity 복원 ======
    if verbose:
        print(f'  [7/9] 이진 → 좌표 복원')

    ECC_payload = tri_part.flatten()
    if Null_count > 0:
        ECC_payload = ECC_payload[:-Null_count]
    if total_data % 2 != 0:
        ECC_payload = ECC_payload[:-1]

    po_size = ncolpo * nbitpo * 3
    po2row = ECC_payload[:po_size]
    co2row = ECC_payload[po_size:]

    po_bin = po2row.reshape(ncolpo * 3, nbitpo)
    po_dec = np.array([_bi2de(po_bin[i]) for i in range(po_bin.shape[0])], dtype=np.float64)

    if len(co2row) >= ncolco * nbitco * 3:
        co_bin = co2row[:ncolco * nbitco * 3].reshape(ncolco * 3, nbitco)
        co_dec = np.array([_bi2de(co_bin[i]) for i in range(co_bin.shape[0])], dtype=np.int64)
        connects = co_dec.reshape(ncolco, 3)
    else:
        connects = np.array([[1, 1, 1]], dtype=np.int64)

    # ====== Step 8: 역양자화 ======
    if verbose:
        print(f'  [8/9] 역양자화')

    # scale factor 추정: 가장 작은 non-zero 값으로 판단
    nonzero = po_dec[po_dec > 0]
    if len(nonzero) > 0:
        scaled_min = nonzero.min()
        if scaled_min < 100:
            # 정수 양자화 (scale=1): 최소값이 작음 (1~166 범위)
            scale_factor = 1
        else:
            # 레거시 (scale=10^N): 최소값이 매우 큼
            scale_exp = int(round(np.log10(scaled_min)))
            scale_factor = 10 ** scale_exp
    else:
        scale_factor = 1

    po_dec = po_dec / scale_factor
    points_3d = po_dec.reshape(ncolpo, 3)
    points_3d = points_3d - 1.0

    if verbose:
        print(f'        scale_factor = {scale_factor}')
        print(f'        3D points: {points_3d.shape}')

    # ====== Step 9: 3D → 2D (z열 제거) ======
    if verbose:
        print(f'  [9/9] 3D → 2D 변환')

    z_col = points_3d[:, 2]
    z_all_zero = np.allclose(z_col, 0, atol=1e-6)

    points_2d = points_3d[:, :2]

    if verbose:
        print(f'        z열 제거 (all zero: {z_all_zero})')
        print(f'        2D points: {points_2d.shape}')

    elapsed = time.time() - t0

    stats.update({
        'num_points_3d': points_3d.shape[0],
        'scale_factor': scale_factor,
        'z_all_zero': z_all_zero,
        'points_2d_shape': list(points_2d.shape),
        'elapsed': elapsed,
        'decode_success': True,
    })

    return points_2d, points_3d, connects, stats


# ==============================================================================
# 전체 디코딩 + 라운드트립 검증
# ==============================================================================

def decode_all():
    os.makedirs(OUT_DIR, exist_ok=True)

    print('=' * 72)
    print(f'  Mario DNA → 2D Motion Decoding (100 bp v4: integer quantization)')
    print(f'  Layout : {PRIMER_LEN} F + {PAYLOAD_BP} payload + {PRIMER_LEN} R = {OLIGO_LEN} bp')
    print(f'  Process: CSV → strip primers → DNA→bin → RS(64,56) → meta → XOR → inv_quant → 2D')
    print('=' * 72)

    # 원본 키프레임 로드 (검증용)
    npz_path = os.path.join(SEQ_DIR, 'keyframes.npz')
    info_path = os.path.join(SEQ_DIR, 'motion_info.json')

    original_frames = {}
    if os.path.exists(npz_path) and os.path.exists(info_path):
        with open(info_path, 'r', encoding='utf-8') as f:
            info = json.load(f)
        npz = np.load(npz_path)
        for name, mdata in info['motions'].items():
            n_kf = mdata['n_keyframes']
            frames = []
            for fi in range(n_kf):
                key = f'{name}_f{fi+1}'
                if key in npz:
                    frames.append(npz[key])
            original_frames[name] = frames

    csv_files = sorted([
        f for f in os.listdir(SEQ_DIR)
        if f.endswith('.csv')
    ])

    if not csv_files:
        print(f'\n  ERROR: {SEQ_DIR}에 CSV 파일 없음')
        return

    report = {'version': 'v4', 'style': 'integer quantization decode', 'motions': {}}
    results = []

    for csv_file in csv_files:
        csv_path = os.path.join(SEQ_DIR, csv_file)
        base = os.path.splitext(csv_file)[0]

        parts = base.split('_', 1)
        motion_name = parts[1] if len(parts) > 1 else base

        print(f'\n--- {base} ---')

        try:
            pts_2d, pts_3d, connects, stats = decode_motion(csv_path, verbose=True)
        except Exception as e:
            print(f'  DECODE FAILED: {e}')
            import traceback
            traceback.print_exc()
            results.append((base, 'FAIL', str(e)))
            continue

        npz_out = os.path.join(OUT_DIR, f'{motion_name}_decoded_100bp_v4.npz')
        np.savez_compressed(npz_out, points_2d=pts_2d, points_3d=pts_3d, connects=connects)

        # 라운드트립 검증
        max_err = None
        rt_status = '?'

        if motion_name in original_frames:
            orig_frames = original_frames[motion_name]
            orig_flat = np.vstack(orig_frames).astype(np.float64)

            if pts_2d.shape == orig_flat.shape:
                dec_shifted = pts_2d - pts_2d.min()
                orig_shifted = orig_flat - orig_flat.min()
                err = np.abs(dec_shifted - orig_shifted)
                max_err = float(err.max())
                rt_status = 'OK' if max_err < 1e-6 else f'err={max_err:.2e}'
            else:
                rt_status = f'shape mismatch: {pts_2d.shape} vs {orig_flat.shape}'
        else:
            rt_status = 'no reference'

        print(f'\n  Result: {pts_2d.shape[0]} points (2D), max_err={max_err}, status={rt_status}')

        report['motions'][motion_name] = {
            'csv_file': csv_file,
            'decode_stats': stats,
            'max_error': max_err,
            'round_trip_status': rt_status,
        }
        results.append((base, rt_status, max_err))

    # 리포트 저장
    with open(os.path.join(OUT_DIR, 'decode_report.json'), 'w', encoding='utf-8') as f:
        json.dump(report, f, indent=2, ensure_ascii=False, default=str)

    # 요약 출력
    print(f'\n{"=" * 72}')
    print(f'  Decoding Summary (100bp v4, integer quantization)')
    print(f'{"=" * 72}')
    print(f'  {"File":<20}{"Status":>10}{"Max Error":>15}')
    print(f'  {"-" * 45}')
    all_ok = True
    for name, status, merr in results:
        merr_str = f'{merr:.2e}' if merr is not None else 'N/A'
        ok = 'OK' in str(status)
        mark = 'V' if ok else 'X'
        if not ok:
            all_ok = False
        print(f'  {name:<20}{mark:>10}{merr_str:>15}')

    print(f'\n  Output: {OUT_DIR}/')
    if all_ok:
        print(f'  All motions decoded successfully (round-trip verified)!')
    else:
        print(f'  WARNING: Some motions failed round-trip verification.')

    return all_ok


# ==============================================================================
# GIF 생성 (선택적)
# ==============================================================================

def generate_gif():
    """디코딩된 키프레임으로 애니메이션 GIF 생성."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.animation import FuncAnimation, PillowWriter
    except ImportError:
        print('  (matplotlib 없음 — GIF 생략)')
        return

    JOINT_NAMES = ['Head','Shoulder','F_Hand','B_Hand','Hip','F_Knee','B_Knee','F_Foot','B_Foot']
    BONES = [[0,1],[1,4],[1,2],[1,3],[4,5],[4,6],[5,7],[6,8]]

    npz_files = sorted([
        f for f in os.listdir(OUT_DIR)
        if f.endswith('_decoded_100bp_v4.npz')
    ])

    if not npz_files:
        return

    # 원본 keyframes.npz 로드 (shift 복원용)
    orig_kf_path = os.path.join(SEQ_DIR, 'keyframes.npz')
    orig_kf = np.load(orig_kf_path) if os.path.exists(orig_kf_path) else None

    all_frames = {}
    for nf in npz_files:
        motion = nf.replace('_decoded_100bp_v4.npz', '')
        data = np.load(os.path.join(OUT_DIR, nf))
        pts = data['points_2d']
        n_joints = len(JOINT_NAMES)
        n_kf = pts.shape[0] // n_joints

        # 절대좌표 복원
        if orig_kf is not None and motion in orig_kf.files:
            orig_pts = orig_kf[motion].reshape(-1, 2)
            shift = orig_pts.min() - pts.min()
            pts = pts + shift

        frames = [pts[i * n_joints:(i + 1) * n_joints] for i in range(n_kf)]
        all_frames[motion] = frames

    n_motions = len(all_frames)
    fig, axes = plt.subplots(1, n_motions, figsize=(5 * n_motions, 6))
    if n_motions == 1:
        axes = [axes]

    motion_list = list(all_frames.items())

    def draw_frame(frame_idx):
        for ax_idx, (name, frames) in enumerate(motion_list):
            axes[ax_idx].clear()
            fi = frame_idx % len(frames)
            pts = frames[fi]
            axes[ax_idx].set_title(f'{name} (f{fi + 1}/{len(frames)})', fontsize=12)
            axes[ax_idx].set_xlim(-50, 50)
            axes[ax_idx].set_ylim(-60, 130)
            axes[ax_idx].set_aspect('equal')
            axes[ax_idx].grid(True, alpha=0.3)
            axes[ax_idx].invert_yaxis()

            for b in BONES:
                x = [pts[b[0], 0], pts[b[1], 0]]
                y = [pts[b[0], 1], pts[b[1], 1]]
                axes[ax_idx].plot(x, y, 'b-', linewidth=2)

            axes[ax_idx].scatter(pts[:, 0], pts[:, 1], c='red', s=30, zorder=5)

    max_frames = max(len(f) for f in all_frames.values())
    total_frames = max_frames * 3

    anim = FuncAnimation(fig, draw_frame, frames=total_frames, interval=400)
    gif_path = os.path.join(OUT_DIR, 'decoded_animation_100bp_v4.gif')
    anim.save(gif_path, writer=PillowWriter(fps=2.5))
    plt.close()
    print(f'  GIF: {gif_path}')


if __name__ == '__main__':
    success = decode_all()
    if success:
        generate_gif()
