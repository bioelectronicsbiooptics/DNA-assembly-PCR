# DNA-assembly-PCR

This repository contains the MATLAB and Python code for a DNA data storage study. We used overlap extension PCR (OE-PCR) to assemble synthetic DNA fragments in different orders. The fragments encode either **words** that form sentences or **joint coordinates** that describe movement.

The word analysis identifies word combinations in sequencing reads. The motion analysis determines the order of the movements and reconstructs two-dimensional coordinates for nine joints across four keyframes per movement.

## Where to start

| Goal | Entry point | Data required |
| --- | --- | --- |
| Check the word decoder | [Word analysis](word/ngs/analyze_figure4.py) with `--tests-only` | No FASTQ files |
| Encode and decode the motion designs | [Motion encoder](motion/code/dna_encode_100bp_v4.py) and [decoder](motion/code/dna_decode_100bp_v4.py) | No FASTQ files |
| Analyze sequenced sentences | [Word analysis](word/ngs/analyze_figure4.py) and [codec](word/ngs/codec.py) | Word FASTQ pairs |
| Recover joint coordinates from reads | [Motion reconstruction](motion/code/fastq_to_motion.py) | One motion FASTQ pair |
| Encode a word in MATLAB | [Word encoder](word/matlab/Letter_Encoding.m) | MATLAB with Communications Toolbox; see [MATLAB notes](#matlab-notes) |

## Python setup

Run the commands below from the repository root. These examples use Python 3.12 and a macOS or Linux shell.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r word/ngs/requirements.txt -r motion/requirements.txt
```

### Try the code without sequencing data

Run the built-in checks for the word decoder:

```bash
python word/ngs/analyze_figure4.py --tests-only
```

The script writes the check results to `word/ngs/results/checks.json`.

To try the motion workflow, run the encoder first, then the decoder:

```bash
python motion/code/dna_encode_100bp_v4.py
python motion/code/dna_decode_100bp_v4.py
```

The encoder writes the designed sequences to `motion/code/dna_sequences_100bp_v4/`. The decoder reads those sequences and writes `motion/code/decoded_100bp_v4/decode_report.json`. This is a computational round trip using the designs, **not** a test of sequencing accuracy.

## Sequencing data

The raw paired-end FASTQ files are not included in this repository. The default input directory is `../NCBI/`, a folder **beside** the repository. The names below are local filenames, not NCBI accession numbers.

| Sample | Encoded content | Read 1 | Read 2 |
| --- | --- | --- | --- |
| F2 | DNAdata Stores Parallelly Apple | `F2_1.fastq.gz` | `F2_2.fastq.gz` |
| F3 | DNAdata Stores Parallelly Orange | `F3_1.fastq.gz` | `F3_2.fastq.gz` |
| F4 | DNAdata Stores Parallelly Grape | `F4_1.fastq.gz` | `F4_2.fastq.gz` |
| FM | The three sentences assembled in one reaction | `FM_1.fastq.gz` | `FM_2.fastq.gz` |
| 123 | Walk → Crouch → Jump | `123_R1.fastq.gz` | `123_R2.fastq.gz` |
| 132 | Walk → Jump → Crouch | `132_R1.fastq.gz` | `132_R2.fastq.gz` |

### Analyze word samples

```bash
python word/ngs/analyze_figure4.py --input-dir ../NCBI --samples F2 F3 F4 FM
```

To analyze just one sample, replace `--samples F2 F3 F4 FM` with `--samples F2`. The script writes a JSON summary for each sample and an input manifest to `word/ngs/results/`.

### Reconstruct motion from sequencing reads

```bash
python motion/code/fastq_to_motion.py --sample 123
python motion/code/fastq_to_motion.py --sample 132
```

Each run creates a separate folder in `motion/code/results/`. Open `analysis.json` to check the observed order and coordinate accuracy, or `decoded_keyframes.png` to view the recovered poses. To use files elsewhere, specify both `--r1` and `--r2`.

The sample label selects the input files. The script determines the observed order from the reads and compares the recovered coordinates with the design **after** decoding.

For the separate Figure 5 analysis, run:

```bash
mkdir -p motion/results
python motion/code/analyze_ngs.py --ngs-dir ../NCBI --sample both
```

This analysis uses the reference files in [motion/inputs](motion/inputs/) and writes results to `motion/results/`.

## MATLAB notes

In MATLAB, set the current folder to [word/matlab](word/matlab/) and run `Letter_Encoding`. Enter the word, its numeric identifier, and whether it is a noun (`Y` or `N`). [primerselect.m](word/matlab/primerselect.m) supplies the primer sequences for that identifier. The script writes the encoded sequence to `DNA_encoded_<word>.txt` in the current folder.

**Correction to the archived script:** In [Letter_Encoding.m](word/matlab/Letter_Encoding.m#L46), the misspelled function name `rcsen` was corrected to [`rsenc`](https://www.mathworks.com/help/comm/ref/rsenc.html), the Reed–Solomon encoder in MATLAB Communications Toolbox. No other changes were made to this script.

The original MATLAB decoder (`단어 디코딩.m`) expects numbered, uncompressed FASTQ files. For the compressed files listed above, use the Python word analysis.

## Third-party software

The bundled copy of `reedsolo` is distributed with its [license](motion/code/vendor/reedsolo_LICENSE.txt).
