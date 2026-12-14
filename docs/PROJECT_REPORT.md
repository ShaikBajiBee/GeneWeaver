# Project Report — "GeneWeaver": GPU-Accelerated CRISPR Alignment Engine

- **Intern Name:** Shaik Baji Bee
- **Role / Domain:** Data Associate L1. Intern — Python Development
- **Reference No.:** `ITS/PY/1469`
- **Batch:** Batch-22.1 (Python Development, 3 Months)
- **Repository:** `https://github.com/ShaikBajiBee/GeneWeaver`

---

## 1. Executive Summary & Objective
**GeneWeaver** is a modular Python bioinformatics platform designed to perform fast **CRISPR PAM target discovery**, **sgRNA on-target/off-target alignment**, and **comprehensive DNA/FASTA sequence analysis**. It exposes three interfaces—an interactive Flask web workbench, a JSON REST API, and an `argparse` CLI—backed by automated unit/integration tests, Docker containerization, and GitHub Actions CI.

---

## 2. System Architecture

| Layer | File(s) | Responsibilities |
| :--- | :--- | :--- |
| **CRISPR Engine** | `crispr_engine.py` | IUPAC PAM matching (`SpCas9`, `SaCas9`, `Cas12a`), 2-bit integer encoding, CuPy/NumPy/2-bit CPU mismatch counting, efficiency & seed-weighted off-target scoring |
| **Core Genomics** | `analyzer.py` | Sequence validation, GC/AT content, $T_m$, molecular weight, ORFs, $pI$, restriction digestion, SNP variant calling |
| **Specialized Modules** | `primers.py`, `batch_analyzer.py`, `gc_skew_analyzer.py`, `cai_analyzer.py` | PCR primer design, reverse-translation, multi-FASTA distance matrix, sliding GC skew + SVG plot, Codon Adaptation Index |
| **Web & REST API** | `app.py`, `templates/index.html`, `static/style.css` | Flask routes, JSON/TXT export, REST API (`/api/crispr/*`, `/api/analyze`, `/api/compare`, etc.), 3-tab UI |
| **CLI** | `cli.py` | Scriptable terminal workflows (`--crispr`, `--guide`, `--cas`, `--compare`, `--batch`, `--skew`, `--json`) |
| **DevOps & QA** | `tests/`, `Dockerfile`, `docker-compose.yml`, `.github/workflows/python-app.yml` | 53 automated `unittest` cases, containerized deployment with healthcheck, multi-Python CI |

---

## 3. CRISPR Alignment Algorithm & Acceleration Design
1. **Backend Selection (`get_acceleration_status`)**:
   - Detects CUDA GPU availability via `cupy` (`cupy-gpu`).
   - Falls back to vectorized array comparison via `numpy` (`numpy-cpu`) or a zero-dependency **2-Bit Bit-Parallel CPU Engine** (`bitparallel-cpu`) packing bases (`A=00, C=01, G=10, T=11`) into integers for XOR mismatch counting.
2. **PAM Scanning (`scan_crispr_targets`)**:
   - Scans both `+` and `-` strands against IUPAC PAM motifs (`NGG`, `NNGRRT`, `TTTV`), computes genomic cut sites, and scores candidate sgRNA efficiency (`0–100`) using GC range (`40–60%`), poly-T (`TTTT`) penalty, and PAM-proximal base preferences.
3. **Off-Target Alignment (`align_sgrna_targets`)**:
   - Normalizes RNA (`U -> T`), counts mismatches across all PAM-adjacent protospacers up to `max_mismatches`, and computes CFD-inspired seed-weighted specificity (`100` for exact match; stronger penalties within 8 nt of the PAM).

---

## 4. Verification & Evaluation Results

### 4.1 Automated Test Suite
- Command: `python -m unittest discover tests -v`
- Result: **53/53 tests passing** across 7 test suites:
  - `test_analyzer.py` (20 tests)
  - `test_api_endpoints.py` (10 tests)
  - `test_crispr_engine.py` (7 tests)
  - `test_batch_analyzer.py` (5 tests)
  - `test_primers.py` (5 tests)
  - `test_cai.py` (3 tests)
  - `test_gc_skew.py` (3 tests)

### 4.2 CRISPR Engine Runtime Benchmark (2-Bit Bit-Parallel CPU Engine)
Measured locally on synthetic random DNA sequences (`SpCas9`, `NGG` PAM, `20 nt` guide, `max_mismatches=4`):

| Sequence Length | SpCas9 PAM Targets Found | `scan_crispr_targets` Time | `align_sgrna_targets` Time |
| :--- | :---: | :---: | :---: |
| `1,000 bp` | 137 | `1.975 ms` | `4.355 ms` |
| `10,000 bp` | 1,180 | `18.036 ms` | `18.749 ms` |
| `50,000 bp` | 6,163 | `101.690 ms` | `112.547 ms` |

---

## 5. Future Scope
- Multi-chromosome / whole-genome FASTA streaming and indexed k-mer pre-filtering for large genomes.
- Interactive SVG visualization of CRISPR cut sites alongside restriction digestion maps.
- Exporting CRISPR alignment reports directly to CSV/JSON from the web tab.
