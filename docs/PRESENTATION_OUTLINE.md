# Presentation (PPT) Slide Outline — GeneWeaver

## Slide 1: Title Slide
- **Title:** `"GeneWeaver": GPU-Accelerated CRISPR Alignment Engine`
- **Subtitle:** Python Development Internship Capstone (`ITS/PY/1469` · Batch-22.1)
- **Presenter:** Shaik Baji Bee (Data Associate L1. Intern)

## Slide 2: Problem Statement & Objective
- Designing CRISPR-Cas9/Cas12a guide RNAs requires fast scanning of PAM sites and accurate off-target mismatch scoring.
- Traditional tools often require heavy external binaries or lack an integrated web UI, REST API, and CLI in pure Python.
- **Goal:** Build a modular, GPU-ready Python bioinformatics platform with zero-dependency CPU fallback.

## Slide 3: System Architecture
- **Frontend:** Tabbed HTML/CSS/JS UI (`Sequence Analysis`, `Variant & SNP Comparison`, `CRISPR Alignment Engine`).
- **Backend (`Flask`):** Web views, JSON/TXT export, and 9 REST API endpoints (`/api/crispr/*`, `/api/analyze`, etc.).
- **CLI (`cli.py`):** Scriptable pipelines with `--crispr`, `--guide`, `--cas`, `--compare`, `--batch`, `--skew`, `--json`.

## Slide 4: CRISPR Alignment Engine (`crispr_engine.py`)
- Supported systems: **SpCas9** (`NGG`, 20 nt), **SaCas9** (`NNGRRT`, 21 nt), **Cas12a** (`TTTV`, 23 nt).
- Dual-strand (`+` / `-`) IUPAC PAM extraction & genomic cut-site calculation.
- Execution hierarchy: **CuPy CUDA GPU** -> **NumPy Vectorized CPU** -> **2-Bit Bit-Parallel CPU** (`A=00, C=01, G=10, T=11` XOR mismatch counting).

## Slide 5: Scoring & Off-Target Risk Classification
- **On-Target Efficiency (0–100):** Optimal GC (`40–60%`), RNA Pol III poly-T (`TTTT`) penalty, PAM-proximal seed nucleotide bonuses.
- **Off-Target Specificity (1–100):** CFD-inspired seed-weighted penalties (positions 1–8 near PAM penalized heaviest).
- Risk tiers: `On-Target`, `High Risk Off-Target` (1–2 MM), `Moderate Risk Off-Target` (3 MM), `Low Risk Off-Target` (4+ MM).

## Slide 6: Additional Bioinformatics Capabilities
- **Core DNA Metrics:** Nucleotide composition, GC skew, $T_m$, molecular weight, ORFs, $pI$.
- **Restriction Digestion & Agarose Gel:** 10 standard enzymes + simulated gel lane vs. 1 kb ladder.
- **Comparative & Expression Tools:** Pairwise SNP calling ($T_s/T_v$), PCR primer design, Multi-FASTA distance matrix, Sliding GC skew ($oriC$/$ter$ SVG), and CAI analysis.

## Slide 7: Evaluation & Benchmark Results
- **Automated Testing:** `53/53` `unittest` cases passing across 7 modules (`test_crispr_engine.py`, `test_api_endpoints.py`, etc.).
- **Local Benchmark (`bitparallel-cpu`):**
  - `1,000 bp` (137 targets): Scan `1.975 ms` | Align `4.355 ms`
  - `10,000 bp` (1,180 targets): Scan `18.036 ms` | Align `18.749 ms`
  - `50,000 bp` (6,163 targets): Scan `101.690 ms` | Align `112.547 ms`

## Slide 8: DevOps, Containerization & CI/CD
- `Dockerfile` & `docker-compose.yml` with automated test verification during image build and `/api/health` healthcheck.
- GitHub Actions CI (`.github/workflows/python-app.yml`) testing Python `3.10`, `3.11`, and `3.12` plus CLI checks.

## Slide 9: Live Demo Plan
1. Run `python app.py` and open `http://127.0.0.1:5000`.
2. Demo **CRISPR Alignment Engine** tab: `Load CRISPR Demo` -> `Scan PAM Targets` -> `Align sgRNA & Score Off-Targets`.
3. Show CLI output (`python cli.py -s ATGGCCATTGTAATGGGCCGCGG --guide AUGGCCAUUGUAAUGGGCCG`) and test run (`53/53 OK`).

## Slide 10: Conclusion & Future Enhancements
- Delivered a unified, well-tested Python bioinformatics and CRISPR alignment suite ready for local, CLI, and Docker deployment.
- Future enhancements: indexed genome-scale k-mer pre-filtering and interactive CRISPR cut-site SVG plotting.
