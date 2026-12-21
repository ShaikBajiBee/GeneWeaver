# GeneWeaver — GPU-Accelerated CRISPR Alignment Engine

**GeneWeaver** is a modular Python bioinformatics workbench, Flask web application, REST API, and CLI built for **CRISPR PAM target scanning, sgRNA off-target alignment, and comprehensive DNA/FASTA sequence analysis**.

---

## Key Features

- **GPU-Accelerated CRISPR Alignment Engine (`crispr_engine.py`)**:
  - Multi-backend execution: automatically selects **CuPy CUDA GPU** (`cupy-gpu`) when available, **NumPy vectorized CPU** (`numpy-cpu`), or a zero-dependency **2-Bit Bit-Parallel CPU Engine** (`bitparallel-cpu`) using packed 2-bit XOR mismatch counting.
  - Supports **SpCas9** (`5'-NGG-3'`, 20 nt), **SaCas9** (`5'-NNGRRT-3'`, 21 nt), and **Cas12a / Cpf1** (`5'-TTTV-3'`, 23 nt) across both `+` and `-` strands.
  - Heuristic on-target sgRNA efficiency scoring (GC balance, poly-T termination penalty, PAM-proximal seed preference) and CFD-inspired seed-weighted off-target specificity scoring (`On-Target`, `High/Moderate/Low Risk Off-Target`).
- **DNA Sequence Validation & Biochemical Properties (`analyzer.py`)**:
  - Strict base validation (`A`, `T`, `G`, `C`), nucleotide composition, GC/AT percentages, and global GC skew `(G - C) / (G + C)`.
  - Melting temperature ($T_m$), ssDNA/dsDNA molecular weight, ORF detection across forward reading frames, and protein isoelectric point ($pI$) / net charge at pH 7.4.
- **Restriction Endonuclease Digestion & Gel Simulation (`analyzer.py`)**:
  - Scans recognition sites (`EcoRI`, `BamHI`, `HindIII`, `NotI`, `PstI`, `SmaI`, `XhoI`, `TaqI`, `HaeIII`, `AluI`), cut coordinates, fragment lengths, and renders an in silico agarose gel lane vs. a 1 kb ladder.
- **Pairwise Alignment & SNP Variant Calling (`analyzer.py`)**:
  - Detects point mutations, Transition/Transversion ($T_s/T_v$) ratio, and functional impact (`Synonymous`, `Missense`, `Nonsense`).
- **PCR Primer Design & Reverse-Translation (`primers.py`)**:
  - Flanking forward/reverse primer generation with $T_m$ compatibility checks and peptide-to-degenerate-DNA reverse translation.
- **Multi-FASTA Batch Analysis & Genetic Distance Matrix (`batch_analyzer.py`)**:
  - Batch sequence metrics, pairwise Hamming distance / percent identity matrix, and closest/most-divergent pair identification.
- **Sliding-Window GC Skew & Origin Prediction (`gc_skew_analyzer.py`)**:
  - Sliding-window and cumulative GC skew calculation, $oriC$/$ter$ coordinate prediction, and inline SVG plot generation.
- **Codon Adaptation Index (`cai_analyzer.py`)**:
  - *E. coli* reference codon usage evaluation, geometric-mean CAI score, rare codon detection, and expression level classification.

---

## Project Structure

```text
GeneWeaver/
├── app.py                        # Flask web server, REST API & export routes
├── crispr_engine.py              # CRISPR PAM scanner & 2-bit/NumPy/CuPy sgRNA aligner
├── analyzer.py                   # Core DNA analysis, ORFs, digestion & SNP comparison
├── batch_analyzer.py             # Multi-FASTA comparative metrics & distance matrix
├── cai_analyzer.py               # Codon Adaptation Index (CAI) analyzer
├── gc_skew_analyzer.py           # Sliding-window GC skew & oriC prediction
├── primers.py                    # PCR primer design & reverse-translation engine
├── cli.py                        # Command-line interface (argparse)
├── requirements.txt              # Python dependencies
├── Dockerfile                    # Container build with test verification
├── docker-compose.yml            # Production compose stack with healthcheck
├── .github/workflows/            # GitHub Actions CI pipeline
├── sample.fasta                  # Sample single-record FASTA
├── sample_multi.fasta            # Sample multi-record comparative FASTA
├── templates/
│   └── index.html                # Tabbed web UI (Analysis, Comparison, CRISPR Engine)
├── static/
│   └── style.css                 # Responsive stylesheet
└── tests/
    ├── test_analyzer.py          # Core analyzer unit tests (20 tests)
    ├── test_api_endpoints.py     # REST API integration tests (10 tests)
    ├── test_batch_analyzer.py    # Batch & distance matrix tests (5 tests)
    ├── test_cai.py               # CAI unit tests (3 tests)
    ├── test_crispr_engine.py     # CRISPR scan, alignment & scoring tests (7 tests)
    ├── test_gc_skew.py           # Sliding GC skew & SVG tests (3 tests)
    └── test_primers.py           # Primer & reverse-translation tests (5 tests)
```

---

## Setup & Execution

### 1. Local Setup (Windows PowerShell)

```powershell
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python app.py
```

Open **`http://127.0.0.1:5000`** in your browser.
*(Optional acceleration: install `numpy` for vectorized CPU alignment or `cupy` for CUDA GPU execution; otherwise GeneWeaver automatically runs on the built-in 2-bit bit-parallel CPU engine.)*

### 2. Docker Execution

```powershell
docker compose up --build
```

---

## Command-Line Interface (`cli.py`)

```powershell
# 1. Analyze a DNA sequence
python cli.py -s ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG

# 2. Scan for CRISPR PAM targets (SpCas9, SaCas9, or Cas12a)
python cli.py -s ATGGCCATTGTAATGGGCCGCGG --crispr --cas SpCas9

# 3. Align an sgRNA guide with off-target mismatch scoring
python cli.py -s ATGGCCATTGTAATGGGCCGCGG --guide AUGGCCAUUGUAAUGGGCCG --max-mm 4 --json

# 4. Compare query vs. reference for SNPs
python cli.py -s ATGGCCATTGTA --compare ATGGCCATGGTA

# 5. Design flanking PCR primers / restriction sites / GC skew
python cli.py -f sample.fasta --primers
python cli.py -f sample.fasta --enzymes
python cli.py -f sample.fasta --skew

# 6. Multi-FASTA batch analysis & genetic distance matrix
python cli.py -f sample_multi.fasta --batch
```

---

## REST API Endpoints

| Method | Endpoint | Purpose |
| :--- | :--- | :--- |
| `GET` | `/api/health` | Service health check |
| `GET` | `/api/crispr/status` | Active CRISPR acceleration backend & Cas system specs |
| `POST` | `/api/crispr/scan` | Scan sequence for PAM targets and rank candidate sgRNAs |
| `POST` | `/api/crispr/align` | Align an sgRNA guide (`DNA`/`RNA`) and score off-target risk |
| `POST` | `/api/analyze` | Full single-sequence biochemical, ORF, and digestion report |
| `POST` | `/api/compare` | Pairwise reference vs. query SNP variant detection |
| `POST` | `/api/primers` | Flanking PCR primer design |
| `POST` | `/api/reverse-translate` | Peptide to degenerate IUPAC DNA consensus |
| `POST` | `/api/batch-analyze` | Multi-FASTA metrics and pairwise genetic distance matrix |

---

## Running Automated Tests

Run the complete test suite (**53/53 tests passing** across 7 test suites):

```powershell
python -m unittest discover tests -v
```

---

## Disclaimer
Developed as an internship project (`ITS/PY/1469`) for computational learning, bioinformatics simulation, and Python software engineering workflows.


## Project Testing and Quality Assurance

GeneWeaver includes automated testing to validate its bioinformatics analysis modules, REST API endpoints, and command-line tools.

The testing framework verifies DNA sequence validation, sequence analysis, batch processing, PCR primer design, GC skew analysis, Codon Adaptation Index calculations, and CLI functionality.

The project uses Python unittest-based testing, Docker configuration, and GitHub Actions CI to improve reliability, maintainability, and deployment readiness.

These testing and automation practices help ensure that new features work correctly and existing functionality remains stable.

## Project Maintenance and Future Improvements

GeneWeaver is continuously improved through testing, documentation, and code quality updates. Future enhancements include better sequence analysis, improved error handling, additional genomic data support, and optimized performance. Regular maintenance helps keep the application reliable and easy to use.

 "`n## Development Progress`n- Verified project setup, Flask dependencies, and Git tracking for final review submission."

- [2026-12-20] Added Flask route validation notes and verified repository sync for final review.

- [2026-12-20] Reviewed virtual environment exclusions (.gitignore) and verified clean Flask startup.

- [2026-12-21] Completed Day 19 review: verified Flask app configuration, routes, and dependency notes.

- [2026-12-21] Final review prep: verified Flask routes, environment setup, and GitHub sync.

- [2026-12-22] Final documentation wrap-up and repository verification for GeneWeaver.

- [2026-12-22] Final commit (20/20): completed GeneWeaver documentation and verified repository readiness for review.
