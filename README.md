# SeqSense

**SeqSense** is a DNA sequence analysis toolkit built with Python, Biopython and
Streamlit. You give it a DNA sequence (FASTA file, TXT file, or pasted text) and
it reports nucleotide composition, GC content, the reverse complement, and
potential open reading frames (ORFs), with charts and downloadable reports.

SeqSense is a learning and demonstration project. It is **not** a clinical tool
and does not perform gene annotation, clinical diagnosis or definitive gene
prediction.

## Project status

| Phase | Scope | Status |
| ----- | ----- | ------ |
| 1 | Project foundation, environment, app shell | ✅ Complete |
| 2 | Sequence input and validation | Next |
| 3 | Nucleotide frequency analysis | Planned |
| 4 | GC content analysis | Planned |
| 5 | Reverse complement | Planned |
| 6 | ORF detection (six frames) | Planned |
| 7 | Streamlit dashboard | Planned |
| 8 | Export and reporting | Planned |
| 9 | Testing and optimisation | Planned |
| 10 | Documentation and finalisation | Planned |

The project is built one working phase at a time. Modules listed in the roadmap
are created when their phase begins, not as empty placeholders.

## Technology stack

| Technology | Role |
| ---------- | ---- |
| Python | Language for all analysis and interface code |
| Biopython | Parsing FASTA (`SeqIO`), sequence objects, reverse complement, translation |
| Streamlit | Local interactive application |
| Pandas | Tables and CSV export |
| Matplotlib | Charts (nucleotide composition, sliding-window GC) |
| Pytest | Automated tests |

Matplotlib is used instead of Plotly because it needs no extra browser-side
JavaScript bundle and covers the charts this project needs.

## Requirements

- Python 3.10 or newer (developed and verified on Python 3.14.7)
- `pip`

## Installation

From the project root:

```bash
# 1. Create a virtual environment (one time only)
python -m venv .venv

# 2. Activate it
source .venv/Scripts/activate     # Git Bash on Windows (Freebuff terminal)
# .venv\Scripts\Activate.ps1      # PowerShell on Windows
# .venv\Scripts\activate.bat      # Command Prompt on Windows
# source .venv/bin/activate       # macOS / Linux

# 3. Install dependencies
pip install -r requirements.txt
```

A virtual environment is a per-project copy of Python's packages. It keeps
SeqSense's pinned versions separate from the rest of your machine, so the
project behaves the same way later.

## Running the application

With the virtual environment activated:

```bash
streamlit run app.py
```

Streamlit prints a local URL and normally opens it automatically
(`http://localhost:8501`). If your terminal cannot open a browser, start it in
headless mode and open the URL yourself:

```bash
streamlit run app.py --server.headless true
```

Stop the server with `Ctrl+C`.

## Testing

```bash
python -m pytest tests
```

`python -m pytest` (rather than plain `pytest`) puts the project root on
Python's import path, so `src` imports resolve without extra configuration.

The Phase 1 suite checks that Python, Biopython, Streamlit, Pandas, Matplotlib
and Pytest are installed, that `app.py` exists, and that the example FASTA file
parses into one non-empty record using only valid IUPAC DNA letters.

## Project structure

```
seqsense/
├── app.py                  Streamlit entry point (shell in Phase 1)
├── requirements.txt        Pinned dependencies
├── README.md               This file
├── .gitignore              Excludes .venv, caches and generated reports
├── data/
│   └── example.fasta       Small synthetic example sequence for demos and tests
├── reports/
│   └── .gitkeep            Keeps the (empty) reports directory in git
├── src/
│   └── __init__.py         Package docstring and module roadmap
└── tests/
    └── test_environment.py Phase 1 environment and data checks
```

Later phases add one module per responsibility inside `src/` (sequence loading,
validation, nucleotide analysis, GC analysis, reverse complement, ORF detection,
report generation) with a matching test file in `tests/`.

## Example data

`data/example.fasta` contains a **synthetic** 114 bp sequence created for this
project. It starts with `ATG`, ends with the stop codon `TAA`, contains no
internal stop codons, and has a GC content of 51.8%. It is teaching data, not a
real gene, and should not be cited as one.

## Limitations (Phase 1)

- No sequence input, analysis or export yet; `app.py` only reports environment
  status and the roadmap.
- `reports/` is present but unused until Phase 8.
- Pinned versions are those verified on Windows with Python 3.14.7.

## Roadmap

Sequence validation for FASTA/TXT/pasted input and the IUPAC ambiguous DNA
alphabet, nucleotide and GC analysis with charts, reverse complement,
six-frame ORF detection with documented coordinate rules, the full dashboard,
CSV/TXT/FASTA/consolidated exports, a full test pass, and final documentation.
