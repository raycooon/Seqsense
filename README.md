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
| 2 | Sequence input and validation | ✅ Complete |
| 3 | Nucleotide frequency analysis | Next |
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

The suite is split by responsibility:

| Test file | Covers |
| --------- | ------ |
| `test_environment.py` | Installed packages, `app.py` presence, example FASTA parses |
| `test_sequence_validator.py` | Cleaning, IUPAC alphabet, invalid characters, positions |
| `test_sequence_loader.py` | FASTA/TXT/pasted input, identifiers, decode and format errors |

## Sequence input and validation

The `src` modules are usable without Streamlit:

```python
from src.sequence_loader import load_pasted_sequence, load_sequence_from_path

# Pasted text: whitespace is removed, lowercase is uppercased.
sequence = load_pasted_sequence("  atg cgt\nACGT  ")
print(sequence.identifier)  # pasted_sequence
print(sequence.sequence)    # ATGCGTACGT

# A FASTA file keeps its record identifier and description.
record = load_sequence_from_path("data/example.fasta")
print(record.identifier)    # seqsense_example
print(record.length)        # 114
```

### Input rules

- **File types:** `.fasta`, `.fa`, `.fna`, `.fas` and `.txt` (case-insensitive).
- **TXT flexibility:** if the first non-blank line of a `.txt` file starts with
  `>`, the file is parsed as FASTA.
- **One sequence at a time:** a FASTA file with several records raises an error
  instead of silently using the first one.
- **Alphabet:** `A`, `C`, `G`, `T` plus the IUPAC ambiguity codes
  `N R Y S W K M B D H V`. Ambiguous codes are accepted and counted separately.
- **No silent substitution:** invalid characters are reported with 1-based
  positions in the cleaned sequence. `U` gets an extra note explaining that it
  belongs to RNA, where uracil replaces thymine.
- **Encoding:** uploaded files must be UTF-8 (a byte-order mark is tolerated).
- **Blank lines:** leading blank lines, wrapped sequence lines, spaces, tabs and
  Windows (CRLF) line endings are all accepted.
- **Identifier rules:** FASTA identifiers/descriptions are preserved exactly;
  a plain `.txt` file uses its file name without the extension.

### Error types

Every error is a `ValueError`, so the interface can catch them uniformly:

| Error | Raised when |
| ----- | ----------- |
| `EmptySequenceError` | No nucleotides remain after removing whitespace |
| `InvalidSequenceError` | A character is not in the IUPAC DNA alphabet |
| `EmptyFileError` | The uploaded file contains no text |
| `UnsupportedFileFormatError` | The extension is not `.fasta`/`.fa`/`.fna`/`.fas`/`.txt` |
| `MalformedFastaError` | FASTA text is headerless, has an empty header, or confuses Biopython |
| `MultipleFastaRecordsError` | More than one FASTA record is present |
| `SequenceLoadingError` | The file is missing, unreadable or not UTF-8 |

## Project structure

```
seqsense/
├── app.py                     Streamlit entry point (shell until Phase 7)
├── requirements.txt           Pinned dependencies
├── README.md                  This file
├── .gitignore                 Excludes .venv, caches and generated reports
├── data/
│   └── example.fasta          Small synthetic example sequence for demos and tests
├── reports/
│   └── .gitkeep               Keeps the (empty) reports directory in git
├── src/
│   ├── __init__.py            Package docstring and module roadmap
│   ├── sequence_loader.py     FASTA/TXT/pasted input -> DNASequence
│   └── sequence_validator.py  Cleaning, IUPAC alphabet check, counts
└── tests/
    ├── test_environment.py    Environment and example-data checks
    ├── test_sequence_loader.py
    └── test_sequence_validator.py
```

Later phases add one module per responsibility inside `src/` (nucleotide
analysis, GC analysis, reverse complement, ORF detection, report generation)
with a matching test file in `tests/`.

## Example data

`data/example.fasta` contains a **synthetic** 114 bp sequence created for this
project. It starts with `ATG`, ends with the stop codon `TAA`, contains no
internal stop codons, and has a GC content of 51.8%. It is teaching data, not a
real gene, and should not be cited as one.

## Limitations (after Phase 2)

- The loading and validation modules exist, but `app.py` does not yet offer file
  upload or a paste box; those controls arrive with the interface in Phase 7.
- One sequence per analysis. Multi-record FASTA files are rejected, not sampled.
- FASTA parsing is via Biopython's strict `fasta` parser; `fasta-pearson`
  comment syntax (`;` lines) is not supported.
- No analysis features yet (composition, GC, reverse complement, ORFs) and no
  export; `reports/` stays unused until Phase 8.
- Files must be UTF-8; no legacy encodings or compressed (`.gz`) input.
- Pinned versions are those verified on Windows with Python 3.14.7.

## Roadmap

Nucleotide and GC analysis with charts, reverse complement, six-frame ORF
detection with documented coordinate rules, the full dashboard, CSV/TXT/FASTA/
consolidated exports, a full test pass, and final documentation.
