# SeqSense

**SeqSense** is a DNA sequence analysis toolkit built with Python, Biopython and
Streamlit. You give it a DNA sequence (FASTA file, TXT file, or pasted text) and
it reports nucleotide composition, GC content, the reverse complement, and
potential open reading frames (ORFs), with charts, CSV/FASTA exports, a PDF
scientific report and a validation panel.

SeqSense is a learning and demonstration project. It is **not** a clinical tool
and does not perform gene annotation, clinical diagnosis or definitive gene
prediction.

## Project status

| Phase | Scope | Status |
| ----- | ----- | ------ |
| 1 | Project foundation, environment, app shell | ✅ Complete |
| 2 | Sequence input and validation | ✅ Complete |
| 3 | Nucleotide frequency analysis | ✅ Complete |
| 4 | GC content analysis | ✅ Complete |
| 5 | Reverse complement | ✅ Complete |
| 6 | ORF detection (six frames) | ✅ Complete |
| 7 | Interface refinement | ✅ Complete |
| 8 | Export and reporting | 🟡 In review |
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
| Matplotlib | Charts (nucleotide composition, sliding-window GC, six-frame ORF map) |
| ReportLab | A4 PDF scientific report |
| pypdf | PDF verification in the automated tests |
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
| `test_nucleotide_analysis.py` | Base counts, percentages, ambiguity handling, frequency table |
| `test_frequency_plot.py` | Bar chart bars, colours, labels, legend, PNG rendering |
| `test_gc_analysis.py` | Overall GC, denominator rules, window geometry, window validation |
| `test_gc_plot.py` | GC profile line, gaps, reference line, axis limits, PNG rendering |
| `test_chart_theme.py` | Light/dark palettes, unknown-name handling, colour contrast |
| `test_sequence_transformations.py` | Complements, reverse complements, IUPAC pairs, normalisation |
| `test_orf_analysis.py` | Six frames, start/stop rules, nested ORFs, reverse coordinates, translation, ambiguity |
| `test_orf_plot.py` | Six-frame map, ORF placement, arrow direction, empty result |
| `test_orf_testing.py` | Twelve predefined cases, independent expected values, field comparison, deliberate failure detection |
| `test_app_sequence_input.py` | Paste/FASTA/TXT input, record switching, error retention, analysis wiring |
| `test_app_orf_detection.py` | ORF results from pasted, FASTA, TXT and multi-record input |
| `test_app_orf_testing.py` | Validation panel button, dashboard, PASS/FAIL details, normal analysis unaffected |
| `test_export_data.py` | CSV columns and values, FASTA formatting, ORF/protein labels, empty ORF handling |
| `test_report_generator.py` | PDF structure, content, metadata, charts, page numbers, footer, empty/undefined results |
| `test_app_exports.py` | Export tab, offered downloads, no-ORF behaviour, on-request PDF preparation |

The suite currently holds **467 tests**.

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
- **Multiple FASTA records:** the page reads every record and offers them in a
  selector; the analyses always run on one selected record at a time. The
  original single-sequence loader helpers still raise
  `MultipleFastaRecordsError` instead of silently using the first record.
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

## Interactive sequence input

The page has a **DNA Sequence Input** section directly below the header:

1. Choose **Paste sequence**, **Upload FASTA (.fasta, .fa, .fna)** or
   **Upload TXT (.txt)**.
2. Paste the sequence or choose the file.
3. Select **Analyse Sequence**.

The submitted sequences are kept in Streamlit session state, so changing the
selected FASTA record, moving a GC slider or switching a tab does not discard
them. When a file contains several FASTA records, a **Sequence record** selector
lists each one with its original identifier and length. Every analysis below —
nucleotide frequency, GC content, sliding-window GC, complement and reverse
complement — is recalculated from the active selection.

Invalid input is rejected by the Phase 2 validator: the page shows the error and
keeps the previously active sequence on screen, so a bad edit never wipes a
valid analysis. Before anything is submitted, the bundled `data/example.fasta`
record is used as the demonstration.

```python
from src.sequence_loader import load_sequences_from_file_bytes

records = load_sequences_from_file_bytes(file_bytes, "multi.fasta")
records[0].identifier   # identifier preserved from the FASTA header
```

No sequence parsing or biology is written in `app.py`; the page calls the
loader and the Phase 3–5 analysis modules.

## Nucleotide frequency analysis (Phase 3)

```python
from src.nucleotide_analysis import analyse_nucleotide_frequency

analysis = analyse_nucleotide_frequency("ATGCNN")

analysis.length            # 6
analysis.counts           # {'A': 1, 'T': 1, 'G': 1, 'C': 1, 'N': 2}
analysis.ambiguous_letters # ('N',)
analysis.percentage_of("A")  # 16.666...
analysis.to_dataframe()    # Base / Count / Percentage (%) / Type
```

The result is a frozen `NucleotideAnalysis` dataclass, so it cannot be edited by
accident after it is built. Each row is a `NucleotideFrequency` holding a base,
its count, its percentage and whether it is canonical or ambiguous.

### Counting rules

- **All four canonical bases are always reported**, including a base with a
  count of 0, so an absent base is visible rather than missing.
- **Ambiguity codes are counted separately.** `N` means "A, C, G or T, unknown
  which", so it is never added to any one base or split between the four.
  Only the codes that actually appear get a row.
- **Percentages use the full sequence length** as the denominator
  (`count / length × 100`). With ambiguity codes present the four canonical
  percentages therefore add up to less than 100; the ambiguous rows make up
  the rest, so all rows total 100.
- **The analysis validates its input** with the Phase 2 validator, so lowercase
  and wrapped text are accepted and invalid characters raise an error instead
  of being counted as an unknown base.
- **Table percentages are rounded to 2 decimals** for display; the analysis
  object keeps the exact values. Because of rounding, a table's percentages can
  total 99.99 or 100.01.

### Chart

`src/frequency_plot.py` builds a Matplotlib bar chart from a
`NucleotideAnalysis`. Canonical bases use the SeqSense accent colour; ambiguity
codes get grey bars and a legend. The module avoids `pyplot` and attaches an
Agg canvas, so it renders identically in tests and inside the Streamlit server
without needing a display.

```python
from src.frequency_plot import build_frequency_bar_chart

figure = build_frequency_bar_chart(analysis)
figure.savefig("reports/frequency.png", dpi=150)
```

## GC content analysis (Phase 4)

```python
from src.gc_analysis import analyse_gc_content

analysis = analyse_gc_content("GGCCATATGGCC", window_size=4, step_size=4)

analysis.gc_count         # 8
analysis.canonical_count  # 12
analysis.gc_percentage    # 66.666...
analysis.windows          # (GCWindow(start=0, end=4, ...), ...)
analysis.to_dataframe()   # Window / Start / End / GC bases / Canonical bases / GC (%)
```

### Overall GC rules

- **The denominator is the canonical count** (`A + T + G + C`), not the full
  sequence length. `ACGTNNNN` is therefore 50 %, not 25 %: only the four
  positions that name a base are counted.
- **Ambiguity codes are excluded from both the numerator and the denominator.**
  Phase 3 reports each base as a share of the *full* sequence because it asks
  "what is this sequence made of?". GC asks "of the bases we can call, how many
  are G or C?", so unknown positions are removed. The two percentages are not
  interchangeable on sequences that contain ambiguity codes.
- **Undefined is not zero.** `NNNN` has no canonical base, so `gc_percentage` is
  `None`; reporting 0 % would claim the region is AT-rich, which the data does
  not say. An empty sequence is rejected by the Phase 2 validator with
  `EmptySequenceError` instead of being treated as 0 %.
- **Biopython's convention differs for `S` and `W`.** `Bio.SeqUtils.gc_fraction`
  counts `S` ("G or C") as a GC base and `W` ("A or T") as an AT base. SeqSense's
  Phase 3 rule treats every non-ACGT letter as ambiguous, so each window is
  reduced to its canonical letters before `gc_fraction` is called. `ACTGS` is
  therefore 50 %, where Biopython's default would say 60 %.

### Sliding window

```python
analysis = analyse_gc_content(sequence, window_size=20, step_size=10)

analysis.window_size   # 20
analysis.step_size     # 10
first = analysis.windows[0]
first.start            # 0   (0-based, inclusive)
first.end              # 20  (exclusive)
analysis.sequence[first.start:first.end]
```

- **Positions are 0-based and end-exclusive**, like Python slicing: `start` is
  the index of the first nucleotide and `end` is one past the last, so the
  window covers `start` to `end - 1` (positions 1-20 in 1-based biological
  notation). The table shows both so the coordinates can be checked.
- **Only full-length windows are reported.** The trailing fragment at the end of
  the sequence is dropped, so every window has the same size and the percentages
  stay comparable.
- **The step controls overlap:** `step < window` overlaps, `step == window` tiles
  the sequence, and `step > window` leaves gaps.
- **Each window has its own canonical denominator**, so an ambiguity code inside
  a window is removed from that window's percentage only.
- **A window with no canonical bases reports `None`** and is drawn as a gap in
  the chart rather than as 0 %.
- **Invalid settings raise:** a missing partner setting, a size below 1, a window
  longer than the sequence, or a non-integer size.

### Chart

`src/gc_plot.py` draws window starts on the x-axis and GC content (0-100 %) on
the y-axis, with the overall GC as a dashed reference line. Undefined windows
break the line instead of dipping to 0. Like the Phase 3 chart it avoids
`pyplot` and attaches an Agg canvas, so it renders in tests and inside the
Streamlit server without a display.

```python
from src.gc_plot import build_gc_profile_chart

figure = build_gc_profile_chart(analysis)
figure.savefig("reports/gc_profile.png", dpi=150)
```

### Chart theming

All three chart modules accept `theme="light"` (the default) or `theme="dark"`,
and `src/chart_theme.py` holds the palettes. The Streamlit page is locked to the
light editorial palette in `.streamlit/config.toml` and passes
`APP_CHART_THEME = "light"` to every chart. The dark palette remains available
to direct Python callers but is not used by the application.

The figure and axes backgrounds are **transparent** by design: the page's
`#F5F2E9` paper shows through, which avoids guessing Streamlit's exact
background colour and removes the card edge entirely. Exported PNGs therefore
carry an alpha channel; flatten them with
`figure.savefig(path, facecolor="white")` when an opaque image is wanted.

## Reverse complement (Phase 5)

```python
from src.sequence_transformations import transform_sequence

result = transform_sequence("  atg cgt\n  ")

result.original            # ATGCGT
result.complement          # TACGCA
result.reverse_complement  # ACGCAT
```

`complement_sequence()` and `reverse_complement_sequence()` are also available
when only one form is needed. All three helpers validate their input with the
Phase 2 validator, so lowercase text and whitespace are accepted and invalid
characters raise the usual errors.

### Complement vs reverse complement

DNA strands pair by the rules **A–T** and **G–C**. The *complement* is the
partner strand written in the same left-to-right order. Because the two strands
of a double helix run in opposite directions, the partner strand is normally
written 5' to 3' in the other direction — that is the *reverse complement*.
They are not the same string: for `ATGC` the complement is `TACG`, while the
reverse complement is `GCAT`.

- **Biopython performs the pairing.** `Seq.complement()` and
  `Seq.reverse_complement()` already encode every IUPAC pair
  (`R`↔`Y`, `K`↔`M`, `B`↔`V`, `D`↔`H`, and `S`/`W`/`N` with themselves), so
  SeqSense does not keep a second hand-written substitution table.
- **Output format is consistent:** uppercase, no whitespace, matching
  `DNASequence.sequence`. Lowercase input is normalised, not echoed back in
  mixed case.
- **Ambiguity codes stay ambiguous.** An `N` complements to `N`; SeqSense never
  guesses which base it stands for.
- **Applying the reverse complement twice returns the normalised original**, a
  property the tests check for canonical, lowercase and fully ambiguous input.
- **Empty and invalid input behaves as elsewhere:** an empty sequence raises
  `EmptySequenceError`, and a non-DNA character raises `InvalidSequenceError`.

## Open reading frames (Phase 6)

```python
from src.orf_analysis import detect_orfs

analysis = detect_orfs("AAAATGAAATAACCC")

analysis.count                  # 1
analysis.incomplete_start_count # 0
orf = analysis.orfs[0]
orf.identifier                  # ORF+1.1
orf.dna_sequence                # ATGAAATAA
orf.protein_sequence            # MK
orf.signed_frame                # +1
orf.start, orf.stop             # 3, 12  (0-based, half-open)
orf.coordinates_text            # 4..12  (1-based, inclusive)
orf.length                      # 9 nt, including the stop codon
orf.protein_length              # 2 aa, stop excluded
analysis.to_dataframe()
```

### What counts as an ORF

SeqSense reports **complete** ORFs: a literal `ATG` start codon followed, in
the same reading frame, by the first literal `TAA`, `TAG` or `TGA` stop codon.
The search covers all six frames — +1, +2 and +3 on the forward strand, and
-1, -2 and -3 on the reverse strand through its reverse complement.

- **Every ATG is evaluated separately.** A nested in-frame ATG produces its own
  ORF sharing the outer ORF's stop codon, and an ATG after a stop starts
  another ORF in the same frame.
- **Incomplete starts are not ORFs.** An ATG with no downstream in-frame stop
  codon is counted in `incomplete_start_count` so the interface can explain an
  empty result, but it is never reported as a complete ORF.
- **Translation uses the standard genetic code** (NCBI table 1) through
  Biopython. The start methionine is included and the terminal stop codon is
  removed, so `protein_length == length // 3 - 1`.

### Coordinate conventions

Internally, `ORF.start` and `ORF.stop` are **zero-based and half-open** on the
input forward sequence, so `length == stop - start` and a forward ORF satisfies
`dna_sequence == sequence[start:stop]`.

Reverse-strand coordinates also refer to the **input forward sequence**, not to
the reverse complement: a reverse ORF's DNA is
`reverse_complement(sequence[start:stop])`, and its 5' end is the input base at
`stop - 1`. The conversion from reverse-complement indices is done once, in
`src/orf_analysis.py`.

The interface shows **one-based, inclusive** coordinates, as biologists write
them: `start_1based = start + 1` and `stop_1based = stop`.

### Ambiguous nucleotides

IUPAC codes are preserved and never resolved. A triplet must be exactly `ATG`
to start or exactly `TAA`/`TAG`/`TGA` to stop, so `NTG` or `TAR` is never a
definite start or stop. Biopython translates an ambiguous codon to a single
amino acid only when every possible expansion agrees (for example `GCN` to
alanine); otherwise the residue is `X`. A codon such as `TAR` is compatible
only with stop codons, but because it did not actually end the ORF it is shown
as `X`, not as a misleading `*`.

### ORF Testing & Validation panel

The **ORF validation** tab runs twelve predefined sequences through the same
`detect_orfs` function used everywhere else and compares the result with
values that were verified separately, without importing the analysis module.
Keeping it in its own tab means the validation detail never dominates the
normal sequence analysis.

1. Open the **ORF validation** tab.
2. Choose **Run all ORF tests**.
3. Read the dashboard: total, passed, failed and overall pass rate.
4. Open any case to see its input sequence, expected ORFs, actual ORFs and a
   field-by-field comparison table. Each row has its own PASS/FAIL status.
   Actual ORFs are listed under the identifier SeqSense assigned, such as
   `ORF+1.1` or `ORF-2.1`, and the comparison table uses the same identifier so
   a failed row points straight at that ORF.

The cases cover a basic forward ORF, a reverse ORF, no ORF, multiple ORFs,
an ambiguous codon, an incomplete start, and one dedicated sequence for each
of the six reading frames. Every ORF is compared on strand, reading frame,
start and stop (one-based), DNA, protein, DNA length and protein length. The
incomplete-start count is compared too, so the incomplete case cannot pass
just because the result is empty.

Expected values are deliberately kept in `src/orf_testing.py`, not in the
analysis module, and the comparison code can fail: the tests include wrong
expectations that must produce FAIL. A genuine mismatch is therefore a reason
to investigate `src/orf_analysis.py`, never to edit a test until it agrees.

Reverse-strand expectations use coordinates on the original input sequence.
For example, `GGCCCTTAAGCCAT` contains an ORF in frame -1 at one-based
positions 6..14, whose DNA read 5' to 3' is `ATGGCTTAA`.

## Interface (Phase 7)

The interface follows the approved **Swiss research editorial** direction. It
is a warm ivory research workspace, not a dashboard: Instrument Serif headings,
IBM Plex Sans prose, IBM Plex Mono for DNA, coordinates and technical labels,
and hairline rules instead of rounded cards.

The sequence editor is always visible at the top of the workspace. It is a dark
forest-green editing surface with a row-number gutter, monospaced DNA,
line-by-line editing, and Paste, FASTA and TXT input modes. FASTA and TXT use
the real Streamlit file control in a compact sage-ruled panel; the broken
Material icon ligature is removed rather than replaced with an icon font. The
six analysis tabs and the export tab sit directly below the editor, separated
by thin rules and a sage active indicator:

| Tab | Contents |
| --- | -------- |
| **Overview** | Active record, source, format, length and copyable sequence |
| **Nucleotide Frequency** | Counts, percentages, total length and the composition chart |
| **GC Content** | Window controls, overall GC metrics, sliding-window profile and window table |
| **Reverse Complement** | Original, complement and reverse-complement blocks, each copyable |
| **ORF Detection** | Six-frame map, per-ORF scientific records and the full ORF table |
| **ORF Validation** | The twelve predefined ORF cases and their PASS/FAIL comparison |
| **Export & Reports** | CSV and FASTA downloads plus the on-request PDF report |

The SeqSense wordmark and the `DNA ANALYSIS` descriptor sit in a compact
masthead at the top of the full-width workspace. There is no sidebar, roadmap,
version badge or diagnostics panel in the application chrome. The selected tab
carries a restrained sage-green rule.

The palette is defined once in `.streamlit/config.toml` and mirrored by
`LIGHT_THEME` in `src/chart_theme.py`: paper `#F5F2E9`, deep forest
`#14291D`, primary ink `#19251D`, secondary ink `#667267`, sage `#A3B895`,
forest accent `#536C56`, sequence editor `#172B20`, rules `#C9CEC1`, non-ORF
tracks `#E5E1D7`, and a muted terracotta `#A8553F` for reverse-strand features.
Charts keep transparent backgrounds, so they sit directly on the paper. The
six-frame map draws non-ORF tracks in the neutral tint, forward ORFs in forest
green and reverse ORFs in terracotta; every arrow still points from its 5' end
to its 3' end.

Layout is responsive. Below 1100 px the analysis navigation wraps rather than
hiding tabs behind a horizontal scroll; record facts reflow to two columns; on
phones the masthead and editor stay usable, the frequency, GC and ORF charts
keep a readable minimum width and scroll inside their own containers, and
scientific tables scroll horizontally without the page itself overflowing.
The analysis modules remain independent of Streamlit.

## Exports and reports (Phase 8)

The **Export & Reports** tab offers only exports that are relevant to the
active sequence. All three formats are built from the analysis objects already
shown on the page, so no biological calculation is repeated.

### CSV

| Download | Contents |
| -------- | -------- |
| Nucleotide frequency | `Nucleotide`, `Count`, `Percentage (%)`, `Total Sequence Length (nt)`, `Type` |
| GC content | Overall GC, GC count, sequence length, canonical bases, and each window's start, end, counts and GC percentage |
| ORF results | ORF identifier, strand, reading frame, start/stop, DNA and protein lengths, DNA and protein sequences |

Percentages are exported at full precision rather than as the rounded values
shown on screen. An undefined GC percentage (a window or sequence with no
canonical bases) stays an empty field, never `0`. Files are UTF-8 CSV.

### FASTA

Five downloads are available: original DNA, complement, reverse complement,
ORF nucleotide sequences and ORF protein translations. Records are written by
Biopython's `SeqIO`, wrapped at 60 characters, with a meaningful identifier and
a description giving length, strand, frame and coordinates. Protein records
carry a `_protein` suffix and "protein translation" in the description, so a
nucleotide and a protein file cannot be confused.

When no complete ORF is detected, the ORF nucleotide and protein downloads are
not offered. The tab says why instead of producing an empty file that would
look like a failed export; the empty ORF CSV table still has its headers.

### PDF report

The complete report is an A4 document generated on request from the current
results. It contains:

- SeqSense branding, report title, generation date and sequence identifier.
- Sequence information, including the full original DNA sequence.
- Nucleotide table and frequency chart.
- Overall GC, window settings, GC count and GC profile chart.
- Original, complement and reverse complement.
- ORF counts, table with coordinates and protein translations, and the
  six-frame map.
- Footer with the SeqSense version, a scientific disclaimer and `Page n of m`.

Charts are the same Matplotlib figures used by the page, rendered into the PDF;
no values or illustrations are hard-coded. The report PDF metadata records the
sequence identifier, author and SeqSense version.

## Project structure

```
seqsense/
├── app.py                     Streamlit entry point, layout and interactive input
├── .streamlit/
│   └── config.toml            Locked light editorial theme and palette
├── requirements.txt           Pinned dependencies
├── README.md                  This file
├── .gitignore                 Excludes .venv, caches and generated reports
├── data/
│   └── example.fasta          Small synthetic example sequence for demos and tests
├── reports/
│   └── .gitkeep               Keeps the (empty) reports directory in git
├── src/
│   ├── __init__.py            Package docstring and module roadmap
│   ├── chart_theme.py         Light/dark palettes shared by all three charts
│   ├── frequency_plot.py      Matplotlib bar chart for base counts
│   ├── gc_analysis.py         Overall GC and sliding-window GC profile
│   ├── gc_plot.py             Matplotlib line chart for the GC profile
│   ├── nucleotide_analysis.py A/T/G/C counts, percentages, frequency table
│   ├── orf_analysis.py        Six-frame ORF detection, coordinates, translation
│   ├── orf_plot.py            Matplotlib six-frame ORF map
│   ├── orf_testing.py         Twelve verified cases and PASS/FAIL comparison
│   ├── export_data.py         CSV tables and Biopython FASTA exports
│   ├── report_generator.py    A4 PDF report built from the analysis objects
│   ├── sequence_loader.py     FASTA/TXT/pasted input -> DNASequence
│   ├── sequence_transformations.py Complement and reverse complement
│   └── sequence_validator.py  Cleaning, IUPAC alphabet check, counts
└── tests/
    ├── test_app_orf_detection.py   ORF results from every input method
    ├── test_app_orf_testing.py     Validation panel in the Streamlit page
    ├── test_app_sequence_input.py  End-to-end input and analysis wiring
    ├── test_chart_theme.py    Palette values and contrast checks
    ├── test_environment.py    Environment and example-data checks
    ├── test_frequency_plot.py
    ├── test_gc_analysis.py
    ├── test_gc_plot.py
    ├── test_nucleotide_analysis.py
    ├── test_orf_analysis.py
    ├── test_orf_plot.py
    ├── test_orf_testing.py
    ├── test_export_data.py
    ├── test_report_generator.py
    ├── test_app_exports.py
    ├── test_sequence_loader.py
    ├── test_sequence_transformations.py
    └── test_sequence_validator.py
```

Later phases add one module per responsibility inside `src/` with a matching
test file in `tests/`.

## Example data

`data/example.fasta` contains a **synthetic** 114 bp sequence created for this
project. It starts with `ATG`, ends with the stop codon `TAA`, contains no
internal stop codons, and has a GC content of 51.8%. It is teaching data, not a
real gene, and should not be cited as one.

## Limitations (after Phase 8)

- The page analyses one selected record at a time. Multi-record FASTA files are
  available through the record selector, but there is no batch analysis across
  records.
- Exports cover the active record only; there is no batch export across a
  multi-record FASTA file.
- The PDF is generated on request rather than streamed continuously, because
  it renders the three charts.
- FASTA parsing is via Biopython's strict `fasta` parser; `fasta-pearson`
  comment syntax (`;` lines) is not supported.
- Nucleotide frequency, GC content, reverse complement and ORF detection are
  the analyses so far; there is no gene annotation or alignment.
- ORF detection uses `ATG` as the only start codon and does not model
  alternative starts (such as `GTG` or `TTG` in bacteria), ribosome-binding
  sites, promoters, splicing or coding-sequence scores. A reported ORF is a
  candidate coding region, not a confirmed gene.
- Ambiguous codons are translated as `X` when their expansions disagree; they
  are never resolved into a specific base or amino acid.
- GC content describes base composition only. It does not test for GC skew,
  isochores or selection pressure, and the window profile is a fixed-size scan
  with no smoothing or segmentation.
- Files must be UTF-8; no legacy encodings or compressed (`.gz`) input.
- Pinned versions are those verified on Windows with Python 3.14.7.

## Roadmap

Phase 8 is in review. Phase 9 covers a full test and performance pass, and
Phase 10 finalises the documentation.
