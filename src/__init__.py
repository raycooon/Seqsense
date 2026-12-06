"""SeqSense analysis package.

All biological and numerical logic lives in this package, separate from the
Streamlit interface in ``app.py``. That separation is deliberate: the analysis
can be tested and reused without starting a web server, and the interface only
displays results it is given.

Each module has one responsibility and is added in the phase that needs it:

- ``sequence_loader``         read FASTA / TXT files and pasted text (Phase 2)
- ``sequence_validator``      check nucleotide characters and report problems (Phase 2)
- ``nucleotide_analysis``     nucleotide counts and percentages (Phase 3)
- ``frequency_plot``          Matplotlib bar chart for base counts (Phase 3)
- ``gc_analysis``             overall and sliding-window GC content (Phase 4)
- ``gc_plot``                 Matplotlib line chart for the GC profile (Phase 4)
- ``chart_theme``             light/dark palettes shared by both charts (Phase 4)
- ``sequence_transformations`` reverse complement via Biopython (Phase 5)
- ``orf_analysis``            six-frame open reading frame detection (Phase 6)
- ``orf_plot``                Matplotlib six-frame ORF map (Phase 6)
- ``orf_testing``             predefined ORF validation cases and comparisons (Phase 6)
- ``export_data``             CSV tables and Biopython FASTA exports (Phase 8)
- ``report_generator``        A4 PDF scientific report (Phase 8)

Importing a module before its phase has been implemented raises
``ModuleNotFoundError``. That is intentional: SeqSense is built one working
phase at a time rather than as a set of empty placeholders.
"""

__version__ = "0.1.0"
