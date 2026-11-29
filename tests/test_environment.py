"""Phase 1 environment tests for SeqSense.

These tests contain no biology yet. Their job is to fail loudly if the
virtual environment is missing a dependency, or if the example data file is
missing or unreadable — exactly the problems that would block Phase 2.

Run them from the project root with:

    python -m pytest tests
"""

import platform
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_FASTA = PROJECT_ROOT / "data" / "example.fasta"

# Distribution names as installed by pip. "biopython" provides the "Bio" module.
REQUIRED_PACKAGES = ["biopython", "streamlit", "pandas", "matplotlib", "pytest"]


def test_python_version_is_supported():
    """The project targets Python 3.10+ (modern type hints and Streamlit)."""
    assert sys.version_info >= (3, 10), f"Python {platform.python_version()} is too old"


@pytest.mark.parametrize("package_name", REQUIRED_PACKAGES)
def test_required_package_is_installed(package_name):
    """Every dependency listed in requirements.txt must be importable."""
    try:
        installed_version = version(package_name)
    except PackageNotFoundError:
        pytest.fail(
            f"{package_name} is not installed. "
            "Activate the virtual environment and run: pip install -r requirements.txt"
        )
    assert installed_version, f"{package_name} reports an empty version string"


def test_biopython_reverse_complement_works():
    """A minimal Biopython call, so a broken build fails here and not in Phase 5."""
    assert str(Seq("ATGCGT").reverse_complement()) == "ACGCAT"


def test_app_entry_point_exists():
    """Streamlit is started with `streamlit run app.py`, so the file must exist."""
    assert (PROJECT_ROOT / "app.py").is_file()


def test_example_fasta_has_one_non_empty_record():
    """data/example.fasta is the shared fixture for later analysis tests."""
    assert EXAMPLE_FASTA.is_file(), "data/example.fasta is missing"

    records = list(SeqIO.parse(str(EXAMPLE_FASTA), "fasta"))
    assert len(records) == 1, f"expected 1 FASTA record, found {len(records)}"

    record = records[0]
    assert record.id, "FASTA record is missing an identifier"
    assert len(record.seq) > 0, "FASTA record has an empty sequence"


def test_example_fasta_uses_only_valid_dna_letters():
    """IUPAC DNA alphabet: ACGT plus the ambiguous codes, nothing else."""
    valid_iupac_dna = set("ACGTNRYSWKMBDHV")

    records = list(SeqIO.parse(str(EXAMPLE_FASTA), "fasta"))
    sequence_letters = set(str(records[0].seq).upper())

    assert sequence_letters <= valid_iupac_dna, (
        f"invalid characters in example.fasta: {sorted(sequence_letters - valid_iupac_dna)}"
    )
