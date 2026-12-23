"""Tests for the single-isolate input paths.

The .tsv path is the one a user exercises with their own genome, so it is
tested against a real AMRFinderPlus report layout rather than a minimal stub.
"""

from pathlib import Path

import pytest

from src.predict import genes_from_amrfinder_tsv

ROOT = Path(__file__).resolve().parent.parent
EXAMPLE = ROOT / "examples" / "SAMN02141982_amrfinder.tsv"

HEADER = "Element symbol\tMethod\tClass\n"


def write(tmp_path, text, name="report.tsv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_reads_the_current_element_symbol_column(tmp_path):
    path = write(tmp_path, HEADER + "blaKPC-2\tALLELEX\tBETA-LACTAM\n")
    assert genes_from_amrfinder_tsv(path) == {"blaKPC-2"}


def test_reads_the_legacy_gene_symbol_column(tmp_path):
    """AMRFinderPlus renamed the column between major versions."""
    path = write(tmp_path, "Gene symbol\tMethod\n" + "blaKPC-2\tALLELEX\n")
    assert genes_from_amrfinder_tsv(path) == {"blaKPC-2"}


def test_keeps_every_confident_method(tmp_path):
    rows = ["aac(3)-IVa\tEXACTX\tAMINOGLYCOSIDE",
            "blaSHV-12\tALLELEP\tBETA-LACTAM",
            "sul3\tBLASTP\tSULFONAMIDE",
            "gyrA_S83I\tPOINTX\tQUINOLONE",
            "ompK36_D135DGD\tPOINTN\tBETA-LACTAM"]
    path = write(tmp_path, HEADER + "\n".join(rows) + "\n")
    assert genes_from_amrfinder_tsv(path) == {
        "aac(3)-IVa", "blaSHV-12", "sul3", "gyrA_S83I", "ompK36_D135DGD"}


def test_drops_calls_that_are_not_confident(tmp_path):
    """A gene cut off at a contig edge must not be reported as present.

    This is not hypothetical: isolate SAMN02141982 carries a blaKPC call
    truncated at a contig end. Counting it would turn the meropenem rule
    from susceptible to resistant on evidence that does not support it.
    """
    rows = ["blaKPC\tPARTIAL_CONTIG_ENDX\tBETA-LACTAM",
            "aadA1\tPARTIALX\tAMINOGLYCOSIDE",
            "mcr-9\tHMM\tCOLISTIN",
            "blaTEM-1\tINTERNAL_STOP\tBETA-LACTAM",
            "fosA\tEXACTX\tFOSFOMYCIN"]
    path = write(tmp_path, HEADER + "\n".join(rows) + "\n")
    assert genes_from_amrfinder_tsv(path) == {"fosA"}


def test_keeps_every_row_when_the_file_has_no_method_column(tmp_path):
    path = write(tmp_path, "Element symbol\tClass\n" + "fosA\tFOSFOMYCIN\n")
    assert genes_from_amrfinder_tsv(path) == {"fosA"}


def test_rejects_a_file_with_no_gene_column(tmp_path):
    path = write(tmp_path, "Contig id\tMethod\n" + "contig01\tEXACTX\n")
    with pytest.raises(ValueError, match="No gene symbol column"):
        genes_from_amrfinder_tsv(path)


@pytest.mark.skipif(not EXAMPLE.exists(), reason="example report not present")
def test_example_report_matches_the_dataset_gene_set():
    """The bundled report reproduces the gene set the NCBI table gives for
    the same isolate, so the two input paths cannot drift apart."""
    expected = {
        "aac(3)-IVa", "aadA2", "aph(4)-Ia", "blaSHV-12", "emrD", "estX-3",
        "fosA", "gyrA_D87N", "gyrA_S83I", "ompK35_E42RfsTer47",
        "ompK36_D135DGD", "oqxA", "oqxB", "parC_S80I", "phoQ_D438N", "sul3",
    }
    assert genes_from_amrfinder_tsv(EXAMPLE) == expected


# --- MicroBIGG-E and other NCBI spellings ---------------------------------

MICROBIGGE = (
    "#Scientific name\tBioSample\tElement symbol\tType\tSubtype\tMethod\n"
    "Klebsiella pneumoniae\tSAMN1\tblaNDM-1\tAMR\tAMR\tALLELEX\n"
    "Klebsiella pneumoniae\tSAMN1\tparC_S80I\tAMR\tPOINT\tPOINTX\n"
    "Klebsiella pneumoniae\tSAMN1\tompK35_R60LfsTer31\tAMR\tPOINT_DISRUPT\tPOINTX\n"
    "Klebsiella pneumoniae\tSAMN1\tsilA\tSTRESS\tMETAL\tBLASTX\n"
    "Klebsiella pneumoniae\tSAMN1\tqacEdelta1\tSTRESS\tBIOCIDE\tALLELEX\n"
    "Klebsiella pneumoniae\tSAMN1\tybtP\tVIRULENCE\tVIRULENCE\tBLASTX\n"
    "Klebsiella pneumoniae\tSAMN1\tblaOXA\tAMR\tAMR\tPARTIAL_CONTIG_ENDX\n"
)


def test_microbigge_download_drops_stress_and_virulence_elements(tmp_path):
    """A MicroBIGG-E export lists copper, silver and virulence elements too.

    The isolate table this project trained on keeps those in separate
    columns, so counting them would report copper resistance as antibiotic
    resistance and inflate the gene count the application displays.
    """
    path = write(tmp_path, MICROBIGGE)
    assert genes_from_amrfinder_tsv(path) == {
        "blaNDM-1", "parC_S80I", "ompK35_R60LfsTer31"}


def test_reads_the_bigquery_column_spelling(tmp_path):
    """The Google Cloud export uses lower-case names with underscores."""
    path = write(tmp_path, "element_symbol\ttype\tamrfinder_method\n"
                           "blaKPC-2\tAMR\tALLELEP\n"
                           "silA\tSTRESS\tBLASTP\n")
    assert genes_from_amrfinder_tsv(path) == {"blaKPC-2"}


def test_accepts_the_ncbi_detection_category_vocabulary(tmp_path):
    """Some NCBI exports report COMPLETE / PARTIAL_END_OF_CONTIG instead of
    the method names AMRFinderPlus itself writes."""
    path = write(tmp_path, "Element symbol\tMethod\n"
                           "fosA\tCOMPLETE\n"
                           "blaKPC\tPARTIAL_END_OF_CONTIG\n")
    assert genes_from_amrfinder_tsv(path) == {"fosA"}
