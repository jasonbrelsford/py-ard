"""
DQ heterodimer names against a real database.

These build (or reuse) an IPD-IMGT/HLA 3.64.0 database in /tmp/py-ard, the
first version with HATS, so they need the network on the first run.
"""

import os
import shutil
import sqlite3

import pytest

import pyard
from pyard import data_repository

pytestmark = pytest.mark.integration

IMGT_VERSION = "3640"
DATA_DIR = "/tmp/py-ard"


@pytest.fixture(scope="module")
def ard():
    os.environ["PYARD_RC"] = "no"
    return pyard.init(IMGT_VERSION, data_dir=DATA_DIR)


def test_s_reduction_of_a_dq_pair(ard):
    assert ard.redux("DQA1*05:01~DQB1*02:01", "S") == "DQA05~DQ2"
    assert ard.is_serology("DQA05")
    assert not ard.is_serology("DQ05")


def test_names_of_a_dq_pair(ard):
    assert ard.dq_heterodimer_names("DQA1*05:01~DQB1*02:01") == ["DQA05~DQ2", "DQ2.5"]
    # Trans-encoded DQ2.5
    assert ard.dq_heterodimer_names("DQA1*05:05~DQB1*02:02") == ["DQA05~DQ2", "DQ2.5"]
    assert ard.dq_heterodimer_names("DQA1*03:01~DQB1*03:02") == ["DQA03~DQ8", "DQ8.1"]


def test_expansion_is_the_same_for_both_chains(ard):
    # The README example
    dqa1, dqb1 = ard.dq_heterodimer_to_glstring("DQA03~DQ8").split("~")
    dqa1_alleles = dqa1.split("/")
    dqb1_alleles = dqb1.split("/")
    assert "DQA1*03:01" in dqa1_alleles
    assert "DQB1*03:02" in dqb1_alleles
    # HATS gives DQA03 the whole DQA1*03 group, not only the WMDA assignment
    assert len(dqa1_alleles) > 1
    assert all(a.startswith("DQA1*03:") for a in dqa1_alleles)
    assert all(a.startswith("DQB1*03:") for a in dqb1_alleles)
    # Round trip: every pair in the expansion is named DQA03~DQ8
    assert "DQA03~DQ8" in ard.dq_heterodimer_names(f"{dqa1_alleles[-1]}~DQB1*03:02")


def test_old_cache_is_rebuilt(ard, tmp_path):
    """
    A database cached by an earlier py-ard has DQ01-DQ06 for DQA1 serology.
    It must be rebuilt, not mixed with the new names.
    """
    db_file = f"pyard-{IMGT_VERSION}.sqlite3"
    shutil.copy(os.path.join(DATA_DIR, db_file), tmp_path / db_file)
    with sqlite3.connect(tmp_path / db_file) as connection:
        connection.execute("DROP TABLE IF EXISTS data_versions")
        connection.execute("DELETE FROM serology_mapping WHERE serology LIKE 'DQA%'")
        connection.execute(
            "INSERT INTO serology_mapping VALUES ('DQ05', 'DQA1*05:01', "
            "'DQA1*05:01', 'DQA1*05:XX')"
        )
    connection.close()

    old_cache_ard = pyard.init(IMGT_VERSION, data_dir=str(tmp_path))

    assert old_cache_ard.redux("DQA1*05:01", "S") == "DQA05"
    assert old_cache_ard.is_serology("DQA05")
    assert not old_cache_ard.is_serology("DQ05")
    with sqlite3.connect(tmp_path / db_file) as connection:
        assert data_repository.is_serology_mapping_current(connection)
    connection.close()
