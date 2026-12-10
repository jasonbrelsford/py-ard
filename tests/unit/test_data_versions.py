import sqlite3

from pyard import data_repository, db


def test_data_version_is_zero_when_not_recorded():
    connection = sqlite3.connect(":memory:")
    assert db.get_data_version(connection, "serology_mapping") == 0


def test_data_version_round_trip():
    connection = sqlite3.connect(":memory:")
    db.set_data_version(connection, "serology_mapping", 2)
    db.set_data_version(connection, "serology_mapping", 3)
    assert db.get_data_version(connection, "serology_mapping") == 3
    assert db.get_data_version(connection, "something_else") == 0


def test_serology_mapping_from_an_older_py_ard_is_not_current():
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE serology_mapping (serology TEXT)")
    connection.execute("CREATE TABLE antigen_specifities (allele TEXT)")
    assert not data_repository.is_serology_mapping_current(connection)
    db.set_data_version(
        connection, "serology_mapping", data_repository.SEROLOGY_MAPPING_VERSION
    )
    assert data_repository.is_serology_mapping_current(connection)
