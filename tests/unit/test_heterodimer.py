import sqlite3
from typing import ClassVar

import pytest

from pyard import heterodimer
from pyard.data_repository import to_serological_name
from pyard.exceptions import InvalidTypingError
from pyard.serology import SerologyMapping


class FakeARD:
    """
    Stands in for ARD with the reductions seen in IPD-IMGT/HLA 3.64.0, so the
    heterodimer logic can be tested without building a 3.64.0 database.
    """

    serology: ClassVar[dict] = {
        "DQA05": "DQA1*05:01",
        "DQA03": "DQA1*03:01",
        "DQA02": "DQA1*02:01",
        "DQ2": "DQB1*02:01/DQB1*02:02",
        "DQ8": "DQB1*03:02",
        "DQ7": "DQB1*03:01",
        "DQ3": "DQB1*03:01/DQB1*03:02",
    }
    hats: ClassVar[dict] = {
        "DQA1*05:01": "DQA05",
        "DQA1*05:05": "DQA05",
        "DQA1*03:01": "DQA03",
        "DQA1*02:01": "DQA02",
        "DQA1*01:02": "DQA01",
        "DQB1*02:01": "DQ2",
        "DQB1*02:02": "DQ2",
        "DQB1*03:01": "DQ7",
        "DQB1*03:02": "DQ8",
    }
    s: ClassVar[dict] = {
        "DQB1*03:01": "DQ3/DQ7",
        "DQB1*03:02": "DQ3/DQ8",
    }

    # lgx groups: DQB1*02:02 shares its ARD with DQB1*02:01
    lgx: ClassVar[dict] = {"DQB1*02:02": "DQB1*02:01"}

    def __init__(self, has_hats=True):
        self.db_connection = sqlite3.connect(":memory:")
        if has_hats:
            # HATS values are stored without the serology prefix
            rows = [
                (allele, value[3:] if value.startswith("DQA") else value[2:])
                for allele, value in self.hats.items()
            ]
            # 3-field alleles are in the table too, but aren't expanded to
            rows.append(("DQA1*05:01:01", "05"))
            self.db_connection.execute(
                "CREATE TABLE antigen_specifities (allele TEXT, hats TEXT)"
            )
            self.db_connection.executemany(
                "INSERT INTO antigen_specifities VALUES (?, ?)", rows
            )

    def is_serology(self, name):
        return name in self.serology

    def redux(self, glstring, redux_type="lgx"):
        if "~" in glstring:
            return "~".join(self.redux(p, redux_type) for p in glstring.split("~"))
        if "/" in glstring:
            reduced = [self.redux(a, redux_type) for a in glstring.split("/")]
            return "/".join(dict.fromkeys(r for r in reduced if r))
        prefix = ""
        if glstring.startswith("HLA-"):
            prefix, glstring = "HLA-", glstring[4:]
        if redux_type == "hats":
            return prefix + self.hats.get(glstring, "")
        if redux_type == "S":
            return prefix + self.s.get(glstring, self.hats.get(glstring, ""))
        if glstring in self.serology:
            return "/".join(prefix + a for a in self.serology[glstring].split("/"))
        return prefix + self.lgx.get(glstring, glstring)


class OldDatabaseARD(FakeARD):
    """No HATS before IPD-IMGT/HLA 3.64.0, so S reduction is used."""

    def __init__(self):
        super().__init__(has_hats=False)

    def redux(self, glstring, redux_type="lgx"):
        assert redux_type != "hats", "no antigen_specifities table"
        return super().redux(glstring, redux_type)

    s: ClassVar[dict] = {
        "DQA1*05:01": "DQA05",
        "DQB1*02:01": "DQ2",
    }


@pytest.fixture
def ard():
    return FakeARD()


def test_dqa1_serology_has_dqa_prefix():
    assert to_serological_name("DQA1*05") == "DQA05"
    assert to_serological_name("DQA1*01") == "DQA01"


def test_other_serology_names_unchanged():
    assert to_serological_name("DQB1*2") == "DQ2"
    assert to_serological_name("C*4") == "Cw4"
    assert to_serological_name("DRB5*51") == "DR51"
    assert to_serological_name("A*1") == "A1"


def test_dqa_serology_maps_to_dqa1_xx():
    assert SerologyMapping({}, {}).map_serology_to_xx("DQA05") == "DQA1*05:XX"
    assert SerologyMapping({}, {}).map_serology_to_xx("DQ2") == "DQB1*02:XX"


def test_recognised_heterodimers_are_well_formed():
    assert len(heterodimer.RECOGNISED_DQ_HETERODIMERS) == 15
    assert len(set(heterodimer.RECOGNISED_DQ_HETERODIMERS)) == 15
    for name in heterodimer.RECOGNISED_DQ_HETERODIMERS:
        dqa, dqb = name.split("~")
        assert dqa in SerologyMapping.valid_serology_map["DQA1"]
        assert dqb in SerologyMapping.valid_serology_map["DQB1"]


def test_every_alias_has_a_source():
    for name, alias in heterodimer.DQ_HETERODIMER_ALIASES.items():
        assert alias.name == name
        assert alias.dqa1.startswith("DQA1*")
        assert alias.dqb1.startswith("DQB1*")
        assert alias.source.startswith("doi:")
        if alias.antigen is not None:
            assert alias.antigen in heterodimer.RECOGNISED_DQ_HETERODIMERS


def test_alias_levels():
    aliases = heterodimer.DQ_HETERODIMER_ALIASES
    # DQ2.5 is any DQA1*05 with DQB1*02, cis or trans
    assert aliases["DQ2.5"].antigen == "DQA05~DQ2"
    # DQ2.2 and DQ8.1 are narrower than their serology, so they're exact pairs
    assert aliases["DQ2.2"].antigen is None
    assert aliases["DQ8.1"].antigen is None


@pytest.mark.parametrize(
    "name,expected",
    [
        ("DQ2.5", True),
        ("HLA-DQ8.1", True),
        ("DQA05~DQ2", True),
        ("HLA-DQA05~HLA-DQ2", True),
        # Not a cis antigen in the 2026 report
        ("DQA01~DQ2", False),
        ("DQ2", False),
        ("DQ2~DQA05", False),
        ("DQA05", False),
        ("DQ9.9", False),
    ],
)
def test_is_dq_heterodimer_name(ard, name, expected):
    assert heterodimer.is_dq_heterodimer_name(ard, name) is expected


def test_is_dq_heterodimer_name_trans_pairs():
    # FakeARD knows DQA01 only through HATS, so add it as serology here
    fake = FakeARD()
    fake.serology = {**FakeARD.serology, "DQA01": "DQA1*01:02"}
    assert heterodimer.is_dq_heterodimer_name(fake, "DQA01~DQ2") is False
    assert (
        heterodimer.is_dq_heterodimer_name(fake, "DQA01~DQ2", recognised_only=False)
        is True
    )
    assert (
        heterodimer.is_dq_heterodimer_name(fake, "DQ2~DQA01", recognised_only=False)
        is False
    )


@pytest.mark.parametrize(
    "name,expected",
    [
        # Antigen alias: every DQA1*05 and DQB1*02 allele, from HATS
        ("DQ2.5", "DQA1*05:01/DQA1*05:05~DQB1*02:01"),
        # Pair aliases, at lgx: DQB1*02:02 shares its ARD with DQB1*02:01
        ("DQ2.2", "DQA1*02:01~DQB1*02:01"),
        ("DQ8.1", "DQA1*03:01~DQB1*03:02"),
        ("HLA-DQ8.1", "HLA-DQA1*03:01~HLA-DQB1*03:02"),
        ("DQA05~DQ2", "DQA1*05:01/DQA1*05:05~DQB1*02:01"),
        ("HLA-DQA05~HLA-DQ2", "HLA-DQA1*05:01/HLA-DQA1*05:05~HLA-DQB1*02:01"),
        ("DQA03~DQ8", "DQA1*03:01~DQB1*03:02"),
    ],
)
def test_dq_heterodimer_to_glstring(ard, name, expected):
    assert heterodimer.dq_heterodimer_to_glstring(ard, name) == expected


def test_dq_heterodimer_to_glstring_without_hats():
    # Falls back to the WMDA serology assignments, which give DQA05 one allele
    assert (
        heterodimer.dq_heterodimer_to_glstring(OldDatabaseARD(), "DQA05~DQ2")
        == "DQA1*05:01~DQB1*02:01/DQB1*02:02"
    )


def test_dq_heterodimer_to_glstring_needs_both_chains():
    fake = OldDatabaseARD()
    fake.serology = {**FakeARD.serology, "DQA04": ""}
    with pytest.raises(InvalidTypingError):
        heterodimer.dq_heterodimer_to_glstring(fake, "DQA04~DQ7")


def test_dq_heterodimer_to_glstring_rejects_other_names(ard):
    with pytest.raises(InvalidTypingError):
        heterodimer.dq_heterodimer_to_glstring(ard, "DQ2")
    with pytest.raises(InvalidTypingError):
        heterodimer.dq_heterodimer_to_glstring(ard, "DQA01~DQ2")


@pytest.mark.parametrize(
    "glstring,expected",
    [
        ("DQA1*05:01~DQB1*02:01", ["DQA05~DQ2", "DQ2.5"]),
        # Trans-encoded DQ2.5
        ("DQA1*05:05~DQB1*02:02", ["DQA05~DQ2", "DQ2.5"]),
        ("DQA1*02:01~DQB1*02:02", ["DQA02~DQ2", "DQ2.2"]),
        ("DQA1*03:01~DQB1*03:02", ["DQA03~DQ8", "DQ8.1"]),
        ("DQA1*05:05~DQB1*03:01", ["DQA05~DQ7"]),
        ("HLA-DQA1*05:01~HLA-DQB1*02:01", ["HLA-DQA05~HLA-DQ2", "HLA-DQ2.5"]),
        # DQA01~DQ2 is not in the 2026 report's list of cis heterodimers
        ("DQA1*01:02~DQB1*02:01", []),
        # Ambiguous, but every allele is DQA05, so it's still DQ2.5
        ("DQA1*05:01/DQA1*05:05~DQB1*02:01", ["DQA05~DQ2", "DQ2.5"]),
        # Could be DQ2.2 or DQ2.5, so neither alias is given
        ("DQA1*02:01/DQA1*05:01~DQB1*02:01", ["DQA02~DQ2", "DQA05~DQ2"]),
    ],
)
def test_dq_heterodimer_names(ard, glstring, expected):
    assert heterodimer.dq_heterodimer_names(ard, glstring) == expected


def test_dq_heterodimer_names_unrecognised_pairs(ard):
    assert heterodimer.dq_heterodimer_names(
        ard, "DQA1*01:02~DQB1*02:01", recognised_only=False
    ) == ["DQA01~DQ2"]


def test_dq_heterodimer_names_without_hats():
    assert heterodimer.dq_heterodimer_names(
        OldDatabaseARD(), "DQA1*05:01~DQB1*02:01"
    ) == ["DQA05~DQ2", "DQ2.5"]


@pytest.mark.parametrize(
    "glstring", ["DQA1*05:01", "DQB1*02:01~DQA1*05:01", "A*01:01~B*08:01"]
)
def test_dq_heterodimer_names_rejects_other_typings(ard, glstring):
    with pytest.raises(InvalidTypingError):
        heterodimer.dq_heterodimer_names(ard, glstring)
