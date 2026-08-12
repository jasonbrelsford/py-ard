import pytest

from pyard.data_repository import to_serological_name


@pytest.mark.parametrize(
    "locus_name, expected",
    [
        # Loci whose serology prefix is the locus name itself
        ("A*1", "A1"),
        ("A*24", "A24"),
        ("B*7", "B7"),
        # C is written as Cw in serology
        ("C*1", "Cw1"),
        ("C*10", "Cw10"),
        # The DRB paralogues share the DR prefix, including DR51/52/53
        ("DRB1*1", "DR1"),
        ("DRB3*52", "DR52"),
        ("DRB4*53", "DR53"),
        ("DRB5*51", "DR51"),
    ],
)
def test_to_serological_name(locus_name, expected):
    assert to_serological_name(locus_name) == expected


@pytest.mark.parametrize(
    "locus_name, expected",
    [
        # The alpha chain gets its own DQA prefix so it doesn't collide with
        # the beta chain's DQ antigens. Antigen numbers are zero padded here
        # because that's how they're given in rel_dna_ser.txt.
        ("DQA1*01", "DQA01"),
        ("DQA1*05", "DQA05"),
        ("DQA2*01", "DQA01"),
        # ... while the beta chain keeps DQ
        ("DQB1*2", "DQ2"),
        ("DQB1*6", "DQ6"),
    ],
)
def test_to_serological_name_dq_heterodimer(locus_name, expected):
    assert to_serological_name(locus_name) == expected


def test_dqa_and_dqb_do_not_collide():
    """DQA1*01 and DQB1*01 are different antigens and must not share a name."""
    assert to_serological_name("DQA1*01") != to_serological_name("DQB1*01")
