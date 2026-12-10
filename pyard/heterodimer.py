#
#    py-ard
#    Copyright (c) 2023 Be The Match operated by National Marrow Donor Program. All Rights Reserved.
#
#    This library is free software; you can redistribute it and/or modify it
#    under the terms of the GNU Lesser General Public License as published
#    by the Free Software Foundation; either version 3 of the License, or (at
#    your option) any later version.
#
#    This library is distributed in the hope that it will be useful, but WITHOUT
#    ANY WARRANTY; with out even the implied warranty of MERCHANTABILITY or
#    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public
#    License for more details.
#
#    You should have received a copy of the GNU Lesser General Public License
#    along with this library;  if not, write to the Free Software Foundation,
#    Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307  USA.
#
#    > http://www.fsf.org/licensing/licenses/lgpl.html
#    > http://www.opensource.org/licenses/lgpl-license.php
#
"""
HLA-DQA1~DQB1 heterodimer names.

Two kinds of names are supported:

* The WHO-recognised heterodimer antigens, written as a DQA1 specificity and
  a DQB1 specificity joined by the GL String haplotype operator, e.g.
  ``DQA05~DQ2``. The list of recognised cis-encoded antigens is Table 5 of the
  2026 WHO Nomenclature Committee report.

* Names used in the literature for specific DQA1/DQB1 allele pairs, such as
  ``DQ2.5``. Each one carries the publication that defines its alleles, so a
  typing can be linked back to the papers that use the name.
"""

from __future__ import annotations

from dataclasses import dataclass

from . import db
from .constants import HLA_regex

# Marsh SGE et al. Nomenclature for factors of the HLA system, 2026.
# HLA. 2026;107(3):e70595.
WHO_2026_REPORT = "doi:10.1111/tan.70595"

# Table 5: HLA-DQA1~DQB1 cis-encoded heterodimer antigens.
# The report notes that trans-encoded heterodimers use the same format.
RECOGNISED_DQ_HETERODIMERS = (
    "DQA01~DQ5",
    "DQA01~DQ6",
    "DQA02~DQ2",
    "DQA02~DQ9",
    "DQA03~DQ2",
    "DQA03~DQ4",
    "DQA03~DQ7",
    "DQA03~DQ8",
    "DQA03~DQ9",
    "DQA04~DQ4",
    "DQA04~DQ7",
    "DQA05~DQ2",
    "DQA05~DQ7",
    "DQA05~DQ9",
    "DQA06~DQ7",
)


@dataclass(frozen=True)
class DQHeterodimerAlias:
    """A literature name for a specific DQA1~DQB1 allele pair."""

    name: str
    dqa1: str
    dqb1: str
    source: str

    @property
    def glstring(self) -> str:
        return f"{self.dqa1}~{self.dqb1}"


# Literature names and the allele pairs their sources define them as.
# Add a name only with a publication that states its DQA1 and DQB1 alleles.
DQ_HETERODIMER_ALIASES = {
    alias.name: alias
    for alias in (
        DQHeterodimerAlias(
            name="DQ2.5",
            dqa1="DQA1*05:01",
            dqb1="DQB1*02:01",
            # Dewan AE et al. Generation of an HLA-DQ2.5 Knock-In Mouse.
            # ImmunoHorizons. 2021;5(1):25-32.
            source="doi:10.4049/immunohorizons.2000107",
        ),
        DQHeterodimerAlias(
            name="DQ2.2",
            dqa1="DQA1*02:01",
            dqb1="DQB1*02:02",
            # Selleski N et al. Prevalence of celiac disease predisposing
            # genotypes, including HLA-DQ2.2 variant, in Brazilian children.
            # Arq Gastroenterol. 2018;55(1):82-85.
            source="doi:10.1590/S0004-2803.201800000-16",
        ),
        DQHeterodimerAlias(
            name="DQ8.1",
            dqa1="DQA1*03:01",
            dqb1="DQB1*03:02",
            # Atanasova M et al. Assessment of Novel Proteins Triggering
            # Celiac Disease via Docking-Based Approach.
            # Molecules. 2023;29(1):138.
            source="doi:10.3390/molecules29010138",
        ),
    )
}


def _strip_hla_prefix(name: str) -> tuple[str, bool]:
    """Remove ``HLA-`` from a name or from each part of a ``~`` pair."""
    parts = name.split("~")
    has_prefix = any(HLA_regex.search(part) for part in parts)
    if has_prefix:
        parts = [part[4:] if HLA_regex.search(part) else part for part in parts]
    return "~".join(parts), has_prefix


def _specificities(ard, allele: str) -> list[str]:
    """
    Serological specificities of an allele.

    HATS is used when it has a value, because the WMDA serology file assigns
    a DQA1 specificity to only a few alleles in each group. Otherwise this
    falls back to S reduction. HATS isn't in databases built from
    IPD-IMGT/HLA versions before 3.64.0.
    """
    has_hats = db.tables_exist(ard.db_connection, ["antigen_specifities"])
    redux_types = ("hats", "S") if has_hats else ("S",)
    for redux_type in redux_types:
        specificities = [s for s in ard.redux(allele, redux_type).split("/") if s]
        if specificities:
            return specificities
    return []


def is_dq_heterodimer_name(ard, name: str) -> bool:
    """
    Is ``name`` a DQ heterodimer name?

    True for a literature alias (e.g. ``DQ2.5``) or for a DQA1 specificity and
    a DQB1 specificity joined by ``~`` (e.g. ``DQA05~DQ2``).
    """
    name, _ = _strip_hla_prefix(name)
    if name in DQ_HETERODIMER_ALIASES:
        return True
    parts = name.split("~")
    if len(parts) != 2:
        return False
    dqa, dqb = parts
    return (
        dqa.startswith("DQA")
        and dqb.startswith("DQ")
        and not dqb.startswith("DQA")
        and ard.is_serology(dqa)
        and ard.is_serology(dqb)
    )


def dq_heterodimer_to_glstring(ard, name: str, redux_type: str = "lgx") -> str:
    """
    Expand a DQ heterodimer name to a DQA1~DQB1 GL String.

    A literature alias expands to the allele pair its source defines.
    A heterodimer antigen such as ``DQA05~DQ2`` expands to the alleles of
    each specificity.

    :param ard: ARD instance
    :param name: heterodimer name, with or without ``HLA-`` prefix
    :param redux_type: reduction type applied to the alleles
    :return: GL String
    """
    from .exceptions import InvalidTypingError

    bare_name, has_prefix = _strip_hla_prefix(name)
    if bare_name in DQ_HETERODIMER_ALIASES:
        glstring = DQ_HETERODIMER_ALIASES[bare_name].glstring
    elif is_dq_heterodimer_name(ard, bare_name):
        glstring = bare_name
    else:
        raise InvalidTypingError(f"{name} is not a DQ heterodimer name.")
    if has_prefix:
        glstring = "~".join(f"HLA-{part}" for part in glstring.split("~"))
    return ard.redux(glstring, redux_type)


def dq_heterodimer_names(ard, glstring: str, recognised_only: bool = True) -> list[str]:
    """
    Find the heterodimer names for a DQA1~DQB1 pair.

    :param ard: ARD instance
    :param glstring: ``DQA1*..~DQB1*..`` haplotype of two alleles
    :param recognised_only: only return heterodimer antigens listed in the
        2026 WHO report. When False, every combination of the DQA1 and DQB1
        specificities is returned, which includes trans-encoded pairs.
    :return: heterodimer antigen names followed by literature aliases
    """
    from .exceptions import InvalidTypingError

    bare_glstring, has_prefix = _strip_hla_prefix(glstring)
    parts = bare_glstring.split("~")
    if len(parts) != 2:
        raise InvalidTypingError(f"{glstring} is not a DQA1~DQB1 pair.")
    dqa1, dqb1 = parts
    if not (dqa1.startswith("DQA1*") and dqb1.startswith("DQB1*")):
        raise InvalidTypingError(f"{glstring} is not a DQA1~DQB1 pair.")

    dqa_serology = _specificities(ard, dqa1)
    dqb_serology = _specificities(ard, dqb1)
    names = []
    for dqa in dqa_serology:
        for dqb in dqb_serology:
            name = f"{dqa}~{dqb}"
            if not recognised_only or name in RECOGNISED_DQ_HETERODIMERS:
                names.append(name)

    dqa1_lgx = ard.redux(dqa1, "lgx")
    dqb1_lgx = ard.redux(dqb1, "lgx")
    for alias in DQ_HETERODIMER_ALIASES.values():
        if (
            ard.redux(alias.dqa1, "lgx") == dqa1_lgx
            and ard.redux(alias.dqb1, "lgx") == dqb1_lgx
        ):
            names.append(alias.name)

    if has_prefix:
        names = ["~".join(f"HLA-{part}" for part in n.split("~")) for n in names]
    return names
