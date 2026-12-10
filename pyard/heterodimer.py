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

* Names used in the literature, such as ``DQ2.5``. Each one carries the
  publication that defines it, so a typing can be linked back to the papers
  that use the name. A name covers either a heterodimer antigen or one exact
  allele pair, whichever its source defines (see ``DQHeterodimerAlias``).
"""

from __future__ import annotations

import functools
from dataclasses import dataclass

from . import db
from .constants import HLA_regex
from .misc import is_2_field_allele
from .smart_sort import smart_sort_comparator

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

# Serology prefix of each DQ locus
_SEROLOGY_PREFIX = {"DQA1": "DQA", "DQB1": "DQ"}


@dataclass(frozen=True)
class DQHeterodimerAlias:
    """
    A literature name for DQ heterodimers.

    ``dqa1`` and ``dqb1`` are an allele pair the source gives for the name.
    What the name covers depends on ``antigen``:

    * ``antigen`` is None: the name is that exact allele pair, compared at
      lgx level. Use this when the source defines the name more narrowly than
      the serology, as with DQ8.1, which is one of several DQA03~DQ8 pairs.
    * ``antigen`` is a heterodimer antigen such as ``DQA05~DQ2``: the name is
      any pair of that antigen, cis or trans. Use this only when the source
      defines the name at that level, as it does for DQ2.5.
    """

    name: str
    dqa1: str
    dqb1: str
    source: str
    antigen: str | None = None

    @property
    def glstring(self) -> str:
        return f"{self.dqa1}~{self.dqb1}"


# Literature names and what their sources define them as.
# Add a name only with a publication that states its DQA1 and DQB1 alleles.
DQ_HETERODIMER_ALIASES = {
    alias.name: alias
    for alias in (
        DQHeterodimerAlias(
            name="DQ2.5",
            dqa1="DQA1*05:01",
            dqb1="DQB1*02:01",
            # Megiorni F, Pizzuti A. HLA-DQA1 and HLA-DQB1 in Celiac disease
            # predisposition: practical implications of the HLA molecular
            # typing. J Biomed Sci. 2012;19:88.
            # DQ2.5 is encoded by DQA1*05 and DQB1*02, in cis or in trans.
            source="doi:10.1186/1423-0127-19-88",
            antigen="DQA05~DQ2",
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


def _add_hla_prefix(glstring: str) -> str:
    """Add ``HLA-`` to each allele or name in a ``~`` and ``/`` GL String."""
    return "~".join(
        "/".join(f"HLA-{allele}" for allele in part.split("/"))
        for part in glstring.split("~")
    )


def _has_hats(ard) -> bool:
    # HATS isn't in databases built from IPD-IMGT/HLA versions before 3.64.0
    return db.tables_exist(ard.db_connection, ["antigen_specifities"])


def _specificities(ard, allele: str) -> list[str]:
    """
    Serological specificities of an allele or allele list.

    HATS is used when it has a value, because the WMDA serology file assigns
    a DQA1 specificity to only a few alleles in each group. Otherwise this
    falls back to S reduction.
    """
    redux_types = ("hats", "S") if _has_hats(ard) else ("S",)
    for redux_type in redux_types:
        specificities = [s for s in ard.redux(allele, redux_type).split("/") if s]
        if specificities:
            return list(dict.fromkeys(specificities))
    return []


def _specificity_to_alleles(ard, specificity: str, locus: str) -> str:
    """
    Alleles of a DQ specificity, as a ``/`` separated allele list.

    With HATS, these are the 2-field alleles whose HATS value is the
    specificity, so DQA1 and DQB1 are expanded the same way. Without HATS
    (databases before IPD-IMGT/HLA 3.64.0) the specificity is returned as
    serology, which expands to the WMDA serology assignments. Those assign
    a DQA1 specificity to only a few alleles in each group.
    """
    if _has_hats(ard):
        hats = specificity[len(_SEROLOGY_PREFIX[locus]) :]
        alleles = {
            allele
            for allele in db.hats_to_alleles(ard.db_connection, hats, locus)
            if is_2_field_allele(allele)
        }
        if alleles:
            return "/".join(
                sorted(alleles, key=functools.cmp_to_key(smart_sort_comparator))
            )
    return specificity


def _is_antigen_name(ard, name: str) -> bool:
    """Is ``name`` a DQA1 specificity and a DQB1 specificity joined by ``~``?"""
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


def is_dq_heterodimer_name(ard, name: str, recognised_only: bool = True) -> bool:
    """
    Is ``name`` a DQ heterodimer name?

    True for a literature alias (e.g. ``DQ2.5``) or a heterodimer antigen
    (e.g. ``DQA05~DQ2``).

    :param recognised_only: only accept the heterodimer antigens listed in
        the 2026 WHO report. When False, any valid DQA1 specificity and DQB1
        specificity joined by ``~`` is accepted, which includes trans-encoded
        pairs such as ``DQA01~DQ2``.
    """
    name, _ = _strip_hla_prefix(name)
    if name in DQ_HETERODIMER_ALIASES:
        return True
    if recognised_only and name not in RECOGNISED_DQ_HETERODIMERS:
        return False
    return _is_antigen_name(ard, name)


def dq_heterodimer_to_glstring(
    ard, name: str, redux_type: str = "lgx", recognised_only: bool = True
) -> str:
    """
    Expand a DQ heterodimer name to a DQA1~DQB1 GL String.

    A heterodimer antigen such as ``DQA05~DQ2`` expands to the alleles of each
    specificity (see ``_specificity_to_alleles``). A literature alias expands
    to its antigen when it has one, otherwise to its exact allele pair.

    :param ard: ARD instance
    :param name: heterodimer name, with or without ``HLA-`` prefix
    :param redux_type: reduction type applied to the alleles
    :param recognised_only: as in ``is_dq_heterodimer_name``
    :return: GL String
    """
    from .exceptions import InvalidTypingError

    bare_name, has_prefix = _strip_hla_prefix(name)
    if bare_name in DQ_HETERODIMER_ALIASES:
        alias = DQ_HETERODIMER_ALIASES[bare_name]
        if alias.antigen is None:
            glstring = alias.glstring
        else:
            bare_name = alias.antigen
            glstring = None
    elif is_dq_heterodimer_name(ard, bare_name, recognised_only):
        glstring = None
    else:
        raise InvalidTypingError(f"{name} is not a DQ heterodimer name.")
    if glstring is None:
        dqa, dqb = bare_name.split("~")
        glstring = (
            f"{_specificity_to_alleles(ard, dqa, 'DQA1')}"
            f"~{_specificity_to_alleles(ard, dqb, 'DQB1')}"
        )
    if has_prefix:
        glstring = _add_hla_prefix(glstring)
    reduced = [ard.redux(part, redux_type) for part in glstring.split("~")]
    if not all(reduced):
        # e.g. older IPD-IMGT/HLA releases have no DQA1 serology
        raise InvalidTypingError(
            f"{name} has no alleles for both chains in this database."
        )
    return "~".join(reduced)


def dq_heterodimer_names(ard, glstring: str, recognised_only: bool = True) -> list[str]:
    """
    Find the heterodimer names for a DQA1~DQB1 pair.

    Heterodimer antigens are every combination of the specificities the DQA1
    and DQB1 sides can have, so an ambiguous typing such as
    ``DQA1*02:01/DQA1*05:01~DQB1*02:01`` gives each antigen it could be.
    Literature aliases are only given when the typing settles them: an
    antigen alias needs a single DQA1 and a single DQB1 specificity, and a
    pair alias needs each side to reduce to the alias allele at lgx level.
    So ``DQA1*05:01/DQA1*05:05~DQB1*02:01`` is DQ2.5 (both are DQA05), but
    isn't given a pair alias.

    :param ard: ARD instance
    :param glstring: ``DQA1*..~DQB1*..`` haplotype of two alleles or allele lists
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
    if not (
        all(a.startswith("DQA1*") for a in dqa1.split("/"))
        and all(a.startswith("DQB1*") for a in dqb1.split("/"))
    ):
        raise InvalidTypingError(f"{glstring} is not a DQA1~DQB1 pair.")

    dqa_serology = _specificities(ard, dqa1)
    dqb_serology = _specificities(ard, dqb1)
    antigens = [f"{dqa}~{dqb}" for dqa in dqa_serology for dqb in dqb_serology]
    names = [
        antigen
        for antigen in antigens
        if not recognised_only or antigen in RECOGNISED_DQ_HETERODIMERS
    ]

    dqa1_lgx = ard.redux(dqa1, "lgx")
    dqb1_lgx = ard.redux(dqb1, "lgx")
    for alias in DQ_HETERODIMER_ALIASES.values():
        if alias.antigen is not None:
            if antigens == [alias.antigen]:
                names.append(alias.name)
        elif (
            ard.redux(alias.dqa1, "lgx") == dqa1_lgx
            and ard.redux(alias.dqb1, "lgx") == dqb1_lgx
        ):
            names.append(alias.name)

    if has_prefix:
        names = [_add_hla_prefix(n) for n in names]
    return names
