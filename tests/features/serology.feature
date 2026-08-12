Feature: Serology Reduction

  For a GL String, find the serological equivalents
  Serological reduction mode is *S*

  Scenario Outline: Serology Reduction

    Given the allele as <Allele>
    When reducing on the <Level> level with ping
    Then the reduced allele is found to be <Redux Serology>

    Examples: Alleles to Serology
      | Allele                      | Level | Redux Serology |
      | A*01:01:01:01               | S     | A1             |
      | A*01:01                     | S     | A1             |
      | A*01:AABJE                  | S     | A1/A36         |
      | A*03:XX                     | S     | A3             |
      | B*44:02:01:11/B*44:02:01:12 | S     | B12/B44        |
      | B*13:03                     | S     | B13            |
      | B*13:04                     | S     | B15/B21        |

    Examples: Serology Sorted Properly
      | Allele                                   | Level | Redux Serology      |
      | B*15:01/B*15:02/B*15:03/B*15:04          | S     | B15/B62/B70/B72/B75 |
      | B*15:10                                  | S     | B15/B70/B71         |
      | A*24:03/A*24:10/A*24:23/A*24:33/A*24:374 | S     | A9/A24/A2403        |


    Examples:  Skip Loci that don't have Serology mappings
      | Allele                                                                          | Level | Redux Serology      |
      | A*01:01+A*01:01^B*08:ASXJP+B*07:02^C*02:02+C*07:HTGM^DPB1*28:01:01G+DPB1*296:01 | S     | A1+A1^B7+B8^Cw2+Cw7 |

    Examples: 2 field Serology Reduction uses lgx version of serology mapping

      | Allele        | Level | Redux Serology |
      | DRB1*07:34    | S     | DR7            |
      | DRB1*07:34:01 | S     | DR7            |
      | DRB1*07:34:02 | S     | DR7            |
      | DRB4*01:03N   | S     | X              |

    # DQA1 antigens are only assigned in rel_dna_ser.txt from IPD-IMGT/HLA
    # 3.64.0 onwards, so reducing a DQA1 allele can't be exercised here --
    # these tests are pinned to 3.44.0. tests/unit/test_to_serological_name.py
    # covers the naming itself, which doesn't depend on the database version.
    Examples: DQB1 keeps the DQ prefix now that DQA1 has its own

      | Allele     | Level | Redux Serology |
      | DQB1*02:01 | S     | DQ2            |
      | DQB1*06:02 | S     | DQ1/DQ6        |
      | DQB1*03:01 | S     | DQ3/DQ7        |

  Scenario Outline: Serology without corresponding allele_list

    Given the allele as <Allele>
    When reducing on the <Level> level with ping
    Then the reduced allele is found to be <Redux>

    Examples: Sero to Serology
      | Allele | Level | Redux |
      | Bw4    | lgx   | X     |
      | Dw8    | lgx   | X     |

  Scenario Outline: Serology Validation

  All recognized serology are valid, even those with no corresponding DNA alleles.

    Given the serology typing is <Serology>
    When checking for validity of the allele in non-strict mode
    Then the validness of the allele is <Validity>

    Examples:
      | Serology | Validity |
      | DR7      | Valid    |
      | DR99     | Invalid  |
      | A10      | Valid    |
      | A101     | Invalid  |
      | DQ8      | Valid    |
      | DQ20     | InValid  |
      | DQA01    | Valid    |
      | DQA06    | Valid    |
      | DQA09    | InValid  |
      | DPw6     | Valid    |
      | DPw7     | InValid  |

  Scenario Outline: Serology XX Mapping

  Serology to XX Mappings

    Given the serology typing is <Serology>
    When finding the XX version of the serology
    Then the XX version is <XX>

    Examples:
      | Serology | XX         |
      | A9       | A*09:XX    |
      | A23      | A*23:XX    |
      | A24      | A*24:XX    |
      | A2403    | A*24:XX    |
      | B70      | B*15:XX    |
      | B71      | B*15:XX    |
      | B72      | B*15:XX    |
      | B15      | B*15:XX    |
      | B40      | B*40:XX    |
      | B60      | B*40:XX    |
      | B703     | B*07:XX    |
      | DQ1      | DQB1*01:XX |
      | DQ3      | DQB1*03:XX |
      | DQ7      | DQB1*03:XX |
      | DQ8      | DQB1*03:XX |
      | DQ9      | DQB1*03:XX |
      | DQA01    | DQA1*01:XX |
      | DQA02    | DQA1*02:XX |
      | DQA05    | DQA1*05:XX |
