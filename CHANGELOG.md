# Changelog

## 2026-12-30: accuracy fixes

If you used this dashboard before this date, load your file again. Some results were wrong.

**Wrong results fixed**
- APOE ε3/ε4 showed as "Average Risk", and ε2/ε2 showed as ε3/ε3.
- TPMT, Lp(a), UGT1A1 and CYP3A5 showed the wrong answer for people with two variant copies. TPMT showed nothing for everyone else.
- Backwards: eye color, bitter taste, FUT2 secretor status, FADS1 omega-3 conversion, SRD5A2, CTLA4, APOC3, HTR1A, SOD2, HLA-B27 marker, vitamin D receptor.
- Unreadable because they used the other DNA strand: FSHR, IL-10, NQO1, GPX1, XPC, CYP1A1. Celiac carriers got no card.
- Blood type showed O when the marker was missing, and never showed B or AB correctly.
- The BRCA and blood pressure bars were the same fixed number for everyone. Removed.
- Missing markers were scored as average or normal. They are now left out.
- CYP2D6 now says it cannot be determined from a consumer chip.
- Folic acid advice for MTHFR now matches the CDC: it is not a reason to avoid folic acid.
- CYP2C9 *2/*2 is now Intermediate, matching CPIC, not Poor.
- A clear result on a drug or cancer card no longer says "no concerns". It says other variants were not checked.
- Softened or removed risky advice: NAC before drinking, high-dose niacin, selenium, B6 and retinol, thyroid ultrasound, and overstated Factor V, statin and clopidogrel warnings.
- HFE now reads C282Y as well as H63D.

**Files**
- AncestryDNA files now load correctly. Before, only one of the two letters was read.
- Male X markers (one letter) are now readable.
- Returning visitors now get updates. The old offline cache kept serving the first version they saw.

**Removed**
- Wrong gene or variant: "TCN2" rs1805313, "CHEK2" rs16897117, "Catalase" rs1056806, "DEC2" rs57875989, "MTNR1A" rs4753426, "5-HTTLPR" rs25531.
- Direction not supported by consistent evidence: TRPV1 rs8065080, MAOA rs6323, ESR1 rs2234693, TSHR rs1991517, TPH2 rs4570625, and the serotonin score.
- SIRT1 rs3758391 (it was backwards), and the 5-HTP, astragalus and NMN advice built on these markers.

**Added**
- Tests for every card, the parser and the most important results.
