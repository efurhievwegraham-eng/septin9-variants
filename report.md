# SEPTIN9 variants in ClinVar and gnomAD: what African-ancestry data add

Data retrieved 2026-12-30 09:21 UTC. Genome build GRCh38, transcript NM_001113491.2.

## Question

SEPTIN9 is the gene linked to hereditary neuralgic amyotrophy (HNA). Most of its
protein-changing variants in ClinVar have no firm classification. How many can public
population data help settle, and for how many does the answer depend on people of
African ancestry?

## Result

- ClinVar lists **305** protein-changing SEPTIN9 variants as uncertain or
  conflicting. **81** of them are seen in gnomAD's African/African American group.
- **25** have enough computed evidence for a provisional "likely benign". Two of these
  (p.Gln118Pro and p.Gln118His) are probably one event, so 24 separate events.
- **3** of them qualify only because African-ancestry data exist. Without that group
  they would stay uncertain.
- In every "conflicting" record the labs disagree between uncertain and benign.
  None has a pathogenic call.

| DNA change | Protein change | ClinVar | African/African American | European | REVEL |
|---|---|---|---|---|---|
| c.703A>G | p.Thr235Ala | Uncertain significance (1); Likely benign (1) | 28 in 74,100 | 0 | 0.071 |
| c.487C>T | p.Arg163Trp | Uncertain significance (1); Likely benign (1) | 27 in 74,920 | 3 in 1,177,828 | 0.084 |
| c.28C>T | p.Arg10Trp | Uncertain significance | 25 in 75,048 | 13 in 1,179,824 | 0.154 |

![Filtering allele frequency by ancestry](results/figures/ancestry_frequency.png)

### Are African-ancestry variants missing from ClinVar?

Not clearly. 65% of protein-changing variants seen in the African/African American group have a
ClinVar record (95% CI 56 to 73%). Scaled to the same sample size, the European figure
is 71%, which is inside that range.

### Nigerian genomes

gnomAD includes 240 Yoruba and Esan genomes. Only 3 protein-changing SEPTIN9 variants
appear in them: one common variant (p.Met576Val) and two seen once each (p.Ser4Cys and
p.Lys458Glu), neither of which is in ClinVar. That is too few people to say how often
rare variants occur in Nigeria.

## Method

1. All ClinVar records for SEPTIN9 (839) and all gnomAD v4.1 variants on the main transcript
   were downloaded and matched by exact position and alleles.
2. Two kinds of evidence were scored, using published cut-offs:
   - **Frequency:** BS1 if the 95% lower-bound frequency in any ancestry group is above
     0.0001; BA1 above 0.05; PM2 (supporting) if a single-letter
     change is absent and the position is well covered.
   - **Prediction:** PP3 or BP4 from REVEL and SpliceAI.
3. Points were added and turned into a category. "Likely benign" needed one strong and one
   supporting benign line, so a prediction score alone never moves a variant.
4. The frequency step was repeated without the African/African American group.

## How far the result depends on the assumptions

The prevalence of HNA is not known. The 0.0001 cut-off assumes at most 1 in 10,000 people
and 50% penetrance, which is a choice made for this project. All 3 variants keep the same result
for any cut-off between 3.3e-05 and 2.3e-04. The upper end matches a prevalence of about
1 in 4,300. If HNA is more common than that, they go back to uncertain.
`results/threshold_sensitivity.csv` has the full range.

## Check against known variants

| Name in papers | DNA change | gnomAD copies | REVEL | Computed result |
|---|---|---|---|---|
| 5'UTR -131G>C | c.76+12996G>C | 0 | - | Uncertain |
| R88W | c.316C>T | 1 | 0.363 | Uncertain |
| S93F | c.332C>T | 0 | 0.338 | Uncertain |

The three small variants ClinVar calls pathogenic for HNA all come out as "uncertain" here.
That is expected: their evidence is family and laboratory data, which this pipeline does not
read. It also means a result of "uncertain" says nothing against a variant.

## Limits

- Provisional classes are not clinical classifications.
- Large duplications and deletions are not analysed (37 ClinVar records had no simple
  position). Duplications are an established cause of HNA, so this is a real gap. They need
  another method: their start and end points are often unknown, REVEL does not rate them, and
  gnomAD keeps them in a separate dataset with far fewer people.
- gnomAD does not separate the African/African American group by country.
- gnomAD is not screened for neuralgic amyotrophy, which is often missed.
- Variants that change only a different SEPTIN9 isoform are left out.

## References

- Richards 2015, ACMG/AMP guideline. doi:10.1038/gim.2015.30
- Whiffin 2017, frequency cut-offs. doi:10.1038/gim.2017.26
- Tavtigian 2020, points system. doi:10.1002/humu.24088
- Pejaver 2022, REVEL cut-offs. doi:10.1016/j.ajhg.2022.10.013
- Bergquist 2025, cap on benign prediction strength. doi:10.1016/j.gim.2025.101402
- Walker 2023, SpliceAI cut-offs. doi:10.1016/j.ajhg.2023.06.002
- Ioannidis 2016, REVEL. doi:10.1016/j.ajhg.2016.08.016
- Chen 2024, gnomAD. doi:10.1038/s41586-023-06045-0
- Landrum 2018, ClinVar. doi:10.1093/nar/gkx1153
- Kuhlenbäumer 2005, SEPT9 in HNA. doi:10.1038/ng1649
- Theuriet 2026, SEPTIN9-related HNA, including duplications. doi:10.1111/ene.70603
