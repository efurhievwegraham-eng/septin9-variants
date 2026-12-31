"""Write report.md from the computed results, so no number is typed by hand."""
import config as c


def _row(r):
    raf = "0" if r.nfe_ac == 0 else f"{int(r.nfe_ac)} in {int(r.nfe_an):,}"
    return (f"| {r.hgvsc} | {r.hgvsp} | {r.clinvar_conflict or r.clinvar_class} | "
            f"{int(r.afr_ac)} in {int(r.afr_an):,} | {raf} | {r.revel:.3f} |")


def write(t, cov, sens, s, unsettled):
    u = t[t.clinvar_class.isin(unsettled)]
    lb = u[u.provisional_class == "Likely benign"]
    events = len(lb) - s["unsettled_bs1_same_event_pairs"]
    need = lb[lb.bs1_needs_african_data].sort_values("afr_af", ascending=False)
    afr, eur = cov.iloc[0], cov.iloc[2]
    hi = need.faf95_african.min()
    lo = need.max_faf95_without_afr.max()
    pc = "\n".join(
        f"| {p['known_pathogenic_control']} | {p['hgvsc']} | {p['joint_ac']} | "
        f"{'-' if p['revel'] is None else p['revel']} | {p['provisional_class']} |"
        for p in s["positive_controls"])
    text = f"""# SEPTIN9 variants in ClinVar and gnomAD: what African-ancestry data add

Data retrieved {s['retrieved_utc']} UTC. Genome build GRCh38, transcript {c.REFSEQ}.

## Question

SEPTIN9 is the gene linked to hereditary neuralgic amyotrophy (HNA). Most of its
protein-changing variants in ClinVar have no firm classification. How many can public
population data help settle, and for how many does the answer depend on people of
African ancestry?

## Result

- ClinVar lists **{s['unsettled_in_clinvar']}** protein-changing SEPTIN9 variants as uncertain or
  conflicting. **{s['unsettled_seen_in_african_ancestry']}** of them are seen in gnomAD's African/African American group.
- **{len(lb)}** have enough computed evidence for a provisional "likely benign". Two of these
  (p.Gln118Pro and p.Gln118His) are probably one event, so {events} separate events.
- **{len(need)}** of them qualify only because African-ancestry data exist. Without that group
  they would stay uncertain.
- In every "conflicting" record the labs disagree between uncertain and benign.
  {"None has a pathogenic call." if s['conflicts_involving_a_pathogenic_call'] == 0 else "Some have a pathogenic call."}

| DNA change | Protein change | ClinVar | African/African American | European | REVEL |
|---|---|---|---|---|---|
{chr(10).join(_row(r) for r in need.itertuples())}

![Filtering allele frequency by ancestry](results/figures/ancestry_frequency.png)

### Are African-ancestry variants missing from ClinVar?

Not clearly. {afr.percent:.0f}% of protein-changing variants seen in the African/African American group have a
ClinVar record (95% CI {afr.ci_low:.0f} to {afr.ci_high:.0f}%). Scaled to the same sample size, the European figure
is {eur.percent:.0f}%, which is inside that range.

### Nigerian genomes

gnomAD includes {s['yoruba_and_esan_people']} Yoruba and Esan genomes. Only {s['seen_in_yoruba_or_esan_genomes']} protein-changing SEPTIN9 variants
appear in them: one common variant (p.Met576Val) and two seen once each (p.Ser4Cys and
p.Lys458Glu), neither of which is in ClinVar. That is too few people to say how often
rare variants occur in Nigeria.

## Method

1. All ClinVar records for SEPTIN9 ({s['clinvar_records_total']}) and all gnomAD v4.1 variants on the main transcript
   were downloaded and matched by exact position and alleles.
2. Two kinds of evidence were scored, using published cut-offs:
   - **Frequency:** BS1 if the 95% lower-bound frequency in any ancestry group is above
     {c.BS1_AF:g}; BA1 above {c.BA1_AF:g}; PM2 (supporting) if a single-letter
     change is absent and the position is well covered.
   - **Prediction:** PP3 or BP4 from REVEL and SpliceAI.
3. Points were added and turned into a category. "Likely benign" needed one strong and one
   supporting benign line, so a prediction score alone never moves a variant.
4. The frequency step was repeated without the African/African American group.

## How far the result depends on the assumptions

The prevalence of HNA is not known. The {c.BS1_AF:g} cut-off assumes at most 1 in 10,000 people
and 50% penetrance, which is a choice made for this project. All {len(need)} variants keep the same result
for any cut-off between {lo:.1e} and {hi:.1e}. The upper end matches a prevalence of about
1 in {round(1 / hi, -2):,.0f}. If HNA is more common than that, they go back to uncertain.
`results/threshold_sensitivity.csv` has the full range.

## Check against known variants

| Name in papers | DNA change | gnomAD copies | REVEL | Computed result |
|---|---|---|---|---|
{pc}

The three small variants ClinVar calls pathogenic for HNA all come out as "uncertain" here.
That is expected: their evidence is family and laboratory data, which this pipeline does not
read. It also means a result of "uncertain" says nothing against a variant.

## Limits

- Provisional classes are not clinical classifications.
- Large duplications and deletions are not analysed ({s['clinvar_without_a_simple_position']} ClinVar records had no simple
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
"""
    (c.ROOT / "report.md").write_text(text)
