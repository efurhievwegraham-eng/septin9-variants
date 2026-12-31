# SEPTIN9 variants and African ancestry

SEPTIN9 is the gene linked to hereditary neuralgic amyotrophy (HNA). This project asks how many
of its uncertain protein-changing variants public population data can help settle, and for how
many the answer depends on people of African ancestry.

**Start with [report.md](report.md).** It has the result, method, assumptions and limits.

## Run it

```
pip install -r requirements.txt
python run.py              # uses the saved data, a few seconds
python run.py --refresh    # downloads fresh data first, about 2 minutes
python -m pytest           # tests
```

A refresh can change the numbers, because ClinVar is updated often. `data/raw/manifest.json`
records when the saved data were downloaded.

## Files

| Path | What it is |
|---|---|
| `src/config.py` | Every threshold and assumption, with its source |
| `src/criteria.py` | The evidence rules |
| `src/fetch.py`, `src/analyse.py` | Download, matching and scoring |
| `results/review_sheet.csv` | Variants to review by hand |
| `results/all_variants.csv` | Every variant with its evidence |
| `results/african_ancestry_variants.csv` | Only those seen in African-ancestry people |
| `results/threshold_sensitivity.csv` | What changes with a different cut-off |

## Manual review: not done yet

The pipeline scores only what can be computed: population frequency and prediction scores.
`results/review_sheet.csv` has empty columns for the evidence a person has to judge from papers:
affected carriers, family segregation, laboratory data, the final class and the reasoning.
`python run.py` rewrites that file, so save a filled-in copy under another name.

## Authorship

Code and draft report written with Claude (Anthropic). Manual review and final classifications: pending.

## Data

ClinVar (NCBI), gnomAD v4.1 (Broad Institute), and REVEL scores through gnomAD and MyVariant.info
(dbNSFP, non-commercial use). Research use only. Not for clinical decisions.
