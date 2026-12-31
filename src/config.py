"""Every assumption and threshold used in the project, in one place.

Change a value here, run `python run.py`, and every table and figure updates.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"

# --- Gene -------------------------------------------------------------------
GENE = "SEPTIN9"
CHROM = "17"
CHROM_ACC = "NC_000017.11"          # GRCh38 chromosome 17
TRANSCRIPT = "ENST00000427177"      # MANE Select, = NM_001113491.2
REFSEQ = "NM_001113491.2"
GNOMAD_DATASET = "gnomad_r4"        # served as v4.1 by the gnomAD browser API

# Consequences on the MANE Select transcript that change the protein.
PROTEIN_ALTERING = {
    "missense_variant", "inframe_deletion", "inframe_insertion",
    "frameshift_variant", "stop_gained", "stop_lost", "start_lost",
    "splice_donor_variant", "splice_acceptor_variant",
}
LOF = {"frameshift_variant", "stop_gained", "start_lost",
       "splice_donor_variant", "splice_acceptor_variant"}

# --- Disease model for the frequency threshold --------------------------------
# Maximum credible allele frequency for a dominant disorder
# (Whiffin et al. 2017, Genet Med, doi:10.1038/gim.2017.26):
#   prevalence x genetic contribution x allelic contribution / 2 / penetrance
#
# The prevalence of HNA is NOT known. 1 in 10,000 is a deliberately generous
# assumption, not a published estimate. The two contributions are set to their
# maximum of 1. Generous inputs give a higher threshold, so fewer variants are
# called "too common". results/threshold_sensitivity.csv shows what changes.
HNA_PREVALENCE = 1 / 10_000
GENETIC_CONTRIBUTION = 1.0
ALLELIC_CONTRIBUTION = 1.0
PENETRANCE = 0.5


def max_credible_af(prevalence=HNA_PREVALENCE, genetic=GENETIC_CONTRIBUTION,
                    allelic=ALLELIC_CONTRIBUTION, penetrance=PENETRANCE):
    return prevalence * genetic * allelic / 2 / penetrance


BS1_AF = max_credible_af()          # 0.0001
BA1_AF = 0.05                       # Richards et al. 2015, general ACMG/AMP rule
SENSITIVITY_THRESHOLDS = [2e-5, 5e-5, 1e-4, 2e-4, 3e-4, 5e-4, 1e-3]

# --- Prediction scores --------------------------------------------------------
# REVEL cut-offs: Pejaver et al. 2022, Table 2, doi:10.1016/j.ajhg.2022.10.013
REVEL_PP3 = [(0.932, 4), (0.773, 2), (0.644, 1)]                 # score >= cut-off
# Benign strength is capped at Moderate, following Bergquist et al. 2025
# (Genet Med 27:101402), although Table 2 gives a Strong band for REVEL <= 0.016.
REVEL_BP4 = [(0.183, -2), (0.290, -1)]                           # score <= cut-off
# SpliceAI cut-offs: Walker et al. 2023, doi:10.1016/j.ajhg.2023.06.002
SPLICEAI_PP3 = 0.20
SPLICEAI_BP4 = 0.10

# --- Points to category -------------------------------------------------------
# Tavtigian et al. 2020, Table 3, doi:10.1002/humu.24088
# Pathogenic >= 10 | Likely pathogenic 6-9 | Uncertain 0-5
# Likely benign -1 to -6 | Benign <= -7
#
# Used as published, a single weak prediction score (-1) would be enough for
# "Likely benign". This project is stricter: it needs -5, i.e. one strong plus one
# supporting benign line, which is the combining rule in Richards et al. 2015.
LIKELY_BENIGN_AT = -5

# --- Populations --------------------------------------------------------------
# Groups gnomAD uses for its joint group-maximum filtering frequency.
FAF_GROUPS = ["afr", "amr", "eas", "mid", "nfe", "sas"]
NIGERIAN = {"1kg:yri": "Yoruba (1000 Genomes)", "1kg:esn": "Esan (1000 Genomes)",
            "hgdp:yoruba": "Yoruba (HGDP)"}

# --- Variants ClinVar calls pathogenic for neuralgic amyotrophy ---------------
# Used as positive controls only: ClinVar variation ID -> name used in papers.
KNOWN_PATHOGENIC = {"5863": "R88W", "5864": "S93F", "5865": "5'UTR -131G>C"}
