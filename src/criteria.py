"""Evidence rules. Pure functions, no network or file access, covered by tests/.

Only criteria that can be computed from public data are scored here:
    BA1, BS1, PM2_Supporting, PP3, BP4
Criteria that need a person to read papers or see a family (PS2, PS3, PS4, PP1,
PP4, PM1, PM5, BS2, BS3, BS4 ...) are never filled in automatically.
"""
from scipy.stats import chi2

import config as c


def faf95(ac, an):
    """Filtering allele frequency: lower bound of the one-sided 95% Poisson CI.

    Same definition gnomAD uses, which returns 0 for a single observation.
    """
    if not an or ac <= 1:
        return 0.0
    return float(chi2.ppf(0.05, 2 * ac) / 2 / an)


def frequency_evidence(max_faf, joint_ac, covered, bs1=None):
    """(code, points) from population frequency, or (None, 0)."""
    bs1 = c.BS1_AF if bs1 is None else bs1
    if max_faf > c.BA1_AF:
        return "BA1", None                      # stand-alone benign
    if max_faf > bs1:
        return "BS1", -4
    if joint_ac == 0 and covered:               # dominant disorder: absent only
        return "PM2_Supporting", 1
    return None, 0


_LABEL = {8: "VeryStrong", 4: "Strong", 2: "Moderate", 1: "Supporting"}


def prediction_evidence(consequence, revel, spliceai):
    """(code, points) from REVEL and SpliceAI, or (None, 0).

    Loss-of-function variants get nothing: REVEL does not apply, and loss of
    function is not an established cause of HNA.
    """
    if consequence in c.LOF:
        return None, 0
    if spliceai is not None and spliceai >= c.SPLICEAI_PP3:
        best = 1                                # splicing: supporting only
        if revel is not None:
            best = max([best] + [p for cut, p in c.REVEL_PP3 if revel >= cut])
        return f"PP3_{_LABEL[best]}", best
    if consequence != "missense_variant" or revel is None:
        return None, 0
    for cut, pts in c.REVEL_PP3:
        if revel >= cut:
            return f"PP3_{_LABEL[pts]}", pts
    # Benign prediction needs a low SpliceAI score too. A missing one is not low.
    if spliceai is None or spliceai > c.SPLICEAI_BP4:
        return None, 0
    for cut, pts in c.REVEL_BP4:
        if revel <= cut:
            return f"BP4_{_LABEL[-pts]}", pts
    return None, 0


def category(points, ba1=False):
    if ba1 or points <= -7:
        return "Benign"
    if points <= c.LIKELY_BENIGN_AT:
        return "Likely benign"
    if points <= 5:
        return "Uncertain"
    if points <= 9:
        return "Likely pathogenic"
    return "Pathogenic"


def chance_seen(ac, an, sample):
    """Probability a variant with `ac` copies in `an` alleles is seen at least
    once in a random sample of `sample` alleles (hypergeometric)."""
    if sample >= an:
        return 1.0 if ac else 0.0
    miss = 1.0
    for i in range(ac):
        miss *= max(an - sample - i, 0) / (an - i)
        if miss < 1e-15:
            return 1.0
    return 1 - miss
