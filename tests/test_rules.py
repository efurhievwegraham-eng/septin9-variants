import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))
import analyse, config as c, criteria as k  # noqa: E402,E401


def test_threshold_from_disease_model():
    assert c.max_credible_af(1 / 10_000, 1, 1, 0.5) == pytest.approx(1e-4)


def test_faf_matches_gnomad_for_thr235ala():
    # 28 copies in 74,100 alleles; gnomAD reports 0.00026818, rounded to about 1e-6
    assert k.faf95(28, 74100) == pytest.approx(0.00026818, abs=1e-6)
    assert k.faf95(1, 74100) == 0


@pytest.mark.parametrize("faf,ac,covered,code", [
    (0.06, 9000, True, "BA1"), (2e-4, 30, True, "BS1"), (1e-5, 3, True, None),
    (0, 0, True, "PM2_Supporting"), (0, 0, False, None)])
def test_frequency(faf, ac, covered, code):
    assert k.frequency_evidence(faf, ac, covered)[0] == code


@pytest.mark.parametrize("cons,revel,splice,code", [
    ("missense_variant", 0.95, 0.0, "PP3_Strong"),
    ("missense_variant", 0.70, 0.0, "PP3_Supporting"),
    ("missense_variant", 0.40, 0.0, None),
    ("missense_variant", 0.25, 0.0, "BP4_Supporting"),
    ("missense_variant", 0.01, 0.0, "BP4_Moderate"),      # capped
    ("missense_variant", 0.01, None, None),               # missing is not low
    ("missense_variant", 0.01, 0.5, "PP3_Supporting"),    # splicing wins
    ("stop_gained", 0.95, 0.0, None)])                    # LoF not scored
def test_prediction(cons, revel, splice, code):
    assert k.prediction_evidence(cons, revel, splice)[0] == code


def test_prediction_alone_never_moves_a_variant():
    worst = min(p for _, p in c.REVEL_BP4)
    best = max(p for _, p in c.REVEL_PP3) + 1             # plus PM2_Supporting
    assert k.category(worst) == "Uncertain"
    assert k.category(best) == "Uncertain"


def test_strong_plus_supporting_is_likely_benign():
    assert k.category(-4) == "Uncertain"
    assert k.category(-5) == "Likely benign"


def test_chance_seen():
    assert k.chance_seen(1, 1000, 100) == pytest.approx(0.1)
    assert k.chance_seen(500, 1000, 900) == pytest.approx(1)


@pytest.mark.parametrize("name,expected", [
    ("NM_001113491.2(SEPTIN9):c.332C>T (p.Ser111Phe)", "missense_variant"),
    ("NM_001113491.2(SEPTIN9):c.1671C>T (p.Phe557=)", "synonymous_variant"),
    ("NM_001113491.2(SEPTIN9):c.10C>T (p.Gln4Ter)", "stop_gained"),
    ("NM_001113491.2(SEPTIN9):c.77-1G>A", "splice_acceptor_variant"),
    ("NM_001113491.2(SEPTIN9):c.76+12996G>C", "non_coding_or_other")])
def test_consequence_from_name(name, expected):
    assert analyse.consequence_from_name(name) == expected


def test_known_pathogenic_variants_are_present_and_not_called_benign():
    t, *_ = analyse.build_table()
    known = t[t.known_pathogenic_control != ""]
    assert len(known) == 3
    assert not known.provisional_class.str.contains("enign").any()


def test_no_threshold_disagreement_with_gnomad():
    t, *_ = analyse.build_table()
    x = t[(t.gnomad_status == "seen") & t.gnomad_faf95.notna()]
    assert ((x.max_faf95 > c.BS1_AF) == (x.gnomad_faf95 > c.BS1_AF)).all()


def test_multi_letter_change_gets_no_credit_for_being_absent():
    t, *_ = analyse.build_table()
    r = t[t.variant_id == "17-77402335-AG-CC"].iloc[0]    # c.353_354delinsCC
    assert r.gnomad_status == "absent" and r.frequency_evidence == ""
