"""Join ClinVar and gnomAD, score the computable evidence, write results/."""
import json
import math
import re

import pandas as pd

import config as c
import criteria as k
import fetch

UNSETTLED = {"Uncertain significance", "Conflicting classifications of pathogenicity"}


def consequence_from_name(name):
    """Protein consequence from a ClinVar name on NM_001113491.2.
    Only used for variants gnomAD has never seen."""
    if not name.startswith(c.REFSEQ):
        return None
    p = re.search(r"\(p\.(.+?)\)$", name)
    if p:
        p = p.group(1)
        if p.endswith("="):
            return "synonymous_variant"
        if "fs" in p:
            return "frameshift_variant"
        if p.startswith("Met1") and not re.match(r"Met1\d", p):
            return "start_lost"
        if re.match(r"Ter\d+", p):
            return "stop_lost"
        if p.endswith("Ter"):
            return "stop_gained"
        if re.search(r"del|dup|ins", p):
            return "inframe_deletion" if p.endswith("del") else "inframe_insertion"
        return "missense_variant"
    s = re.search(r"c\.\d+([+-])([12])(?!\d)", name)
    if s:
        return "splice_donor_variant" if s.group(1) == "+" else "splice_acceptor_variant"
    return "non_coding_or_other"


def spdi_to_id(spdi):
    s = (spdi or "").split(":")
    if len(s) == 4 and s[0] == c.CHROM_ACC and len(s[2]) == len(s[3]) == 1:
        return f"{c.CHROM}-{int(s[1]) + 1}-{s[2]}-{s[3]}"
    return None


def build_table():
    clinvar, variants = fetch.load("clinvar"), fetch.load("gnomad_variants")
    gene, nig, revel, conflicts = (fetch.load(n) for n in (
        "gnomad_gene", "gnomad_nigerian", "revel", "clinvar_conflicts"))
    cov = {}
    for kind in ("exome", "genome"):
        for x in gene["coverage"][kind]:
            cov[x["pos"]] = max(cov.get(x["pos"], 0), x["over_20"] or 0)
    uid_to_id = {x["clinvar_variation_id"]: x["variant_id"] for x in gene["clinvar_variants"]}

    # Small variants are matched by exact position and alleles. Records without
    # one (mostly large duplications and deletions) are listed, not analysed.
    cv, unmatched = {}, []
    for r in clinvar:
        ids = [spdi_to_id(m.get("canonical_spdi")) for m in r["variation_set"]]
        vid = next((i for i in ids if i), None) or uid_to_id.get(r["uid"])
        if vid:
            cv[vid] = r
        else:
            unmatched.append(r)

    gv = {v["variant_id"]: v for v in variants}
    rows = []
    for vid in sorted(set(gv) | set(cv), key=lambda x: (int(x.split("-")[1]), x)):
        v, r = gv.get(vid), cv.get(vid)
        title = r["title"] if r else ""
        cons = v["consequence"] if v else consequence_from_name(title)
        known = c.KNOWN_PATHOGENIC.get(r["uid"]) if r else None
        if cons not in c.PROTEIN_ALTERING and not known:
            continue
        j = v["joint"] if v else None
        ac = j["ac"] if j else 0
        # "Reliable": at least one passing data type actually carries the variant
        passing = bool(v) and any(v[t] and v[t]["ac"] and not v[t]["filters"]
                                  for t in ("exome", "genome"))
        if not r and not passing:
            continue                                 # gnomAD artefacts only
        status = "seen" if passing else ("absent" if v is None else "filtered")
        pops = {p["id"]: (p["ac"], p["an"]) for p in j["populations"]} if j else {}
        faf = {g: k.faf95(*pops.get(g, (0, 0))) for g in c.FAF_GROUPS} if passing else {}
        top = max(faf, key=faf.get) if faf and max(faf.values()) > 0 else ""
        max_faf = max(faf.values(), default=0.0)
        no_afr = max((x for g, x in faf.items() if g != "afr"), default=0.0)

        pred = {p["id"]: p["value"] for p in (v["in_silico_predictors"] or [])} if v else {}
        pos, ref, alt = vid.split("-")[1:]
        rv = pred.get("revel_max", revel.get(f"chr{c.CHROM}:g.{pos}{ref}>{alt}"))
        rv = float(rv) if rv not in (None, "") else None
        sp = float(pred["spliceai_ds_max"]) if pred.get("spliceai_ds_max") not in (None, "") else None

        # gnomAD can store one multi-letter change as separate single letters, so
        # "absent" is only trusted for single-letter changes.
        covered = cov.get(int(pos), 0) >= 0.8 and len(ref) == len(alt) == 1
        f_code, f_pts = (None, 0)
        if status != "filtered":
            f_code, f_pts = k.frequency_evidence(max_faf, ac, covered)
        p_code, p_pts = k.prediction_evidence(cons, rv, sp)
        ba1 = f_code == "BA1"
        points = None if ba1 else f_pts + p_pts
        afr = pops.get("afr", (0, 0)) if passing else (0, 0)
        nfe = pops.get("nfe", (0, 0)) if passing else (0, 0)
        hgvsc = v["hgvsc"] if v else (re.search(r":(c\.\S+)", title) or [None, ""])[1]
        hgvsp = v["hgvsp"] if v else (re.search(r"\((p\..+?)\)$", title) or [None, ""])[1]
        n = {x: y for x, y in nig.get(vid, {}).items() if x != "in_genomes"}
        g = r["germline_classification"] if r else {}
        rows.append({
            "variant_id": vid, "hgvsc": hgvsc, "hgvsp": hgvsp or "", "consequence": cons,
            "known_pathogenic_control": known or "",
            "clinvar_id": r["accession"] if r else "",
            "clinvar_class": (g.get("description") or "No germline class") if r else "Not in ClinVar",
            "clinvar_review": g.get("review_status", ""),
            "clinvar_conflict": conflicts.get(r["uid"], "") if r else "",
            "gnomad_status": status, "joint_ac": ac if passing else 0,
            "afr_ac": afr[0], "afr_an": afr[1],
            "afr_af": afr[0] / afr[1] if afr[1] else 0.0,
            "nfe_ac": nfe[0], "nfe_an": nfe[1],
            "nfe_af": nfe[0] / nfe[1] if nfe[1] else 0.0,
            "nigerian_ac": sum(x[0] for x in n.values()),
            "faf95_african": faf.get("afr", 0.0), "faf95_european": faf.get("nfe", 0.0),
            "faf95_highest_other": max((faf.get(g, 0.0) for g in ("amr", "eas", "mid", "sas"))),
            "max_faf95": max_faf, "max_faf95_group": top, "max_faf95_without_afr": no_afr,
            "gnomad_faf95": (j["fafmax"]["faf95_max"] if j and j["fafmax"] else None),
            "revel": rv, "spliceai": sp,
            "frequency_evidence": f_code or "", "prediction_evidence": p_code or "",
            "points": points, "provisional_class": k.category(points or 0, ba1),
            "bs1_needs_african_data": f_code == "BS1" and no_afr <= c.BS1_AF,
            "clinvar_url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{r['uid']}/" if r else "",
            "gnomad_url": f"https://gnomad.broadinstitute.org/variant/{vid}?dataset=gnomad_r4" if v else "",
        })
    t = pd.DataFrame(rows)
    t["same_event_as"] = same_event(t)
    return t, unmatched, clinvar, gene


def same_event(t):
    """Flag neighbouring single-letter changes in one codon with nearly the same
    count: probably one two-letter change that databases list as two."""
    flag = {}
    s = t[(t.joint_ac >= 10) & t.hgvsc.str.match(r"c\.\d+[ACGT]>[ACGT]$")]
    at = {int(re.findall(r"\d+", h)[0]): (h, a) for h, a in zip(s.hgvsc, s.joint_ac)}
    for n, (h, a) in at.items():
        for m in (n - 2, n - 1, n + 1, n + 2):
            if m in at and (m - 1) // 3 == (n - 1) // 3:
                h2, a2 = at[m]
                if abs(a - a2) / max(a, a2) < 0.05:
                    flag[h] = h2
    return t.hgvsc.map(flag).fillna("")


def wilson(x, n, z=1.96):
    if not n:
        return (0, 0)
    p, d = x / n, 1 + z * z / n
    m, h = p + z * z / (2 * n), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((m - h) / d, (m + h) / d)


def clinvar_coverage(t):
    """Is a protein-altering variant seen in African-ancestry people as likely to
    have a ClinVar record as one seen in Europeans? gnomAD has ~16x more
    European alleles, so Europeans are scaled down to the African sample size."""
    seen = t[t.gnomad_status == "seen"]
    a, e = seen[seen.afr_ac > 0], seen[seen.nfe_ac > 0]
    size = int(a.afr_an.median())
    p = e.apply(lambda r: k.chance_seen(int(r.nfe_ac), int(r.nfe_an), size), axis=1)
    ain, ein = a.clinvar_id != "", e.clinvar_id != ""
    lo, hi = wilson(ain.sum(), len(a))
    return pd.DataFrame([
        {"group": "African/African American", "variants": len(a), "in_clinvar": int(ain.sum()),
         "percent": 100 * ain.mean(), "ci_low": 100 * lo, "ci_high": 100 * hi, "alleles": size},
        {"group": "European (all)", "variants": len(e), "in_clinvar": int(ein.sum()),
         "percent": 100 * ein.mean(), "ci_low": 100 * wilson(ein.sum(), len(e))[0],
         "ci_high": 100 * wilson(ein.sum(), len(e))[1], "alleles": int(e.nfe_an.median())},
        {"group": "European (same sample size)", "variants": round(p.sum(), 1),
         "in_clinvar": round((p * ein).sum(), 1), "percent": 100 * (p * ein).sum() / p.sum(),
         "ci_low": None, "ci_high": None, "alleles": size}])


def sensitivity(t):
    u = t[t.clinvar_class.isin(UNSETTLED) & (t.gnomad_status == "seen")]
    out = []
    for th in c.SENSITIVITY_THRESHOLDS:
        hit = u[(u.max_faf95 > th) & (u.max_faf95 <= c.BA1_AF)]
        need = hit[hit.max_faf95_without_afr <= th]
        out.append({"threshold_af": th, "equivalent_prevalence_at_50pct_penetrance": f"1 in {round(1 / th):,}",
                    "too_common": len(hit), "of_these_only_with_african_data": len(need),
                    "variants_needing_african_data": "; ".join(need.hgvsp)})
    return pd.DataFrame(out)


def yoruba_esan_people():
    """Largest allele count per group / 2, summed: the number of genomes."""
    top = {}
    for v in fetch.load("gnomad_nigerian").values():
        for g in c.NIGERIAN:
            if g in v:
                top[g] = max(top.get(g, 0), v[g][1])
    return sum(x // 2 for x in top.values())


MANUAL = ["PS2/PM6 de novo", "PS3/BS3 functional data", "PS4 affected carriers", "PM1 domain or hotspot",
          "PM5 same residue", "PP1/BS4 family segregation", "PP4 phenotype match",
          "PubMed IDs used", "final points", "final class", "reviewer", "date", "reasoning"]


def main():
    c.FIGURES.mkdir(parents=True, exist_ok=True)
    t, unmatched, clinvar, gene = build_table()
    t.to_csv(c.RESULTS / "all_variants.csv", index=False)
    afr = t[t.afr_ac > 0].sort_values("afr_af", ascending=False)
    afr.to_csv(c.RESULTS / "african_ancestry_variants.csv", index=False)
    cov, sens = clinvar_coverage(t), sensitivity(t)
    cov.to_csv(c.RESULTS / "clinvar_coverage.csv", index=False)
    sens.to_csv(c.RESULTS / "threshold_sensitivity.csv", index=False)

    unsettled = t[t.clinvar_class.isin(UNSETTLED)]
    short = unsettled[(unsettled.afr_ac > 0) & (unsettled.frequency_evidence == "BS1")]
    short = short.sort_values(["bs1_needs_african_data", "afr_af"], ascending=False)
    cols = ["hgvsc", "hgvsp", "same_event_as", "clinvar_class", "clinvar_conflict", "afr_ac", "afr_an", "nfe_ac", "nfe_an", "max_faf95",
            "max_faf95_group", "bs1_needs_african_data", "revel", "spliceai", "frequency_evidence",
            "prediction_evidence", "points", "provisional_class", "clinvar_url", "gnomad_url"]
    short[cols].assign(**{m: "" for m in MANUAL}).to_csv(c.RESULTS / "review_sheet.csv", index=False)

    def counts(s):
        return {str(a): int(b) for a, b in s.value_counts().items()}
    s = {
        "retrieved_utc": json.loads((c.RAW / "manifest.json").read_text())["retrieved_utc"],
        "clinvar_records_total": len(clinvar),
        "clinvar_without_a_simple_position": len(unmatched),
        "protein_altering_in_clinvar": int(((t.clinvar_id != "") & t.consequence.isin(c.PROTEIN_ALTERING)).sum()),
        "protein_altering_seen_in_gnomad": int(((t.gnomad_status == "seen") & t.consequence.isin(c.PROTEIN_ALTERING)).sum()),
        "seen_in_african_ancestry": len(afr),
        "seen_in_yoruba_or_esan_genomes": int((t.nigerian_ac > 0).sum()),
        "clinvar_class_all": counts(t[t.clinvar_id != ""].clinvar_class),
        "unsettled_in_clinvar": len(unsettled),
        "unsettled_seen_in_african_ancestry": int((unsettled.afr_ac > 0).sum()),
        "unsettled_provisional": counts(unsettled.provisional_class),
        "unsettled_bs1": int((unsettled.frequency_evidence == "BS1").sum()),
        "unsettled_bs1_same_event_pairs": int(((unsettled.frequency_evidence == "BS1")
                                               & (unsettled.same_event_as != "")).sum() // 2),
        "unsettled_bs1_needing_african_data": unsettled[unsettled.bs1_needs_african_data].hgvsp.tolist(),
        "unsettled_likely_benign_needing_african_data": unsettled[
            unsettled.bs1_needs_african_data & (unsettled.provisional_class == "Likely benign")].hgvsp.tolist(),
        "conflicts_involving_a_pathogenic_call": int(
            unsettled.clinvar_conflict.str.contains("athogenic").sum()),
        "yoruba_and_esan_people": yoruba_esan_people(),
        "bs1_threshold": c.BS1_AF, "gene_constraint": gene["gnomad_constraint"],
        "positive_controls": t[t.known_pathogenic_control != ""][
            ["known_pathogenic_control", "hgvsc", "hgvsp", "joint_ac", "afr_ac", "revel", "spliceai",
             "frequency_evidence", "prediction_evidence", "points", "provisional_class"]
        ].astype(object).where(lambda d: d.notna(), None).to_dict("records"),
    }
    (c.RESULTS / "summary.json").write_text(json.dumps(s, indent=2) + "\n")
    return t, cov, sens, s
