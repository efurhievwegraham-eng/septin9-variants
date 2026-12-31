"""Download the raw data once and cache it in data/raw/ with the date.

Sources: ClinVar (NCBI E-utilities), gnomAD v4.1 (browser API),
MyVariant.info (REVEL for variants gnomAD has never seen).
"""
import datetime as dt
import gzip
import hashlib
import json
import time
import xml.etree.ElementTree as ET

import requests

import config as c

GNOMAD = "https://gnomad.broadinstitute.org/api"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _retry(call, tries=6):
    for i in range(tries):
        try:
            r = call()
            if r.status_code == 200:
                return r
        except requests.RequestException:
            pass
        time.sleep(5 * (i + 1))
    raise RuntimeError("A data source did not answer. Try again later.")


def gnomad(query):
    r = _retry(lambda: requests.post(GNOMAD, json={"query": query}, timeout=300)).json()
    if r.get("data") is None:
        raise RuntimeError(str(r.get("errors"))[:300])
    return r["data"]


def save(name, obj):
    c.RAW.mkdir(parents=True, exist_ok=True)
    # mtime=0 so identical data gives an identical file
    (c.RAW / f"{name}.json.gz").write_bytes(
        gzip.compress(json.dumps(obj, sort_keys=True).encode(), mtime=0))


def load(name):
    return json.loads(gzip.decompress((c.RAW / f"{name}.json.gz").read_bytes()))


def fetch_clinvar():
    ids = _retry(lambda: requests.get(f"{EUTILS}/esearch.fcgi", timeout=60, params={
        "db": "clinvar", "term": f"{c.GENE}[gene]", "retmode": "json",
        "retmax": 5000})).json()["esearchresult"]["idlist"]
    out = []
    for i in range(0, len(ids), 200):
        r = _retry(lambda: requests.post(f"{EUTILS}/esummary.fcgi", timeout=120, data={
            "db": "clinvar", "id": ",".join(ids[i:i + 200]), "retmode": "json"})).json()["result"]
        out += [r[u] for u in r["uids"]]
        time.sleep(0.5)
    save("clinvar", out)
    return out


def fetch_conflicts(clinvar):
    """What each "conflicting" ClinVar record actually disagrees about."""
    ids = [r["uid"] for r in clinvar
           if r["germline_classification"]["description"].startswith("Conflicting")]
    out = {}
    for i in range(0, len(ids), 20):
        x = _retry(lambda: requests.get(f"{EUTILS}/efetch.fcgi", timeout=120, params={
            "db": "clinvar", "rettype": "vcv", "is_variationid": "",
            "id": ",".join(ids[i:i + 20])}))
        for rec in ET.fromstring(x.content).iter("VariationArchive"):
            e = rec.find("./ClassifiedRecord/Classifications/GermlineClassification/Explanation")
            out[rec.get("VariationID")] = (e.text or "").strip() if e is not None else ""
        time.sleep(0.5)
    save("clinvar_conflicts", out)


def fetch_gnomad():
    pops = "populations{id ac an}"
    v = gnomad(f'''{{transcript(transcript_id:"{c.TRANSCRIPT}",reference_genome:GRCh38){{
        variants(dataset:{c.GNOMAD_DATASET}){{variant_id pos ref alt consequence hgvsc hgvsp flags
        exome{{ac an filters}} genome{{ac an filters}}
        joint{{ac an homozygote_count fafmax{{faf95_max faf95_max_gen_anc}} {pops}}}
        in_silico_predictors{{id value flags}}}}}}}}''')["transcript"]["variants"]
    save("gnomad_variants", v)
    g = gnomad(f'''{{gene(gene_symbol:"{c.GENE}",reference_genome:GRCh38){{
        gnomad_constraint{{pLI oe_lof_upper mis_z oe_mis}}
        clinvar_variants{{variant_id clinvar_variation_id}}
        coverage(dataset:{c.GNOMAD_DATASET}){{exome{{pos over_20}} genome{{pos over_20}}}}}}}}''')["gene"]
    save("gnomad_gene", g)
    return v


def fetch_nigerian(variants):
    """Counts in the Yoruba and Esan genomes. The variant list does not carry
    them, so each African-ancestry variant is looked up individually."""
    ids = [v["variant_id"] for v in variants
           if v["consequence"] in c.PROTEIN_ALTERING and v["joint"]
           and any(p["id"] == "afr" and p["ac"] for p in v["joint"]["populations"])]
    out = {}
    for i in range(0, len(ids), 5):
        q = " ".join(f'v{n}:variant(variantId:"{x}",dataset:{c.GNOMAD_DATASET})'
                     f'{{variant_id genome{{ac populations{{id ac an}}}}}}'
                     for n, x in enumerate(ids[i:i + 5]))
        for v in gnomad("{" + q + "}").values():
            if v:
                p = (v["genome"] or {}).get("populations") or []
                out[v["variant_id"]] = {"in_genomes": bool(v["genome"]), **{
                    x["id"]: [x["ac"], x["an"]] for x in p if x["id"] in c.NIGERIAN}}
        time.sleep(1.5)
    save("gnomad_nigerian", out)


def fetch_revel(clinvar, variants):
    """REVEL for ClinVar substitutions, including those absent from gnomAD."""
    hgvs = set()
    for r in clinvar:
        for m in r["variation_set"]:
            s = (m.get("canonical_spdi") or "").split(":")
            if len(s) == 4 and len(s[2]) == len(s[3]) == 1 and s[0] == c.CHROM_ACC:
                hgvs.add(f"chr{c.CHROM}:g.{int(s[1]) + 1}{s[2]}>{s[3]}")
    hgvs = sorted(hgvs)
    out = {}
    for i in range(0, len(hgvs), 500):
        r = _retry(lambda: requests.post("https://myvariant.info/v1/variant", timeout=120, json={
            "ids": hgvs[i:i + 500], "fields": "dbnsfp.revel.score", "assembly": "hg38"})).json()
        for x in r:
            s = x.get("dbnsfp", {}).get("revel", {}).get("score")
            s = [y for y in (s if isinstance(s, list) else [s]) if isinstance(y, (int, float))]
            if s:
                out[x["query"]] = max(s)
    save("revel", out)


def fetch_all():
    print("ClinVar ..."); cv = fetch_clinvar(); fetch_conflicts(cv)
    print("gnomAD ..."); gv = fetch_gnomad()
    print("Yoruba and Esan counts ..."); fetch_nigerian(gv)
    print("REVEL ..."); fetch_revel(cv, gv)
    manifest = {"retrieved_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M"),
                "gene": c.GENE, "transcript": f"{c.TRANSCRIPT} / {c.REFSEQ}",
                "gnomad_dataset": c.GNOMAD_DATASET, "genome_build": "GRCh38",
                "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in sorted(c.RAW.glob("*.json.gz"))}}
    (c.RAW / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
