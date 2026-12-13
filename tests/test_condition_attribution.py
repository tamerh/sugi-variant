"""A condition on a ClinVar record is a FILING, not a claim about the allele.

ClinVar splits one variation into RCVs, one per condition, and classifies each
separately. VCV000199699 is the case that exposed the defect: clinically it carries
"familial thoracic aortic aneurysm and aortic dissection" (2 submissions,
Benign/Likely benign) and "Ehlers-Danlos syndrome, vascular type" (3 submissions,
Conflicting). The page led with the first under "Disease context" and the patient
sentence said the variant "is linked to" it — a variant-level causal claim the
record does not make, on the one condition its own submitters called benign.

These tests pin the wording that replaced it, on every surface that carried it.
"""
import os

os.environ.setdefault("BASE_PATH", "/variant")

COND_A = {"mondo_id": "MONDO:0019625",
          "name": "familial thoracic aortic aneurysm and aortic dissection"}
COND_B = {"mondo_id": "MONDO:0017314",
          "name": "Ehlers-Danlos syndrome, vascular type"}

REC = {
    "variation_id": "199699", "canonical_slug": "col3a1-p-gly748ser",
    "gene_symbol": "COL3A1", "hgvs_p": "p.Gly748Ser", "hgvs_c": "c.2242G>A",
    "classification": "Conflicting classifications of pathogenicity",
    "review_status": "criteria provided, conflicting classifications",
    "submitter_count": 7, "last_evaluated": "2025-12-19",
    "conditions": [COND_A, COND_B],
    "alphamissense": None, "gnomad": None,
    "concordance": {"flags": [], "lines": [], "verdict": None, "consensus": None},
}


def _html(rec=None):
    import app
    from sugivariant.enrich import refresh_record
    r = dict(rec or REC)
    refresh_record(r)
    return app._render("variant.html", v=r, canonical=r["canonical_slug"],
                       nav="variant", jsonld="", freq_g=None, freq_pops=[])


# ── the plain-language sentence (pickled, corrected on serve) ────────────────
def test_plain_sentence_files_the_variant_under_the_condition():
    from sugivariant.enrich import plain_summary
    s = plain_summary(REC)
    assert "ClinVar files it under familial thoracic aortic aneurysm" in s
    assert "is linked to" not in s
    assert "associated with" not in s


def test_a_pickled_sentence_with_the_old_wording_is_corrected_at_serve_time():
    """`plain` is stored in the pickle, so a wording fix must not need a rebuild of
    18,792 genes — refresh_record re-derives it, exactly as it does concordance."""
    from sugivariant.enrich import refresh_record
    r = dict(REC)
    r["plain"] = ("This is a change in the COL3A1 gene that is of uncertain or "
                  "conflicting significance, and is linked to familial thoracic "
                  "aortic aneurysm and aortic dissection.")
    refresh_record(r)
    assert "is linked to" not in r["plain"]
    assert "ClinVar files it under" in r["plain"]


# ── the answer-first summary (also the JSON-LD description) ──────────────────
def test_summary_states_the_filing_not_an_association():
    from sugivariant.render import declarative
    s = declarative(REC)
    assert ("ClinVar lists familial thoracic aortic aneurysm and aortic dissection "
            "among the conditions for this variant") in s
    assert "associated with" not in s


# ── the AI-citation payload ──────────────────────────────────────────────────
def test_jsonld_condition_answer_says_the_record_files_it():
    from sugivariant import jsonld
    faq = next(n for n in jsonld.build_jsonld(REC)["@graph"] if n["@type"] == "FAQPage")
    q = next(x for x in faq["mainEntity"] if "condition" in x["name"].lower())
    assert q["name"].startswith("What conditions does the ClinVar record list for")
    answer = q["acceptedAnswer"]["text"]
    assert answer.startswith("ClinVar files ")
    assert "is associated with" not in answer
    assert "not a statement that this variant causes" in answer


# ── the .md twin ─────────────────────────────────────────────────────────────
def test_md_condition_section_is_labelled_as_a_filing():
    from sugivariant.render import render_body
    md = render_body(dict(REC))
    assert "## Conditions on the ClinVar record {#conditions}" in md
    assert "## Associated conditions" not in md
    assert "is not a statement that this change causes it" in md
    # both conditions are listed; neither is singled out as "the" condition
    assert COND_A["name"] in md and COND_B["name"] in md


# ── the page ─────────────────────────────────────────────────────────────────
def test_page_labels_the_conditions_and_drops_the_primary_hierarchy():
    html = _html()
    assert "ClinVar conditions" in html                   # tile label
    assert "Conditions on the ClinVar record" in html     # block heading
    assert "is not a statement that this change causes it" in html
    assert "Disease context" not in html
    assert "Also linked" not in html                      # no "primary + also" split
    # both conditions get equal chips
    assert COND_A["name"] in html and COND_B["name"] in html


def test_page_and_md_state_the_same_rule():
    """Surface parity: the qualification is a rule, so both surfaces carry it."""
    from sugivariant.render import render_body
    rule = "is not a statement that this"
    assert rule in _html()
    assert rule in render_body(dict(REC))


# ── the gene hub's condition column means the same thing ─────────────────────
def test_gene_hub_labels_what_the_condition_column_is():
    from sugivariant.render import render_gene_md
    ctx = {"gene": "BRCA1", "total": 1,
           "groups": [{"cls": "Pathogenic", "total": 1, "shown": [
               {"slug": "brca1-p-v1", "hgvs_p": "p.Val1Ala", "hgvs_c": None,
                "classification": "Pathogenic", "stars": 3,
                "primary_condition": "Breast cancer", "flag": None}]}]}
    md = render_gene_md(ctx)
    assert "not a statement that the variant causes that condition" in md


def test_the_submitter_breakdown_is_on_the_page_not_only_in_the_md_twin():
    """The patient page showed "7 submitters" with no way to see who said what; the
    per-submitter rows existed only in the .md twin. That is the fact this variant
    turns on, so both surfaces must carry it — verbatim, and never re-tallied."""
    subs = [{"submitter": "GeneDx", "classification": "Uncertain significance",
             "review_status": "criteria provided, single submitter",
             "method": "clinical testing", "date": "2024-05-02"},
            {"submitter": "Ambry Genetics", "classification": "Benign",
             "review_status": "criteria provided, single submitter",
             "method": "clinical testing", "date": "2025-02-12"}]
    r = dict(REC)
    r["submissions"] = subs
    html = _html(r)
    for s in subs:
        assert s["submitter"] in html
        assert s["classification"] in html
    assert "does not re-tally them into a classification" in html
    from sugivariant.render import render_body
    md = render_body(dict(r))
    for s in subs:
        assert s["submitter"] in md and s["classification"] in md


def test_phenotype_placeholders_are_not_printed_as_disease_names():
    """ClinVar's phenotype_list is a union of submitter trait strings that includes
    placeholders. "not provided" beside real disease names reads as a phenotype."""
    from sugivariant.render import render_body
    r = dict(REC)
    r["phenotype_list"] = ["Ehlers-Danlos syndrome, type 4", "not provided",
                           "not specified", "AllHighlyPenetrant", "none provided"]
    md = render_body(r)
    seg = md.split("Reported phenotype names", 1)[1].split("\n", 1)[0]
    assert "Ehlers-Danlos syndrome, type 4" in seg
    for placeholder in ("not provided", "not specified", "AllHighlyPenetrant",
                        "none provided"):
        assert placeholder not in seg


# ── tier 2: the per-RCV split ────────────────────────────────────────────────
# ClinVar emits `rcv` only for multi-RCV variants; a single-RCV record is the
# aggregate already shown above, so its absence is "not split", never "no
# conditions". These rows are the difference between "conflicting" as a label and
# "conflicting" as a fact: benign for one condition, uncertain for another.
RCV = [
    {"accession": "RCV000477906", "version": 18,
     "condition": "Ehlers-Danlos syndrome, type 4", "condition_db": "MedGen",
     "condition_id": "C0268338",
     "classification": "Conflicting classifications of pathogenicity",
     "review_status": "criteria provided, conflicting classifications",
     "count": 3, "date": "2025-12-19"},
    {"accession": "RCV001189436", "version": 11,
     "condition": "Familial thoracic aortic aneurysm and aortic dissection",
     "condition_db": "MedGen", "condition_id": "C4707243",
     "classification": "Benign/Likely benign",
     "review_status": "criteria provided, multiple submitters, no conflicts",
     "count": 2, "date": "2025-02-12"},
    {"accession": "RCV004589834", "version": 2, "condition": "not provided",
     "condition_db": "MedGen", "condition_id": "C3661900",
     "classification": "Uncertain significance",
     "review_status": "criteria provided, single submitter",
     "count": 1, "date": "2024-12-19"},
    {"accession": "RCV005406901", "version": 1, "condition": "not specified",
     "condition_db": "MedGen", "condition_id": "CN169374",
     "classification": "Uncertain significance",
     "review_status": "criteria provided, single submitter",
     "count": 1, "date": "2024-12-19"},
]


def _rec_rcv():
    r = dict(REC)
    r["rcv"] = RCV
    return r


def test_only_a_condition_we_map_links_to_atlas():
    """ClinVar calls the same disease "type 4" and "vascular type"; only the latter
    has an Atlas page, so an alias name must not become a 404 link."""
    from sugivariant.present import rcv_view
    rows = {r["accession"]: r for r in rcv_view(_rec_rcv())}
    assert rows["RCV001189436"]["url"]          # matches a MONDO condition
    assert rows["RCV000477906"]["url"] is None  # alias, no page of its own
    assert rows["RCV004589834"]["url"] is None  # "not provided"
    assert rows["RCV005406901"]["url"] is None  # "not specified"


def test_md_renders_one_row_per_rcv():
    from sugivariant.render import render_body
    md = render_body(_rec_rcv())
    seg = md.split("## Conditions on the ClinVar record", 1)[1].split("\n## ", 1)[0]
    assert "| Condition | Classification | Submissions | Review | RCV |" in seg
    for r in RCV:
        assert r["accession"] in seg
        assert r["classification"] in seg
        assert f"| {r['count']} |" in seg
    assert "One row per ClinVar RCV" in seg
    # both surfaces must not drift: the .md at-a-glance counts CONDITIONS, not RCVs
    assert "2 ClinVar conditions" in md


def test_page_renders_the_split_as_a_table_not_chips():
    html = _html(_rec_rcv())
    for r in RCV:
        assert r["accession"] in html
        assert r["condition"] in html
        assert r["classification"] in html
    assert "<th>Submissions</th>" in html and "<th>RCV</th>" in html
    assert "One row per ClinVar RCV" in html
    # the chips are the no-split fallback; they must not render alongside the table
    assert "vv-chip vv-chip-lnk" not in html


def test_no_rcv_keeps_the_chips_and_invents_nothing():
    from sugivariant.render import render_body
    md = render_body(dict(REC))
    seg = md.split("## Conditions on the ClinVar record", 1)[1].split("\n## ", 1)[0]
    assert "| Condition | Classification |" not in seg
    assert COND_A["name"] in seg and COND_B["name"] in seg
    html = _html(dict(REC))
    assert "<th>Submissions</th>" not in html
    assert "vv-chip vv-chip-lnk" in html


def test_jsonld_states_each_rcv_verbatim():
    from sugivariant import jsonld
    faq = next(n for n in jsonld.build_jsonld(_rec_rcv())["@graph"]
               if n["@type"] == "FAQPage")
    answer = next(q for q in faq["mainEntity"]
                  if "condition" in q["name"].lower())["acceptedAnswer"]["text"]
    assert "Per RCV, as filed" in answer
    assert "Ehlers-Danlos syndrome, type 4 — Conflicting classifications of pathogenicity, 3 submissions" in answer
    assert "Familial thoracic aortic aneurysm and aortic dissection — Benign/Likely benign, 2 submissions" in answer
    assert "not a tally by Sugi Variant" in answer


def test_collect_stores_the_split_with_short_keys(monkeypatch):
    """biotree's field names are not the record's; the collector renames them so the
    renderer and the pickles carry one vocabulary."""
    import sugivariant.collect as C
    fake = {"Attributes": {"Clinvar": {
        "variation_id": "199699",
        "name": "NM_000090.4(COL3A1):c.2242G>A (p.Gly748Ser)",
        "germline_classification": "Conflicting classifications of pathogenicity",
        "review_status": "criteria provided, conflicting classifications",
        "gene_symbol": "COL3A1",
        "rcv": [{"rcv_accession": "RCV000477906", "rcv_version": 18,
                 "condition_name": "Ehlers-Danlos syndrome, type 4",
                 "condition_db": "MedGen", "condition_id": "C0268338",
                 "classification": "Conflicting classifications of pathogenicity",
                 "review_status": "criteria provided, conflicting classifications",
                 "submission_count": 3, "date_last_evaluated": "2025-12-19"}],
    }}}
    monkeypatch.setattr(C, "entry", lambda i, s: fake)
    monkeypatch.setattr(C, "map_all", lambda *a, **k: [])
    rec = C.collect(199699)
    assert rec["rcv"] == [{"accession": "RCV000477906", "version": 18,
                           "condition": "Ehlers-Danlos syndrome, type 4",
                           "condition_db": "MedGen", "condition_id": "C0268338",
                           "classification": "Conflicting classifications of pathogenicity",
                           "review_status": "criteria provided, conflicting classifications",
                           "count": 3, "date": "2025-12-19"}]




# ── v2.20.10 fields: origin / affected_status, other_names, ICD-10-CM ────────
def test_icd_codes_render_on_both_surfaces():
    from sugivariant.render import render_body
    r = dict(REC)
    r["conditions"] = [dict(COND_A, icd10cm=[{"code": "Q79.63",
                                              "description": "Vascular Ehlers-Danlos syndrome",
                                              "billable": True}]), COND_B]
    md = render_body(r)
    assert "**ICD-10-CM:** **Q79.63** Vascular Ehlers-Danlos syndrome (billable)" in md
    assert "only conditions it maps" in md
    html = _html(r)
    assert "Q79.63" in html and "Vascular Ehlers-Danlos syndrome" in html


def test_no_icd_mapping_renders_nothing_not_a_false_absence():
    from sugivariant.render import render_body
    r = dict(REC)
    r["conditions"] = [dict(COND_A, icd10cm=[]), dict(COND_B, icd10cm=[])]
    assert "ICD-10-CM:**" not in render_body(r)
    assert "ICD-10-CM:" not in _html(r)


def test_icd_view_dedupes_across_conditions():
    from sugivariant.present import icd_view
    r = dict(REC)
    r["conditions"] = [dict(COND_A, icd10cm=[{"code": "Q79.63", "description": "x",
                                              "billable": True}]),
                       dict(COND_B, icd10cm=[{"code": "Q79.63", "description": "x",
                                              "billable": True},
                                             {"code": "Q79.6", "description": "y",
                                              "billable": False}])]
    assert [x["code"] for x in icd_view(r)] == ["Q79.63", "Q79.6"]


def test_somatic_submissions_suppress_the_germline_digest():
    from sugivariant.present import patient_digest
    base = {"digest": {"name": "x", "inheritance": ["Autosomal dominant"]}}
    assert patient_digest(base) == base["digest"]           # no submissions: unchanged
    rec = dict(base, submissions=[{"origin": "somatic"}])
    assert patient_digest(rec) == {}
    rec = dict(base, submissions=[{"origin": "somatic"}, {"origin": "unknown"}])
    assert patient_digest(rec) == {}                        # unknown does not rescue it
    rec = dict(base, submissions=[{"origin": "germline"}, {"origin": "somatic"}])
    assert patient_digest(rec) == base["digest"]            # mixed: keep the digest


def test_somatic_only_page_says_why_inheritance_is_not_projected():
    from sugivariant.render import render_body
    r = dict(REC)
    r["digest"] = {"name": "x", "inheritance": ["Autosomal dominant"]}
    r["submissions"] = [{"submitter": "Lab", "classification": "Pathogenic",
                         "origin": "somatic", "affected": "yes"}]
    md = render_body(r)
    assert "submissions for this variant are somatic" in md
    assert "Typical inheritance" not in md
    # the HTML has no patient zone, so the conditions block must say it there too —
    # silently dropping the disease context would be the same §8 error in reverse
    html = _html(r)
    assert "submissions for this variant are somatic" in html
    assert "Autosomal dominant" not in html


def test_submitter_table_carries_origin_and_affected():
    from sugivariant.render import render_body
    r = dict(REC)
    r["submissions"] = [{"submitter": "Lab", "classification": "Pathogenic",
                         "review_status": "criteria provided, single submitter",
                         "method": "clinical testing", "date": "2026-01-01",
                         "origin": "germline", "affected": "yes"}]
    md = render_body(r)
    assert "| Submitter | Classification | Origin | Affected |" in md
    assert "| Lab | Pathogenic | germline | yes |" in md
    html = _html(r)
    assert "<th>Origin</th>" in html and "<th>Affected</th>" in html
    assert "germline" in html and "yes" in html


def test_submitter_citations_render_as_pubmed_links():
    from sugivariant.render import render_body
    r = dict(REC)
    r["submissions"] = [{"submitter": "Lab", "classification": "Pathogenic",
                         "review_status": "criteria provided, single submitter",
                         "method": "clinical testing", "date": "2026-01-01",
                         "origin": "germline", "affected": "yes",
                         "pmids": ["123", "456", "789", "101112"]}]
    md = render_body(r)
    assert "| Citations |" in md
    assert "[123](https://pubmed.ncbi.nlm.nih.gov/123/)" in md
    assert "+1" in md                       # fourth citation is counted, not hidden
    html = _html(r)
    assert "https://pubmed.ncbi.nlm.nih.gov/123/" in html
    assert "<th>Citations</th>" in html
