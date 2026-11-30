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

