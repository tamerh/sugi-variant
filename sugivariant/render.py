"""Deterministic markdown renderer for a variant record — NO model. Mirrors the
gene/drug/disease renderers: every fact verbatim from the collected record.
"""
import re

from sugivariant import links
from sugivariant.present import icd_view, patient_digest, rcv_view, transcript_view
from sugivariant.util import kv_table, table

# A delins/ins/dup can carry a huge inserted sequence (satellite DNA, etc.). For
# DISPLAY, collapse a long run to a short preview + length so it doesn't blow out
# the page title/heading. The full HGVS is still shown (wrapped) in the identity
# section, and resolution is unaffected (this is presentation only).
_LONG_INS_RE = re.compile(r"((?:delins|ins|dup))([A-Za-z]{25,})")


def short_hgvs(s, keep=10):
    if not s:
        return s
    m = _LONG_INS_RE.search(s)
    if not m:
        return s
    seq = m.group(2)
    nt = set(seq.upper()) <= set("ACGTN")
    n, unit = (len(seq), "bp") if nt else (len(seq) // 3, "aa")
    return s[:m.start(2)] + f"{seq[:keep]}…[{n} {unit}]"

# Data sources + attribution. AlphaMissense (CC BY 4.0) and REVEL (ODbL) legally
# REQUIRE attribution; the rest are credited as good practice.
#
# AlphaMissense licence, verified against Zenodo on 2026-10-06 (both records fetched):
#   zenodo.org/records/8360242  -> cc-by-nc-sa-4.0, version 1, "is_last": FALSE (superseded)
#   zenodo.org/records/10813168 -> cc-by-4.0,       version 2, "is_last": TRUE  (current)
# The NC-SA string here previously came from the superseded v1 record. The current
# release is CC BY 4.0, which is why this product may use it. Everything here is
# usable in this FREE/non-commercial product (see docs/variant-product-strategy).
# Single source of truth — the HTML template reads the same list via env.globals.
# (name, license/credit, biobtree group). The group joins to the live per-dataset
# build date (enrich.dataset_versions) so provenance shows the HONEST version.
DATA_SOURCES = [
    ("ClinVar", "NCBI — public domain", "clinvar"),
    ("gnomAD v4.1", "Broad Institute", "gnomad_variant"),
    ("AlphaMissense", "Cheng et al. 2023, © Google DeepMind — CC BY 4.0", "alphamissense"),
    ("REVEL", "Ioannidis et al. 2016 — ODbL", "revel"),
    ("SaProt", "Su et al. 2023 — MIT", "saprot"),
    ("SpliceAI", "Illumina — free for non-commercial use", "spliceai"),
    # CADD is shown on the variant page but was never declared here (shipped in 1a98550) —
    # a provenance gap on a source with a RESTRICTIVE licence: free for academic/non-commercial
    # use, commercial use needs a University of Washington licence. This product is free, so
    # the terms are met; they still have to be stated.
    ("CADD", "Rentzsch et al. 2019, University of Washington \u2014 free for non-commercial use", "cadd"),
    ("Conservation (phyloP/phastCons/GERP)", "UCSC hg38 470-way mammal (Hiller Lab) + Ensembl Compara",
     "conservation"),
    # Regional constraint — both CC0, per the gnomAD release terms carried in the biobtree
    # dataset metadata. Separate entries, not folded into gnomAD v4.1: they are distinct
    # datasets with their own build dates, and the provenance table joins on the group.
    ("gnomAD Non-coding Constraint (Gnocchi)", "Chen et al. 2024, Broad Institute \u2014 CC0", "gnomad_gnocchi"),
    ("gnomAD Regional Missense Constraint", "Broad Institute \u2014 CC0", "gnomad_rmc"),
    # Pangolin — CC BY 4.0 (Zenodo 15649338), so attribution is the only condition.
    ("Pangolin", "Zeng & Li 2022 \u2014 CC BY 4.0", "pangolin"),
    # Repeat tracks are UCSC/Dfam derived and carry no redistribution restriction.
    ("Repeat regions", "UCSC — RepeatMasker, TRF, segmental duplications", "repeat"),
    ("ClinGen", "ClinGen", "clingen"),
    ("UniProt", "CC BY 4.0", "uniprot"),
    ("Reactome / GO", "CC BY 4.0", "reactome"),
    ("MaveDB", "per-record license", "mavedb"),
    ("CIViC", "CC0", "civic_variant"),
    ("Orphanet", "Orphanet", "orphanet"),
]

# name -> (citation, homepage) for the About sources table (mirrors the Sugi Atlas table).
SOURCE_REFS = {
    "ClinVar":                              ("Landrum et al., NAR 2018",            "https://www.ncbi.nlm.nih.gov/clinvar/"),
    "gnomAD v4.1":                          ("Chen et al., Nature 2024",            "https://gnomad.broadinstitute.org/"),
    "AlphaMissense":                        ("Cheng et al., Science 2023",          "https://github.com/google-deepmind/alphamissense"),
    "REVEL":                                ("Ioannidis et al., AJHG 2016",         "https://sites.google.com/site/revelgenomics/"),
    "SaProt":                               ("Su et al., ICLR 2024",                "https://github.com/westlake-repl/SaProt"),
    "SpliceAI":                             ("Jaganathan et al., Cell 2019",        "https://github.com/Illumina/SpliceAI"),
    "CADD":                                 ("Rentzsch et al., NAR 2019",           "https://cadd.gs.washington.edu/"),
    "Pangolin":                             ("Zeng & Li, Genome Biol 2022",         "https://github.com/tkzeng/Pangolin"),
    "Repeat regions":                       ("Smit et al.; Benson, NAR 1999",        "https://genome.ucsc.edu/"),
    "Conservation (phyloP/phastCons/GERP)": ("Pollard et al. 2010; Davydov et al. 2010", "https://genome.ucsc.edu/"),
    "gnomAD Non-coding Constraint (Gnocchi)": ("Chen et al., Nature 2024",          "https://gnomad.broadinstitute.org/downloads"),
    # The dataset is gnomAD's v4.1.1 MCR release (Wang et al. 2024, bioRxiv
    # 10.1101/2024.04.11.588920 — "all_mcrs"); Samocha et al. 2017 is the original method.
    "gnomAD Regional Missense Constraint":  ("Wang et al. 2024; method Samocha et al. 2017", "https://gnomad.broadinstitute.org/downloads"),
    "ClinGen":                              ("Rehm et al., NEJM 2015",              "https://clinicalgenome.org/"),
    "UniProt":                              ("UniProt Consortium, NAR 2025",        "https://www.uniprot.org/"),
    "Reactome / GO":                        ("Milacic et al. 2024; Ashburner et al. 2000", "https://reactome.org/"),
    "MaveDB":                               ("Esposito et al., Genome Biol 2019",   "https://www.mavedb.org/"),
    "CIViC":                                ("Griffith et al., Nat Genet 2017",     "https://civicdb.org/"),
    "Orphanet":                             ("Rath et al., 2012",                   "https://www.orpha.net/"),
    # Structural variants are a separate corpus (dbVar), but the About page covers
    # the whole product, so the archive is credited there without claiming that
    # small-variant records read it.
    "dbVar":                                ("Lappalainen et al., Nat Genet 2013",   "https://www.ncbi.nlm.nih.gov/dbvar/"),
}


# ClinGen dosage: 0-3 is the EVIDENCE scale, but 30 and 40 are category codes, not
# points on it. 30 means "gene associated with a recessive phenotype" -- i.e.
# haploinsufficiency is NOT the mechanism -- so printing it as a score on a 0-3 scale
# does not merely look odd, it inverts the meaning: a reader (or a language model) takes
# 30 for maximal haploinsufficiency evidence. The HTML had this map; the .md twin did
# not, and printed "haploinsufficiency 30 ... (0-3 scale)" on 459,525 pages.
HI_CATEGORY = {"30": "gene assoc. with recessive phenotype",
               "40": "dosage-sensitivity unlikely"}


def hi_display(h):
    """A ClinGen dosage value as a reader should see it: a category code by name, a
    score as a score. Shared by both surfaces so they cannot drift apart again."""
    if h is None or str(h).strip() == "":
        return "—"
    k = str(h).strip()
    return HI_CATEGORY.get(k, f"{k}/3")


def source_refs():
    """[(name, citation, url)] for the About sources table."""
    return [(name, *SOURCE_REFS.get(name, ("", ""))) for name, _lic, _grp in DATA_SOURCES]


def data_provenance():
    """[(name, license, built_date)] — sources joined to their live biobtree build
    date (None if unknown). The auditability payload: what, under what licence, as of when."""
    from sugivariant.enrich import dataset_versions
    ver = dataset_versions()
    return [(name, lic, ver.get(group)) for name, lic, group in DATA_SOURCES]


def data_asof():
    """OLDEST dataset build date (YYYY-MM) across the cited sources, or None.

    "Data current as of X" is only true if EVERY source is at least as fresh as X, so
    this is a min, not a max. It used to be max(), which reported the freshest source
    and silently masked the stale ones — the footer claimed 2026-09 (gnomAD) while
    AlphaMissense was 2026-01 and SpliceAI 2026-02. Per-source dates remain on
    /about#sources; this is the floor."""
    dates = [b for _n, _lic, b in data_provenance() if b and not b.startswith("0001")]
    return min(dates)[:7] if dates else None


def source_asof(name_prefix="ClinVar"):
    """Build date (YYYY-MM) of one named source — ClinVar by default, since "how current
    is the clinical data" is the question a reader actually has."""
    for n, _lic, b in data_provenance():
        if b and n.startswith(name_prefix):
            return b[:7]
    return None


def source_built(name_prefix="ClinVar"):
    """Full build date (YYYY-MM-DD) of one named source, or None."""
    for n, _lic, b in data_provenance():
        if b and n.startswith(name_prefix):
            return b[:10]
    return None


def data_asof_range():
    """(oldest, newest) YYYY-MM across cited sources — for showing the real spread."""
    dates = sorted(b for _n, _lic, b in data_provenance() if b and not b.startswith("0001"))
    return (dates[0][:7], dates[-1][:7]) if dates else (None, None)


def attribution_md():
    return "; ".join(f"{n} ({lic}" + (f", built {b}" if b else "") + ")"
                     for n, lic, b in data_provenance())

# ClinVar review status → gold-star tier (the standard 0-4 confidence scale).
_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
}


def _review(review_status):
    """Named review-status tier for markdown prose (no ★ rating metaphor)."""
    from sugivariant.enrich import review_tier
    return review_tier(review_status)["label"]


def _label(v):
    """Human page label: 'ACTA1 p.Gln248Lys (c.742C>A)'. Long insertions are
    collapsed for display (see short_hgvs)."""
    g = v.get("gene_symbol") or ""
    p, c = short_hgvs(v.get("hgvs_p")), short_hgvs(v.get("hgvs_c"))
    core = f"{g} {p}" if p else f"{g} {c}" if c else g
    return core + (f" ({c})" if p and c else "")


def page_title(v):
    """The page <title>: the label plus the rsID when the variant has one.

    2,720,253 records (68.7%) carry an rsID and it appeared in no ranking-weighted
    field — not the title, not the H1, not the meta description — while rsID queries
    convert at the highest rate of any query shape in the search data (46% CTR, on
    almost no impressions). Kept separate from _label() because that also feeds
    declarative(), where an accession would be noise in a plain-language sentence.
    """
    rs = (v.get("rsid") or "").strip()
    label = _label(v)
    return f"{label} {rs}" if rs else label


def meta_description(v):
    """The search snippet. Leads with the notation people actually type.

    It used to be the plain-language sentence alone, which carries no notation at all:
    a result for "rs2519708540" or "c.1543C>T" showed neither, so nothing in the snippet
    could match — or bold against — the query that surfaced it.
    """
    rs = (v.get("rsid") or "").strip()
    lead = _label(v) + (f", {rs}" if rs else "")
    plain = (v.get("plain") or "").strip()
    return f"{lead}. {plain}" if plain else lead


def declarative(v):
    """Answer-first lead — the self-contained factual block an assistant lifts to
    answer 'is GENE pChange pathogenic?'. Includes the in-silico + population
    differentiators when present."""
    label = _label(v)
    cls = v.get("classification") or "classified"
    gene = v.get("gene_symbol")
    rs = v.get("review_status") or ""
    lead = f"**{label}** is classified **{cls}** in {gene} (ClinVar, {_review(rs)}"
    n_sub = v.get("submitter_count") or 0   # same count as At-a-glance (audit P2b)
    if n_sub:
        lead += f", {n_sub} submitter" + ("s" if n_sub != 1 else "")
    if v.get("last_evaluated"):
        lead += f"; last evaluated {v['last_evaluated']}"
    lead += ")."
    tail = []
    am = v.get("alphamissense")
    if am and am.get("class"):
        tail.append(f"AlphaMissense: {am['class'].replace('_', ' ')} ({am['score']})")
    g = v.get("gnomad")
    if g:
        tail.append(g["band"])
    cond = (v.get("conditions") or [{}])[0].get("name")
    if cond:
        # The VCV's conditions are what ClinVar FILES it under, per RCV. "associated
        # with" read as a variant-level causal claim and is the sentence AI assistants
        # lift — state the filing, not an inference from it.
        tail.append(f"ClinVar lists {cond} among the conditions for this variant")
    return lead + (" " + "; ".join(s[0].upper() + s[1:] for s in tail) + "." if tail else "")


def declarative_plain(v):
    """The lead sentence, markdown-stripped — for the frontmatter/meta
    description (SEO + AI-citation snippet)."""
    import re
    s = declarative(v)
    s = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", s)   # link → label
    s = re.sub(r"[*`_]", "", s)
    return re.sub(r"\s+", " ", s).strip()


def _patient_zone(v):
    """The 'For patients & families' section — plain-language + condition digest,
    every line reference-framed, ending in a counselor CTA."""
    d = patient_digest(v)   # {} when every non-unknown submission is somatic (§8)
    somatic_only = bool(v.get("digest")) and not d
    L = ["", "## For patients & families {#patients}", "",
         v.get("plain") or "", "",
         "*Reference information, not medical advice, and not a prediction for any "
         "individual. A genetic counselor or clinician can interpret what it means "
         "for you and your family.*"]
    if somatic_only:
        L += ["", "*ClinVar submissions for this variant are somatic (as filed), so "
                  "the condition's typical inheritance and onset are not projected "
                  "onto it.*"]
    facts = []
    # Inheritance/onset/prevalence come ONLY from the variant's condition digest
    # (audit P1) — so somatic/acquired conditions, which have no germline Orphanet
    # entry, never get germline framing.
    if d.get("inheritance"):
        facts.append(("Typical inheritance (of this condition)", ", ".join(d["inheritance"][:3])))
    if d.get("onset"):
        facts.append(("Age of onset (of this condition)", ", ".join(d["onset"])))
    if d.get("prevalence"):
        facts.append(("Prevalence", d["prevalence"]))
    cl = v.get("condition_links") or {}
    if cl.get("trial_count"):
        facts.append(("Clinical trials",
                      f"{cl['trial_count']} registered for this condition — see ClinicalTrials.gov"))
    if d and v.get("panels"):    # panel line only alongside a germline condition
        n = len(v["panels"])
        facts.append(("Diagnostic panels",
                      f"{v['gene_symbol']} is a diagnostic-grade gene on "
                      f"{n} Genomics England panel" + ("s" if n != 1 else "")))
    if d and (d.get("inheritance") or d.get("onset") or d.get("prevalence")
              or d.get("phenotypes")):
        # The digest is the disease's general description (Orphanet), routed from
        # conditions[0] — one of possibly several conditions the RECORD carries, not
        # a property of this allele. Say so before the facts, not after.
        L += ["", f"*The inheritance, onset and features below describe "
                  f"{d.get('name') or 'the condition'} in general (Orphanet), "
                  "not this variant.*"]
    if facts:
        L += ["", kv_table(facts, headers=("", ""))]
    # top symptoms — of the variant's OWN condition (audit P1), only when present
    if d.get("phenotypes"):
        L += ["", f"**Commonly reported features of {d.get('name','this condition')}** "
              "(across patients with this condition; presentation varies — "
              "frequencies from Orphanet):", ""]
        L += [f"- {p['term']}" + (f" — {p['freq']}" if p.get("freq") else "")
              for p in d["phenotypes"][:8]]
    # registry + counselor CTA
    cta = []
    if cl.get("gard"):
        cta.append(f"[Condition overview & support (NIH GARD)](https://rarediseases.info.nih.gov/diseases/{cl['gard']}/index)")
    cta.append("[Find a genetic counselor (NSGC)](https://findageneticcounselor.nsgc.org/)")
    L += ["", "**Support & next steps:** " + " · ".join(cta) + "."]
    return L


def _gene_context_zone(v):
    gc = v.get("gene_context") or {}
    con, dos, val = gc.get("constraint"), gc.get("dosage"), gc.get("validity")
    if not (con or dos or val):
        return []
    L = ["", "## Gene constraint & dosage {#gene-context}", ""]
    bits = []
    if con and con.get("loeuf"):
        bits.append(f"LOEUF {con['loeuf']}, pLI {con.get('pli')}, missense-Z {con.get('mis_z')}")
    if dos and (dos.get("haplo") or dos.get("triplo")):
        bits.append("ClinGen dosage — haploinsufficiency "
                    f"{hi_display(dos.get('haplo'))}, "
                    f"triplosensitivity {hi_display(dos.get('triplo'))}")
    if bits:
        L.append(f"**{v.get('gene_symbol')}** population constraint: " + "; ".join(bits)
                 + ". *Lower LOEUF and higher pLI indicate a gene that tolerates loss-of-function "
                 "poorly; ClinGen dosage is the curated haploinsufficiency call.*")
    if val:
        L += ["", "Curated gene–disease validity (ClinGen):", ""]
        L += [f"- **{x['disease']}** — {x['classification']} ({x['moi']})" for x in val]
    return L


def _protein_zone(v):
    st = v.get("structural")
    struct = v.get("structure") or {}
    pdb, af = struct.get("pdb") or [], struct.get("alphafold")
    if not (st or pdb or af):
        return []
    L = ["", "## Protein context {#protein}", ""]
    if st and st.get("features"):
        L.append(f"Residue **{st['position']}** lies in " + "; ".join(st["features"]) + ".")
    if af and af.get("plddt"):
        # Link the model, like the PDB entries below are linked. The accession is on the
        # alphafold block where a pass has refreshed it, and otherwise on the
        # AlphaMissense block (missense records only).
        _acc = af.get("acc") or (v.get("alphamissense") or {}).get("uniprot")
        _name = (f"[AlphaFold](https://alphafold.ebi.ac.uk/entry/{_acc})" if _acc
                 else "AlphaFold")
        L.append(f"\n{_name} model confidence (whole protein, not this residue): "
                 f"pLDDT {af['plddt']}, {round(float(af['frac_high'])*100)}% of residues "
                 f"very-high."
                 if af.get("frac_high") else
                 f"\n{_name} pLDDT {af['plddt']} (whole protein, not this residue).")
    if pdb:
        mut = [p for p in pdb if any(w in (p.get("title") or "").lower()
                                     for w in ("mutant", "variant"))]
        line = f"\n**{len(pdb)} experimental structure(s)** (PDB): " + ", ".join(
            f"[{p['id']}](https://www.rcsb.org/structure/{p['id']})" for p in pdb[:6])
        if mut:
            line += f" — incl. mutant structure {mut[0]['id']}"
        L.append(line + ".")
    return L


def _civic_zone(v):
    c = v.get("civic")
    if not c or not c.get("evidence"):
        return []
    L = ["", "## Cancer therapy associations (CIViC) {#civic}", "",
         "Curated clinical evidence for this variant from CIViC "
         f"(profile *{c.get('name')}*):", "",
         table(["Disease", "Therapies", "Type", "Level", "Significance"],
               [(e.get("disease"), e.get("therapies"), e.get("type"),
                 e.get("level"), e.get("significance")) for e in c["evidence"]]),
         "*CIViC evidence levels A–E (A strongest). Therapy associations are "
         "context-specific — not a treatment recommendation.*"]
    return L


def _num(s):
    """Round a raw assay score string for display (keep 3 decimals)."""
    try:
        return f"{float(s):.3f}"
    except (TypeError, ValueError):
        return s


def _mechanism_zone(v):
    """'What this gene does' — the variant→gene→pathway→disease story. Explicitly
    GENE-level (honest framing), Reactome disease-pathway callout as the headline."""
    pw = v.get("pathways") or {}
    if not (pw.get("pathways") or v.get("mechanism")):
        return []
    g = v.get("gene_symbol", "the gene")
    L = ["", "## What this gene does {#gene-function}", "",
         f"*Describes the biological roles of {g} (the gene this variant disrupts) — "
         "not effects measured for this specific variant. A damaging variant is expected "
         "to affect these functions and pathways; the degree depends on the variant.*", ""]
    if v.get("mechanism"):
        L += [f"**How this variant is thought to act:** {v['mechanism']}", ""]
    dp = pw.get("disease_pathways") or []
    if dp:
        L.append(f"**Disease mechanism (Reactome):** {g} loss or alteration is curated in "
                 + ", ".join(f"[{p['name']}](https://reactome.org/content/detail/{p['id']})"
                             for p in dp[:3]) + ".")
    pws = pw.get("pathways") or []
    if pws:
        L += ["", "### Pathways affected {#pathways}", "",
              f"{g} participates in **{len(pws)} Reactome pathway"
              + ("s" if len(pws) != 1 else "") + "** (⚕ = disease pathway):", "",
              table(["Pathway (Reactome)", "Evidence"],
                    [(("⚕ " if p["is_disease"] else "")
                      + f"[{p['name']}](https://reactome.org/content/detail/{p['id']})",
                      p["evidence"]) for p in pws])]
    mf, bp = pw.get("go_mf") or [], pw.get("go_bp") or []
    if mf or bp:
        tier = "experimentally supported" if pw.get("go_experimental") else "annotated"
        L += ["", f"### Molecular function & processes (GO — {tier}) {{#go}}", ""]
        if mf:
            L.append("**Molecular function:** " + ", ".join(g_["name"] for g_ in mf[:6]) + ".")
        if bp:
            L.append(("\n" if mf else "") + "**Biological process:** "
                     + ", ".join(g_["name"] for g_ in bp[:6]) + ".")
    return L


def _mavedb_zone(v):
    m = v.get("mavedb")
    if not m:
        return []
    return ["", "## Functional evidence (MaveDB) {#mavedb}", "",
            f"Measured in **{len(m)} multiplexed functional assay"
            + ("s" if len(m) != 1 else "") + "** (deep mutational scanning):", "",
            table(["Assay (MaveDB score set)", "Raw score", "License"],
                  [(f"[{r.get('title') or r['score_set']}](https://www.mavedb.org/score-sets/{r['score_set']}/)",
                    _num(r["score"]), r.get("license")) for r in m]),
            "*Raw per-assay scores — sign and scale differ between assays; interpret "
            "within each score set. Experimental functional evidence (an ACMG PS3/BS3 "
            "input), not a classification.*"]


def _pharmgkb_zone(v):
    p = v.get("pharmgkb")
    if not p or not (p.get("clinical") or p.get("drugs")):
        return []
    L = ["", "## Pharmacogenomics (PharmGKB) {#pgx}", ""]
    if p.get("clinical"):
        L += ["Clinical drug-response annotations:", "",
              table(["Drug(s)", "Evidence level", "Category", "Phenotype"],
                    [(c.get("chemicals"), c.get("level"), c.get("type"), c.get("phenotypes"))
                     for c in p["clinical"]])]
    elif p.get("drugs"):
        L.append("Drugs with reported response associations: " + ", ".join(p["drugs"]) + ".")
    L.append("*PharmGKB levels 1A/1B (highest) → 4. Discuss any medication "
             "decision with your prescriber — reference information, not advice.*")
    return L


# gnomAD v4 genetic-ancestry group codes → readable labels (for the frequency display).
ANCESTRY_NAMES = {
    "afr": "African / African-American", "amr": "Admixed American",
    "asj": "Ashkenazi Jewish", "eas": "East Asian", "fin": "Finnish",
    "nfe": "European (non-Finnish)", "mid": "Middle Eastern", "sas": "South Asian",
    "ami": "Amish", "oth": "Other", "remaining": "Remaining individuals",
}


# gnomAD excludes bottlenecked genetic-ancestry groups from grpmax: founder effects make
# their frequencies unrepresentative for filtering. Verified empirically over 31,737 cached
# variants — these four are NEVER reported as grpmax_ancestry, while mid IS (1,922 times),
# so mid is not excluded in v4. Consequence: a bottlenecked group can show a HIGHER raw
# frequency than the grpmax group, which is why the ancestry table (sorted by frequency)
# can show the grpmax row second. That is correct data, and it needs saying on the page.
GRPMAX_EXCLUDED = {"fin", "asj", "ami", "remaining"}


def anc_name(code):
    return ANCESTRY_NAMES.get((code or "").lower(), (code or "").upper())


def one_in(v):
    """Allele frequency as "1 in N" — the readable form. A grpmax of 8.56e-07 renders as
    "8.56e-05%", which no one can compare at a glance; "1 in 1,168,775" they can."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    if v <= 0:
        return None
    n = 1.0 / v
    return f"{round(n):,}" if n < 1e7 else f"{n:.1e}"


def _ucfirst(t):
    """Capitalise the first character only — str.capitalize() lowercases the rest."""
    return f"{t[:1].upper()}{t[1:]}" if t else t


def _fmt2(v):
    """Two decimals for a score that arrives as a raw source string ("0.4700")."""
    try:
        return f"{float(v):.2f}"
    except (TypeError, ValueError):
        return v


# ClinVar's `phenotype_list` is the union of every submitter's trait strings, and some
# of them are placeholders rather than phenotypes. Printing "not provided" or
# "AllHighlyPenetrant" beside real disease names reads as if they were traits; the
# conditions above are unaffected, because those come from the MONDO mapping.
_PHENO_PLACEHOLDER = {"not provided", "not specified", "none provided",
                      "allhighlypenetrant", "not applicable", "no classification",
                      "unknown", "none"}


def render_body(v, jsonld_tag=""):
    # The concordance readout is pickled with the record, so refresh it from the
    # record's own predictor fields (pure, no lookups) before rendering — otherwise a
    # correction to it would only reach a page after a full rebuild.
    from sugivariant.enrich import refresh_record
    refresh_record(v)
    L = ["## Summary", "", declarative(v), ""]
    # At a glance
    L.append("**At a glance:** "
             + " · ".join(filter(None, [
                 v.get("classification"),
                 f"review: {_review(v.get('review_status'))}",
                 (f"rsID {v['rsid']}" if v.get("rsid") else None),
                 (f"{v['submitter_count']} submitter"
                  + ("s" if v.get("submitter_count") != 1 else "")
                  if v.get("submitter_count") else None),
                 (f"{len(v['conditions'])} ClinVar condition"
                  + ("s" if len(v['conditions']) != 1 else "")
                  if v.get("conditions") else None),
                 (f"AlphaMissense {v['alphamissense']['class'].replace('_', ' ')}"
                  if v.get("alphamissense") and v["alphamissense"].get("class") else None),
                 (v["gnomad"]["band"] if v.get("gnomad") else None),
             ])))

    if jsonld_tag:
        L += ["", jsonld_tag]

    # A page built by the single-variant fallback carries none of the gene-level layers,
    # and said so nowhere: 67,186 pages served a thinner evidence set with no signal that
    # anything was missing. SpliceAI already discloses its own absence this way ("not
    # looked up on this page ... a gap in this page, not in the data"); this applies the
    # same standard to the other nine.
    if v.get("_partial"):
        L += ["", "> **Built without this gene's context.** ClinVar files this variant under an "
                  "overlapping gene, so its own gene's record set does not contain it and this "
                  "page is assembled from the variant alone. Gene constraint and dosage, protein "
                  "structure, pathways, panels and related-variant links were not looked up — "
                  "absent from this page, not from the data."]

    # Patient zone — high on the page (high human value + citable)
    L += _patient_zone(v)

    # Identity. util.table() drops a row only when EVERY cell is empty, so a key/value
    # row with a label and no value still rendered — "| Protein change (HGVS p.) |  |".
    # _kv drops those, matching the HTML, which omits such a row entirely.
    L += ["", "## Identity {#identity}", "",
          kv_table([
              ("Gene", links.maybe_link(v.get("gene_symbol"),
                                        links.gene_url(symbol=v.get("gene_symbol"), hgnc_id=v.get("hgnc_id")))),
              ("Protein change (HGVS p.)", v.get("hgvs_p")),
              ("Coding change (HGVS c.)", v.get("hgvs_c")),
              ("MANE Select transcript",
               (f"[{v['mane']['mrna']}](https://www.ncbi.nlm.nih.gov/nuccore/{v['mane']['mrna']})"
                + (f" (variant reported on {v['mane']['clinvar_transcript']})"
                   if v["mane"].get("clinvar_on_mane") is False else "")
                if v.get("mane") and v["mane"].get("mrna") else None)),
              ("dbSNP", (f"[{v['rsid']}](https://www.ncbi.nlm.nih.gov/snp/{v['rsid']}/)"
                         if v.get("rsid") else None)),
              ("Variant type", v.get("variant_type")),
              ("Location", (f"chr{v['chromosome']}:{v['start']}-{v['stop']} ({v['assembly']})"
                            if v.get("chromosome") else None)),
              ("ClinVar", f"[VCV{v['variation_id']}](https://www.ncbi.nlm.nih.gov/clinvar/variation/{v['variation_id']}/)"),
          ])]
    # Transcript-explicit view: the same rows the HTML renders, so a reader on a
    # different isoform sees their numbering and which transcript the page's
    # consequence belongs to. No per-transcript protein change: a c. string cannot
    # be translated without that transcript's CDS (docs/transcript-scope.md).
    tv = transcript_view(v)
    if tv and tv["rows"]:
        cols = ["Transcript", "Change"]
        if tv["has_protein"]:
            cols.append("Protein")
        if tv["has_consequence"]:
            cols.append("Consequence")
        cols.append("Role")
        L += ["", "### Transcripts", "",
              "| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
        for t in tv["rows"]:
            acc = t["accession"] + (f".{t['version']}" if t["version"] else "")
            if t["also"]:
                acc += f" (also {t['also']})"
            cells = [f"`{acc}`", f"`{t['change']}`"]
            if tv["has_protein"]:
                cells.append(f"`{t['protein']}`" if t["protein"] else "—")
            if tv["has_consequence"]:
                cells.append(t["consequence"] or "—")
            cells.append(" · ".join(t["roles"]))
            L.append("| " + " | ".join(cells) + " |")
        if tv["genomic"]:
            cells = ["genomic", " · ".join(
                f"`{g['accession']}:{g['change']}`" for g in tv["genomic"])]
            cells += ["—"] * (len(cols) - 3) + [""]
            L.append("| " + " | ".join(cells) + " |")
        if tv["note"]:
            L += ["", tv["note"]]

    # Computational & population evidence — the cross-source concordance readout.
    # Renders when there's a concordance verdict OR a molecular-consequence read
    # (non-missense LoF variants often have no coordinate → no verdict, but the
    # consequence/LoF-context is still the key computational signal for them).
    conc = v.get("concordance") or {}
    _gf = v.get("gnomad") or {}
    if (conc.get("verdict") or v.get("lof_context") or v.get("consequence")
            or _gf.get("frequency") or _gf.get("af") or _gf.get("absent")
            or v.get("cadd") or v.get("splice_region") or v.get("conservation")
            or v.get("rmc") or v.get("gnocchi") or v.get("pangolin") or v.get("repeat")
            # spliceai alone can be the whole readout: its snv_only/below-threshold
            # states are disclosures that must not depend on other evidence existing.
            or v.get("spliceai")):
        # CADD, splice-region placement and conservation each open this section on their
        # own. They are precisely the signals that reach variants with nothing else, so
        # gating them behind a concordance verdict hid them exactly where they mattered.
        # `absent` belongs in the gate: absence from gnomAD is PM2-supporting evidence and
        # the HTML states it, so omitting it here left the .md silent on a fact the page
        # reports (caught by tests/test_surface_parity.py, not by hand).
        L += ["", "## Computational & population evidence {#evidence}", ""]
        if conc.get("verdict"):
            L += [f"**Concordance:** {conc['verdict']}.", ""]
            # Records pickled before the frequency prose was removed from concordance
            # still carry it; drop it here so the .md does not state the frequency twice
            # (once in the old format, once in the population-frequency bullet below).
            L += [f"- {ln}" for ln in conc.get("lines", []) if "gnomAD" not in ln]
        # SaProt's three states, matching the HTML row. Without this the .md said NOTHING
        # about SaProt on 97,584 AlphaMissense-scored pages while the methods footer went
        # on calling it one of the agreement signals -- verbatim the defect 96317f5 fixed
        # for the HTML. And on 7,794 pages a WITHHELD score was flattened into "makes no
        # call", which is a different claim: one is a number we refuse to show because it
        # describes the wrong residue, the other is a tool declining to call.
        # A scored SaProt already appears in conc["lines"], so only the dark states here.
        _am = v.get("alphamissense") or {}
        if _am.get("class") and not v.get("saprot"):
            if v.get("saprot_misaligned"):
                L.append("- **SaProt:** withheld — SaProt scored this protein on a different "
                         "isoform than AlphaMissense numbered the variant on, and the two "
                         f"diverge from residue {v['saprot_misaligned']}, so a score under this "
                         "position number would describe a different residue.")
            else:
                L.append("- **SaProt:** not scored — SaProt is structure-aware and AlphaFold DB "
                         "has no model for this protein. That is a property of the dataset, not "
                         "of the variant, and is not evidence either way.")
        mm = v.get("am_isoform_mismatch")
        if mm:
            L.append(f"- ⚠ **Isoform check:** AlphaMissense is numbered on a different transcript "
                     f"(AM **{mm['am']}** vs ClinVar **{mm['clinvar']}**) — the AlphaMissense read here "
                     "may be for a different residue; verify against the ClinVar transcript.")
        lof = v.get("lof_context")
        if lof:
            con = ", ".join(filter(None, [
                f"LOEUF {lof['loeuf']}" if lof.get("loeuf") is not None else None,
                f"pLI {lof['pli']}" if lof.get("pli") is not None else None]))
            if lof.get("lof_disease_gene"):     # germline + (haploinsufficient or constrained)
                if lof.get("haploinsufficient"):
                    # cite constraint numbers ONLY when they also support (else they contradict
                    # the haploinsufficiency claim — e.g. ASXL1 pLI≈0)
                    basis = ("ClinGen curates **sufficient evidence for haploinsufficiency** in this gene"
                             + (f" (constraint {con})" if con and lof.get("constrained") else ""))
                else:
                    basis = f"the gene is **loss-of-function-intolerant** ({con})"
                tail = f" {basis}, supporting a loss-of-function disease mechanism."
            elif con:
                tail = f" Gene population constraint: {con}."
            else:
                tail = ""
            if lof.get("nmd_caveat"):
                tail += (" For a truncating variant the loss-of-function impact is position-dependent — "
                         "C-terminal / last-exon truncations may escape nonsense-mediated decay.")
            L.append(f"- Molecular consequence: **{lof['label']}** — a predicted loss-of-function "
                     f"variant.{tail} *Descriptive; not an applied PVS1 code.*")
            if lof.get("nmd"):
                _n = lof["nmd"]
                L.append(f"- Nonsense-mediated decay: the premature termination codon is "
                         f"**{_n['reason']}**"
                         + (" — predicted to **escape NMD**, so the truncated protein is likely "
                            "expressed. An input to PVS1, not an applied code."
                            if _n["escapes"] else
                            ", so the transcript is predicted to undergo NMD."))
        elif v.get("consequence"):
            # Parity with the HTML row, which says the same two things. "synonymous" must
            # not be read as "no effect": the claim is about the protein sequence, and a
            # synonymous change can still disrupt splicing, which the splice rows carry.
            if v["consequence"]["type"] == "synonymous":
                L.append("- Molecular consequence: **synonymous** — the codon changes but the "
                         "protein sequence does not. This describes the protein only: a "
                         "synonymous change can still affect splicing, which the splicing "
                         "evidence addresses on its own terms.")
            else:
                L.append(f"- Molecular consequence: **{v['consequence']['label']}** — the reading "
                         f"frame is preserved, so this is not a predicted loss-of-function variant.")
        pctl = v.get("am_percentile")
        if pctl and pctl["top_pct"] <= 10:      # only when it's a genuine standout
            L.append(f"- AlphaMissense ranks this among the **top {pctl['top_pct']}%** "
                     f"most-pathogenic-predicted substitutions in {v.get('gene_symbol')} "
                     f"(of {pctl['n']:,} modeled).")
        # SpliceAI with its explicit status — the page states "not assessed" / "scored
        # only under a different allele at this position", and the .md must say the same
        # rather than falling silent, which would read as "no splice signal".
        cd = v.get("cadd")
        if cd and cd.get("phred") is not None:
            L.append(f"- CADD: **PHRED {cd['phred']}**. No single ClinGen-calibrated threshold exists "
                     "and the expert panels that use CADD disagree — GUCY2D/AIPL1 require \u2265 20.0 for "
                     "an untranslated-region variant, ABCA4 \u2265 28.1 for a synonymous or indel variant, "
                     "the Pulmonary Hypertension panel imports Pejaver 2022's missense-calibrated numbers, "
                     "and the Antibody Deficiencies panel declines CADD entirely for PIK3CD. CADD v1.7 also "
                     "incorporates Zoonomia phyloP, so it partly re-expresses the conservation above. "
                     "*Descriptive; no threshold applied.*")
        sr = v.get("splice_region")
        if sr:
            L.append(f"- Splice region: **{sr['label']}**"
                     + (" — inside the zone ClinGen GN167 excludes from BP7, so this variant "
                        "must not be called benign merely for being synonymous or intronic."
                        if sr.get("bp7_excluded") else "."))
        # Regional constraint. Both are REGIONAL, not allele-specific, and the .md has to
        # say so as plainly as the page does — a bare o/e or Z next to allele-specific
        # scores would read as a property of this variant.
        rm = v.get("rmc")
        if rm and rm.get("oe") is not None:
            _span = (f" ({rm['start']:,}\u2013{rm['end']:,})"
                     if rm.get("start") and rm.get("end") else "")
            L.append(f"- Regional missense constraint: **o/e {rm['oe']:.2f}**"
                     + (" across the covering region of the MANE Select transcript"
                        if rm.get("on_mane") else " across the covering region")
                     + _span
                     + (f", spanning {rm['span']:,} bp" if rm.get("span") else "")
                     + (" \u2014 the region is depleted of missense variation."
                        if rm.get("constrained") else ".")
                     + (f" Chi-square p {rm['p']:.2g}." if rm.get("p") is not None else "")
                     + " Describes the region, not this allele; gnomAD v4.1.1's own "
                       "constrained determination. *Descriptive; no ACMG code applied.*")
        gn = v.get("gnocchi")
        if gn and gn.get("z") is None and gn.get("not_covered"):
            L.append(f"- Non-coding constraint (Gnocchi): **not assessed** \u2014 the gnomAD "
                     f"non-coding genomic-constraint release is computed on the autosomes only, so "
                     f"chr{gn['not_covered']} has no window. That is a property of the dataset, not of "
                     f"the variant: it is not evidence that the region is unconstrained.")
        elif gn and gn.get("z") is not None:
            _gw = (f" (1 kb window {gn['start']:,}\u2013{gn['end']:,})"
                   if gn.get("start") and gn.get("end") else "")
            L.append(f"- Non-coding constraint (Gnocchi): **Z {gn['z']:.2f}**"
                     + (f", o/e {gn['oe']:.2f}" if gn.get("oe") is not None else "")
                     + _gw
                     + ". A higher Z means the window carries less variation than expected. "
                       "Describes the 1 kb window, not this allele. No ClinGen expert panel "
                       "references Gnocchi and no ACMG-calibrated threshold exists for it. "
                       "*Descriptive; no cut-point applied.*")
        sa = v.get("spliceai") or {}
        sa_st = sa.get("status")
        _SA_RENDERED = ("scored", "other_allele", "below_threshold", "snv_only",
                        "not_loaded", "absent")
        if sa_st == "scored" and sa.get("ds_dl") is not None:
            # All four deltas, so the reader can see the mechanism rather than take a
            # single dominant label on trust — plus the distance to the affected site,
            # which is what decides whether a loss delta means anything, and the
            # raw/masked convention, without which this cannot be reconciled against
            # Ensembl VEP or the Broad lookup.
            _dp = sa.get("dominant_dp")
            _where = ""
            if _dp is not None:
                _where = (" at this position" if _dp == 0 else f", {abs(_dp)} bp away")
            L.append("- SpliceAI deltas (raw): acceptor loss **{:.2f}**, donor loss **{:.2f}**, "
                     "acceptor gain **{:.2f}**, donor gain **{:.2f}**.{}".format(
                         sa.get("ds_al") or 0, sa.get("ds_dl") or 0,
                         sa.get("ds_ag") or 0, sa.get("ds_dg") or 0,
                         f" Largest is {sa['dominant']}{_where}." if sa.get("dominant") else ""))
            if sa.get("masked_verdict"):
                L.append("- SpliceAI deltas (masked): acceptor loss **{:.2f}**, donor loss "
                         "**{:.2f}**, acceptor gain **{:.2f}**, donor gain **{:.2f}**.".format(
                             sa.get("ds_al_masked") or 0, sa.get("ds_dl_masked") or 0,
                             sa.get("ds_ag_masked") or 0, sa.get("ds_dg_masked") or 0))
            if sa.get("masked_verdict") == "no_effect":
                L.append("  Masked SpliceAI — what Ensembl VEP and the Broad lookup serve by "
                         "default — is below the reporting threshold here, so those tools show "
                         "**no splice signal** for this allele. Masking zeroes a loss scored "
                         "against a position that is not an annotated splice site, and a gain "
                         "that merely strengthens an existing one, so the raw score above is "
                         "describing a cryptic site rather than the site the variant sits on. "
                         "*No ACMG code is assigned either way.*")
            elif not sa.get("masked_verdict"):
                L.append("  These are **raw** scores. Masked SpliceAI — what Ensembl VEP and the "
                         "Broad lookup serve by default — can legitimately show 0 where this "
                         "shows a score; the masked figures are not available for this record.")
        elif sa_st == "other_allele":
            # The sibling of below_threshold, and the same two claims in the same order:
            # what the four numbers are and that the bound is deduced from an absence, then
            # why the absence counts as a result. The difference is that here the second
            # one is PROVEN rather than inferred -- a scored allele sits at the same base,
            # so nothing is taken on trust about the release's coverage -- and saying so is
            # the only honest way to keep the two rows' confidence distinguishable.
            L.append("- SpliceAI: **no splice effect predicted**. SpliceAI outputs four numbers "
                     "per variant, not one: acceptor loss, donor loss, acceptor gain, donor gain "
                     "(DS_AL / DS_DL / DS_AG / DS_DG). The release publishes its own filter rule, "
                     "which we read from the dataset rather than assume: an allele is reported "
                     "only if the largest of its four deltas reaches 0.2. This allele is not in "
                     "the release, so all four of its deltas are under 0.2. No figure is shown "
                     "because none was read: the bound is deduced from that absence. It is a "
                     "result, not a gap in our data, and here that is proven rather than "
                     f"inferred: a different substitution at this very position, {sa.get('ref')}>"
                     f"{sa.get('alt')}, IS in the release and scores \u0394{_fmt2(sa.get('score'))} "
                     f"{(sa.get('effect') or '').replace('_', ' ')}, so SpliceAI evaluated this "
                     "position and this allele was not among the ones that cleared the filter. "
                     "*ClinGen's SVI treats the largest of the four as evidence against a "
                     "splicing effect at or below 0.1, where it may support BP4, and as "
                     "uninformative between 0.1 and 0.2. We cannot tell which applies here, so "
                     "these SpliceAI data support neither BP4 nor PP3; that is a statement about "
                     "this evidence alone, not about the variant's other evidence.*")
        elif sa_st == "below_threshold":
            # Conclusion first, then the concepts, then the nuance. Earlier drafts opened
            # with "all four deltas below 0.2", which reads like a readout, and we never
            # read four values: we read their absence from the release and deduced the
            # bound. They also carried a bare "nearest scored position 1 bp away", a second
            # distance sitting directly under the splice region row's "acceptor -15",
            # measured from a different thing to a different thing with nothing saying so.
            #
            # Three points of precision here came out of review (2026-10-15), and each one
            # is a claim the page would otherwise overstate:
            #   * the filter is the RELEASE's own published rule, read from the dataset
            #     metadata at runtime, not a convention we picked. Saying so is what turns
            #     the inference from an assumption into a citation.
            #   * ClinGen SVI's 0.1 / 0.2 bands apply to the LARGEST of the four deltas,
            #     never to one delta taken alone.
            #   * the covered scope is the transcripts the release is built on (Ensembl
            #     MANE v1.4), not the whole gene body. The bracket test is unaffected, a
            #     transcript span being one interval too, but the wording was wrong.
            # On the page the two justifications are separate tooltips, one for the VALUE
            # claim and one for the COVERAGE claim; .md has no tooltips, so it states both
            # inline in the same order.
            _near = sa.get("nearest_dp")
            _n = sa.get("scored_positions")
            _where = (f" ({_n:,} scored positions" if _n else " (the covered span")
            if _near is not None:
                _where += f", the nearest {_near} base{'' if _near == 1 else 's'} away"
            L.append("- SpliceAI: **no splice effect predicted**. SpliceAI outputs four numbers "
                     "per variant, not one: acceptor loss, donor loss, acceptor gain, donor gain "
                     "(DS_AL / DS_DL / DS_AG / DS_DG). A loss score is an existing splice site "
                     "weakened or destroyed; a gain score is a new site created or an existing "
                     "one strengthened. The release publishes its own filter rule, which we read "
                     "from the dataset rather than assume: an allele is reported only if the "
                     "largest of its four deltas reaches 0.2. No allele at this position is in "
                     "the release, so all four are under 0.2 for every alternate allele here. No "
                     "figure is shown because none was read: the bound is deduced from that "
                     "absence. It is a result, not a gap in our data, because the release scores "
                     "every possible substitution across the transcripts it covers (Ensembl MANE "
                     "v1.4) before it filters, so what survives for a gene is one continuous "
                     "stretch. What is measured is that this position sits inside the stretch "
                     "covered for "
                     f"{v.get('gene_symbol') or 'this gene'}{_where}); what is taken from the "
                     "release's own description, rather than measured, is that coverage inside "
                     "that stretch is continuous. On that, SpliceAI did score it. "
                     "*ClinGen's SVI treats the largest of the four as evidence against a "
                     "splicing effect at or below 0.1, where it may support BP4, and as "
                     "uninformative between 0.1 and 0.2. We cannot tell which applies here, so "
                     "these SpliceAI data support neither BP4 nor PP3; that is a statement about "
                     "this evidence alone, not about the variant's other evidence.*")
        elif sa_st == "snv_only":
            L.append("- SpliceAI: **not assessed** — the release is built from a substitutions-only "
                     "source, so it holds no "
                     f"{(v.get('variant_type') or 'non-substitution').lower()} variants. That is a "
                     "property of the dataset, not of the variant, and is not evidence against a "
                     "splicing effect.")
        elif sa_st == "not_loaded":
            L.append("- SpliceAI: **not looked up on this page** — it was served without the gene's "
                     "SpliceAI index, so no lookup was made. This is a gap in this page, not in the "
                     "data, and says nothing about whether a splicing effect is predicted.")
        elif sa_st == "absent" or (sa_st and sa_st not in _SA_RENDERED):
            # The "or" is the same guard the template spells as {% else %}: records are
            # read from disk and the code is deployed separately, so a status this
            # renderer does not know yet must fall back to the honest gap wording rather
            # than drop the SpliceAI line entirely. A legacy record (a score and no
            # status at all) is deliberately NOT caught — it has a score, so calling it
            # "not assessed" would be the lie this whole chain exists to prevent.
            # Same correction as the template's tooltip: before the span test, "we did not
            # look" and "we looked and found nothing" were the same page, so stating the
            # ambiguity flatly was honest. Now a position inside the gene's scored span
            # renders as below_threshold, so reaching HERE means the test ran and did not
            # reach. Say that, or this page is indistinguishable from one never checked.
            L.append("- SpliceAI: **not assessed** — this absence is genuinely unknown. Where a "
                     "position sits between the lowest and the highest record the release holds "
                     "for its gene, an absent score is a result and we state it as one; this "
                     "position falls outside them, or the gene has no scored position at all, so "
                     "that test did not reach here. It may lie outside the scored MANE transcript "
                     "scope, or it may have been scored with all four deltas below \u03940.2 just "
                     "past the last surviving record. We cannot tell which, so this claims "
                     "neither; absence is not evidence against a splicing effect.")
        pg = v.get("pangolin") or {}
        if pg.get("status") == "scored" and pg.get("score") is not None:
            _sag = v.get("splice_agreement") or {}
            _t = _sag.get("text") or ""
            _ag = f" {_ucfirst(_t)}." if _t else ""
            L.append(f"- Pangolin: \u0394**{pg['score']:.2f}** ({pg.get('effect') or 'splice change'})"
                     + (f", gain {abs(pg['gain']):.2f} / loss {abs(pg['loss']):.2f}"
                        if (pg.get("gain") is not None and pg.get("loss") is not None) else "")
                     + f".{_ag} An independent predictor to SpliceAI \u2014 a different model trained on "
                       "different data. *Descriptive; ClinGen's SVI calibration covers SpliceAI, not "
                       "Pangolin, so no ACMG code is assigned.*")
        rp = v.get("repeat") or {}
        if rp and (rp.get("tandem") or rp.get("segdup")):
            _rb = []
            if rp.get("tandem") and (v.get("variant_type") or "").lower() != "single nucleotide variant":
                _rb.append(f"the alignment of this {(v.get('variant_type') or 'variant').lower()} is "
                           "ambiguous inside a repeating unit, so the same change can be written several "
                           "ways and a frequency lookup keyed on one representation can miss another")
            if rp.get("segdup"):
                _rb.append("short reads may not map uniquely here, so both the call and its population "
                           "frequency are less reliable")
            L.append(f"- Repeat context: **{', '.join(rp.get('classes') or []).lower()}**"
                     + (f" ({', '.join(rp['names'])})" if rp.get("names") else "")
                     + ("." if not _rb else ". " + _ucfirst("; ".join(_rb)) + ".")
                     + " *A qualifier on how reliably this variant can be called and counted \u2014 not a "
                       "pathogenicity signal.*")
        gf = v.get("gnomad")
        if gf and gf.get("unknown"):
            # No frequency for this variant. Say that, and say what it costs the reader:
            # neither the PM2 rarity signal nor BA1/BS1 can be read off a missing number.
            L.append(f"- Population frequency: **{gf.get('band')}** — rarity (ACMG PM2) and "
                     "BA1/BS1 cannot be assessed for this variant.")
        elif gf and not gf.get("absent"):
            gp = []
            if gf.get("popmax") is not None:
                gp.append(f"grpmax **{gf['popmax'] * 100:.3g}%**"
                          + (f" ({gf['ancestry']})" if gf.get("ancestry") else ""))
            elif gf.get("af") or gf.get("frequency"):
                # No coordinate -> the dbSNP inline GLOBAL frequency, not a grpmax.
                # Label it as such rather than dropping the only number we have.
                _af = gf.get("af") or gf.get("frequency")
                try:
                    gp.append(f"global (via dbSNP) **{float(_af) * 100:.3g}%**")
                except (TypeError, ValueError):
                    pass
            _faf95 = gf.get("faf95") if gf.get("faf95") is not None else gf.get("faf")
            if _faf95 is not None:
                gp.append(f"FAF95 {_faf95 * 100:.3g}%")
            if gf.get("faf99") is not None:
                gp.append(f"FAF99 {gf['faf99'] * 100:.3g}%")
            if gf.get("ac_grpmax") and gf.get("an_grpmax"):
                gp.append(f"{int(gf['ac_grpmax']):,}/{int(gf['an_grpmax']):,} in the highest group")
            if gf.get("ac") is not None and gf.get("an"):
                gp.append(f"{gf['ac']:,}/{gf['an']:,} alleles overall")
            if gp:
                L.append(f"- Population frequency (gnomAD v4.1): " + " · ".join(gp)
                         + (f" — {gf['band']}" if gf.get("band") else "") + ".")
                # Ancestry breakdown — the HTML renders this as a table and the .md twin
                # had no equivalent, so the machine surface was strictly poorer than the
                # page. A variant frequent in one group can be near-absent in others.
                pops = sorted(((k, float(x)) for k, x in (gf.get("populations") or {}).items() if x),
                              key=lambda kv: -kv[1])
                if len(pops) > 1:
                    def _lbl(c):
                        if c == gf.get("ancestry"):
                            return anc_name(c) + " (grpmax)"
                        if c in GRPMAX_EXCLUDED:
                            return anc_name(c) + " (not grpmax-eligible)"
                        return anc_name(c)
                    L += ["", table(["Ancestry group", "Allele frequency", "1 in"],
                                    [(_lbl(c), f"{val * 100:.3g}%", one_in(val) or "—")
                                     for c, val in pops])]
                    if pops[0][0] != gf.get("ancestry") and pops[0][0] in GRPMAX_EXCLUDED:
                        L += ["", f"{anc_name(pops[0][0])} shows a higher raw frequency than the grpmax "
                                  "group. gnomAD excludes bottlenecked groups — Finnish, Ashkenazi Jewish, "
                                  "Amish and \"Remaining individuals\" — from grpmax, because founder effects "
                                  "make their frequencies unrepresentative for filtering. The table is sorted "
                                  "by frequency, so an excluded group can sit above the grpmax row."]
        elif gf and gf.get("absent"):
            L.append("- Population frequency: **absent from gnomAD v4.1** — a rarity signal "
                     "(ACMG PM2-supporting), not evidence of pathogenicity on its own.")
        L.append("\n*Computational predictors are not independent (ClinGen Variant "
                 "Classification guidance): AlphaMissense (Cheng et al. 2023) carries the ACMG "
                 "weight for missense and conservation (phyloP/GERP/phastCons) for non-missense; "
                 "REVEL (Pejaver-2022 calibrated strength bands) and SaProt (Su et al. 2023, "
                 "structure-aware, ClinVar-independent protein language model, raw LLR) are shown "
                 "as orthogonal agreement signals, not additive. For frequency, the gnomAD v4.1 "
                 "grpmax filtering allele frequency (FAF95) is ClinGen's designated BA1/BS1 input "
                 "(gnomAD v4 guidance v3.0, June 2025); BA1/BS1 thresholds are disease-specific, "
                 "not a blanket 5%. Predictions, not a clinical determination.*")

    # Gene ACMG context + protein/structural context + mechanism/pathways
    L += _gene_context_zone(v)
    L += _protein_zone(v)
    L += _mechanism_zone(v)

    # Clinical significance + consensus + per-submitter table
    cons = v.get("consensus")
    L += ["", "## Clinical significance {#significance}", "",
          f"**{v.get('classification')}** — review status {_review(v.get('review_status'))} "
          f"*({v.get('review_status')})*"
          + (f", last evaluated {v['last_evaluated']}." if v.get("last_evaluated") else ".")]
    if cons:
        L.append(f"\n**Submitter consensus:** {cons['verdict']}.")
    tl = v.get("timeline")
    if tl and tl["n"] > 1:
        span = f"{tl['first']}" if tl["first"] == tl["last"] else f"{tl['first']}–{tl['last']}"
        L.append(f"\n**Submission history:** {tl['n']} submissions ({span}); "
                 + ("classifications have been stable." if tl["stable"]
                    else "classifications have differed over time."))
    vcep = v.get("vcep") or []
    if vcep:
        c = vcep[0]
        L.append(f"\n**ClinGen expert panel:** {c.get('assertion')} — {c.get('panel')} "
                 f"({c.get('disease')}). *Expert-panel curated (ACMG); the highest "
                 "ClinVar review tier.*")
        cr = c.get("criteria")
        if cr:
            if cr.get("codes_met"):
                L.append("**Applied ACMG criteria (met):** "
                         + ", ".join(f"`{x}`" for x in cr["codes_met"]) + ".")
            if cr.get("codes_not_met"):
                L.append("*Considered but not met:* "
                         + ", ".join(f"`{x}`" for x in cr["codes_not_met"]) + ".")
            if cr.get("moi"):
                L.append(f"Inheritance: {cr['moi']}.")
            if cr.get("summary"):
                L.append(f"\n> **Curation rationale (ClinGen, verbatim):** {cr['summary']}")
            prov = [x for x in (cr.get("guideline"),
                                f"approved {cr['approval_date']}" if cr.get("approval_date") else None,
                                f"[ClinGen Evidence Repository]({cr['erepo']})" if cr.get("erepo") else None) if x]
            if prov:
                L.append("*Source: " + " · ".join(prov) + ".*")
            L.append("*These are ClinGen's applied codes, reported verbatim — Sugi Variant does "
                     "not re-tally or combine them into its own classification.*")
    subs = v.get("submissions") or []
    if subs:
        def _pmids(ids):
            ids = [str(p) for p in (ids or []) if p]
            if not ids:
                return None
            shown = ", ".join(f"[{p}](https://pubmed.ncbi.nlm.nih.gov/{p}/)"
                              for p in ids[:3])
            return shown + (f" +{len(ids) - 3}" if len(ids) > 3 else "")

        L += ["", "### Submitter classifications {#submitters}", "",
              "*Each submission as ClinVar files it: what the laboratory concluded, the "
              "sample origin and affected status it reported, and the citations it "
              "attached.*", "",
              table(["Submitter", "Classification", "Origin", "Affected", "Review",
                     "Method", "Date", "Citations"],
                    [(s.get("submitter"), s.get("classification"),
                      s.get("origin"), s.get("affected"),
                      s.get("review_status"), s.get("method"), s.get("date"),
                      _pmids(s.get("pmids")))
                     for s in subs])]

    # Conditions
    conds = v.get("conditions") or []
    rcv = rcv_view(v)
    if conds or rcv:
        L += ["", "## Conditions on the ClinVar record {#conditions}", "",
              "*ClinVar files this variant under these conditions. Each submission is "
              "classified against the condition its laboratory reported; a condition "
              "appearing here is not a statement that this change causes it.*", ""]
        if rcv:
            # The split is the useful fact: a "conflicting" aggregate can be benign-vs-
            # uncertain across different conditions, which the one-condition summary
            # cannot express. Rows are ClinVar's, verbatim; nothing is re-tallied.
            tbl = table(["Condition", "Classification", "Submissions", "Review", "RCV"],
                        [(links.maybe_link(r["condition"], r["url"]),
                          r["classification"],
                          (str(r["count"]) if r.get("count") is not None else None),
                          r["review_status"],
                          r["accession"]) for r in rcv])
            if tbl:
                L += [tbl, "",
                      "*One row per ClinVar RCV. ClinVar only splits a record this way "
                      "when the variant carries more than one; a single-RCV variant's "
                      "row would just restate the aggregate above.*"]
        else:
            L += [", ".join(links.maybe_link(c.get("name") or c.get("mondo_id"),
                                             links.disease_url(mondo_id=c.get("mondo_id"),
                                                               name=c.get("name")))
                            for c in conds) + "."]
        # ICD-10-CM coding for the condition(s), from MONDO. Only mapped conditions
        # are listed; MONDO links a minority of diseases, so a condition absent here
        # has no mapping rather than no code existing anywhere.
        codes = [f"**{x['code']}** {x['description'] or ''}".strip()
                 + (" (billable)" if x["billable"] else "") for x in icd_view(v)]
        if codes:
            L += ["", "**ICD-10-CM:** " + " · ".join(codes) + ".",
                  "*Coded from MONDO; only conditions it maps to an ICD-10-CM code are "
                  "listed.*"]
    extra = [p for p in (v.get("phenotype_list") or [])
             if p and p.strip().lower() not in _PHENO_PLACEHOLDER]
    if extra:
        L.append("\n**Reported phenotype names (ClinVar):** " + ", ".join(extra[:10]) + ".")

    # Same-residue hotspot context (deterministic, from the gene's own P/LP set)
    hs = v.get("hotspot")
    if hs and hs.get("others"):
        others = hs["others"]
        L += ["", "## Same-residue context {#hotspot}", "",
              f"Residue **{hs['position']}** carries **{len(others)} other pathogenic "
              f"ClinVar variant" + ("s" if len(others) != 1 else "")
              + "** — a recurrently-mutated position: "
              + ", ".join(f"[{o['label']}](/variant/{o['slug']})" for o in others[:12])
              + ". *Positional co-occurrence of independent ClinVar records, not "
              "functional proof.*"]

    # Functional (MaveDB) + cancer-therapy (CIViC) + PGx (PharmGKB) — conditional
    L += _mavedb_zone(v)
    L += _civic_zone(v)
    L += _pharmgkb_zone(v)

    # Similar variants (internal mesh)
    sim = v.get("similar") or []
    if sim:
        L += ["", "## Similar variants {#similar}", "",
              "Related " + v.get("gene_symbol", "") + " variant pages (same residue, "
              "condition, or type): "
              + ", ".join(f"[{s['label']}](/variant/{s['slug']})" for s in sim) + "."]

    L += ["", "### Data sources & attribution {#sources}", "", attribution_md(), "",
          f"*Primary record: NCBI ClinVar (variation {v['variation_id']}). Classifications "
          "reflect these databases as of the page's build date and may change. Free "
          "reference use — not medical advice; consult the primary submitters and a clinician.*"]
    return "\n".join(L)


def render_gene_md(ctx, url="", release_line="", atlas_md=""):
    """Markdown twin of a gene hub: the same facts, one page, capped and honest.

    A resolver hit of kind "gene" had nothing to fetch, so a generic client reported a
    fetch error for a valid answer. This gives that identifier a page like every other.
    Every list is capped and SAYS how many it omitted; the counts above it are exact.
    """
    g = ctx.get("gene") or ""
    total = ctx.get("total") or 0
    L = [f"# {g} — {total:,} ClinVar germline variants", ""]
    if release_line:
        L += [release_line, ""]
    if url:
        L += [url, ""]

    # ---- Counts: the unit, before the number. A count without its basis is the
    # easiest thing for an agent to quote wrongly.
    counts = ctx.get("counts") or {}
    if counts:
        L += ["## Counts {#counts}", "", "| Field | Value |", "| --- | --- |",
              f"| Count basis | {counts.get('count_basis')} |",
              f"| ClinVar build | {counts.get('clinvar_build') or 'not recorded'} |",
              f"| Release | {counts.get('release') or (release_line or '').strip('_')} |",
              f"| Total variants | {counts.get('total', total):,} |"]
        for cls, n in (counts.get("by_class") or {}).items():
            L.append(f"| {cls} | {n:,} |")
        if counts.get("unclassified"):
            L.append(f"| Unclassified | {counts['unclassified']:,} |")
        L.append(f"| Classes sum to total | {'yes' if counts.get('counts_are_disjoint') else 'no'} |")
        sv = counts.get("structural_variants") or {}
        L.append(f"| Structural variants (separate corpus, not in total) | {sv.get('total', 0):,} |")
        L.append("")
        L += ["**Not counted here:**", ""]
        L += [f"- {x}" for x in counts.get("excluded") or []]
        L.append("")

    # ---- Summary: exact counts, the part a question like "how many" needs.
    L += ["## Summary", "", "| Field | Value |", "| --- | --- |",
          f"| Gene | {g} |",
          f"| Variants in this corpus | {total:,} |",
          f"| Flagged for review (evidence disagreement) | {ctx.get('flagged') or 0:,} |",
          f"| Overlapping structural variants | {ctx.get('sv_total') or 0:,} |", ""]
    cls_counts = [(grp["cls"], grp["total"]) for grp in ctx.get("groups") or []]
    if cls_counts:
        L += ["By ClinVar classification:", "", "| Classification | Variants |", "| --- | --- |"]
        L += [f"| {c} | {n:,} |" for c, n in cls_counts]
        L.append("")

    # ---- Variants: capped per classification, with the omitted count stated. The .md
    # cap is deliberately smaller than the HTML hub's: a full hub is ~316 KB for BRCA1,
    # which is fine to browse and wrong to hand an agent in a batch. Counts stay exact.
    cap = min(ctx.get("cap") or 200, 50)
    groups = ctx.get("groups") or []
    if groups:
        L += ["## Variants {#variants}", "",
              f"Showing at most {cap} per classification, pathogenic first. "
              "The count beside each heading is the exact number in the corpus.", "",
              "*The Condition column is what ClinVar files each variant under; it is "
              "not a statement that the variant causes that condition.*", ""]
        for grp in groups:
            shown = (grp.get("shown") or [])[:cap]
            L += [f"### {grp['cls']} — {grp['total']:,}"
                  + (f" (showing {len(shown):,} of {grp['total']:,})"
                     if grp["total"] > len(shown) else ""), ""]
            L += ["| Variant | Review | Condition |", "| --- | --- | --- |"]
            for r in shown:
                name = f"{g} {r.get('hgvs_p') or r.get('hgvs_c') or ''}".strip()
                stars = r.get("stars")
                review = f"{'★' * stars}" if stars else "—"
                cond = (r.get("primary_condition") or "—").replace("|", "/")
                L.append(f"| [{name}](https://sugi.bio/variant/{r['slug']}) | {review} | {cond} |")
            L.append("")

    # ---- Disagreements: the QC view, capped by category.
    dgroups = ctx.get("dgroups") or {}
    dcounts = ctx.get("dcounts") or {}
    cats = ctx.get("cats") or []
    meta = ctx.get("meta") or {}
    if any(dcounts.get(c) for c in cats):
        L += ["## Evidence disagreements {#disagreements}", "",
              "Where the independent signals do not line up. A review flag, never a "
              "reclassification: ClinVar's call is unchanged.", ""]
        for cat in cats:
            n = dcounts.get(cat) or 0
            if not n:
                continue
            label = (meta.get(cat) or {}).get("label") or cat
            L += [f"### {label} — {n:,}", ""]
            for r in (dgroups.get(cat) or [])[:20]:
                name = f"{g} {r.get('hgvs_p') or r.get('hgvs_c') or ''}".strip()
                L.append(f"- [{name}](https://sugi.bio/variant/{r['slug']}) — "
                         f"{r.get('classification') or 'unclassified'}")
            shown_n = len((dgroups.get(cat) or [])[:20])
            if n > shown_n:
                L += ["", f"_Showing {shown_n:,} of {n:,}._"]
            L.append("")

    # ---- Structural variants.
    sv_total = ctx.get("sv_total") or 0
    if sv_total:
        sv_rows = (ctx.get("sv_rows") or [])[:25]
        L += ["## Structural variants {#sv}", "",
              f"{sv_total:,} clinical structural variants overlap this gene"
              + (f"; showing the {len(sv_rows):,} most clinically significant."
                 if sv_total > len(sv_rows) else "."), ""]
        L += ["| SV | Type | Significance |", "| --- | --- | --- |"]
        for r in sv_rows:
            L.append(f"| [{r['nssv']}](https://sugi.bio/variant/sv/{r['nssv']}) | "
                     f"{r.get('svtype') or '—'} | {r.get('significance') or '—'} |")
        L.append("")

    if atlas_md:
        # Phase 3: the Atlas gene context, appended rather than merged. Its headings are
        # already demoted one level by compose.demote_markdown(), and its own provenance
        # lines stay, because they name which Atlas build the prose came from.
        L += ["## Gene context {#gene-context}", "",
              "Gene function, structure, pathways, constraint, disease and drug links, "
              "built by Sugi Atlas from primary databases. This is context for the "
              "variants above; it is not a re-derivation of them, and it carries no "
              "classification. The block below names the Atlas build it came from.", "",
              atlas_md, ""]

    L += ["## Sources {#sources}", "",
          "Every fact on the variant pages traces to one source, carried with its "
          "dataset build date. See https://sugi.bio/variant/about for the list.", ""]
    return "\n".join(L)
