"""Variant collector — a ClinVar variation id → structured page record.

Anchor dataset = ClinVar (enumerated gene-first via >>hgnc>>clinvar; see the gene
§6 collector). Per-variant `entry(vid, "clinvar")` gives HGVS/rsID/coords/
classification + the per-submitter table + phenotype MONDO ids; cross-links add
the linked conditions and (when the gene has a ClinGen VCEP) the expert-panel
ACMG assertion. Positional in-silico predictions (AlphaMissense/SpliceAI) are
optional annotations, joined by substitution/position — never page generators.
"""
import re
import sys
from sugibiobtree import entry, map_all
from sugivariant.slug import parse_hgvs, variant_slugs, name_gene
from sugivariant import enrich as EN

_AM_SHORT_POS = re.compile(r"^[A-Z](\d+)[A-Z]$")

# Classifications we build pages for. Phase 2 (2026-07) widens the gate toward the
# HARD interpretation cases where an integrated substrate is differentiated: VUS is
# added here (the clinical bottleneck); benign follows for full completeness. §8 holds —
# we describe the evidence, we never reclassify a VUS. See VARIANT_PAGES_SPEC.md §3 and
# docs/internal/coverage-expansion-roadmap.md.
BUILD_CLASSES = {
    "pathogenic", "likely pathogenic", "pathogenic/likely pathogenic",
    "conflicting classifications of pathogenicity",
    "uncertain significance",
    "benign", "likely benign", "benign/likely benign",
}


def _attrs(e):
    a = e.get("Attributes") or {}
    return a.get("Clinvar") or a.get("ClinVar") or {}


def should_build(classification):
    return (classification or "").strip().lower() in BUILD_CLASSES


def _order_conditions(conditions, vcep, primary_id=None, primary_name=None):
    """Lead with the DEFINING condition — conditions[0] drives the Summary headline, the
    mechanism narrative, the patient digest routing and the condition links, so the order
    here propagates everywhere (benchmark 2026-07: CFTR alleles headlined 'hereditary chronic
    pancreatitis' over cystic fibrosis; TP53 Li-Fraumeni hotspots headlined 'gastric cancer').

    Priority: (1) ClinVar's AGGREGATE germline condition (biobtree `germline_condition` — the
    trait the classification is asserted for, e.g. CFTR→'Cystic fibrosis', DMD→'Duchenne');
    (2) the ClinGen VCEP disease; (3) stable order otherwise."""
    # (1) ClinVar's own aggregate germline trait — the authoritative primary.
    pid, pname = (primary_id or "").strip(), (primary_name or "").strip().lower()
    if pid or pname:
        idx = next((i for i, c in enumerate(conditions)
                    if (pid and (c.get("mondo_id") or "") == pid)
                    or (pname and (c.get("name") or "").strip().lower() == pname)), None)
        if idx is not None:
            return [conditions[idx]] + conditions[:idx] + conditions[idx + 1:]
        if pname:                       # trait not in the mondo edge → prepend it (still primary)
            return [{"mondo_id": primary_id, "name": primary_name}] + conditions
    # (2) ClinGen VCEP disease.
    vcep_diseases = {(c.get("disease") or "").strip().lower()
                     for c in (vcep or []) if c.get("disease")}
    if not vcep_diseases or len(conditions) < 2:
        return conditions
    return sorted(conditions,
                  key=lambda c: (c.get("name") or "").strip().lower() not in vcep_diseases)


_NAME_TX = re.compile(r"^\s*((?:NM|NR|XM|XR|NC|NG|LRG)_[0-9]+(?:t[0-9]+)?)(?:\.\d+)?\s*\(")


def reported_transcript(name):
    """The transcript ClinVar put in the variant's own name (`NM_001754.5(GENE):c.…`).

    This is the transcript the page's single p. change belongs to, so it anchors the
    transcript table even when it is neither MANE Select nor MANE Plus Clinical."""
    m = _NAME_TX.match(name or "")
    return m.group(1) if m else None


def anchored_transcripts(rows, reported):
    """Keep only the clinically anchored transcripts from a variant's full list.

    A variant can be annotated on 300+ transcripts (BRCA1: 371), and storing them all
    would bloat every record for rows nobody reads. The three anchors are the ones a
    reader can act on: MANE Select, MANE Plus Clinical, and the transcript ClinVar
    itself reported on. `transcript_count` on the record keeps the full number so the
    page can say how many were omitted rather than implying three exist.
    """
    base = (reported or "").split(".")[0]
    out, seen = [], set()
    for x in rows or []:
        tx = (x.get("transcript") or "").strip()
        if not tx:
            continue
        txb = tx.split(".")[0]
        if txb in seen:
            continue
        if not (x.get("mane_select") or x.get("mane_plus_clinical")
                or (base and txb == base)):
            continue
        seen.add(txb)
        out.append({
            "transcript": tx,
            "hgvs_c": x.get("hgvs_c"),
            "hgvs_p": x.get("hgvs_p"),
            "consequence": x.get("consequence"),
            "so_id": x.get("so_id"),
            "mane_select": bool(x.get("mane_select")),
            "mane_plus_clinical": bool(x.get("mane_plus_clinical")),
        })
    return out


def collect(variation_id):
    """Full page record for a ClinVar variation id, or None if it's not a
    buildable classification / can't resolve a slug."""
    v = _attrs(entry(variation_id, "clinvar"))
    if not v:
        return None
    cls = v.get("germline_classification")
    if not should_build(cls):
        return None

    # Prefer the transcript gene from the HGVS name (authoritative) over ClinVar's
    # primary gene_symbol, which for a genomic overlap can mis-file a host gene's
    # variant under an antisense/lncRNA gene (e.g. a TTN variant under TTN-AS1).
    gene = name_gene(v.get("name")) or v.get("gene_symbol")
    c_form, p_form = parse_hgvs(v.get("name"))
    canonical, slugs = variant_slugs(gene, c_form, p_form)
    if not canonical:
        return None   # no parseable HGVS → can't make a deterministic URL

    # Linked conditions (MONDO → disease pages). phenotype_ids mixes OMIM/MedGen/
    # MONDO; the >>clinvar>>mondo edge gives the clean linkable set + names.
    conditions = [{"mondo_id": m.get("id"), "name": m.get("name")}
                  for m in map_all(variation_id, ">>clinvar>>mondo") if m.get("id")]

    # ClinGen VCEP expert-panel ACMG assertion (authority tier above raw ClinVar);
    # only a few hundred genes have a VCEP → usually empty.
    vcep = [{"id": c.get("id"), "assertion": c.get("assertion") or c.get("classification"),
             "panel": c.get("vcep") or c.get("panel"), "disease": c.get("disease")}
            for c in map_all(variation_id, ">>clinvar>>clingen_variant") if c.get("id")]
    # Attach the full applied-ACMG-code record (authority tier) per VCEP assertion —
    # one entry() call, and only for the ~3% of variants that HAVE a VCEP.
    for c in vcep:
        c["criteria"] = EN.clingen_criteria(c["id"])

    conditions = _order_conditions(conditions, vcep,
                                    primary_id=v.get("germline_condition_id"),
                                    primary_name=v.get("germline_condition"))

    subs = v.get("submissions") or []
    # Distinct submitters, not raw submission rows — a lab with multiple SCVs counts
    # once (benchmark 2026-07: '57 submissions' was shown as '57 clinical labs').
    n_submitters = len({s.get("submitter_name") for s in subs if s.get("submitter_name")})
    return {
        "variation_id": variation_id,
        "gene_symbol": gene,
        "hgnc_id": v.get("hgnc_id"),
        "name": v.get("name"),
        "hgvs_c": c_form,
        "hgvs_p": p_form,
        "hgvs_expressions": v.get("hgvs_expressions") or [],
        # Anchored only: MANE Select / MANE Plus Clinical / ClinVar-reported. The
        # count keeps the full number so the page can state how many were omitted.
        "hgvs_transcripts": anchored_transcripts(v.get("hgvs_transcripts") or [],
                                                 reported_transcript(v.get("name"))),
        "transcript_count": len(v.get("hgvs_transcripts") or []),
        "rsid": v.get("dbsnp_id"),
        "chromosome": v.get("chromosome"),
        "start": v.get("start"),
        "stop": v.get("stop"),
        # ClinVar's VCF triplet (added upstream Oct 2026). position_vcf is NOT start:
        # on an indel the VCF form carries the anchor base. These three are what give
        # deletions/dups/delins a chr:pos:ref:alt key at all — see variant_coordinate.
        "position_vcf": v.get("position_vcf"),
        "ref_allele": v.get("reference_allele"),
        "alt_allele": v.get("alternate_allele"),
        "assembly": v.get("assembly"),
        "variant_type": v.get("type"),
        "classification": cls,
        "review_status": v.get("review_status"),
        "last_evaluated": v.get("last_evaluated"),
        "submissions": [{"submitter": s.get("submitter_name"),
                         "classification": s.get("classification"),
                         "review_status": s.get("review_status"),
                         "method": s.get("method_type"),
                         "date": s.get("date_last_evaluated"),
                         # §8: what the submitter reported about the sample and the
                         # individual, as filed — never inferred from the condition.
                         "origin": s.get("origin"),
                         "affected": s.get("affected_status"),
                         "pmids": s.get("pmids")} for s in subs],
        "submitter_count": n_submitters or len(subs),
        "conditions": conditions,
        # Legacy / non-HGVS names ClinVar keeps for the same variant ("300T>G",
        # "EX3-4DEL"). They are what old papers and AI assistants cite, so they
        # become gene-qualified resolution aliases (see index.variant_keys).
        "other_names": [str(n).strip() for n in (v.get("other_names") or []) if str(n).strip()],
        # Per-RCV split: ClinVar classifies each condition separately, and biotree
        # emits `rcv` only for multi-RCV variants (a single-RCV record IS the
        # aggregate). Absent here means "not recorded / single RCV", never "no
        # conditions" — `conditions` above is the mapping for every record.
        "rcv": [{"accession": r.get("rcv_accession"),
                 "version": r.get("rcv_version"),
                 "condition": r.get("condition_name"),
                 "condition_db": r.get("condition_db"),
                 "condition_id": r.get("condition_id"),
                 "classification": r.get("classification"),
                 "review_status": r.get("review_status"),
                 "count": r.get("submission_count"),
                 "date": r.get("date_last_evaluated")}
                for r in (v.get("rcv") or [])
                if r.get("condition_name") or r.get("rcv_accession")],
        "vcep": vcep,
        "phenotype_list": v.get("phenotype_list") or [],
        "canonical_slug": canonical,
        "slugs": slugs,
    }


def _is_pathogenic(cls):
    c = (cls or "").lower()
    return "pathogenic" in c and "conflict" not in c


def build_position_index(recs):
    """{protein_position: [{hgvs_p, label, slug, classification}]} over the gene's
    PATHOGENIC variants — powers the same-residue hotspot context."""
    idx = {}
    for r in recs:
        pos = EN.protein_position(r.get("hgvs_p"))
        if pos is None or not _is_pathogenic(r.get("classification")):
            continue
        idx.setdefault(pos, []).append({"hgvs_p": r.get("hgvs_p"),
                                        "label": f"{r['gene_symbol']} {r['hgvs_p']}",
                                        "slug": r["canonical_slug"],
                                        "classification": r["classification"]})
    return idx


def attach_enrichment(rec, ctx=None):
    """Add the deterministic enrichment layers to a collected record, in place:
    AlphaMissense (from the per-gene `am` cache), gnomAD frequency, cross-source
    concordance, submitter consensus, same-residue hotspot. ctx carries the
    per-gene caches so this stays cheap across a gene's variants."""
    ctx = ctx or {}
    coord = EN.variant_coordinate(rec)
    rec["coordinate"] = coord
    # All three are coordinate-keyed (entry-by-coordinate, not map — audit Tier 1/2)
    am = EN.alphamissense_for(coord)              # by genomic key → fixes isoform-mismatch misses
    gnomad = EN.gnomad_frequency(rec)             # by coordinate via entry() → fixes false-Absent
    # Conservation is ref/alt-AGNOSTIC — it only needs chr:pos. Deriving it from the
    # SNV-only `coord` meant every indel/dup/delins silently got none, even though the
    # record carries chromosome+start and the upstream position resolves fine. ~15% of
    # non-missense variants have no SNV coordinate, so this was the difference between
    # 86% and ~99% coverage on the class that has the least evidence to begin with.
    conservation = EN.conservation_for(coord or EN.position_key(rec))
    revel = EN.revel_for(coord)                   # ensemble missense predictor (agreement signal)
    # SaProt — protein-LM predictor, keyed by the uniprot:protein_variant AM gives us
    saprot = EN.saprot_for(am.get("uniprot"), am.get("short")) if am else None
    rec["alphamissense"] = am
    rec["am_isoform_mismatch"] = EN.am_isoform_mismatch(am, rec.get("hgvs_p"))
    rec["gnomad"] = gnomad
    rec["conservation"] = conservation
    # Deterministic splice-region placement from HGVS. Needs no predictor and no
    # transcript model, so it covers the variants SpliceAI never scores (~98% of
    # non-coding) and the indels that have no usable coordinate at all.
    rec["splice_region"] = EN.splice_region(rec.get("hgvs_c"))
    rec["revel"] = revel
    rec["cadd"] = EN.cadd_for(coord)              # non-missense coverage; descriptive, no band
    # MANE Select transcript — the clinical-reporting reference transcript. Gene-level,
    # so cache once per gene in ctx (works on the empty-ctx fast path too, just one call).
    # Resolved HERE, ahead of regional missense constraint, which needs its ENST to pick
    # the right transcript's region; on the fast path ctx starts empty.
    # Keyed on the variant's OWN gene symbol, not on ClinVar's hgnc_id. ClinVar files an
    # overlapping gene's variant under the HOST gene's id, so keying on hgnc_id returned
    # the host's MANE Select and then labelled the variant's REAL one as the deviation:
    # a pathogenic ATM frameshift read "MANE Select NM_152587 · reported on NM_000051",
    # where NM_152587 is C11orf65's MANE and NM_000051 IS ATM's. 59,805 pages stated it
    # backwards, 3,669 of them P/LP. gene_rmc was fixed for exactly this reason and takes
    # either form, since biobtree resolves a symbol through >>hgnc.
    # Cached per gene rather than per file: one record file holds the host gene's
    # variants AND the overlapping genes', so a single file-level value is wrong for all
    # but the first gene in it.
    _g = rec.get("gene_symbol") or rec.get("hgnc_id")
    _mane_cache = ctx.setdefault("mane_cache", {})
    if _g not in _mane_cache:
        # No fallback to hgnc_id when the symbol does not resolve: showing nothing beats
        # showing another gene's reference transcript.
        _mane_cache[_g] = EN.mane_select(_g)
    ctx["mane"] = _mane_cache[_g]
    # Regional constraint — interval-indexed, so reached by map chain, not by coordinate
    # (entry(chr:pos) raises for both datasets). Each is gated to the variant class it
    # was built for: regional MISSENSE constraint only for missense, and Gnocchi's
    # NON-CODING windows only where no amino acid changes. Showing either outside its
    # class would attach a figure that does not describe the variant.
    pos = coord or EN.position_key(rec)
    rec["gnocchi"] = (EN.gnocchi_for(pos, ctx.setdefault("gnocchi_cache", {}))
                      if EN.is_noncoding(rec) else None)
    # Regional missense constraint is now fetched once per GENE (one map chain plus one
    # entry() per region) and assigned locally, instead of a positional interval lookup
    # per variant. Keyed on the variant's OWN hgnc rather than the file's gene, because
    # an overlapping gene's variants share a record file and their constraint belongs to
    # their own transcript — see gene_rmc.
    # Keyed on gene_symbol, not hgnc_id: the symbol comes from the HGVS name and is the
    # variant's true gene, while ClinVar's hgnc_id can be the overlapping host gene's
    # (a WRAP53 missense is filed under TP53's id). See gene_rmc.
    rec["rmc"] = (EN.rmc_for(pos, EN.gene_rmc(rec.get("gene_symbol") or rec.get("hgnc_id"),
                                              ctx.setdefault("rmc_cache", {})))
                  if EN.is_missense(rec) else None)
    rec["saprot"] = saprot
    rec["spliceai"] = EN.spliceai_for(coord, ctx.get("spliceai") or {})
    # Pangolin — a second, independent splice predictor. Both it and SpliceAI decide
    # SNV-only scope from the coordinate itself: now that indels HAVE a coordinate they
    # reach both functions, and each release is built from a substitutions-only source,
    # so the miss has to be reported as out-of-scope rather than as a quiet absence
    # that reads like "no splice signal".
    rec["pangolin"] = EN.pangolin_for(coord)
    # Repeat context — a confidence qualifier on the call and its frequency, not a
    # pathogenicity signal. Gated to NON-substitutions, for both cost and meaning.
    # Meaning: the consequence that is actually actionable is ambiguous left/right
    # alignment inside a repeating unit, and only an indel has an alignment to be
    # ambiguous about. Cost: positions within a gene rarely repeat, so the cache
    # seldom hits and this was ~1 extra map call per variant — over half the total
    # added build cost — to annotate a class where it says little. (Revisit if we
    # ever act on segmental-duplication mapping reliability for substitutions too.)
    rec["repeat"] = (EN.repeat_for(pos, ctx.setdefault("repeat_cache", {}))
                     if EN.coord_is_snv(coord) is not True else None)
    # Where both splice predictors spoke, say how they stand. Computed here rather
    # than in the templates because the comparison is not the obvious one: SpliceAI's
    # "scored" already means >= 0.2, so the interesting disagreement is Pangolin
    # scoring a variant that SpliceAI leaves under its own threshold.
    rec["splice_agreement"] = EN.splice_agreement(rec.get("spliceai"), rec.get("pangolin"))
    rec["consensus"] = EN.submitter_consensus(rec.get("submissions") or [])
    rec["concordance"] = EN.concordance(rec.get("classification"), am, gnomad,
                                        rec.get("spliceai"), conservation, revel, saprot)
    rec["hotspot"] = EN.residue_hotspot(rec.get("hgvs_p"), ctx.get("positions"))
    # Batch 3 — per-variant derived (in-memory from the per-gene caches)
    am_map = ctx.get("am") or {}          # per-gene AM distribution (for the percentile)
    rec["am_percentile"] = (EN.am_percentile(am["score"], am_map) if (am and am_map) else None)
    # Where ClinVar's numbering disagrees with UniProt's, AlphaMissense's position can
    # stand in -- but only with proof that IT is canonical, which a SaProt score is (see
    # structural_context). 117,671 variants carry that proof.
    _canon = None
    if rec.get("am_isoform_mismatch") and rec.get("saprot"):
        _m = _AM_SHORT_POS.match(((rec.get("alphamissense") or {}).get("short")) or "")
        if _m:
            _canon = int(_m.group(1))
    rec["structural"] = EN.structural_context(
        rec.get("hgvs_p"), (ctx.get("structure") or {}).get("intervals"),
        rec.get("am_isoform_mismatch"), _canon)
    # Similar-variant links are presentation mesh, not evidence. Computing them per
    # record here was O(N²) per gene (most of a whale's build); the app now derives
    # them at serve time from a per-gene prep index (enrich.similar_index). Keep the
    # key so every record has a stable shape.
    rec["similar"] = []
    rec["timeline"] = EN.submission_timeline(rec.get("submissions") or [])
    # patient digest routed via the VARIANT's own condition (audit P1) — cached
    # per condition-MONDO; None for somatic/unannotated conditions (no germline
    # framing). plain_summary is confidence-calibrated (audit P2).
    rec["digest"] = EN.condition_digest(rec.get("conditions"), ctx.setdefault("digest_cache", {}))
    # ICD-10-CM for the condition(s): public-domain coding, mapped from MONDO. Sparse
    # by design (MONDO links only some diseases), so `[]` means "MONDO maps no code"
    # and a missing key means "not looked up" (older record or a failed lookup) — the
    # renderer must not turn those two into the same statement.
    icd = ctx.setdefault("icd_cache", {})
    for c in rec.get("conditions") or []:
        mid = c.get("mondo_id")
        if not mid:
            continue
        if mid not in icd:
            try:
                icd[mid] = [{"code": r.get("code"),
                             "description": r.get("description"),
                             "billable": str(r.get("billable")).lower() == "true"}
                            for r in map_all(mid, ">>mondo>>icd10cm") if r.get("code")]
            except Exception:
                icd[mid] = None          # lookup failed: unknown, not "none"
        if icd[mid] is not None:
            c["icd10cm"] = icd[mid]
    # mtDNA genes are maternally/mitochondrially inherited — never autosomal. Orphanet's
    # inheritance for the linked condition can be mis-anchored (benchmark 2026-07: MT-ATP6
    # showed 'Autosomal recessive'); force the correct mode for MT- loci.
    if rec["digest"] and (rec.get("gene_symbol") or "").upper().startswith("MT-"):
        rec["digest"]["inheritance"] = ["Mitochondrial (maternal)"]
    rec["plain"] = EN.plain_summary(rec)
    rec["pathways"] = ctx.get("pathways")
    rec["mechanism"] = EN.mechanism_narrative(rec, ctx.get("pathways"))
    rec["pharmgkb"] = EN.pharmgkb_for(rec.get("rsid"), ctx.get("pharmgkb") or {})
    rec["civic"] = EN.civic_for(rec.get("variation_id"), ctx.get("has_civic"))
    rec["mavedb"] = EN.mavedb_for(rec.get("hgvs_p"), ctx.get("mavedb") or {})
    # per-gene context is shared (attach the references for the renderer)
    rec["gene_context"] = ctx.get("gene_context")
    rec["structure"] = ctx.get("structure")
    rec["panels"] = ctx.get("panels")
    mane = ctx["mane"]
    if mane:
        cvt = EN.clinvar_transcript(rec.get("name"))
        rec["mane"] = {**mane, "clinvar_transcript": cvt,
                       "clinvar_on_mane": (cvt == mane["mrna"]) if cvt else None}
    else:
        rec["mane"] = None
    # molecular-consequence typing + LoF-intolerance mechanism (the non-missense
    # ~51% where AlphaMissense/REVEL/SaProt are dark). Needs gene_context above.
    rec["consequence"] = EN.molecular_consequence(rec)
    rec["lof_context"] = EN.lof_context(rec, exons=ctx.get("exons"))
    # patient condition links (GARD + trials), routed via the variant's condition
    conds = rec.get("conditions") or []
    rec["condition_links"] = (EN.condition_links(conds[0].get("mondo_id"), ctx.setdefault("trials_cache", {}))
                              if conds else {})
    return rec


def _clinvar_edge_total(hgnc_id):
    """Exact number of rows the `hgnc>>clinvar` edge should yield, or None.

    An hgnc entry carries a dataset|count xref table (`sugibiobtree.xref_counts`),
    which is the source's own total for the edge. Returns None when the endpoint
    publishes no count, in which case the guard is skipped rather than guessed.
    """
    try:
        from sugibiobtree import xref_counts
        return xref_counts(entry(hgnc_id, "hgnc")).get("clinvar")
    except Exception:
        return None


def enumerate_gene(hgnc_id, cap_pages=None):
    """[(variation_id, classification, name)] for a gene's ClinVar variants that
    pass the build gate — the enumeration a variant build fans over.

    cap_pages=None (default) paginates to completion: the variant corpus MUST NOT
    truncate a gene's buildable set — the old 60-page cap silently dropped ~half of
    BRCA2 (3,072 seen vs 11,602 real). Pass an int only to bound it deliberately
    (e.g. a fast smoke test).

    A full enumeration is checked against the edge's own total. `map_all` stops when
    a page yields no NEW ids, so a cursor that repeats ends the loop early and drops
    the tail silently — on 2026-12-04 TTN returned 41,301 of 41,545 rows on one run
    and the full set on the next. Missing rows here are missing clinical pages, so a
    short result is retried once and then raised, never built.
    """
    rows = map_all(hgnc_id, ">>hgnc>>clinvar", cap=cap_pages)
    if cap_pages in (None, 0):
        expected = _clinvar_edge_total(hgnc_id)
        if expected and len(rows) < expected:
            print(f"  WARN enumerate {hgnc_id}: {len(rows):,}/{expected:,} edge rows "
                  f"— retrying", file=sys.stderr)
            rows = map_all(hgnc_id, ">>hgnc>>clinvar", cap=cap_pages)
            if len(rows) < expected:
                raise RuntimeError(
                    f"ClinVar enumeration incomplete for {hgnc_id}: {len(rows):,} of "
                    f"{expected:,} edge rows after a retry. Refusing to build a gene "
                    f"with variants missing; re-run once the pagination cursor is "
                    f"stable.")
    out = []
    for r in rows:
        if should_build(r.get("germline_classification")):
            out.append((r.get("id"), r.get("germline_classification"), r.get("name")))
    return out
