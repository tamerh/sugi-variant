"""Deterministic enrichment for variant pages — the layers that turn a ClinVar
echo into an integrative reference. All computed from primary data:

  - AlphaMissense in-silico pathogenicity (per missense, joined by protein_variant)
  - gnomAD population frequency + a rarity band (joined by rsID)
  - cross-source CONCORDANCE verdict (ClinVar vs AlphaMissense vs gnomAD)
  - submitter-consensus statistics (from the ClinVar submissions[])
  - same-residue hotspot context (from the gene's own ClinVar enumeration)

Nothing here is a clinical call: concordance/consensus are transparent
descriptions of independent evidence, each shown with its source.
"""
import bisect
import heapq
import re
import threading
from collections import Counter

from sugibiobtree import map_all, rows, search

_AA3to1 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
           "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
           "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
           "Tyr": "Y", "Val": "V", "Ter": "*"}
_MISSENSE_RE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def missense_short(hgvs_p):
    """'p.Pro309Ala' → 'P309A' (AlphaMissense key). None for non-missense
    (frameshift/del/dup/nonsense) — AlphaMissense only models missense SNVs."""
    m = _MISSENSE_RE.match((hgvs_p or "").strip())
    if not m:
        return None
    a1, a2 = _AA3to1.get(m.group(1)), _AA3to1.get(m.group(3))
    return f"{a1}{m.group(2)}{a2}" if a1 and a2 else None


def protein_position(hgvs_p):
    """Integer residue position from any p. HGVS ('p.Pro309Ala'→309), or None."""
    m = re.search(r"p\.[A-Za-z]{3}(\d+)", hgvs_p or "")
    return int(m.group(1)) if m else None


# ── per-gene caches (fetch once, reuse across all the gene's variants) ────────
def gene_alphamissense(hgnc_id):
    """{protein_short: (am_class, am_pathogenicity)} for the whole gene."""
    out = {}
    # uncapped: the percentile stats must see the WHOLE distribution — a big
    # protein (e.g. TTN, ~100k substitutions) far exceeds the old 60-page/6k cap,
    # which silently skewed its am_percentile. Runs once per gene (cached).
    for r in map_all(hgnc_id, ">>hgnc>>uniprot>>alphamissense", cap=None):
        pv = (r.get("protein_variant") or "").strip()
        if pv:
            out[pv] = (r.get("am_class"), r.get("am_pathogenicity"))
    return out


_GENOMIC_SNV = re.compile(r"NC_0*\d+\.\d+:g\.(\d+)([ACGT]+)>([ACGT]+)$")


def coord_is_snv(coord):
    """True when a 'chr:pos:ref:alt' key describes a single-nucleotide substitution.

    Read off the coordinate rather than the record's `type` string, because the
    coordinate is what the upstream releases are actually keyed on, and because it
    works identically for a key built from ClinVar's VCF triplet, one built from
    genomic HGVS, and one unpickled from a record predating either. None when there
    is no 4-part key to judge — callers that disclose a release's SNV-only scope
    must not state it on a guess."""
    parts = str(coord or "").split(":")
    if len(parts) != 4 or not (parts[2] and parts[3]):
        return None
    return len(parts[2]) == 1 and len(parts[3]) == 1


def variant_coordinate(rec):
    """GRCh38 gnomAD-style key 'chr:pos:ref:alt' (no chr prefix) — ALL variant types.

    Two routes, tried in order:

      1. ClinVar's own VCF triplet (`position_vcf` + reference/alternate allele).
         Covers deletions, duplications, insertions, delins and microsatellites —
         the ~12% of variants that route 2 can never key. Note it must be
         position_vcf, NOT `start`: on an indel they differ, because the VCF form
         carries the anchor base while `start` is the first affected base. Keying a
         deletion off `start` would look up the wrong position and read as absence.

      2. the genomic-HGVS route, SNV-only. Kept because the ~4.1M records already
         on disk were built before ClinVar carried ref/alt and have no
         position_vcf; they must keep resolving exactly as they did.

    Route 1 is gated on GRCh38: ClinVar files some variants on GRCh37 only, and
    their coordinates would silently key every GRCh38 dataset at the wrong locus.
    Route 2 gates itself by requiring the HGVS position to equal `start`."""
    chrom = str(rec.get("chromosome") or "").strip()
    if not chrom:
        return None

    pos = rec.get("position_vcf")
    ref = (rec.get("ref_allele") or "").strip()
    alt = (rec.get("alt_allele") or "").strip()
    asm = (rec.get("assembly") or "").strip()
    if pos and ref and alt and asm == "GRCh38":
        return f"{chrom}:{pos}:{ref}:{alt}"

    start = rec.get("start")
    if not start:
        return None
    for e in rec.get("hgvs_expressions") or []:
        m = _GENOMIC_SNV.match(e)
        if m and m.group(1) == str(start):
            return f"{chrom}:{start}:{m.group(2)}:{m.group(3)}"
    return None


class _FetchError:
    """Falsy sentinel: a coordinate-keyed fetch FAILED (network/BiobtreeError), as
    distinct from `None` meaning "upstream genuinely has no data for this variant".

    Falsy on purpose, so every existing `if x:` caller keeps its old behaviour
    (degrade to no-data) while a caller that cares can test `x is FETCH_ERROR`.
    Conflating the two let a transient outage render as a positive clinical claim
    ("absent from gnomAD v4.1" -> ACMG PM2-supporting) and persist to disk forever."""
    __slots__ = ()

    def __bool__(self):
        return False

    def __repr__(self):
        return "FETCH_ERROR"


FETCH_ERROR = _FetchError()

_BUILD = threading.local()


def begin_build():
    """Start a fresh degradation scope for the current thread (one per record/gene build)."""
    _BUILD.failures = 0


def note_fetch_failure():
    _BUILD.failures = getattr(_BUILD, "failures", 0) + 1


def build_degraded():
    """True if any upstream fetch failed since begin_build() on this thread. A
    degraded record must NOT be persisted or indexed — it under-reports evidence."""
    return getattr(_BUILD, "failures", 0) > 0


def _coord_entry(coord, dataset):
    """Attributes dict for a coordinate-keyed dataset via entry() — the ONLY
    working access for gnomad_variant / alphamissense / conservation (they are
    NOT map-chainable: `map(coord, '>>gnomad_variant')` returns 0). Audit Tier 1/2."""
    if not coord:
        return None
    from sugibiobtree import entry
    try:
        a = (entry(coord, dataset) or {}).get("Attributes") or {}
    except Exception as e:
        # biobtree signals "this identifier genuinely has no record in this dataset"
        # by RAISING ("Entry not found identifier ... dataset gnomad_variant"), not by
        # returning empty. That is a real negative — for gnomAD it is the PM2-supporting
        # absence signal — so it must stay None (no data), NOT a fetch failure.
        # Everything else (connection reset, timeout, 5xx, "failed after N attempts")
        # is a genuine failure: flag it so the caller degrades honestly and the record
        # is never persisted as though it were complete.
        if "not found" in str(e).lower():
            return None
        note_fetch_failure()
        return FETCH_ERROR
    if not a:
        return None
    # single-key Attributes wrapper (e.g. {"GnomadVariant": {...}}); biobtree
    # returns {"Empty": true} for a key with no data — guard to dict-only.
    v = next(iter(a.values())) if len(a) == 1 else a
    return v if isinstance(v, dict) else None


def _is_mito(coord):
    """Is this coordinate on the mitochondrial genome? ClinVar writes the contig as MT;
    chrM and M appear in other sources."""
    c = (str(coord or "").split(":") or [""])[0].strip().upper()
    return c in ("MT", "M", "CHRM")


def gnomad_frequency(rec):
    """gnomAD v4.1 per-variant frequency — the ACMG BA1/BS1/PM2 layer. Looked up
    by coordinate via entry() (NOT map — that returns 0; audit Tier 1 false-Absent
    bug). Surfaces popmax + faf + per-ancestry. Falls back to the dbSNP global
    frequency when no coordinate can be parsed, and also when a NON-SNV coordinate
    misses — see the comment at that branch for why a miss is not absence there."""
    coord = variant_coordinate(rec)
    if coord:
        g = _coord_entry(coord, "gnomad_variant")
        if g is FETCH_ERROR:
            # The fetch failed. "Unknown" is the only honest answer — asserting
            # absence here would render as an ACMG PM2-supporting rarity claim.
            return None
        if g:
            popmax = _f(g.get("af_grpmax"))
            anc = g.get("grpmax_ancestry")
            pops = {k[3:]: g[k] for k in g if k.startswith("af_") and k not in ("af_grpmax", "af_exomes", "af_genomes") and g.get(k)}
            # ONE denominator for the whole block: the JOINT one upstream publishes.
            #
            # A previous pass recomputed `af` from the observing callset only, on the
            # theory that adding the other callset's AN under-reports. That is wrong, and
            # it made the block self-contradictory. gnomAD's AN is SITE-SPECIFIC coverage
            # -- alleles actually called at that position, not a fixed sample count
            # (measured: 4,951 distinct AN values across 10,466 sampled variants, range
            # 61,784-1,614,278). So the other callset's AN is not padding; it is alleles
            # that WERE examined and came back reference, which is exactly the evidence a
            # frequency estimate needs. TAS2R40 V204D: genomes found 1 copy in 152,100
            # alleles while exomes called 1,461,876 at the same site and found none, so the
            # frequency is 1/1,613,976 = 6.2e-07 -- gnomAD's own `af` -- not 6.57e-06.
            #
            # Keeping a per-callset `af` beside a JOINT grpmax, per-ancestry breakdown and
            # FAF95 produced 28,334 pages whose subgroup AN exceeded the total AN, and an
            # "Overall" a median 7.8x (max 1,424x) above the highest ancestry group. FAF95
            # joint is ClinGen's designated BA1/BS1 input and cannot be recomputed per
            # callset, so the joint convention is the only one the whole block can share.
            # The per-callset figures are surfaced separately instead, as gnomAD does.
            af = _f(g.get("af"))
            ac = int(_f(g.get("ac"))) if _f(g.get("ac")) is not None else None
            an = int(_f(g.get("an"))) if _f(g.get("an")) is not None else None
            no_count = af is None and ac is None and popmax is None
            return {"af": af, "popmax": popmax, "ancestry": anc,
                    # FAF95 (JOINT, i.e. exomes+genomes combined) is ClinGen's designated
                    # BA1/BS1 input — gnomAD v4 guidance v3.0, June 2025. biobtree renamed
                    # faf/faf99 to the explicit faf95_joint/faf99_joint + _exomes variants
                    # (Oct 2026); read the new names first and fall back to the old ones so
                    # records already on disk keep rendering. `faf` stays as an alias.
                    "faf95": _f(g.get("faf95_joint") or g.get("faf")),
                    "faf": _f(g.get("faf95_joint") or g.get("faf")),
                    "faf99": _f(g.get("faf99_joint") or g.get("faf99")),
                    "faf95_exomes": _f(g.get("faf95_exomes")),
                    "faf99_exomes": _f(g.get("faf99_exomes")),
                    "ac": ac, "an": an,
                    # Per-callset, shown as their own labelled figures rather than mixed
                    # into the headline: a reader comparing against gnomAD's variant page
                    # sees the same three numbers there.
                    "af_exomes": _f(g.get("af_exomes")), "af_genomes": _f(g.get("af_genomes")),
                    "ac_exomes": _f(g.get("ac_exomes")), "an_exomes": _f(g.get("an_exomes")),
                    "ac_genomes": _f(g.get("ac_genomes")), "an_genomes": _f(g.get("an_genomes")),
                    "ac_grpmax": _f(g.get("ac_grpmax")), "an_grpmax": _f(g.get("an_grpmax")),
                    "populations": pops,
                    # A gnomAD row carrying AN but NO allele count at all. The shape is
                    # uniform across every one of the 1,602 measured cases — af, ac and
                    # popmax all absent, AN set, median 1.55M alleles — so the position is
                    # deeply sequenced and the count simply is not published in this
                    # projection. We cannot tell AC=0 from "not projected", and asserting
                    # absence would manufacture a PM2-supporting rarity claim out of a
                    # field upstream never populated. Report the coverage we do have.
                    "absent": False, "unknown": no_count,
                    "is_common": (popmax or 0) >= 0.05,
                    "band": (f"no allele count reported in gnomAD v4.1 (AN {an:,})"
                             if no_count and an else
                             "no allele count reported in gnomAD v4.1" if no_count
                             else _gnomad_band(af, popmax, anc)),
                    "source": "gnomAD v4.1"}
        # A coordinate miss asserts ABSENCE, which renders as an ACMG PM2-supporting
        # rarity claim — so only make it where the key is reliable. For a non-SNV it
        # is not: ClinVar and gnomAD can left-align the same indel differently inside
        # a tandem repeat, so a miss may be a representation difference rather than a
        # real absence. Measured on benign BRCA1/BRCA2/CFTR/ATM/NF1 indels, the VCF
        # triplet resolves 67% of the time — good enough to REPORT a hit, not good
        # enough to assert a miss. Non-SNVs therefore keep the dbSNP fallback they
        # had when they could not be keyed at all, and claim nothing.
        # gnomAD v4.1 DOES have a mitochondrial callset -- it is simply a separate dataset
        # with a different schema (ac_hom / ac_het / an / max_heteroplasmy) that our
        # release does not carry. A chrM miss is therefore OUR gap, never an absence.
        # MT-ND4 m.11984T>C rendered "absent from gnomAD v4.1" while gnomAD reports
        # ac_hom 55, ac_het 1 in 56,431 alleles. 3,072 mitochondrial pages asserted that,
        # and they are the pages least able to afford a false negative: the mito class
        # also has no conservation and no CADD, so this line carries the whole section.
        if _is_mito(coord):
            return {"absent": False, "unknown": True, "is_common": False, "popmax": None,
                    "band": "gnomAD v4.1's mitochondrial callset is not in our release",
                    "source": "gnomAD v4.1"}
        if coord_is_snv(coord) is not True:
            return gnomad_for(rec.get("rsid"))
        return {"absent": True, "unknown": False, "is_common": False, "popmax": None,
                "band": "absent from gnomAD v4.1", "source": "gnomAD v4.1"}
    # fallback — dbSNP inline global frequency (no coordinate to key gnomAD v4.1)
    return gnomad_for(rec.get("rsid"))


def alphamissense_for(coord):
    """AlphaMissense for the variant, looked up BY COORDINATE (audit Tier 2: the
    per-gene protein-keyed map uses a different isoform's numbering, so ~43% of
    ASXL1 missense scores were missed). {class, score, short} or None."""
    a = _coord_entry(coord, "alphamissense")
    if not a or a.get("am_pathogenicity") is None:
        return None
    return {"class": a.get("am_class"), "score": str(a.get("am_pathogenicity")),
            "short": a.get("protein_variant"), "uniprot": a.get("uniprot_id")}


_DATASET_VERSIONS = None


_DATASET_META = None
_DATASET_META_FAILED_AT = 0.0
_DATASET_META_RETRY_AFTER = 60.0


def _dataset_meta():
    """{biobtree group → its /ws/meta record}, fetched once. {} if unreachable.

    One fetch backs both the per-dataset build date and the reporting thresholds, so
    a page costs at most one meta call however many of those it reads.

    A FAILURE is cached too, but only briefly. It must stay retryable — a transient
    outage must not blank the version stamps for the life of the process — yet it
    cannot be free to retry either: the fetch carries a 5s timeout and
    dataset_threshold() is called per variant, so an uncached failure would have cost
    5s on every variant of a build. Hence a short negative window rather than none."""
    global _DATASET_META, _DATASET_META_FAILED_AT
    if _DATASET_META:                          # cache only a SUCCESSFUL (non-empty) fetch
        return _DATASET_META
    import time as _time
    if _time.monotonic() - _DATASET_META_FAILED_AT < _DATASET_META_RETRY_AFTER:
        return {}                              # recently failed — don't pay the timeout again
    out = {}
    try:
        import urllib.request
        import json as _json
        import os
        # BIOBTREE_WS overrides; otherwise use the SAME endpoint the rest of the app
        # reaches biobtree on (ATLAS_BIOBTREE). Without this the container queries
        # localhost:9291 (nothing there) and every version stamp goes blank in prod.
        base = (os.environ.get("BIOBTREE_WS")
                or os.environ.get("ATLAS_BIOBTREE", "http://localhost:9291"))
        with urllib.request.urlopen(base + "/ws/meta", timeout=5) as r:
            meta = _json.load(r)
        for v in (meta.get("datasets") or {}).values():
            g = v.get("group")
            if g and g not in out:
                out[g] = v
    except Exception:
        _DATASET_META_FAILED_AT = _time.monotonic()
        return {}                              # retried once the negative window lapses
    _DATASET_META = out
    return out


def dataset_versions():
    """{biobtree group → last_built date YYYY-MM-DD} from the live meta — the HONEST
    per-dataset build date. variant.sh §7: the single biobtree 'dev' version stamp lies,
    so pin per-dataset last_built instead. Cached; {} if meta is unreachable."""
    global _DATASET_VERSIONS
    if _DATASET_VERSIONS:
        return _DATASET_VERSIONS
    out = {}
    for g, v in (_dataset_meta() or {}).items():
        lb = v.get("last_built")
        if lb:
            out[g] = lb[:10]
    if out:
        _DATASET_VERSIONS = out
    return out


_THRESHOLD_RE = re.compile(r">=\s*([0-9]*\.?[0-9]+)")


def dataset_threshold(group, default):
    """The reporting threshold a dataset is filtered at, from its own metadata.

    biobtree publishes this as prose ("reported only if max SpliceAI delta ... >= 0.2;
    a variant absent from this dataset is below threshold ..."), so the number is
    parsed out of it. Prose is not a machine-readable field, which is why `default`
    is always honoured on any doubt — a wrong threshold here would mis-state what an
    absent score MEANS, and that is a claim about the variant. Reading it rather than
    pinning it means the statement follows upstream if they ever retune the filter."""
    raw = ((_dataset_meta().get(group) or {}).get("threshold") or "")
    m = _THRESHOLD_RE.search(raw)
    if not m:
        return default
    try:
        v = float(m.group(1))
    except ValueError:
        return default
    return v if 0 < v < 1 else default


# Datasets whose DATA a per-variant record actually depends on. Stamped beside a
# gene's records so a later upstream release can rebuild only the genes it affects
# rather than all 18,790 — the records cache has never had any way to know what it was
# built from, which is why three full-corpus rebuilds happened in three days.
# `gtex` was in this tuple and is fetched NOWHERE in the package -- so every gene read
# as stale on it the moment upstream went db_v52 -> db_v53 (2026-10-11), i.e. 18,810
# genes queued for a ~90h rebuild over data no record has ever contained. A dataset
# earns a place here by being read, not by being interesting. test_record_datasets_are
# _all_actually_fetched keeps that true.
RECORD_DATASETS = ("clinvar", "gnomad_variant", "alphamissense", "revel", "saprot",
                   "cadd", "spliceai", "pangolin", "conservation", "gnomad_gnocchi",
                   "gnomad_rmc", "repeat", "clingen_variant")


def record_data_versions():
    """{dataset group -> the version of the DATA actually loaded}, for the datasets a
    record depends on.

    biobtree v2.16.1 added data_db_version, which tracks the indexed data. last_built
    does not: on 2026-10-13 it read 2026-10-13T02:43:47 on prod while the masked
    SpliceAI deltas were still absent, and did not change when they landed. So this
    reads data_db_version and never last_built.

    {} when meta is unreachable, which callers must treat as "cannot tell" rather than
    as "unchanged"."""
    meta = _dataset_meta()
    out = {}
    for g in RECORD_DATASETS:
        v = (meta.get(g) or {}).get("data_db_version")
        if v:
            out[g] = v
    return out


def _stamp_path(records_path):
    """Sidecar beside a gene's .pkl.gz. Deliberately NOT a field inside the records:
    the stamp describes the file, adding it to every record would carry it 4.1M times,
    and a new record key is the Jinja Undefined trap that has caused three outages."""
    import os
    d, base = os.path.split(str(records_path))
    return os.path.join(d, base.split(".")[0] + ".dbver.json")


def write_data_stamp(records_path, versions=None):
    """Record which dataset versions a gene's records were built from. Best-effort: a
    missing stamp means "unknown", which is how an unstamped legacy file already reads."""
    import json as _json
    import os
    versions = record_data_versions() if versions is None else versions
    if not versions:
        return False                      # meta unreachable — a wrong stamp is worse
    path = _stamp_path(records_path)
    try:
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w") as f:
            _json.dump(versions, f, sort_keys=True)
        os.replace(tmp, path)             # atomic, like the records write beside it
        return True
    except Exception:
        return False


def read_data_stamp(records_path):
    """The stamp for a gene's records, or None if it was never stamped."""
    import json as _json
    try:
        with open(_stamp_path(records_path)) as f:
            return _json.load(f)
    except Exception:
        return None


def stale_datasets(records_path, versions=None):
    """Which datasets a gene's records are out of date on.

    None means "cannot tell" — either the file predates stamping or meta is
    unreachable — and is deliberately distinct from () meaning "up to date", so a
    caller can choose to rebuild the unknown ones without being told they are current."""
    versions = record_data_versions() if versions is None else versions
    if not versions:
        return None
    stamp = read_data_stamp(records_path)
    if stamp is None:
        return None
    return tuple(sorted(g for g, v in versions.items() if stamp.get(g) != v))


def stored_record_count(records_path):
    """How many records a gene's .pkl.gz already holds, or None if it has none yet.

    Cheap enough to call before every persist: the file is read, not re-enriched."""
    import gzip
    import pickle
    try:
        with gzip.open(records_path, "rb") as f:
            recs = pickle.load(f)
        return len(recs) if isinstance(recs, list) else None
    except Exception:
        return None


# A rebuild may legitimately shrink a gene -- ClinVar does retire and reclassify
# variants -- but not by half in one release. Below this many stored records the
# ratio is noise, so small genes are left to the plain "no records" guard.
COLLAPSE_MIN_STORED = 10
COLLAPSE_RATIO = 0.5


def records_collapsed(records_path, n_new):
    """Would persisting n_new records destroy a materially larger stored set?

    Returns the stored count when the write would collapse the gene, else None.

    This is the "no records" guard generalised to PARTIAL loss. An upstream gap does
    not always present as zero: a missing hgnc>>clinvar link returned ONE record for
    PALS1 (91 stored) and SOX10 (537 stored), which `if recs:` happily wrote. That
    destroys the records AND, because the resolver indexes the pickles, deletes those
    pages at the next index build -- the same failure as reporting missing data as a
    finding, one layer down. Refusing the write leaves the previous records in place,
    which is the only safe default: they are stale at worst, whereas the collapsed
    file is wrong AND unrecoverable."""
    if n_new is None:
        return None
    prev = stored_record_count(records_path)
    if prev is None or prev < COLLAPSE_MIN_STORED:
        return None
    return prev if n_new < prev * COLLAPSE_RATIO else None


def molecular_consequence(rec):
    """Deterministic molecular consequence from HGVS grammar — DESCRIPTIVE typing,
    never an applied PVS1/ACMG code (§8). Predicted-LoF classes (nonsense /
    frameshift / canonical splice ±1,2 / start-loss) set lof=True. {type, label, lof}
    or None. Mainly for the non-missense ~51% where the predictor panel is dark."""
    p = rec.get("hgvs_p") or ""
    c = rec.get("hgvs_c") or ""
    # HGVS '=' means the residue is UNCHANGED, so this has to be settled before the
    # positional branches below, which match on the prefix alone. A stop codon that
    # stays a stop (p.Ter761=, TAA>TAG) is stop-RETAINED: it was read as stop-loss
    # because `p\.Ter\d` ignores what follows the number, and narrowing that branch
    # alone would only drop it into the next one and call it stop-gain instead. Both
    # readings assert a loss of function the data does not support (§8), and the claim
    # propagated into lof_context and the disagreement flagger. p.Met1= is the same
    # error at the start codon.
    #
    # The class is NAMED rather than left to fall through as None. Silence was correct
    # but thin: the page prints "p.Ter1361=" and nothing on it explained what "=" meant.
    # Naming it is also the only way to stay consistent -- labelling just the rows that
    # were wrong would leave p.Gly542= silent beside a p.Ter1361= that says synonymous.
    # lof is False, so lof_context() returns None at its first guard and no mechanism
    # narrative can attach. The label describes the PROTEIN only: a synonymous change can
    # still disrupt splicing, and the splice rows carry that question on their own.
    if p.endswith("=") or re.match(r"p\.\*\d+\*$", p):
        return {"type": "synonymous", "label": "synonymous", "lof": False}
    if "fs" in p:
        return {"type": "frameshift", "label": "frameshift", "lof": True}
    if re.match(r"p\.Met1(\?|=|[A-Za-z]{3})", p):
        return {"type": "start_loss", "label": "start-loss", "lof": True}
    if re.match(r"p\.Ter\d", p) or "ext" in p:
        return {"type": "stop_loss", "label": "stop-loss", "lof": True}
    if "Ter" in p or re.search(r"\*\d*$", p):
        return {"type": "nonsense", "label": "nonsense (stop-gain)", "lof": True}
    if re.search(r"\d[+-][12](?![0-9])", c):
        return {"type": "splice", "label": "canonical splice-site (±1/±2)", "lof": True}
    if "delins" in p:
        return {"type": "inframe_delins", "label": "in-frame delins", "lof": False}
    if any(k in p for k in ("del", "dup", "ins")) and "fs" not in p:
        return {"type": "inframe_indel", "label": "in-frame indel", "lof": False}
    return None


# Somatic/myeloid disease contexts where a germline dosage-mechanism narrative would
# be §8-inappropriate (the ASXL1/CHIP audit case). Deliberately narrow — clear somatic
# drivers only; hereditary-cancer conditions are germline and must NOT match.
_SOMATIC_COND_RE = re.compile(r"leukemi|myelodysplas|myeloproliferat|myeloid|clonal h", re.I)


def lof_context(rec, exons=None):
    """Descriptive loss-of-function mechanism read: a predicted-LoF consequence
    paired with the evidence that LoF causes disease for this gene. The PRIMARY
    signal is ClinGen dosage haploinsufficiency (curated: score 3 = sufficient
    evidence); gnomAD constraint (LOEUF/pLI) is supporting population evidence.
    NOT an applied PVS1 code (§8) — it never assigns ACMG evidence. Returns
    {label, loeuf, pli, haplo, haploinsufficient, constrained, lof_disease_gene}
    or None."""
    cons = rec.get("consequence")
    if not cons or not cons.get("lof"):
        return None
    gc = rec.get("gene_context") or {}
    con, dos = gc.get("constraint") or {}, gc.get("dosage") or {}
    loeuf, pli, haplo = con.get("loeuf"), con.get("pli"), dos.get("haplo")

    def _int(x):
        try:
            return int(float(x))
        except (TypeError, ValueError):
            return None

    haploinsufficient = _int(haplo) == 3          # ClinGen: sufficient evidence
    try:
        # LOEUF < 0.45, not 0.35: gnomAD v4.1.1 (2026-03) recomputed LOEUF under a Bayesian
        # Gamma posterior and moved the recommended cutpoint to 0.45, which sits at the same
        # ~15th percentile the old v2 0.35 did. Keeping 0.35 under v4 silently narrowed what
        # we call constrained. https://gnomad.broadinstitute.org/news/2026-03-gnomad-v4-1-1/
        constrained = ((loeuf is not None and float(loeuf) < 0.45)
                       or (pli is not None and float(pli) >= 0.9))
    except (TypeError, ValueError):
        constrained = False
    # §8: a germline dosage / LoF-disease-mechanism narrative must NOT attach to a
    # SOMATIC-condition variant (the ASXL1/CHIP hazard). Suppress when the variant's
    # primary condition is a somatic/myeloid context; a germline Orphanet digest always
    # overrides. (Gating on the digest alone was too strict — it dropped germline genes
    # like LDLR whose condition has no Orphanet Disease entry.)
    primary = ((rec.get("conditions") or [{}])[0].get("name") or "")
    germline = not _SOMATIC_COND_RE.search(primary)   # the DISPLAYED (primary) condition governs
    # NMD: for a truncating change, LoF impact is position-dependent (C-terminal /
    # last-exon truncations may escape nonsense-mediated decay). We have no exon model,
    # so flag the caveat rather than assert clean LoF.
    truncating = cons["type"] in ("nonsense", "frameshift")
    # Determine NMD escape where we can, instead of caveating every truncating variant.
    # Descriptive only: this is the INPUT a curator feeds to PVS1, never an applied code.
    nmd = nmd_escape(rec, exons) if truncating else None
    # Keep the blanket caveat ONLY where the determination was not possible.
    nmd_caveat = truncating and nmd is None
    return {"label": cons["label"], "loeuf": loeuf, "pli": pli, "haplo": haplo,
            "haploinsufficient": haploinsufficient, "constrained": constrained,
            "germline": germline, "nmd_caveat": nmd_caveat, "nmd": nmd,
            "lof_disease_gene": germline and (haploinsufficient or constrained)}


def _fix_acmg_modifier(code):
    """Repair an ACMG strength modifier truncated in the biobtree staging data: 'PM3_Very'
    is not a valid code (the SVI closed set is _Supporting/_Moderate/_Strong/_VeryStrong), so
    it's a cut of 'PM3_VeryStrong'. Only the clearly-invalid trailing '_Very' is repaired;
    valid codes pass through unchanged. (Temporary guard pending an upstream fix.)"""
    return code[:-5] + "_VeryStrong" if isinstance(code, str) and code.endswith("_Very") else code


_ACMG_FULL = re.compile(r"\b([PB][MVSP]\d)(_[A-Za-z]+)\b")


def _reconcile_codes(codes, summary):
    """Repair truncated/fully-stripped ACMG modifiers by reconciling each applied code against
    the rationale summary, which carries the full form (benchmark 2026-07: chip 'PS4' shown
    while the verbatim rationale says 'PS4_VeryStrong'). Fixes the '_Very' cut too."""
    full = {b: b + m for b, m in _ACMG_FULL.findall(summary or "")}
    out = []
    for code in codes:
        code = _fix_acmg_modifier(code)
        if isinstance(code, str) and "_" not in code and code in full:
            code = full[code]                        # bare code → full form from the rationale
        out.append(code)
    return out


def clingen_criteria(ca_id):
    """Full ClinGen VCEP variant-pathogenicity record by allele-registry (CA) id:
    the applied ACMG codes, per-criterion rationale, and provenance — the authority
    tier. We REPORT the expert panel's applied codes verbatim; we NEVER re-tally or
    combine them into our own score (§8, ClinGen SVI). None if unavailable."""
    if not ca_id:
        return None
    from sugibiobtree import entry
    try:
        a = (entry(ca_id, "clingen_variant") or {}).get("Attributes") or {}
    except Exception:
        return None
    c = a.get("ClingenVariant") or {}
    if not c.get("evidence_codes_met"):
        return None
    return {"codes_met": _reconcile_codes(c.get("evidence_codes_met") or [], c.get("summary")),
            "codes_not_met": _reconcile_codes(c.get("evidence_codes_not_met") or [], c.get("summary")),
            "summary": c.get("summary"), "moi": c.get("moi"),
            "guideline": c.get("guideline"), "approval_date": c.get("approval_date"),
            "published_date": c.get("published_date"),
            "erepo": c.get("evidence_repo_link")}


def am_isoform_mismatch(am, hgvs_p):
    """AlphaMissense is looked up by genomic coordinate and returns ITS transcript's
    protein change. If that residue disagrees with the ClinVar p.HGVS, AM is numbered
    on a DIFFERENT isoform than the reported variant (the known Tier-2 hazard) — a QC
    flag so the AM read isn't silently trusted against the wrong residue. Never
    suppresses the datum; only flags the disagreement. {am, clinvar} or None."""
    if not am or not hgvs_p:
        return None
    am_short = (am.get("short") or "").upper()
    cv_short = (missense_short(hgvs_p) or "").upper()
    if am_short and cv_short and am_short != cv_short:
        return {"am": am.get("short"), "clinvar": missense_short(hgvs_p)}
    return None


_NM_ACCESSION_RE = re.compile(r"^\s*([NX][MR]_\d+)")


def clinvar_transcript(name):
    """Base RefSeq transcript accession (version stripped) from a ClinVar variant name
    like 'NM_000546.6(TP53):c.328C>G' -> 'NM_000546'. None if the name has no NM_/NR_
    prefix (e.g. genomic-only names)."""
    m = _NM_ACCESSION_RE.match(name or "")
    return m.group(1) if m else None


def _approved_symbols(hgnc_id):
    """The symbols HGNC records for an id (approved symbol first), or ()."""
    from sugibiobtree import entry
    try:
        attrs = (entry(hgnc_id, "hgnc") or {}).get("Attributes") or {}
        return tuple((attrs.get("Hgnc") or {}).get("symbols") or ())
    except Exception:
        return ()


def hgnc_for_symbol(symbol):
    """The HGNC id for a gene SYMBOL, preferring an exact APPROVED-symbol match.

    Any chain that starts at `>>hgnc` resolves a symbol by SEARCH, and HGNC keeps
    PREVIOUS symbols, so the first hit is routinely another gene: "MET" returns
    HGNC:20709 ahead of MET's own HGNC:7029, "BAP1" returns HGNC:950 only third, "OPA1"
    returns HGNC:11957 before HGNC:8140. Handing a bare symbol to map_all therefore
    fetches a DIFFERENT gene's transcript or constraint and states it as this gene's.
    build._hgnc_id already guarded the record build against this (the FLG/FGFR1 case);
    the per-gene lookups below did not, so the guard lives here where both can reach it.

    Falls back to the first HGNC hit when no candidate's approved symbol matches, which
    keeps a symbol that only exists as an alias resolvable."""
    want = (symbol or "").strip().upper()
    if not want:
        return None
    if want.startswith("HGNC:"):
        return symbol
    first = None
    for r in rows(search(symbol, source="hgnc")):
        rid = r.get("id", "")
        if not rid.startswith("HGNC:"):
            continue
        if first is None:
            first = rid
        syms = _approved_symbols(rid)
        if syms and syms[0].upper() == want:
            return rid
    return first


def mane_select(hgnc_id):
    """MANE Select transcript for a gene, read the way sugi-atlas reads it — the
    is_mane_select flag lives on the RefSeq relation, not the Ensembl-transcript one:
    map_all(hgnc, '>>hgnc>>ensembl>>refseq[is_mane_select==true]'). Returns
    {mrna, protein} (RefSeq accessions, no version) or None. MANE Select is the single
    NCBI+EMBL-EBI-agreed reference transcript for clinical reporting."""
    if not hgnc_id:
        return None
    # A bare symbol must be resolved to its OWN id first -- see hgnc_for_symbol.
    hgnc_id = hgnc_for_symbol(hgnc_id)
    if not hgnc_id:
        return None
    rows = map_all(hgnc_id, ">>hgnc>>ensembl>>refseq[is_mane_select==true]") or []
    mrna = next((t["id"] for t in rows if t.get("type") == "mRNA"), None)
    if not mrna:
        return None
    prot = next((t["id"] for t in rows if t.get("type") == "protein"), None)
    # The Ensembl transcript for that MANE accession. The is_mane_select flag lives only
    # on the RefSeq relation and `transcript` rows carry no MANE flag, so the ENST has to
    # be reached by hopping back through RefSeq — the same chain sugi-atlas uses
    # (src/atlas/gene/anchors.py). Without it there is no way to pick the MANE transcript
    # out of a gene's dozens (BRCA1 has 44 protein-coding ones).
    enst = None
    try:
        ct = map_all(mrna, ">>refseq>>transcript") or []
        enst = next((t.get("id") for t in ct if t.get("id")), None)
    except Exception:
        pass
    return {"mrna": mrna, "protein": prot, "enst": enst}


def exon_model(enst):
    """MANE transcript exon model in TRANSCRIPT order: {"exons": [(start, end), ...],
    "strand": "+|-", "n": int}. Exons come back unordered and without rank, so order is
    re-derived from coordinates and strand."""
    if not enst:
        return None
    try:
        rows = map_all(enst, ">>transcript>>exon") or []
    except Exception:
        return None
    spans, strand = [], None
    for r in rows:
        try:
            spans.append((int(r["start"]), int(r["end"])))
        except (KeyError, TypeError, ValueError):
            continue
        strand = strand or r.get("strand")
    if not spans:
        return None
    rev = (strand == "-")
    spans.sort(key=lambda x: x[0], reverse=rev)
    return {"exons": spans, "strand": strand or "+", "n": len(spans)}


# ClinGen SVI PVS1 (Abou Tayoun et al., Hum Mutat 2018;39:1517, PMID 30192042): a premature
# termination codon is predicted to ESCAPE nonsense-mediated decay when it lies in the last
# exon, or in the last 50 nucleotides of the penultimate exon.
_NMD_PENULTIMATE_WINDOW = 50


def nmd_escape(rec, model):
    """Does a truncating variant's position escape NMD? Descriptive only — this reports
    the INPUT a curator would use for PVS1, it does not apply PVS1 (§8).

    Returns {escapes, reason, exon_index, n_exons} or None when it cannot be determined."""
    if not model or not model.get("exons"):
        return None
    try:
        pos = int(rec.get("start"))
    except (TypeError, ValueError):
        return None
    exons, n = model["exons"], model["n"]
    idx = next((i for i, (a, b) in enumerate(exons, 1) if a <= pos <= b), None)
    if idx is None:
        return None
    if idx == n:
        return {"escapes": True, "exon_index": idx, "n_exons": n,
                "reason": f"in the last exon ({idx} of {n})"}
    if idx == n - 1:
        a, b = exons[idx - 1]
        # distance to the 3' end of this exon, in transcript orientation
        d = (b - pos) if model["strand"] != "-" else (pos - a)
        if 0 <= d <= _NMD_PENULTIMATE_WINDOW:
            return {"escapes": True, "exon_index": idx, "n_exons": n,
                    "reason": f"within the last {_NMD_PENULTIMATE_WINDOW} nt of the "
                              f"penultimate exon ({idx} of {n}, {d} nt from its 3' end)"}
    # reason stays purely positional; the surrounding sentence carries the verdict
    return {"escapes": False, "exon_index": idx, "n_exons": n,
            "reason": f"in exon {idx} of {n}"}


# ClinVar-calibrated SaProt damaging divider (Youden-optimal; tools/eval/saprot_calibration.py,
# 2026-07-20). Was a -7.5 heuristic; -10.0 lifts specificity 0.69 -> 0.94.
_SAPROT_DAMAGING = -10.0


def saprot_for(uniprot, protein_variant):
    """SaProt-650M structure-aware protein-language-model variant effect (Su et
    al. 2023; computed in-house from MIT weights → redistributable), keyed by
    uniprot:protein_variant (both from AlphaMissense). LLR ≤ 0, more negative =
    more damaging; NO calibrated ACMG threshold — surface the raw LLR and let the
    concordance panel do the work. The 'damaging vs tolerated' divider is used ONLY
    for the agreement read, and is now DATA-CALIBRATED against ClinVar (not a guess):
    on 476 ClinVar P/LP-vs-B/LB missense variants SaProt LLR has AUC 0.917; the
    Youden-optimal cut is -10.0 (sens 0.80, spec 0.94) vs the old heuristic -7.5
    (sens 0.91, spec 0.69 — over-called benign). See tools/eval/saprot_calibration.py.
    Unsupervised → a genuinely orthogonal predictor next to supervised AlphaMissense/
    REVEL.

    COVERAGE, measured 2026-10-14 over all 4.20M records rather than quoted from
    upstream. 2.13M of 2.42M AlphaMissense-scored variants get an LLR (88.1%). The
    shortfall is NOT the "~1.4% of the proteome" the upstream note implies: that figure
    counts proteins, and the uncovered ones are the LONGEST proteins, so by VARIANT it
    is 11.9%. Three distinct causes, which must not be conflated:

    1. NO ALPHAFOLD MODEL — 239 accessions, 268,951 variants, including BRCA2, TTN,
       ATM, APC, RYR1, RYR2, FBN1, DMD, USH2A. SaProt is structure-aware and the
       upstream build fetched per-accession AFDB models, which do not exist for these;
       recovering them needs AFDB's fragmented bulk predictions. Returns None, and the
       page states it ("not scored"), because silence here reads as "no prediction".
    2. ISOFORM-SHIFTED NUMBERING — ~170 accessions. The LLRs are keyed on the sequence
       the upstream build scored; the position we hand it comes from AlphaMissense. Where
       UniProt has changed which isoform is canonical the two differ, so past the
       divergence point the key lands on a DIFFERENT residue -- and still resolves when
       the shifted position happens to carry the same reference letter. 8,055 such
       coincidental hits were live before drop_misaligned_saprot() withheld them; see
       that function for the detection, which needs no upstream metadata.
    3. KEYED UNDER AN ISOFORM ID — 95 accessions, 109,379 variants. The LLR key prefix
       is sometimes `ACC-N` (`Q14315-2`) rather than the bare accession, because the
       AFDB model existed only for a non-canonical isoform. AlphaMissense gives us the
       bare accession, so we never ask the right key and read zero hits as "no model".
       NOT detectable from our side -- this is the one case that needs the upstream
       sequence manifest, which lists the key prefix per accession.

    Absence is therefore never evidence about the variant, and the three cases are
    different claims. AlphaMissense and REVEL are unaffected by all of them."""
    if not (uniprot and protein_variant):
        return None
    a = _coord_entry(f"{uniprot}:{protein_variant}", "saprot")
    # A FAILED fetch must not read as "this variant has no score". It is falsy, so the
    # renderer and concordance still say "no call" (honest either way), but
    # drop_misaligned_saprot DOES care: it derives the divergence point from which
    # positions missed, so an outage counted as a miss would pull D down and withhold
    # correct scores for the whole accession. Propagate the sentinel and let that
    # function decide; it normalises back to None before anything is persisted.
    if a is FETCH_ERROR:
        return FETCH_ERROR
    llr = _f((a or {}).get("saprot_llr"))
    if llr is None:
        return None
    return {"llr": llr, "damaging": llr <= _SAPROT_DAMAGING}


# Splice-region zones, per ClinGen SVI (Walker et al., AJHG 2023;110:1046, PMID 37352859)
# and the GUCY2D spec GN167. Donor region = last 3 exonic bases + 6 intronic nt; acceptor
# region = first exonic base + 20 intronic nt. GN167 additionally excludes donor +1..+7 and
# acceptor -1..-21 from BP7.
_HGVS_INTRONIC = re.compile(r"c\.[-*]?\d+([+-])(\d+)")


def splice_region(hgvs_c):
    """Where a variant sits relative to the nearest splice site, from HGVS alone.

    Deterministic, needs no predictor and no transcript model, and therefore covers every
    variant that has a `c.` HGVS — including the indels that have no usable coordinate and
    the ~98% of non-coding variants SpliceAI never scores. This is the readout that carries
    the splicing section when SpliceAI is dark.

    Returns {offset, side, zone, label} or None for a purely exonic/unparseable HGVS."""
    if not hgvs_c:
        return None
    m = _HGVS_INTRONIC.search(str(hgvs_c))
    if not m:
        return None
    side = "donor" if m.group(1) == "+" else "acceptor"
    try:
        offset = int(m.group(2))
    except ValueError:
        return None
    if offset <= 2:
        zone, label = "canonical", f"canonical splice dinucleotide ({side} {m.group(1)}{offset})"
    elif side == "donor" and offset <= 6:
        zone, label = "donor_region", f"donor splice region (+{offset}, within the first 6 intronic nt)"
    elif side == "acceptor" and offset <= 20:
        zone, label = "acceptor_region", f"acceptor splice region (-{offset}, within the last 20 intronic nt)"
    elif offset <= 50:
        zone, label = "near_intronic", f"near-intronic ({m.group(1)}{offset} nt from the splice site)"
    else:
        zone, label = "deep_intronic", f"deep intronic ({m.group(1)}{offset} nt into the intron)"
    return {"offset": offset, "side": side, "zone": zone, "label": label,
            # GN167: BP7 must not be applied inside a designated splice region.
            "bp7_excluded": (side == "donor" and offset <= 7) or (side == "acceptor" and offset <= 21)}


def position_key(rec):
    """'chr:pos' from the record's own chromosome+start — no ref/alt needed.

    variant_coordinate() is SNV-only by design (it must disambiguate GRCh37/38 via the
    ref/alt-bearing genomic HGVS). Position-keyed datasets like conservation need none of
    that, so they should not inherit the SNV restriction."""
    chrom = str(rec.get("chromosome") or "").strip()
    start = rec.get("start")
    return f"{chrom}:{start}" if chrom and start else None


def conservation_for(coord):
    """Per-position evolutionary conservation (phyloP / GERP++ / phastCons) via
    entry() on the chr:pos (ref/alt-agnostic) key. The ONLY computational signal
    for the non-missense/splice/intronic pages. GERP may be missing where a
    position isn't in the mammalian alignment → None, not zero."""
    if not coord:
        return None
    pos = ":".join(coord.split(":")[:2])          # chr:pos:ref:alt → chr:pos
    a = _coord_entry(pos, "conservation")
    if not a:
        return None
    phylop = _f(a.get("phylop"))
    phastcons = _f(a.get("phastcons"))
    gerp = _f(a.get("gerp"))
    if phylop is None and phastcons is None and gerp is None:
        return None
    return {"phylop": phylop, "phastcons": phastcons, "gerp": gerp}


# REVEL → descriptive strength BAND (NOT an ACMG code). The thresholds are the
# Pejaver-2022 calibration points, but §8 forbids presenting REVEL as an ACMG
# PP3/BP4 vote (it is an agreement signal, not additive evidence). So we describe
# the strength of REVEL's own leaning, never emit a PP3/BP4 code.
def _revel_band(s):
    if s >= 0.932:
        return "strongly pathogenic-leaning"
    if s >= 0.773:
        return "moderately pathogenic-leaning"
    if s >= 0.644:
        return "pathogenic-leaning"
    if s > 0.290:
        return "indeterminate"
    if s >= 0.183:
        return "benign-leaning"
    if s > 0.016:
        return "moderately benign-leaning"
    return "strongly benign-leaning"


# CADD has NO single ClinGen-calibrated threshold, and the expert panels that use it do
# not agree. Verified against the ClinGen CSpec API 2026-10: GUCY2D (GN167) and AIPL1
# (GN208) require >= 20.0 for a UTR variant; ABCA4 (GN164) requires >= 28.1 for synonymous
# or indel variants; Pulmonary Hypertension (GN125) imports Pejaver 2022's MISSENSE-
# calibrated numbers; Antibody Deficiencies (GN141) declines CADD outright for PIK3CD,
# citing "poor performance and significant discordance". So we show the score and the
# disagreement, and pick no threshold ourselves (§8).
CADD_PANEL_THRESHOLDS = [
    ("GUCY2D / AIPL1 (GN167, GN208)", "\u2265 20.0 for a variant in an untranslated region"),
    ("ABCA4 (GN164)", "\u2265 28.1 for a synonymous or indel variant"),
    ("Pulmonary Hypertension (GN125)", "the missense-calibrated thresholds of Pejaver 2022"),
    ("Antibody Deficiencies (GN141)", "declines CADD entirely for PIK3CD"),
]


def cadd_for(coord):
    """CADD PHRED for a variant's coordinate. Descriptive only — no band, no verdict.

    This is the first score we carry that covers non-missense variants allele-specifically:
    AlphaMissense/REVEL/SaProt are missense-only and our SpliceAI release holds roughly one
    of three alternate alleles per position. Note CADD v1.7 incorporates Zoonomia phyloP, so
    it partly re-expresses the conservation shown alongside it rather than being independent
    of it."""
    if not coord:
        return None
    a = _coord_entry(coord, "cadd")
    if a is FETCH_ERROR or not a:
        return None
    phred = _f(a.get("phred"))
    if phred is None:
        return None
    return {"phred": phred}


# Pangolin's release is filtered the same way SpliceAI's is; read from the dataset
# metadata, with this as the fallback.
_PANGOLIN_THRESHOLD = 0.2


def pangolin_for(coord):
    """Pangolin splice prediction — an INDEPENDENT second opinion to SpliceAI.

    A different model trained on different data, so agreement between the two is the
    kind of cross-source concordance this reference is built on, and disagreement is
    worth showing rather than hiding behind whichever predictor we happen to carry.
    Descriptive only: we add no band, pick no cut-point and assign no ACMG code.

    Statuses mirror spliceai_for, because the release has the same two limits — it is
    built from a SNV-only source file and filtered at a 0.2 delta. One difference: it
    is GENCODE-masked to protein-coding genes, so `absent` carries that reading too,
    which is why it claims nothing beyond "not in the release"."""
    if not coord:
        return None
    if coord_is_snv(coord) is False:
        return {"status": "snv_only"}
    a = _coord_entry(coord, "pangolin")
    if a is FETCH_ERROR:
        return None
    if not a:
        return {"status": "absent"}
    score = _f(a.get("score"))
    if score is None:
        return None
    return {"status": "scored", "score": score,
            "effect": ((a.get("effect") or "").strip() or None),
            "gain": _f(a.get("gain_score")), "loss": _f(a.get("loss_score")),
            "gene": (a.get("gene") or None),
            "threshold": dataset_threshold("pangolin", _PANGOLIN_THRESHOLD)}


# ── interval-indexed datasets (regional constraint) ──────────────────────────
#
# gnomad_gnocchi (1kb non-coding windows) and gnomad_rmc (sub-transcript missense
# regions) are INTERVAL datasets. Their own keys are the interval ids —
# "CHR17-43094000-43095000", "ENST00000357654:43045681" — so entry(chr:pos) raises
# "Entry not found" for every position; verified against biobtree 603-dataset build
# 2026-10-11. The covering interval is reached only through the map chain, which does
# the overlap lookup upstream. This is why they need their own accessor rather than
# _coord_entry: a coordinate lookup would report "no data" for every variant forever.


def _interval_map(pos, dataset, cache=None):
    """Overlapping rows for an interval-indexed dataset at a chr:pos, via the map
    chain. Mirrors _coord_entry's failure contract: [] is a genuine empty (the
    position is in no interval), FETCH_ERROR is a transport failure that must
    degrade the build rather than be cached as an absence.

    Cached per position because ClinVar routinely files several alternate alleles at
    one position, and the lookup is ref/alt-agnostic — they all resolve to the same
    interval. A failure is deliberately NOT cached: it must stay retryable."""
    if not pos:
        return None
    # Interval lookup is POSITIONAL: normalise chr:pos:ref:alt down to chr:pos the way
    # conservation_for does. biobtree currently tolerates the 4-part key and returns the
    # same region, but that leniency is undocumented and these datasets are ref/alt-
    # agnostic by construction, so the accessor should not depend on it.
    pos = ":".join(str(pos).split(":")[:2])
    ck = "map:" + pos
    if cache is not None and ck in cache:
        return cache[ck]
    try:
        rows = map_all(pos, ">>" + dataset, cap=None) or []
    except Exception as e:
        if "not found" in str(e).lower():
            rows = []
        else:
            note_fetch_failure()
            return FETCH_ERROR          # never cached — a transport blip must stay retryable
    if cache is not None:
        cache[ck] = rows
    return rows


def _interval_attrs(interval_id, dataset, cache):
    """Full attributes for one interval id. The map chain returns only a partial
    projection (gnocchi: z + oe; rmc: transcript + oe + constrained), so the region
    bounds and the chi-square p-value need a second entry() hop. Interval ids repeat
    heavily across a gene's variants — a 1kb window covers every variant in it — so
    this is cached per build and costs roughly one fetch per region, not per variant."""
    if not interval_id:
        return {}
    ck = "attrs:" + str(interval_id)
    if cache is not None and ck in cache:
        return cache[ck]
    a = _coord_entry(interval_id, dataset)
    out = {} if (a is FETCH_ERROR or not a) else a
    if cache is not None:
        cache[ck] = out
    return out


def gnocchi_for(pos, cache=None):
    """gnomAD non-coding genomic constraint (Gnocchi) for the 1kb window covering a
    position — Chen 2024, gnomAD v3.1 secondary analyses, CC0.

    Descriptive only, and deliberately unbanded: Gnocchi has NO ACMG-calibrated
    threshold, and no ClinGen expert panel references it (the non-coding scorers as a
    class have zero uptake across the 186 published specifications). So we report the
    window's depletion and say plainly that it carries no calibrated threshold, rather
    than inventing a cut-point (§8).

    REGIONAL, not allele-specific: every variant in the same 1kb window gets the same
    figure, and it describes the window, never this allele. That is still the only
    constraint signal we carry for non-coding variants — LOEUF is a coding metric and
    says nothing about an intronic or UTR position, and the missense predictors are
    dark there. Returns {z, oe, start, end, obs, exp} or None."""
    rows = _interval_map(pos, "gnomad_gnocchi", cache)
    if rows is FETCH_ERROR:
        return None
    if not rows:
        # The gnomAD genomic-constraint release covers the AUTOSOMES only: every chrX,
        # chrY and chrM position returns no window (verified against the 2026-10-11 build;
        # the biobtree loader applies no chromosome filter, so the gap is upstream). For an
        # X-linked gene that is a systematic absence, not a finding, and staying silent
        # would make it indistinguishable from an unconstrained window. We say so only
        # where we can explain it — sporadic autosomal gaps stay silent rather than
        # emitting a bare "not assessed".
        chrom = str(pos).split(":")[0].upper().replace("CHR", "")
        if chrom in ("X", "Y", "M", "MT"):
            return {"z": None, "not_covered": chrom}
        return None
    r = rows[0]                                   # 1kb windows do not overlap
    z, oe = _f(r.get("z")), _f(r.get("oe"))
    if z is None and oe is None:
        return None
    full = _interval_attrs(r.get("id"), "gnomad_gnocchi", cache)
    return {"z": z, "oe": oe,
            "start": full.get("start"), "end": full.get("end"),
            "obs": _f(full.get("obs")), "exp": _f(full.get("exp"))}


def gene_rmc(gene, cache=None):
    """Every RMC region for one gene's MANE transcript, fetched once per gene.

    `gene` is an HGNC id or a gene SYMBOL — biobtree resolves either, since the chain
    starts at >>hgnc.

    Replaces the positional interval lookup that ran per missense variant — measured at
    0.36 upstream calls per variant — with one map chain plus one entry() per region,
    about five calls for a whole gene. biobtree v2.16.0 added the
    transcript >> gnomad_rmc edge that makes this possible.

    It also retires a guess. The positional route returned whichever regions overlapped
    a point, could not always tell which transcript they belonged to, and when exactly
    one came back it accepted that one from ANY transcript rather than return nothing.
    Asking the gene's own MANE transcript removes the ambiguity instead of working
    around it, so every region reported is from the transcript the variant is read on.

    Keyed on the variant's TRUE gene, which is its symbol and not its hgnc_id. A record
    file can hold a variant belonging to an overlapping gene — TP53's file contains a
    WRAP53 missense, WRAP53 being antisense to TP53 — and ClinVar files that variant
    under TP53's hgnc_id, so keying on the id reaches the wrong gene and finds no
    region. collect() already derives the authoritative gene from the HGVS name into
    gene_symbol, so that is what this keys on. For the WRAP53 variant it recovers
    o/e 0.97007 on WRAP53's own MANE transcript, which the positional route also found
    but could only report as a guess flagged on_mane=False.

    Verified against the positional route on MECP2/PTEN/CFTR/TP53/SCN1A: 7,021 variants
    assigned identically, 0 differing.

    Returns regions sorted by start, [] if the gene has none, FETCH_ERROR on failure."""
    if not gene:
        return []
    if cache is not None and gene in cache:
        return cache[gene]
    # Resolve a bare symbol to its OWN id before any >>hgnc chain. The chain resolves a
    # symbol by SEARCH and HGNC ranks previous symbols first, so "MET" reaches
    # HGNC:20709 rather than MET's HGNC:7029 and every region returned would belong to
    # another gene -- stated as this one's constraint. See hgnc_for_symbol.
    hgnc = hgnc_for_symbol(gene)
    if not hgnc:
        if cache is not None:
            cache[gene] = []
        return []
    enst = (mane_select(hgnc) or {}).get("enst")
    if not enst:
        if cache is not None:
            cache[gene] = []
        return []
    try:
        rows = map_all(hgnc, ">>hgnc>>ensembl>>transcript>>gnomad_rmc", cap=None) or []
    except Exception as e:
        if "not found" in str(e).lower():
            rows = []
        else:
            note_fetch_failure()
            return FETCH_ERROR        # never cached — a transport blip must stay retryable
    out = []
    for r in rows:
        if (r.get("transcript") or "") != enst:
            continue
        oe = _f(r.get("oe"))
        if oe is None:
            continue
        # biobtree projects the boolean as the STRING "false"/"true" through the map
        # chain; bool("false") is True, so it has to be compared, not truth-tested.
        c = r.get("constrained")
        full = _interval_attrs(r.get("id"), "gnomad_rmc", cache)
        st, en = full.get("start"), full.get("end")
        if not (isinstance(st, int) and isinstance(en, int) and en > st):
            continue                  # without bounds the region cannot be assigned
        out.append({"transcript": r.get("transcript"), "oe": oe,
                    "constrained": (c is True) or (str(c).strip().lower() == "true"),
                    "start": st, "end": en, "span": en - st,
                    "p": _f(full.get("oe_chisq_p")), "on_mane": True})
    out.sort(key=lambda x: x["start"])
    if cache is not None:
        cache[gene] = out
    return out


def rmc_for(pos, regions):
    """The RMC region covering a position — pure arithmetic over gene_rmc()'s output,
    no fetch of its own.

    Descriptive only (§8): we report the region's observed/expected ratio and the
    source's own `constrained` determination, assign no ACMG code and apply no
    threshold. The region SIZE is what makes the o/e interpretable — an o/e of 0.11
    across 886 bp is a focal constrained domain, the same o/e across a whole transcript
    is a gene-level statement — which is why the row leads with span, not coordinates."""
    if regions is FETCH_ERROR:
        return FETCH_ERROR
    if not pos or not regions:
        return None
    try:
        p = int(str(pos).split(":")[1])
    except (IndexError, ValueError, TypeError):
        return None
    for r in regions:
        if r["start"] <= p <= r["end"]:
            return r
    return None


def is_missense(rec):
    """True for a plain single-residue substitution — the class RMC describes. Excludes
    anything molecular_consequence already types (nonsense/frameshift/splice/indel),
    so p.Ter* and extensions do not slip through missense_short's 3-letter match."""
    if molecular_consequence(rec):
        return False
    return missense_short(rec.get("hgvs_p")) is not None


def is_noncoding(rec):
    """True when the variant changes no amino acid at all — intronic, UTR, upstream,
    downstream. The class Gnocchi describes, and the class with the least other
    evidence. Synonymous variants (p.Xxx123=) are coding positions and are excluded:
    Gnocchi's own release restricts the metric to non-coding sequence."""
    return not (rec.get("hgvs_p") or "").strip()


def splice_agreement(sa, pg):
    """How the two independent splice predictors stand relative to each other.

    Only computed when Pangolin scored. Note SpliceAI's own "scored" state already
    implies a delta of at least 0.2, because the release is filtered there — so
    comparing its score against 0.2 would always agree and say nothing. The two
    informative cases are where the predictors disagree about whether there IS a
    signal, and where they agree there is one but disagree on its direction.

    Returns {state, text} or None. Descriptive only: this is a statement about two
    predictors, not a classification, and it feeds no concordance counter."""
    if not isinstance(pg, dict) or pg.get("status") != "scored":
        return None
    if not isinstance(sa, dict):
        return None
    st = sa.get("status")
    if st is None and sa.get("score") is not None:
        st = "scored"                 # legacy record: score, no status field
    if st == "scored":
        eff = (sa.get("effect") or "").lower()
        d_sa = "loss" if "loss" in eff else ("gain" if "gain" in eff else None)
        d_pg = (pg.get("effect") or "").lower() or None
        if d_sa and d_pg and d_sa != d_pg:
            return {"state": "direction_differs",
                    "text": f"SpliceAI calls {d_sa}"}
        if not (d_sa and d_pg):
            # One of the two carries no direction label. Both scored, so they agree a
            # signal exists, but agreement on DIRECTION is not ours to assert.
            return {"state": "both_scored", "text": "both predict an effect"}
        return {"state": "agree", "text": "agrees with SpliceAI"}
    if st in ("other_allele", "below_threshold"):
        # The position WAS evaluated and this allele was not among the scored ones, so
        # the release really does place it under its own 0.2 cut. A genuine disagreement.
        # `below_threshold` reaches the same conclusion by a different route — the
        # position sits inside the span the release covers for the gene, rather than
        # having a scored sibling allele at the identical position — and it is admitted
        # here for exactly the reason `absent` is not: the evidence of evaluation is in
        # hand. The SpliceAI row says "below 0.2" for both, so the page does not
        # contradict itself the way it did when `absent` was read this way.
        return {"state": "spliceai_below", "text": "SpliceAI below 0.2"}
    if st == "absent":
        # No SpliceAI record for this position and nothing placing it inside the scored
        # span. That is missing data, not a sub-threshold score — the delta could be
        # anything, and the SpliceAI row two rows up says "not assessed". Claiming
        # "below 0.2" here made the page contradict itself on 957 of 1,249 measured
        # spliceai_below states, which is why the inference now has to be earned.
        return {"state": "spliceai_absent", "text": "not in the SpliceAI release"}
    return None


# Repeat classes whose defining feature is a repeating unit, which is what makes an
# indel's left/right alignment ambiguous. SINE/LINE/LTR/DNA are interspersed elements:
# they say the position sits in a mobile element, not that the alignment is ambiguous.
_TANDEM_CLASSES = {"simple_repeat", "satellite", "low_complexity"}


def repeat_for(pos, cache=None):
    """Overlapping repeat annotations (RepeatMasker / tandem repeats / segmental dups).

    A CONFIDENCE qualifier, not a pathogenicity signal — and that is exactly why it is
    worth carrying, because it is the one thing none of our scores can tell you. Two
    distinct consequences, which is why the two flags are kept separate:

      tandem  the same deletion or duplication can be written several ways inside a
              repeating unit, so a lookup keyed on one representation can miss a
              record written with another. This is measurable here, not theoretical:
              a third of benign non-SNVs across BRCA1/BRCA2/CFTR/ATM/NF1 fail to
              match gnomAD's own representation. (That a repeat tract is the CAUSE
              of those particular misses is inference from the examples, several of
              which sit in poly-A and GAAGA runs — not something measured.)
      segdup  short reads may not map uniquely, so both the call and its population
              frequency are less reliable than elsewhere in the genome.

    Interval-indexed, so reached by the map chain, like the constraint datasets."""
    rows = _interval_map(pos, "repeat", cache)
    if rows is FETCH_ERROR:
        return FETCH_ERROR
    if not rows:
        return None
    types, classes, names = [], [], []
    tandem = segdup = False
    for r in rows:
        ty = (r.get("repeat_type") or "").strip().lower()
        cl = (r.get("repeat_class") or "").strip()
        nm = (r.get("repeat_name") or "").strip()
        if ty and ty not in types:
            types.append(ty)
        if cl and cl not in classes:
            classes.append(cl)
        if nm and nm not in names:
            names.append(nm)
        if ty == "tandem_repeat" or cl.lower() in _TANDEM_CLASSES:
            tandem = True
        if ty == "segmental_dup":
            segdup = True
    return {"n": len(rows), "types": types, "classes": classes,
            "names": names[:3], "tandem": tandem, "segdup": segdup}


def revel_for(coord):
    """REVEL ensemble missense pathogenicity (0–1) by chr:pos:ref:alt, with a
    descriptive strength band (Pejaver-2022 thresholds) + direction. Presented as
    an AGREEMENT signal only — never an additive ACMG PP3/BP4 code (§8, ClinGen SVI)."""
    a = _coord_entry(coord, "revel")
    s = _f((a or {}).get("revel"))
    if s is None:
        return None
    direction = "pathogenic" if s >= 0.644 else "benign" if s <= 0.290 else "indeterminate"
    return {"score": s, "band": _revel_band(s), "direction": direction}


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _gnomad_band(af, popmax, ancestry):
    """ACMG-flavoured frequency band from gnomAD popmax (the ACMG-standard
    metric). Descriptive, not a clinical criterion call."""
    p = popmax if popmax is not None else af
    if not p:
        # Only reachable on the branch where the gnomAD record WAS found, so absence is
        # not ours to claim here — the no-allele-count shape is handled by the caller.
        return "frequency not reported in gnomAD v4.1"
    # ONE unit for the popmax value everywhere (audit P2a): a percentage, 3 s.f.
    pct = f"popmax {p * 100:.3g}%" + (f", {ancestry}" if ancestry else "")
    if p >= 0.05:
        return f"common ({pct}) — too common for a highly-penetrant pathogenic allele"
    if p >= 0.01:
        return f"low-frequency ({pct})"
    if p >= 1e-3:
        return f"rare ({pct})"
    if p >= 1e-4:
        return f"ultra-rare ({pct})"
    return f"very rare ({pct})"


def _sci(x):
    return f"{x:.1e}"


def gnomad_for(rsid):
    """Population-frequency read from the dbSNP inline global frequency (fallback
    when no coordinate is available). Absence is itself a signal."""
    if not rsid:
        return None
    try:
        d = map_all(rsid, ">>dbsnp")
    except Exception:
        # A failed fetch is not an absence, and must not surface as a 500 either.
        note_fetch_failure()
        return None
    if not d:
        return None
    freq = (d[0].get("gnomad_frequency") or "").strip()
    # Three states, not two. An EMPTY string means dbSNP carries no gnomAD frequency for
    # this rsID; "0" means it carries an explicit zero. Collapsing them made 22.6% of
    # pathogenic/LP pages assert "absent from gnomAD" — an ACMG PM2-supporting rarity
    # claim, repeated into the meta description and the JSON-LD FAQ — from a field that
    # was simply never populated.
    unknown = freq == ""
    absent = freq in ("0", "0.0")
    # Return the SAME key set as the coordinate path (gnomad_frequency) — a divergent
    # shape here crashed the variant template on every fallback record with a frequency
    # (Jinja: a missing key is Undefined, and `Undefined is not none` is True).
    return {"frequency": freq, "af": _f(freq), "absent": absent, "unknown": unknown,
            "popmax": None, "ancestry": None, "faf": None, "faf95": None, "faf99": None,
            "faf95_exomes": None, "faf99_exomes": None,
            "ac": None, "an": None, "ac_grpmax": None, "an_grpmax": None,
            "populations": {},
            "is_common": (d[0].get("is_common") == "true"),
            "band": ("no gnomAD frequency available for this variant" if unknown
                     else _freq_band(freq, absent)), "source": "dbSNP/gnomAD"}


def _freq_band(freq, absent):
    if absent:
        return "absent from gnomAD"
    try:
        f = float(freq)
    except ValueError:
        return "present in gnomAD"
    if f < 1e-4:
        return f"ultra-rare (gnomAD MAF {freq})"
    if f < 1e-3:
        return f"rare (gnomAD MAF {freq})"
    if f < 1e-2:
        return f"low-frequency (gnomAD MAF {freq})"
    return f"common (gnomAD MAF {freq})"


# ── derived analyses ─────────────────────────────────────────────────────────
def submitter_consensus(submissions):
    """Agreement among ClinVar submitters — from submissions[]. Returns a small
    dict {n, breakdown, verdict} or None."""
    calls = [(s.get("classification") or "").strip() for s in submissions if s.get("classification")]
    if not calls:
        return None
    bd = Counter(calls)
    top, topn = bd.most_common(1)[0]
    if len(bd) == 1:
        verdict = f"unanimous ({topn}/{len(calls)} {top})"
    else:
        parts = ", ".join(f"{n} {c}" for c, n in bd.most_common())
        verdict = f"conflicting ({parts})"
    return {"n": len(calls), "breakdown": dict(bd), "verdict": verdict}


# phyloP bands. ACGS 2024 operationalises BP7's conservation clause as "not highly
# conserved regions are those with e.g. PhyloP score < 0.1", which is the only published
# cut available here, so it is the one used rather than an invented midpoint. The old
# chain labelled everything in (-2, 2) "moderately conserved position" — including
# phyloP -0.8, where GERP and phastCons both say the opposite, on 2,193 pathogenic/LP
# records. A negative phyloP is acceleration, not moderate conservation.
def conservation_note(p, weighted):
    """Label a phyloP value. `weighted` marks the non-missense branch, where conservation
    is the single ACMG-weighted computational signal and so carries the PP3-type note."""
    if p >= 2:
        return "highly conserved position (PP3-type support)" if weighted else "highly conserved"
    if p <= -2:
        return "fast-evolving / accelerated position"
    if p >= 0.1:
        return "weakly conserved position"
    return "not a conserved position (phyloP < 0.1, ACGS BP7 cut)"


def _not_voting(indeterminate, unscored):
    """Phrase why predictors are out of the vote, keeping the two reasons apart.

    "is indeterminate" for a tool that returned a score pointing neither way, "makes no
    call" only for a tool with no score at all. The distinction is visible to the reader:
    an indeterminate tool still has a value on the card, so describing it as silent
    contradicts the row right above."""
    bits = []
    if indeterminate:
        bits.append(f"{_and_list(indeterminate)} "
                    f"{'is' if len(indeterminate) == 1 else 'are'} indeterminate")
    if unscored:
        bits.append(f"{_and_list(unscored)} "
                    f"make{'s' if len(unscored) == 1 else ''} no call")
    return " and ".join(bits)


def _and_list(xs):
    """["a"] -> "a"; ["a","b"] -> "a and b"; ["a","b","c"] -> "a, b and c"."""
    xs = list(xs)
    return xs[0] if len(xs) == 1 else " and ".join([", ".join(xs[:-1]), xs[-1]]) if xs else ""


def concordance(classification, am, gnomad, spliceai=None, conservation=None, revel=None, saprot=None):
    """Cross-source concordance readout: do the computational predictors agree with
    ClinVar? Returns {lines, verdict, flags}. ClinGen-SVI framing: in-silico
    predictors are NOT independent, so exactly ONE calibrated tool carries the
    ACMG weight — AlphaMissense for missense, conservation for non-missense — and
    REVEL (+ conservation, on missense) is shown as an AGREEMENT signal, never an
    additive vote. Population rarity is shown but never counted (audit P2). Never a
    clinical determination."""
    cls = (classification or "").lower()
    clinvar_path = "pathogenic" in cls and "conflict" not in cls
    clinvar_vus = "uncertain" in cls
    clinvar_benign = "benign" in cls and "conflict" not in cls
    lines, flags, agree, total, consensus, verdict_kind = [], [], 0, 0, None, None
    am_call, abstained, indeterminate, unscored = None, [], [], []

    if am:
        amclass, amscore = am.get("class"), am.get("score")
        # AlphaMissense makes a THREE-way call. 'ambiguous' is an ABSTENTION — the tool
        # declined to call this variant — and must never be read as a tolerated vote.
        # Collapsing it to `== "likely_pathogenic"` made REVEL and SaProt "agree with" a
        # call that was never made, and let the consensus claim "all 3 predictors call
        # this tolerated" on pathogenic variants (~2,700 of which carried a severity-3
        # disagreement flag built on that phantom vote).
        am_call = (True if amclass == "likely_pathogenic"
                   else False if amclass == "likely_benign" else None)
        am_path = am_call is True
        if am_call is not None:
            total += 1
        pretty = (amclass or "").replace("_", " ")
        if clinvar_path and am_path:
            agree += 1
            lines.append(f"AlphaMissense **{pretty}** ({amscore}) — concordant with the pathogenic call")
        elif clinvar_path and am_call is False:
            flags.append("AlphaMissense predicts likely-benign")
            lines.append(f"AlphaMissense **{pretty}** ({amscore}) — ⚠ discordant with the pathogenic call")
        elif am_call is None:
            lines.append(f"AlphaMissense **{pretty}** ({amscore}) — no call either way")
        else:
            lines.append(f"AlphaMissense **{pretty}** ({amscore})")
        # REVEL — an AGREEMENT check on AlphaMissense (NOT a second vote; ClinGen SVI).
        # Where either tool abstained there is nothing to agree with, so REVEL is
        # reported on its own rather than against an absent call.
        if revel:
            if am_call is None or revel["direction"] == "indeterminate":
                lines.append(f"REVEL {revel['score']} ({revel['band']})")
            else:
                rel = "agrees with" if (revel["direction"] == "pathogenic") == am_call else "differs from"
                lines.append(f"REVEL {revel['score']} ({revel['band']}) — {rel} AlphaMissense")
        # SaProt — orthogonal (ClinVar-independent) protein-language-model opinion,
        # also an agreement signal (not additive). Raw LLR surfaced; the ClinVar-
        # calibrated -10.0 cut divides the damaging/tolerated *read* only.
        if saprot:
            read = "damaging" if saprot["damaging"] else "tolerated"
            if am_call is None:
                lines.append(f"SaProt LLR {saprot['llr']:g} ({read})")
            else:
                rel = "agrees with" if saprot["damaging"] == am_call else "differs from"
                lines.append(f"SaProt LLR {saprot['llr']:g} ({read}) — {rel} AlphaMissense")
        # In-silico CONSENSUS — descriptive agreement of the independent missense
        # predictors (do they concur?). NOT additive ACMG evidence (ClinGen SVI).
        # Only tools that actually made a call are counted; the ones that abstained are
        # named, so the readout can never imply a unanimity that excluded a silent tool.
        preds = [("AlphaMissense", am_call)] if am_call is not None else []
        if revel and revel["direction"] != "indeterminate":
            preds.append(("REVEL", revel["direction"] == "pathogenic"))
        if saprot:
            preds.append(("SaProt", saprot["damaging"]))
        # SaProt goes dark for a whole PROTEIN, not just a variant: it is structure-aware,
        # and AlphaFold DB's human proteome release excluded sequences longer than 2,700
        # residues, so 182 genes with scored missense -- TTN, BRCA2, ATM, APC, RYR1, DMD --
        # have no SaProt at all (289,227 variants, 11.9% of the AlphaMissense-covered set).
        # Omitted from this list it was INVISIBLE: no table row, no mention in the
        # consensus, while the note under the card still told the reader SaProt was one of
        # the agreement signals. Named here, a silent third tool can never pass for a
        # consenting one.
        # TWO different claims, which must not render as one phrase. AlphaMissense and
        # REVEL are only ever listed here when they DID score the variant and the score
        # points neither way (AM class 'ambiguous'; REVEL inside its indeterminate band) --
        # both branches above are already inside `if am:` / `if revel:`. SaProt is listed
        # when there is no score at all. Calling all three "makes no call" put "REVEL
        # makes no call" in the consensus tile directly above a card row reading
        # "REVEL 0.636 (indeterminate)": the reader can see both and only one can be true.
        # Found on ush2a-p-pro1490his.
        indeterminate += [n for n, out in (("AlphaMissense", am_call is None),
                                           ("REVEL", bool(revel) and revel["direction"] == "indeterminate"))
                          if out]
        unscored += ["SaProt"] if not saprot else []
        abstained += indeterminate + unscored
        if len(preds) >= 2:
            n_dmg = sum(1 for _, d in preds if d)
            names = ", ".join(n for n, _ in preds)
            alln = "both" if len(preds) == 2 else "all"
            # NAME the tools. "both scoring predictors call this tolerated" was true but
            # made the reader work out which two, from a card of up to thirteen rows —
            # and "scoring" only hinted that a third had sat out. Saying "REVEL and SaProt
            # both call this tolerated; AlphaMissense makes no call" needs no decoding.
            if n_dmg == len(preds):
                summary = f"{_and_list([n for n, _ in preds])} {alln} call this damaging"
            elif n_dmg == 0:
                summary = f"{_and_list([n for n, _ in preds])} {alln} call this tolerated"
            else:
                dmg = _and_list([n for n, d in preds if d])
                tol = _and_list([n for n, d in preds if not d])
                n_tol = len(preds) - n_dmg
                summary = (f"{dmg} call{'s' if n_dmg == 1 else ''} this damaging; "
                           f"{tol} do{'es' if n_tol == 1 else ''} not")
            if abstained:
                summary += "; " + _not_voting(indeterminate, unscored)
            # `unanimous` says the predictors agree WITH EACH OTHER. It must not drive
            # the styling on its own: a unanimous "tolerated" against a Likely pathogenic
            # ClinVar call was rendered in the agreement colour, which reads as "all fine"
            # on exactly the page where the evidence conflicts. `stance` is the relation
            # to the clinical call, which is what a reader takes a colour to mean.
            unanimous = n_dmg in (0, len(preds))
            lean_damaging = n_dmg == len(preds)
            if not unanimous:
                stance = "mixed"
            elif clinvar_path:
                stance = "concordant" if lean_damaging else "discordant"
            elif clinvar_benign:
                stance = "concordant" if not lean_damaging else "discordant"
            else:
                # VUS or conflicting: ClinVar has made no settled call, so there is
                # nothing for the predictors to be concordant WITH.
                stance = "neutral"
            consensus = {"n_damaging": n_dmg, "total": len(preds),
                         "names": names, "summary": summary,
                         "unanimous": unanimous, "stance": stance,
                         "abstained": abstained,
                         "indeterminate": indeterminate, "unscored": unscored}
            lines.append(f"→ **In-silico consensus:** {summary}")
    else:
        lines.append("**Missense predictors (AlphaMissense/REVEL/SaProt) do not apply** to this "
                     "variant type — they score amino-acid substitutions only. For non-missense "
                     "variants the computational signal comes from conservation"
                     + (" and, for splice-region changes, SpliceAI"
                        if spliceai_scored(spliceai) else "")
                     + " (below), not from a missing predictor score.")

    if spliceai_scored(spliceai):
        # spliceai is now always a dict carrying a status; only a real score belongs here,
        # and legacy records (score, no status) must keep working until they are rebuilt.
        # SpliceAI is a descriptive AGREEMENT signal for splice-region variants, NOT an additive
        # vote. For a non-missense variant the single calibrated tool is conservation (below), so
        # SpliceAI does not increment the concordance counter. (It is only surfaced at delta >= 0.2,
        # i.e. it always predicts a splice-altering effect; counting it both double-counted with
        # conservation on splice variants and let it only ever confirm — never dissent from — a
        # pathogenic call. It is now described and its agreement noted, without being counted.)
        effect = (spliceai.get('effect') or '').replace('_', ' ')
        if clinvar_path:
            note = "consistent with the pathogenic call"
        elif clinvar_vus:
            note = "a splice-altering prediction on an uncertain variant — a signal for review"
        else:
            note = "a splice-altering prediction the current classification does not reflect"
        try:
            _sc = f"{float(spliceai.get('score')):.2f}"
        except (TypeError, ValueError):
            _sc = spliceai.get("score")
        lines.append(f"SpliceAI predicts **{effect}** (Δ {_sc}) — {note}")

    if conservation and conservation.get("phylop") is not None:
        p, gerp, pc = conservation["phylop"], conservation.get("gerp"), conservation.get("phastcons")
        conserved = p >= 2
        detail = ("phyloP %g" % p) + (", GERP %g" % gerp if gerp is not None else "") \
            + (", phastCons %g" % pc if pc is not None else "")
        if not am:
            # non-missense/splice/intronic: conservation IS the primary computational
            # signal (AlphaMissense/REVEL are missense-only) → it carries the weight.
            total += 1
            if conserved and clinvar_path:
                agree += 1
            lines.append(f"Conservation: {detail} — {conservation_note(p, True)}")
        else:
            # missense: conservation is an agreement check on AlphaMissense (not counted).
            # It can only "agree" with a call that was made, and with a likely-benign call
            # a conserved position DIFFERS — the old wording said "agrees" for both.
            # Same bands as the non-missense branch — phyloP 1.9 used to read "low
            # conservation" here and "moderately conserved" there, from one threshold.
            note = conservation_note(p, False)
            if conserved and am_call is not None:
                note += " (agrees)" if am_call else " (differs from AlphaMissense)"
            lines.append(f"Conservation: {detail} — {note}")

    # Population frequency — it still raises the "common in gnomAD" disagreement FLAG
    # (which feeds the verdict), but it no longer contributes a prose line here. The
    # dedicated population-frequency block renders it on both surfaces with the ancestry
    # breakdown and FAF95; repeating it in the concordance readout stated the same figure
    # twice in the .md twin, in two different formats.
    if gnomad and gnomad.get("is_common"):
        flags.append(gnomad.get("band", "common in gnomAD"))

    if flags:
        verdict = "Evidence sources **disagree** — " + "; ".join(flags)
    elif total == 0 and consensus:
        # The one ACMG-weighted tool abstained, but the others did score it. Say so
        # plainly instead of going silent, and mark it descriptive (ClinGen SVI, §8).
        verdict = (f"AlphaMissense makes no call; {consensus['summary']} — descriptive only")
    elif total == 0 and abstained:
        # Both calibrated missense tools declined (AlphaMissense is ambiguous on 10.4% of
        # the missense it scores, and REVEL is indeterminate on 39.7% of those). Too few
        # predictors remain to state agreement, so name the tools that went quiet —
        # omitting the verdict silently reads as missing data rather than as a tool
        # declining to call, which is a materially different thing.
        # _and_list, not " and ".join: now that SaProt is named, three tools can go quiet
        # at once and "AlphaMissense and REVEL and SaProt" is not a sentence.
        verdict = (f"{_not_voting(indeterminate, unscored)} here — "
                   "the available evidence is described below")
    elif total == 0:
        verdict = None
    elif agree == total and clinvar_path:
        verdict = (f"{agree} independent predictor{'s' if agree != 1 else ''} "
                   "**concordant** with the ClinVar classification")
    elif clinvar_vus and consensus and consensus.get("unanimous"):
        # VUS triage (§8): ClinVar has no definitive call, so there is nothing to be
        # concordant WITH — instead surface where the independent predictors unanimously
        # lean. Explicitly NOT a reclassification; a signal for prioritising review.
        lean = "damaging" if consensus["n_damaging"] else "tolerated"
        verdict = (f"ClinVar classifies this **uncertain**; the computational predictors "
                   f"unanimously lean **{lean}** — a triage signal, not a reclassification")
        verdict_kind = "triage"
    else:
        verdict = "Mixed / partial computational evidence (see below)"
    # The template used to decide this line's colour by testing `'triage' in verdict` —
    # presentation keyed on an incidental substring of its own prose, so a reworded
    # verdict would silently restyle. The branch that produces it says so instead.
    return {"lines": lines, "verdict": verdict, "flags": flags, "consensus": consensus,
            "verdict_kind": verdict_kind}


def refresh_record(rec):
    """Re-derive every pickled readout that is a pure function of the record's own
    stored fields, before anything renders or classifies it.

    This is the one entry point deliberately: there are three of these now, each with
    its own set of call sites, and the first round of this work shipped with index.py
    still reading a stale concordance — the single site that PERSISTS its answer. One
    function to call means a new caller cannot pick up two of the three.

    All three are lookup-free, which is what lets a correction reach the 4.12M records
    already on disk without an 18,792-gene rebuild.
    """
    refresh_concordance(rec)
    refresh_frequency(rec)
    refresh_splice_agreement(rec)
    refresh_consequence(rec)
    refresh_plain(rec)
    return rec


def refresh_plain(rec):
    """Recompute `rec["plain"]` from the record's own stored fields.

    `plain_summary()` is pickled at build time, so without this a correction to its
    wording would reach a page only after an 18,792-gene rebuild — the same trap
    `refresh_concordance` exists for. The wording is not cosmetic: the sentence used
    to read "and is linked to <condition>", which turns a condition ClinVar files the
    variant UNDER into a claim that the variant CAUSES it (§8: describe the record's
    evidence, never assert more than it does).

    Runs after refresh_concordance, whose flags calibrate the confidence phrasing.
    Pure: reads only keys the record already carries. Mutates in place.
    """
    rec["plain"] = plain_summary(rec)
    return rec


def refresh_consequence(rec):
    """Drop a stored consequence/lof_context that the HGVS grammar no longer supports.

    The typing of a stop codon that stayed a stop (p.Ter761=, p.Met1=) was wrong: it
    read as stop-loss with lof=True, so lof_context asserted a loss-of-function disease
    mechanism and disagreement_flag could side against ClinVar on the strength of it.
    567 records carry that claim on disk.

    It settles ONE class and leaves every other record alone: a protein the variant
    does not change. That restriction is what lets it live here. lof_context() needs
    the gene's exon model, which is not one of the record's own stored fields, so
    re-deriving the typing in general would not be lookup-free. For this class the
    answer needs no exons at all -- the consequence is a pure function of hgvs_p, and
    lof is False, so lof_context() returns None at its first guard whatever the exon
    model would have said. Nothing is invented and nothing else is touched.

    It both corrects and fills: the 611 records that stored stop-loss or stop-gain get
    the right label, and the ~669k that stored nothing get one for the first time, so
    the two cannot disagree about what a synonymous page says.

    Mutates in place, once per record per process.
    """
    if rec.get("_cons_fresh"):
        return rec.get("consequence")
    rec["_cons_fresh"] = True
    cons = molecular_consequence(rec)
    if (cons or {}).get("type") == "synonymous":
        rec["consequence"] = cons
        rec["lof_context"] = None
    return rec.get("consequence")


def refresh_splice_agreement(rec):
    """Recompute `rec["splice_agreement"]` from the stored spliceai/pangolin blocks."""
    if not rec.get("_sag_fresh"):
        rec["splice_agreement"] = splice_agreement(rec.get("spliceai"), rec.get("pangolin"))
        rec["_sag_fresh"] = True
    return rec["splice_agreement"]


def refresh_frequency(rec):
    """Correct a stored gnomad block that asserts an absence it cannot support.

    Unlike the concordance readout, the frequency block cannot be recomputed at render
    time — `gnomad_frequency()` needs a lookup. But both bad shapes are identifiable
    from the stored dict alone, so the correction is pure and reaches the records
    already on disk without a rebuild:

      · source gnomAD v4.1, found (absent False), yet af/ac/popmax all absent while AN
        is set. Coverage known, allele count not published. Was rendering "absent from
        gnomAD v4.1" beside a tile reading "Rare" — one of the two necessarily untrue.
      · source dbSNP/gnomAD with an EMPTY frequency string and absent True. dbSNP
        carries no gnomAD frequency for the rsID; an explicit "0" still counts as a
        real zero and is left alone.

    Mutates in place, once per record per process.
    """
    g = rec.get("gnomad")
    if not g or g.get("_freq_fresh"):
        return g
    g["_freq_fresh"] = True
    src, freq = g.get("source"), g.get("frequency")
    no_count = not g.get("af") and not g.get("ac") and g.get("popmax") is None
    # A chrM record that says "absent" is stating OUR gap as the variant's absence:
    # gnomAD v4.1 has a mitochondrial callset, with its own schema, that our release does
    # not carry. Corrected here rather than only in gnomad_frequency() so the 3,072 pages
    # already on disk stop asserting it without waiting for a rebuild. MT-ND4 m.11984T>C
    # is the worked case: gnomAD has it at ac_hom 55, ac_het 1 in 56,431 alleles.
    if g.get("absent") and _is_mito(rec.get("coordinate") or rec.get("chromosome")):
        g["absent"] = False
        g["unknown"] = True
        g["band"] = "gnomAD v4.1's mitochondrial callset is not in our release"
        return g
    if src == "gnomAD v4.1" and not g.get("absent") and no_count:
        an = g.get("an")
        g["unknown"] = True
        g["band"] = (f"no allele count reported in gnomAD v4.1 (AN {an:,})" if an
                     else "no allele count reported in gnomAD v4.1")
    elif src == "dbSNP/gnomAD" and g.get("absent") and freq in (None, ""):
        g["absent"] = False
        g["unknown"] = True
        g["band"] = "no gnomAD frequency available for this variant"
    else:
        g.setdefault("unknown", False)
    return g


def refresh_concordance(rec):
    """Recompute `rec["concordance"]` from the record's own stored predictor fields.

    `concordance()` is a pure function of seven keys the record already carries
    (classification, alphamissense, gnomad, spliceai, conservation, revel, saprot),
    so it costs no lookups and is safe to run at render time. That is the point: the
    readout is built at collect time and pickled, so without this a correction to the
    wording or to the vote arithmetic would only reach a page after a full 18,792-gene
    rebuild. Mutates the record in place and runs once per record per process.
    """
    if not rec.get("_conc_fresh"):
        rec["concordance"] = concordance(
            rec.get("classification"), rec.get("alphamissense"), rec.get("gnomad"),
            rec.get("spliceai"), rec.get("conservation"), rec.get("revel"), rec.get("saprot"))
        rec["_conc_fresh"] = True
    return rec["concordance"]


# Category order for the /disagreements browse view (higher = surfaced first).
DISAGREEMENT_CATEGORIES = ("predictor_vs_clinvar", "resolves_conflicting",
                           "lof_resolves_conflicting", "vus_predictors_lean",
                           "predictors_split")


def disagreement_flag(rec):
    """Classify a record's evidence disagreement for the /disagreements browse view,
    from the ALREADY-computed concordance (no new biobtree lookups). Returns
    {category, label, reason, severity} or None.

    The three disagreements no competitor surfaces (benchmark 2026-07):
      predictor_vs_clinvar     — a pathogenic/LP ClinVar call the predictors lean against
                                 (AlphaMissense — the ACMG-weighted tool — calls benign, or
                                 the in-silico consensus is majority-tolerant)
      resolves_conflicting     — ClinVar 'conflicting', but the missense predictors agree
      lof_resolves_conflicting — ClinVar 'conflicting', but it's a predicted loss-of-function
                                 change in a LoF-intolerant gene (the non-missense analog)
      predictors_split         — the independent predictors disagree with each other

    Descriptive only — a QC signal, NOT a reclassification (ClinGen SVI, variant.sh §8)."""
    # Classifies the readout the record carries; it does NOT rebuild it. Callers that
    # render a possibly-stale pickled record call refresh_concordance() first — keeping
    # that out of here leaves the category routing a pure function of the readout.
    c = rec.get("concordance") or {}
    cons = c.get("consensus") or {}
    abst = cons.get("abstained") or []
    total = cons.get("total") or 0
    n_dmg = cons.get("n_damaging") or 0
    cls = (rec.get("classification") or "").lower()
    is_path = "pathogenic" in cls and "conflict" not in cls
    is_conf = "conflict" in cls
    is_vus = "uncertain" in cls
    am_benign = any("likely-benign" in f for f in (c.get("flags") or []))

    if is_path and (am_benign or (total and n_dmg * 2 < total)):
        detail = cons.get("summary") if total else "AlphaMissense predicts likely-benign"
        # When the ACMG-weighted tool itself abstained, the remaining predictors can still
        # lean against the clinical call — but that is weaker, and the flag must name the
        # tool that declined rather than implying the full panel dissented.
        am_out = "AlphaMissense" in abst and not am_benign
        tail = " (AlphaMissense ambiguous)" if am_out else ""
        return {"category": "predictor_vs_clinvar", "label": "Predictors vs ClinVar",
                "reason": f"ClinVar {rec.get('classification')}, but {detail}{tail}",
                "severity": 2 if am_out else 3}
    if is_conf and total >= 2 and cons.get("unanimous"):
        return {"category": "resolves_conflicting", "label": "Predictors agree, ClinVar conflicts",
                "reason": f"ClinVar conflicting; {cons.get('summary')} — a QC flag, not a reclassification",
                "severity": 2}
    # non-missense: a predicted-LoF change in a LoF-intolerant gene is a mechanism-based
    # resolving signal on a conflicting call (brings the non-missense half into the QC view).
    lof = rec.get("lof_context")
    if is_conf and lof and lof.get("lof_disease_gene"):
        why = ("a gene with sufficient ClinGen haploinsufficiency evidence"
               if lof.get("haploinsufficient") else "a LoF-intolerant gene")
        nmd = " (verify NMD-escape for C-terminal truncations)" if lof.get("nmd_caveat") else ""
        return {"category": "lof_resolves_conflicting", "label": "Predicted LoF vs a conflicting call",
                "reason": f"ClinVar conflicting; predicted {lof['label']} in {why}{nmd} — flagged for review",
                "severity": 2}
    # VUS with a unanimous predictor lean — the highest-value new triage class (Phase 2).
    # ClinVar has no definitive call; the independent predictors all point one way. A
    # prioritisation signal for review, explicitly NOT a reclassification (ClinGen SVI, §8).
    if is_vus and total >= 2 and cons.get("unanimous"):
        lean = "damaging" if n_dmg else "tolerated"
        tail = (" (" + ", ".join(f"{n} ambiguous" for n in abst) + ")") if abst else ""
        return {"category": "vus_predictors_lean", "label": "Predictors lean, ClinVar uncertain",
                "reason": f"ClinVar uncertain significance; {cons.get('summary')} ({lean}){tail} "
                          "— a triage signal, not a reclassification", "severity": 2}
    if total >= 2 and not cons.get("unanimous"):
        return {"category": "predictors_split", "label": "Predictors split",
                "reason": cons.get("summary"), "severity": 1}
    return None


# ── Batch 3: per-gene context (fetched once per gene, cached in ctx) ─────────
def gene_context(hgnc_id, gene_symbol=None):
    """ACMG-adjacent gene block: gnomAD constraint + ClinGen dosage + gene-disease
    validity + inheritance (GenCC/validity). Fetched once per gene."""
    con = map_all(hgnc_id, ">>hgnc>>gnomad_constraint")
    constraint = None
    if con:
        c = con[0]
        # Guard: the >>gnomad_constraint edge can return a DIFFERENT gene's row — e.g. RMRP
        # (an ncRNA with no gnomAD constraint) yields NME1's LOEUF/pLI (benchmark 2026-07).
        # gnomAD constraint is protein-coding only; only trust an exact gene-symbol match.
        row_gene = (c.get("gene_symbol") or "").strip().upper()
        if not gene_symbol or (row_gene and row_gene == gene_symbol.strip().upper()):
            constraint = {"pli": c.get("pli"), "loeuf": c.get("loeuf"), "mis_z": c.get("mis_z")}
    dos = map_all(hgnc_id, ">>hgnc>>clingen_dosage")
    dosage = ({"haplo": dos[0].get("haplo_score"), "triplo": dos[0].get("triplo_score")}
              if dos else None)
    validity = [{"disease": v.get("disease_label"), "moi": v.get("moi"),
                 "classification": v.get("classification")}
                for v in map_all(hgnc_id, ">>hgnc>>clingen_gene_validity") if v.get("disease_label")]
    inh = []
    for g in map_all(hgnc_id, ">>hgnc>>gencc"):
        t = (g.get("moi_title") or "").strip()
        if t and t not in inh:
            inh.append(t)
    return {"constraint": constraint, "dosage": dosage, "validity": validity[:4],
            "inheritance": inh}


# Meaningful UniProt feature types → a human phrase ('{d}' = the description).
_UF_KEEP = {
    "domain": "the {d} domain", "region of interest": "the '{d}' region",
    "binding site": "a binding site", "active site": "an active site",
    "modified residue": "a modified residue ({d})", "helix": "an α-helix",
    "strand": "a β-strand", "turn": "a turn", "motif": "the {d} motif",
    "zinc finger": "a zinc-finger region", "metal binding": "a metal-binding site",
    "dna-binding region": "a DNA-binding region", "site": "a functional site ({d})",
    "nucleotide binding region": "a nucleotide-binding region",
    "cross-link": "a cross-link site", "disulfide bond": "a disulfide bond",
    "sequence variant": "a UniProt-annotated variant site ({d})",
    # Membrane topology. The type string is "transmembrane region", NOT "transmembrane":
    # _UF_KEEP is an exact lowercase match, so the shorter spelling silently keeps nothing.
    # UniProt describes each of these only as "helical" and does not NUMBER them, so the
    # phrase cannot say "TM4" -- that would be us counting intervals, and literature TM
    # numbering does not reliably follow UniProt's order. The interval carries the detail.
    "transmembrane region": "a transmembrane helix",
    # "cytoplasmic" / "extracellular" / "lumenal", straight from UniProt's description.
    "topological domain": "the {d} side of the membrane",
}


def gene_structure(hgnc_id):
    """PDB structures + AlphaFold confidence + parsed UniProt feature intervals
    (for per-residue structural context). Fetched once per gene."""
    pdb = [{"id": p.get("id"), "title": p.get("title"), "method": p.get("method"),
            "resolution": p.get("resolution")}
           for p in map_all(hgnc_id, ">>hgnc>>uniprot>>pdb")]
    af = map_all(hgnc_id, ">>hgnc>>uniprot>>alphafold")
    # `acc` is the UniProt accession, which the alphafold row already carries as its id.
    # Keeping it is what lets a page link to the model: the accession otherwise only
    # exists on records that have an AlphaMissense score, i.e. missense ones.
    # NB: that row's `sequence_length` is NOT the protein length (reported upstream,
    # systematically ~7.8x too large), so it is deliberately not read here.
    alphafold = ({"plddt": af[0].get("global_metric"),
                  "frac_high": af[0].get("fraction_plddt_very_high"),
                  "acc": af[0].get("id")} if af else None)
    intervals = []
    for f in map_all(hgnc_id, ">>hgnc>>uniprot>>ufeature", cap=60):
        t = (f.get("type") or "").strip().lower()
        if t not in _UF_KEEP:
            continue
        try:
            b, e = int(f.get("location_begin")), int(f.get("location_end"))
        except (TypeError, ValueError):
            continue
        intervals.append({"type": t, "desc": (f.get("description") or "").strip(),
                          "begin": b, "end": e})
    return {"pdb": pdb, "alphafold": alphafold, "intervals": intervals}


def gene_mavedb(hgnc_id):
    """{hgvs_pro: [{score, score_set, title, license}]} of the gene's MaveDB
    multiplexed functional-assay measurements, fetched once per gene. Empty for
    most genes (only MAVE-assayed genes carry scores). score_set_title is looked
    up once per score set (it's not in the lite map projection)."""
    from collections import defaultdict
    from sugibiobtree import entry
    by_hgvs, rep = defaultdict(list), {}
    for x in map_all(hgnc_id, ">>hgnc>>mavedb", cap=200):
        hp, ss = x.get("hgvs_pro"), x.get("score_set")
        if hp and ss and x.get("score") is not None:
            by_hgvs[hp].append({"score": x["score"], "score_set": ss,
                                "license": x.get("license")})
            rep.setdefault(ss, x.get("id"))
    titles = {}
    for ss, rid in rep.items():
        if rid:
            a = (entry(rid, "mavedb") or {}).get("Attributes") or {}
            m = a.get("Mavedb") or (next(iter(a.values()), {}) if a else {})
            titles[ss] = (m or {}).get("score_set_title")
    for lst in by_hgvs.values():
        for r in lst:
            r["title"] = titles.get(r["score_set"])
    return dict(by_hgvs)


def mavedb_for(hgvs_p, cache):
    """Deduped MaveDB assay measurements for a variant's protein change (one row
    per score set), or None."""
    rows_ = (cache or {}).get(hgvs_p)
    if not rows_:
        return None
    seen, out = set(), []
    for r in rows_:
        if r["score_set"] not in seen:
            seen.add(r["score_set"])
            out.append(r)
    return out[:6]


def gene_spliceai(hgnc_id):
    """The gene's SpliceAI predictions, indexed two ways:
        by_allele: {"chr:pos:ref:alt": {effect, score, ds_*, ds_*_masked}}
        by_pos:    {"chr:pos": [{ref, alt, effect, score, ds_*, ds_*_masked}, ...]}
        masked_loaded: whether the masked deltas are populated at all (see below)

    The by-position index exists so that a variant whose own allele is missing is
    distinguishable from one SpliceAI never scored — we used to render nothing in both
    cases, which reads as "no splice signal". Measured on BRCA1 (Oct 2026): 1,315
    scored positions, 272 of them carrying all three alternate alleles. The alleles
    that are missing are not a gap in the release — they are the ones whose deltas
    fell below the 0.2 reporting threshold, which is why that case can now be stated
    as negative evidence. The index is free: built from keys we already fetch."""
    by_allele, by_pos = {}, {}
    masked_seen = False
    # uncapped: every variant's coordinate must resolve its SpliceAI score — a
    # 60-page cap would drop splice annotations on big genes. Once per gene (cached).
    for r in map_all(hgnc_id, ">>hgnc>>spliceai", cap=None):
        cid = r.get("id")
        if cid and r.get("score"):
            hit = {"effect": r.get("effect"), "score": r.get("score")}
            for k in _SPLICEAI_DELTA_LABEL:
                hit[k] = _f(r.get(k))
                mv = _f(r.get(k + "_masked"))
                hit[k + "_masked"] = mv
                if mv:
                    masked_seen = True
            by_allele[cid] = hit
            parts = cid.split(":")
            if len(parts) == 4:
                by_pos.setdefault(":".join(parts[:2]), []).append(
                    {"ref": parts[2], "alt": parts[3], **hit})
    # Whether the masked deltas are POPULATED, which is not the same as present.
    # Verified 2026-10-13: prod served all four masked keys for every one of PTEN's
    # 1,851 scored variants with the value 0.00, while dev served the real figures —
    # same version, same commit, same last_built. Reading the keys' presence as
    # evidence would have rendered "masked predicts no effect" on every splice
    # readout on the site. Genuine data has non-zero masked deltas somewhere in a
    # gene (dev PTEN: 1,156 of 1,851), unpopulated data has none at all, so one
    # non-zero value anywhere in the gene is the discriminator. Costs nothing — it
    # is read off rows already fetched — and starts working by itself once the data
    # lands, with no deploy.
    # The region the release actually covers for this gene, per chromosome, plus every
    # scored position in order. SpliceAI's precomputed release scores EVERY possible
    # single-nucleotide substitution across the transcripts it covers and only then keeps
    # the alleles whose largest delta reaches the reporting filter, so what we hold is one
    # contiguous interval sampled sparsely. (The interval is the TRANSCRIPT span, not the
    # gene body: the dataset's own data_version says "Ensembl MANE v1.4 SpliceAI
    # (SpliceAIv1.3.1), RAW+MASKED SNV merged (raw delta>=0.2), GRCh38". A MANE transcript
    # span is still one interval, which is all the bracket test needs, and deriving the
    # span from the records we actually hold means it IS that span rather than a guess
    # at it.) The lowest and highest position we hold a record for therefore bracket the
    # interval, which is what lets spliceai_for() tell "evaluated, every allele under the
    # filter" apart from "outside the scope".
    # Costs nothing: read off keys already fetched, and the cache is per-gene, never
    # pickled into a record.
    ordered = {}
    for key in by_pos:
        chrom, _, p = key.partition(":")
        try:
            ordered.setdefault(chrom, []).append(int(p))
        except ValueError:
            continue
    for ps in ordered.values():
        ps.sort()
    return {"by_allele": by_allele, "by_pos": by_pos, "masked_loaded": masked_seen,
            "span": {c: (ps[0], ps[-1]) for c, ps in ordered.items() if ps},
            "ordered_pos": ordered}


# ClinGen SVI calibration of SpliceAI (Walker et al., AJHG 2023;110:1046, PMID 37352859).
# Our release is pre-filtered at >=0.2, so in practice only the first band is reachable —
# the others are implemented so the readout is correct if that ever changes.
def spliceai_band(score):
    try:
        d = float(score)
    except (TypeError, ValueError):
        return None
    if d >= 0.2:
        return "SVI PP3-supporting (raw \u0394\u22650.2)"
    if d > 0.1:
        return "SVI: 0.1-0.2 uninformative"
    return "SVI BP4 band (raw \u0394\u22640.1)"


def spliceai_scored(sa):
    """True when this SpliceAI readout carries an actual score.

    Records pickled before spliceai_for() gained a status carry {effect, score} with no
    status at all, so a bare `status == "scored"` test silently dropped the SpliceAI line
    for every already-cached variant. Treat "has a score and no status" as scored."""
    if not isinstance(sa, dict):
        return False
    st = sa.get("status")
    return st == "scored" or (st is None and sa.get("score") is not None)


# The upstream release keeps only variants whose largest delta clears this, so an
# allele's ABSENCE from it is a statement about the allele, not a gap in our data.
# biobtree publishes the filter in each dataset's metadata (Oct 2026), so it is read
# from there; this value is only the fallback for when meta is unreachable. NOTE this
# is the RELEASE's reporting filter, which is a different thing from ClinGen SVI's
# calibrated 0.2 band boundary in spliceai_band() — they coincide numerically today
# and must not be driven from one constant.
_SPLICEAI_THRESHOLD = 0.2

_SPLICEAI_DELTA_LABEL = {"ds_ag": "acceptor gain", "ds_al": "acceptor loss",
                         "ds_dg": "donor gain", "ds_dl": "donor loss"}


def _spliceai_dp(coord, delta_key):
    """The dp_* offset for one delta, via entry(). None if unavailable.

    The map projection carries all eight deltas but not the four dp_* offsets, so the
    distance to the affected site still costs one entry(). It is now paid only where
    it earns its keep: when masked disagrees with raw, the distance is the explanation
    (a loss scored 10 bp from any annotated site is a cryptic-site artifact), and when
    masked agrees there is nothing to explain. Scored variants are a small share of the
    corpus and disagreements a share of those, so this is cheaper than the old
    unconditional hop while losing nothing a reader uses."""
    if not coord or not delta_key:
        return None
    a = _coord_entry(coord, "spliceai")
    if a is FETCH_ERROR or not a:
        return None
    try:
        return int(a.get("dp_" + delta_key[3:]))
    except (TypeError, ValueError):
        return None


def spliceai_for(coord, cache):
    """SpliceAI readout with an explicit STATUS, never a bare None.

    Absence of a score is not evidence of no splicing effect, and we used to render
    nothing for it — which reads as "no splice signal". Four states:

      scored        this exact allele is in the release; carries all four deltas
      snv_only      the variant is not a substitution. The release is built from a
                    SNV-only source file, so it can never hold this variant. New
                    state: until ClinVar carried ref/alt, an indel had no coordinate
                    and never reached this function at all.
      other_allele  this position IS scored, under a different alternate allele, so
                    this allele was evaluated and its deltas fell below the 0.2
                    reporting threshold — genuine negative evidence for this allele.
                    (The status name is historical; it used to be read as a gap in
                    our data. Legacy records on disk carry it, so it is kept.)
      below_threshold
                    no allele at this exact position is in the release, but the position
                    lies INSIDE the span the release covers for this gene, so it was
                    evaluated and every alternate allele fell under the 0.2 filter. Same
                    negative evidence as other_allele, reached without needing a scored
                    neighbouring allele at the identical position. See the derivation at
                    the foot of this function.
      absent        the position is in no record of the release AND lies outside the span
                    the release covers for this gene — so it may be outside the scored
                    scope or below threshold for every allele. Those two are
                    indistinguishable from here, so this one claims neither.
      not_loaded    the gene's SpliceAI index was never built for this page, so nothing
                    was looked up. Previously this also returned `absent`, which turned
                    "we did not look" into a statement about the release: BRCA1
                    c.4357+2T>A, a pathogenic canonical donor whose real readout is
                    donor_loss delta 0.99, rendered as "not assessed". It happens on the
                    whale fast path before a gene's pickle exists, and permanently for
                    variants served under a different gene's record (WRAP53 under TP53,
                    MT-ATP8 under MT-ATP6, OMG/EVI2A/EVI2B under NF1).

    Returns None only when the variant has no coordinate to look up with."""
    if not coord:
        return None
    # gene_spliceai() always returns a fully populated dict, empty maps included, so a
    # falsy cache means it was never built — never that the gene has no SpliceAI data.
    if not cache:
        return {"status": "not_loaded"}
    if coord_is_snv(coord) is False:
        return {"status": "snv_only"}
    by_allele = (cache or {}).get("by_allele")
    by_pos = (cache or {}).get("by_pos")
    if by_allele is None:                       # legacy flat {coord: hit} shape
        by_allele, by_pos = (cache or {}), None
    hit = by_allele.get(coord)
    if hit:
        out = dict(hit)
        out["status"] = "scored"
        out["band"] = spliceai_band(out.get("score"))
        # Dominant effect decided from the four RAW deltas, which the projection now
        # carries, so this costs nothing and no longer trusts a single stored label.
        ds = {k: out.get(k) for k in _SPLICEAI_DELTA_LABEL}
        scored = [k for k in ds if ds[k] is not None]
        best = max(scored, key=lambda k: ds[k]) if scored else None
        if best:
            out["dominant"] = _SPLICEAI_DELTA_LABEL[best]
            out["dominant_score"] = ds[best]
        # The masked release is what Ensembl VEP and the Broad lookup serve. Where it
        # disagrees with raw, that disagreement is the single most useful thing on the
        # row — but only claim it where the gene's masked deltas are actually
        # populated, because unpopulated zeros are indistinguishable from a genuine
        # "no effect" on any one variant.
        if (cache or {}).get("masked_loaded"):
            mx = max((out.get(k + "_masked") or 0.0) for k in _SPLICEAI_DELTA_LABEL)
            out["masked_max"] = mx
            out["masked_verdict"] = (
                "agrees" if mx >= dataset_threshold("spliceai", _SPLICEAI_THRESHOLD)
                else "no_effect")
        if best and out.get("masked_verdict") != "agrees":
            dp = _spliceai_dp(coord, best)
            if dp is not None:
                out["dominant_dp"] = dp
        return out
    pos = ":".join(str(coord).split(":")[:2])
    others = (by_pos or {}).get(pos) or []
    if others:
        best = max(others, key=lambda d: (_f(d.get("score")) or 0))
        return {"status": "other_allele", "effect": best.get("effect"),
                "score": best.get("score"), "ref": best.get("ref"), "alt": best.get("alt"),
                "threshold": dataset_threshold("spliceai", _SPLICEAI_THRESHOLD)}

    # Nothing at this exact position cleared the release's filter. That is only a GAP if
    # the position lies outside what the release covers for this gene -- and usually it
    # does not.
    #
    # The derivation. SpliceAI's precomputed release scores every possible single-
    # nucleotide substitution across the transcripts it covers, then keeps only the
    # alleles whose largest delta reaches 0.2. The covered region is therefore ONE
    # contiguous interval, sampled sparsely by the filter. So a position lying between the
    # lowest and the highest position we hold any record for in this gene is inside that
    # interval, SpliceAI did evaluate it, and the absence of all three alternate alleles
    # means all four deltas of each fell under 0.2 -- a prediction of no splicing effect
    # at this position, which is evidence, not a hole in our data.
    #
    # THE FILTER RULE IS NOT AN ASSUMPTION. biobtree publishes it in the dataset's own
    # metadata and dataset_threshold() reads the number out of it at runtime, so the page
    # follows upstream if they ever retune it (verified 2026-10-15):
    #
    #   threshold:    "reported only if max SpliceAI delta (DS_AG/AL/DG/DL) >= 0.2; a
    #                  variant absent from this dataset is below threshold (no predicted
    #                  splice effect), not 'not assessed'"
    #   keyScheme:    "chr:pos:ref:alt"
    #   data_version: "Ensembl MANE v1.4 SpliceAI (SpliceAIv1.3.1), RAW+MASKED SNV merged
    #                  (raw delta>=0.2), GRCh38; indels pending a valid public source"
    #
    # keyScheme settles the question the inference actually turns on: the filter is applied
    # per ALTERNATE ALLELE, not per position or per gene, so one allele at a position can
    # be in the release while its siblings are not. Observed on the page that prompted
    # this: 19:17,832,943 carries A>C (0.77) and A>T (0.61) and not A>G.
    #
    # SpliceAI's own FAQ lists other reasons a variant can be missing, and each is excluded
    # before this line rather than assumed away. Not a substitution: returns `snv_only`
    # above, and data_version confirms the release is SNV-only. Outside the scored
    # transcripts, or against a chromosome end: that is exactly what the bracket below
    # rules out. A reference-sequence disagreement at a position that IS scored: lands on
    # `other_allele` above, because by_pos is keyed without ref/alt.
    #
    # The bracket test is deliberately the weakest claim available: no transcript model,
    # no exon coordinates, nothing about HOW the release defines its scope. A position
    # OUTSIDE lo..hi may well have been covered too -- we do not guess, it stays `absent`.
    #
    # It is NOT assumption-free, and the page says which step is not measured. Measured:
    # the position sits inside the span of records the release holds for the gene. Taken
    # from the release's own description: that coverage INSIDE that span is continuous,
    # i.e. every possible substitution there was scored before the filter was applied. A
    # hole in coverage inside the span (a reference N run, say) would defeat the
    # inference, which is why the distance to the nearest scored position is carried and
    # shown rather than kept as an internal detail. Measured over the 21,739 upgraded
    # records in the five preview genes (2026-10-15): median 10 bp, p90 126 bp, p99 604 bp,
    # worst case 2,299 bp. Half of these positions have a scored neighbour within ten
    # bases, so a coverage hole at the position but not at its neighbours is not a
    # plausible reading of the data.
    #
    # Note we are deliberately MORE conservative than upstream asks: its metadata says to
    # read any absence as below threshold, and we say so only where coverage reaches.
    #
    # Worked example, the page that prompted this (2026-10-15): JAK3 c.2351-15A>G,
    # 19:17832944:T:C, an acceptor -15 variant. JAK3 holds 1,818 scored alleles over
    # 1,138 positions spanning 17,825,373-17,847,949 -- the whole transcript span -- and
    # 17,832,943, ONE base away, carries A>C acceptor_loss 0.77 and A>T 0.61. The intron
    # was plainly evaluated. Nothing at 17,832,944 cleared the filter, and the page said
    # "not assessed", i.e. disclosed a gap that does not exist.
    #
    # Measured 2026-10-15 over 39 sampled genes and 5,046 `absent` readouts: 4,700
    # (93.1%) sit inside their gene's scored span. Only the other 6.9% are genuinely
    # unknown. Before this, all 100% rendered as "not assessed".
    chrom, _, pstr = pos.partition(":")
    span = ((cache or {}).get("span") or {}).get(chrom)
    ordered = ((cache or {}).get("ordered_pos") or {}).get(chrom) or []
    try:
        here = int(pstr)
    except ValueError:
        here = None
    if span and here is not None and span[0] <= here <= span[1]:
        # Distance to the nearest position the release DOES hold -- the concrete evidence
        # the page shows, so the reader can check the inference rather than take it.
        i = bisect.bisect_left(ordered, here)
        near = [ordered[j] for j in (i - 1, i) if 0 <= j < len(ordered)]
        return {"status": "below_threshold",
                "nearest_dp": min(abs(n - here) for n in near) if near else None,
                "scored_positions": len(ordered),
                "span_lo": span[0], "span_hi": span[1],
                "threshold": dataset_threshold("spliceai", _SPLICEAI_THRESHOLD)}
    return {"status": "absent"}


# GO experimental-evidence ECO set (mirrors gene §7 s07_pathways).
_GO_EXPERIMENTAL = {"ECO:0000314", "ECO:0000315", "ECO:0000316", "ECO:0000353",
                    "ECO:0000270", "ECO:0000269", "ECO:0006056", "ECO:0007005",
                    "ECO:0007007", "ECO:0007003"}
_REACTOME_EV = {"TAS": "curated", "IEA": "electronic"}


def gene_pathways(hgnc_id):
    """Reactome pathways (disease-flagged, evidence-merged) + experimental GO
    terms for the gene, fetched once. GENE-level context — 'the gene this variant
    disrupts acts in these pathways', never a per-variant claim."""
    rx = {}
    for t in map_all(hgnc_id, ">>hgnc>>uniprot>>reactome"):
        pid = t.get("id")
        if not pid:
            continue
        ev = _REACTOME_EV.get((t.get("evidence") or "").strip(), "other")
        cur = rx.get(pid)
        best = "curated" if ev == "curated" or (cur and cur["evidence"] == "curated") else ev
        rx[pid] = {"id": pid, "name": t.get("name") or (cur or {}).get("name"),
                   "evidence": best,
                   "is_disease": (t.get("is_disease_pathway") == "true") or bool(cur and cur["is_disease"])}
    # disease pathways first, then curated, then by name
    pathways = sorted(rx.values(), key=lambda p: (not p["is_disease"],
                                                  p["evidence"] != "curated", p["name"] or ""))
    go_rows = list(map_all(hgnc_id, ">>hgnc>>uniprot>>go"))
    has_eco = any(r.get("evidence", "").startswith("ECO:") for r in go_rows)

    def _pick(ns):
        # experimental terms when ECO present; else top terms w/o the exp. claim
        rows = [r for r in go_rows if r.get("type") == ns
                and (not has_eco or r.get("evidence") in _GO_EXPERIMENTAL)]
        return [{"id": r.get("id"), "name": r.get("name")} for r in rows if r.get("name")]

    return {"pathways": pathways,
            "disease_pathways": [p for p in pathways if p["is_disease"]],
            "go_mf": _pick("molecular_function"),
            "go_bp": _pick("biological_process"),
            "go_experimental": has_eco,
            "top_function": (_pick("molecular_function")[:1] or [{}])[0].get("name")}


def mechanism_narrative(rec, pathways):
    """Deterministic variant→gene→pathway→disease sentence (NOT an LLM). Only
    fires with a real anchor (a Reactome disease pathway OR an experimental GO
    molecular-function term). Gene-level, framed 'thought to act' — never 'causes'."""
    disease_pw = (pathways or {}).get("disease_pathways") or []
    top_fn = (pathways or {}).get("top_function")
    if not (disease_pw or top_fn):
        return None
    from sugivariant.render import short_hgvs   # local: render has no top-level enrich dep
    gene = rec.get("gene_symbol")
    pchange = short_hgvs(rec.get("hgvs_p") or rec.get("hgvs_c"))
    st = rec.get("structural") or {}
    dom = next((f for f in (st.get("features") or []) if "domain" in f or "region" in f), None)
    if dom:
        dom = dom.replace("'", "")           # drop stray quotes from the UniProt feature label
    # Gene function first (this section is gene-level), then the variant's position as a
    # plain locational fact — never an asserted effect.
    parts = []
    if top_fn:
        parts.append(f"{gene}'s established molecular role includes {top_fn}.")
    if dom:
        parts.append(f"{' ' if parts else ''}{pchange} falls in {dom}.")
    elif not top_fn:
        parts.append(f"{gene} participates in disease-associated pathways.")
    # (per-variant AlphaMissense/SpliceAI predictions live in the Computational card — this
    #  gene-function narrative stays gene-level; benchmark 2026-07 flagged a SpliceAI overclaim.)
    if disease_pw:
        # Report the Reactome annotation as a FACT — do NOT assert an arbitrary disease
        # pathway is "the mechanism" of this variant's condition (benchmark 2026-07: that
        # glued the first/alphabetical disease pathway to conditions[0], fabricating causal
        # links — e.g. a somatic-cancer pathway as the mechanism of germline Loeys-Dietz).
        names = ", ".join(f"**{p['name']}**" for p in disease_pw[:2] if p.get("name"))
        if names:
            parts.append(f" In Reactome, {gene} is annotated in disease pathway(s) including {names}.")
    return "".join(parts)


def gene_pharmgkb(hgnc_id):
    """{rsID: {annotations, clinical}} pharmacogenomics for the gene, fetched once.
    Empty for the vast majority of genes (only pharmacogenes carry PGx)."""
    out = {}
    for a in map_all(hgnc_id, ">>hgnc>>pharmgkb_var_annotation", cap=20):
        rs = a.get("variant")
        if rs and a.get("drugs"):
            out.setdefault(rs, {"annotations": [], "clinical": []})["annotations"].append(
                {"drugs": a.get("drugs"), "category": a.get("phenotype_category"),
                 "significance": a.get("significance"), "sentence": a.get("sentence"),
                 "pmid": a.get("pmid")})
    for c in map_all(hgnc_id, ">>hgnc>>pharmgkb_clinical", cap=20):
        rs = c.get("variant")
        if rs and c.get("chemicals"):
            out.setdefault(rs, {"annotations": [], "clinical": []})["clinical"].append(
                {"chemicals": c.get("chemicals"), "level": c.get("level_of_evidence"),
                 "type": c.get("type"), "phenotypes": c.get("phenotypes")})
    return out


def pharmgkb_for(rsid, cache):
    """PGx for a variant's rsID from the per-gene cache, deduped."""
    if not rsid or rsid not in (cache or {}):
        return None
    e = cache[rsid]
    drugs = sorted({a["drugs"] for a in e["annotations"] if a.get("drugs")})
    return {"drugs": drugs[:8], "n": len(e["annotations"]),
            "clinical": sorted(e["clinical"], key=lambda c: (c.get("level") or "9"))[:5]}


def gene_has_civic(hgnc_id):
    """Whether the gene has any CIViC curation — gates the per-variant CIViC
    lookup so non-oncology genes cost one probe, not one call per variant."""
    return bool(map_all(hgnc_id, ">>hgnc>>civic", cap=1))


def civic_for(variation_id, has_civic):
    """CIViC predictive/prognostic evidence for a variant (cancer genes). Joined
    via the clinvar↔civic_variant xref. None unless the gene has CIViC data."""
    if not has_civic:
        return None
    cv = map_all(variation_id, ">>clinvar>>civic_variant")
    if not cv:
        return None
    ev = map_all(cv[0]["id"], ">>civic_variant>>civic_evidence")
    if not ev:
        return None
    return {"name": cv[0].get("name"),
            "evidence": [{"disease": e.get("disease"), "therapies": e.get("therapies"),
                          "type": e.get("evidence_type"), "level": e.get("evidence_level"),
                          "significance": e.get("significance")} for e in ev[:8]]}


def gene_variant_landscape(recs):
    """Aggregate profile of the gene's built variants — for the per-gene index.
    Zero new calls: everything from the in-memory record list."""
    from collections import Counter
    by_cls = Counter(r.get("classification") for r in recs)
    by_type = Counter(r.get("variant_type") for r in recs if r.get("variant_type"))
    pos = Counter()
    for r in recs:
        p = protein_position(r.get("hgvs_p"))
        if p is not None and "pathogenic" in (r.get("classification") or "").lower():
            pos[p] += 1
    recurrent = [(p, n) for p, n in pos.most_common(8) if n > 1]
    span = None
    ps = [p for p in pos]
    if ps:
        span = (min(ps), max(ps))
    return {"by_class": dict(by_cls), "by_type": dict(by_type.most_common(6)),
            "recurrent": recurrent, "n": len(recs), "residue_span": span}


def condition_digest(conditions, cache):
    """Patient digest for the VARIANT's OWN condition (audit P1: not a gene-level
    constant). Routes each of the variant's ClinVar-linked conditions through
    Orphanet and returns the first that yields a germline Disease entry (climbing
    one MONDO parent level for thinly-annotated subtypes). Crucially, SOMATIC/
    acquired conditions (leukemia, mastocytosis…) have no Orphanet germline Disease
    → they yield no digest → no germline inheritance/onset/HPO framing is projected
    onto them. Cached per MONDO id."""
    # Route ONLY the PRIMARY condition (conditions[0], anchored to ClinVar's germline trait)
    # — never a sibling. Falling through to the next condition projected a DIFFERENT disease's
    # inheritance onto the headline (benchmark 2026-07: ACTA1 recessive alpha-actinopathy showed
    # a sibling's 'Autosomal dominant'). Better to show nothing than the wrong mode.
    c = (conditions or [None])[0]
    mid = c.get("mondo_id") if c else None
    if not mid:
        return None
    if mid not in cache:
        cache[mid] = _digest_via_mondo(mid) or _digest_via_parent(mid)
    return cache[mid]


def _digest_via_mondo(mondo_id):
    orphas = [o for o in map_all(mondo_id, ">>mondo>>orphanet")
              if (o.get("disorder_type") or "") == "Disease"]
    if not orphas:
        return None
    best = max(orphas, key=lambda o: int(o.get("phenotype_count") or 0))
    return _build_orphanet_digest(best.get("id"), best.get("name"))


def _digest_via_parent(mondo_id):
    for par in map_all(mondo_id, ">>mondo>>mondoparent")[:2]:
        d = _digest_via_mondo(par.get("id"))
        if d:
            return d
    return None


_ORPHA_PREFIX = re.compile(r"^[A-Z][A-Z0-9 ,/'()\-]{2,}:\s*")


def _clean_disorder_name(name):
    """Strip Orphanet classification-of-rarity prefixes (e.g. 'NON RARE IN EUROPE: ')
    that leak into the disorder name. Only removes a leading ALL-CAPS 'PREFIX: ' run,
    so real names like 'Hemochromatosis type 1' are untouched."""
    if not name:
        return name
    return _ORPHA_PREFIX.sub("", name).strip() or name


def _build_orphanet_digest(oid, fallback_name=None):
    o = _orphanet_entry(oid)
    if not o:
        return None
    phen = sorted((o.get("phenotypes") or []),
                  key=lambda p: -(p.get("frequency_value") or 0))
    prev = (o.get("prevalences") or [{}])[0]
    pc = prev.get("prevalence_class")
    return {
        "name": _clean_disorder_name(o.get("name")) or fallback_name,
        "inheritance": o.get("inheritance") or [],
        "onset": o.get("onset") or [],
        "prevalence": (f"{pc} ({prev.get('geographic')})"
                       if pc and pc.lower() != "unknown" else None),
        "phenotypes": [{"term": p.get("hpo_term"), "freq": p.get("frequency")}
                       for p in phen[:8] if p.get("hpo_term")],
    }


def _orphanet_entry(oid):
    from sugibiobtree import entry
    a = (entry(oid, "orphanet") or {}).get("Attributes") or {}
    return a.get("Orphanet") or (next(iter(a.values()), {}) if a else {})


def gene_panelapp(hgnc_id):
    """Green (diagnostic-grade) Genomics England panels the gene is on."""
    return [p.get("panel_name") for p in map_all(hgnc_id, ">>hgnc>>panelapp_gene")
            if (p.get("confidence") or "").lower() == "green" and p.get("panel_name")]


def condition_links(mondo_id, cache):
    """GARD registry + clinical-trial count for the variant's EXACT condition.
    Cached per MONDO id. Audit P2c: we no longer climb to a MONDO parent for
    trials — climbing to a broad umbrella term (e.g. autism spectrum disorder)
    inflated the count into the thousands and mis-attributed unrelated trials."""
    if not mondo_id:
        return {}
    if mondo_id in cache:
        return cache[mondo_id]
    gard = [g.get("id") for g in map_all(mondo_id, ">>mondo>>gard") if g.get("id")]
    trials = map_all(mondo_id, ">>mondo>>clinical_trials")
    out = {"gard": gard[0] if gard else None, "trial_count": len(trials)}
    cache[mondo_id] = out
    return out


_AA3 = {"ala":"A","arg":"R","asn":"N","asp":"D","cys":"C","gln":"Q","glu":"E","gly":"G",
        "his":"H","ile":"I","leu":"L","lys":"K","met":"M","phe":"F","pro":"P","ser":"S",
        "thr":"T","trp":"W","tyr":"Y","val":"V"}

# UniProt records a disulfide bond, and a two-residue cross-link, as the PAIR of bonded
# residues -- begin and end are the two partners, NOT the span between them. Treating
# them as a range made every residue in between "a disulfide bond": NGF p.Arg221Trp
# (Likely pathogenic, HSAN5) was told it sits on the 179<->229 bond, 42 residues from
# either cysteine, and DUOX2 p.Tyr413Asn on a 124<->1162 bond.
_UF_ENDPOINT_TYPES = {"disulfide bond", "cross-link"}

# Residues a feature REQUIRES by chemistry. A contradiction with the variant's own
# reference residue is proof the position is being read in the wrong sequence's
# numbering -- the feature belongs to some other residue entirely.
_UF_REQUIRES = (
    ("phosphoserine", "S"), ("phosphothreonine", "T"), ("phosphotyrosine", "Y"),
    ("sulfotyrosine", "Y"), ("n6-acetyllysine", "K"), ("n6-methyllysine", "K"),
    ("n6,n6-dimethyllysine", "K"), ("n6,n6,n6-trimethyllysine", "K"),
    ("n6-succinyllysine", "K"), ("n6-malonyllysine", "K"), ("n6-glutaryllysine", "K"),
    ("omega-n-methylarginine", "R"), ("symmetric dimethylarginine", "R"),
    ("asymmetric dimethylarginine", "R"), ("citrulline", "R"),
    ("s-nitrosocysteine", "C"), ("s-palmitoyl cysteine", "C"),
    ("s-glutathionyl cysteine", "C"), ("4-hydroxyproline", "P"),
    ("3-hydroxyproline", "P"), ("4-carboxyglutamate", "E"),
    ("pyrrolidone carboxylic acid", "Q"),
)


def _ref_residue(hgvs_p):
    """One-letter reference residue from a p. HGVS ('p.Pro309Ala' -> 'P'), or None."""
    m = re.search(r"p\.([A-Za-z]{3})\d+", hgvs_p or "")
    return _AA3.get(m.group(1).lower()) if m else None


def _required_residue(ftype, desc):
    """The residue a feature cannot describe without, or None."""
    if ftype in _UF_ENDPOINT_TYPES:
        return "C" if ftype == "disulfide bond" else None
    d = (desc or "").lower()
    for token, aa in _UF_REQUIRES:
        if token in d:
            return aa
    return None


# ── Batch 3: per-variant derived (mostly in-memory, no new calls) ────────────
def structural_context(hgvs_p, intervals, mismatch=None, canonical_pos=None):
    """UniProt features overlapping the variant's residue → human phrases.

    The intervals are numbered on the UniProt CANONICAL sequence; `hgvs_p` is numbered
    on ClinVar's transcript. Nothing guarantees those are the same sequence, and when
    they are not every feature reported here belongs to a different residue:
    kat5-p-asn150thr claimed "a modified residue (n6-acetyllysine)" -- an acetyl-LYSINE
    site on an ASPARAGINE -- because KAT5's ClinVar transcript is 546aa while UniProt
    Q92993 is 513aa, putting the real residue at 117.

    Two guards, both self-contained:
      `mismatch` (the record's am_isoform_mismatch) is proof that ClinVar's numbering
      and the UniProt-space numbering AlphaMissense uses disagree for this variant.
      A feature whose chemistry contradicts the variant's own reference residue proves
      the same thing, and invalidates every feature at that position, not just itself.
    Either way we report nothing rather than a confident claim about the wrong residue."""
    pos = protein_position(hgvs_p)
    if pos is None or not intervals:
        return None
    uniprot_numbering = False
    if mismatch:
        # ClinVar's number is not the features' number. AlphaMissense's is -- but only
        # where that has been PROVEN for this variant: a SaProt LLR exists only because
        # AlphaMissense's position resolved against the AlphaFold model of the CURRENT
        # canonical sequence, which is the sequence the features are numbered on. With
        # that proof, read the features at AlphaMissense's residue instead of dropping
        # them; without it (no SaProt, or SaProt withheld because AlphaMissense itself
        # diverges from canonical) report nothing.
        if canonical_pos is None:
            return None
        pos = canonical_pos
        uniprot_numbering = True
    ref = _ref_residue(hgvs_p)
    out, seen = [], set()
    for f in intervals:
        ftype = f["type"]
        if ftype in _UF_ENDPOINT_TYPES:
            hit = pos == f["begin"] or pos == f["end"]
        else:
            hit = f["begin"] <= pos <= f["end"]
        if hit:
            # Strip a foreign dbSNP id from the feature description — it's the rsID of the
            # UniProt-catalogued variant at this residue, not OUR variant (benchmark 2026-07:
            # ACADVL R459Q surfaced R459W's rs766742117).
            desc = re.sub(r"[;,]?\s*dbsnp:rs\d+\.?", "", f["desc"] or "", flags=re.I).strip(" ;.")
            need = _required_residue(ftype, desc)
            if need and ref and need != ref:
                return None          # the numbering is wrong; withhold the whole block
            phrase = _UF_KEEP[ftype].replace("{d}", desc or ftype)
            if phrase not in seen:                      # dedup UniProt's duplicate curations
                seen.add(phrase)
                out.append(phrase)
    if not out:
        return None
    # The number shown is not the one in the variant's own p. name when it came from
    # AlphaMissense, so say which sequence it belongs to rather than let the reader
    # assume they match.
    got = {"position": pos, "features": out}
    if uniprot_numbering:
        got["uniprot_numbering"] = True      # only when true: an extra key on every
    return got                                # record would rewrite the whole corpus


_AM_SHORT = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def drop_misaligned_saprot(recs, only=None):
    """Withhold SaProt LLRs that describe a DIFFERENT residue than the variant.

    SaProt is keyed `uniprot:refPosAlt` with the position taken from AlphaMissense.
    For ~170 accessions the two were computed on DIFFERENT isoforms of the same
    accession, so from the point where the sequences diverge our key lands on the
    wrong residue -- and it still RESOLVES whenever the shifted position happens to
    carry the same reference letter. MEN1/O00255 is the worked case: SaProt is on the
    610aa canonical, AlphaMissense on the 615aa Long isoform, identical to residue 149
    and +5 from 150 on. Those coincidental hits are not gaps, they are plausible
    numbers attached to the wrong amino acid, and they moved real triage flags.

    The divergence point is derivable from the lookups we already made, with no
    upstream manifest: a MISS at a position BELOW the accession's highest HIT cannot
    be explained by coverage -- the dataset reaches that far -- so only a
    reference-letter mismatch explains it. D is the lowest such miss; every score at
    or above it is suspect. Scores below D are in the aligned prefix and are kept
    (MEN1 keeps 374, withholds 112). Verified equivalent to the same rule driven by
    the upstream sequence manifest: identical 8,055 withheld over identical 173 genes.

    `only`, a set of accessions, scopes the pass to those groups. An INCREMENTAL
    repair needs it: a group whose scores are already withheld presents them as
    misses, so re-deriving D over the whole file would read the withholding as new
    coverage evidence and ratchet D downward on groups nothing changed for. Scoping
    to the accessions that actually gained scores keeps every other group's verdict
    exactly as the full pass left it.

    Mutates recs in place and returns the number withheld."""
    by_acc = {}
    for r in recs:
        am = r.get("alphamissense") or {}
        u = am.get("uniprot")
        m = _AM_SHORT.match(am.get("short") or "")
        if u and m and (only is None or u in only):
            by_acc.setdefault(u, []).append((int(m.group(2)), r))
    dropped = 0
    for items in by_acc.values():
        # A failed lookup is indistinguishable from a miss once it is None, and D is the
        # LOWEST miss -- so a single transient error below the aligned prefix would
        # withhold every score at or above it for this accession. The group's verdict is
        # therefore unsafe to derive at all: leave its scores exactly as fetched rather
        # than withhold on evidence that may be an outage. Only this accession is
        # skipped, because a failure says nothing about any other group.
        if any(r.get("saprot") is FETCH_ERROR for _, r in items):
            continue
        hits = [p for p, r in items if r.get("saprot")]
        if not hits:
            continue
        top = max(hits)
        below = [p for p, r in items if not r.get("saprot") and p < top]
        if not below:
            continue
        d = min(below)
        for p, r in items:
            if p >= d and r.get("saprot"):
                r["saprot"] = None
                # Why it is absent, so the page can say "withheld" rather than
                # "never scored" -- a withheld value must not read as a missing one.
                r["saprot_misaligned"] = d
                dropped += 1
    # The sentinel exists to inform the decision above, not to be pickled. Records are
    # written straight after this pass, so it is flattened to None here -- the shape every
    # reader already handles -- rather than leaking a live object into 4M record files.
    for r in recs:
        if r.get("saprot") is FETCH_ERROR:
            r["saprot"] = None
    return dropped


def am_percentile(score, am_map):
    """The variant's AlphaMissense percentile within the gene's full modeled set
    ('top 3% most-pathogenic-predicted of N'), or None."""
    try:
        s = float(score)
    except (TypeError, ValueError):
        return None
    vals = []
    for _, sc in am_map.values():
        try:
            vals.append(float(sc))
        except (TypeError, ValueError):
            pass
    if len(vals) < 20:
        return None
    n_below = sum(1 for v in vals if v < s)
    pct = round(100 * (len(vals) - n_below) / len(vals))
    return {"top_pct": max(pct, 1), "n": len(vals)}


def _interest(cls):
    cl = (cls or "").lower()
    if "pathogenic" in cl and "conflict" not in cl:
        return 3
    if "uncertain" in cl or "conflict" in cl:
        return 2
    if "benign" in cl:
        return 1
    return 0


def similar_index(recs):
    """Per-gene prep for similar_variants.

    Each tuple is (protein_pos, condition_ids, variant_type, stars, interest,
    slug, record). Built once when a gene is loaded and reused for every variant
    page, so the per-page cost is a scan plus an 8-item heap rather than a scan
    plus a full sort and re-parsing HGVS for every candidate.
    """
    out = []
    for r in recs:
        out.append((protein_position(r.get("hgvs_p")),
                    frozenset(c.get("mondo_id") for c in (r.get("conditions") or [])),
                    r.get("variant_type"),
                    _STAR_N.get((r.get("review_status") or "").strip().lower(), 0),
                    _interest(r.get("classification")),
                    r["canonical_slug"],
                    r))
    return out


def similar_variants_from_index(rec, index):
    """Up to 8 sibling pages from a prepped index. O(N log 8), not O(N log N).

    Exact equivalent of the old sort-everything version: same score, same
    tie-break (-score, -stars, -interest, slug), same relation label.
    """
    pos = protein_position(rec.get("hgvs_p"))
    conds = frozenset(c.get("mondo_id") for c in (rec.get("conditions") or []))
    vtype = rec.get("variant_type")
    me = rec["canonical_slug"]

    def _candidates():
        for p, c, v, stars, interest, slug, r in index:
            if slug == me:
                continue
            same_pos = pos is not None and p == pos
            same_cond = bool(conds & c)
            same_type = bool(vtype and v == vtype)
            if not (same_pos or same_cond or same_type):
                continue
            s = (3 if same_pos else 0) + (2 if same_cond else 0) + (1 if same_type else 0)
            rel = "same residue" if same_pos else ("same condition" if same_cond else "same type")
            yield (-s, -stars, -interest, slug), rel, r

    out = []
    for _key, rel, r in heapq.nsmallest(8, _candidates(), key=lambda x: x[0]):
        out.append({"label": f"{r['gene_symbol']} {r.get('hgvs_p') or r.get('hgvs_c')}",
                    "slug": r["canonical_slug"],
                    "classification": r.get("classification"),
                    "stars": _STAR_N.get((r.get("review_status") or "").strip().lower(), 0),
                    "relation": rel})
    return out


def similar_variants(rec, recs):
    """Compatibility wrapper: prep a gene and return its similar list.

    The live app uses similar_index() once per gene and
    similar_variants_from_index() per page; this wrapper keeps the static build
    and the tests on the same implementation.
    """
    return similar_variants_from_index(rec, similar_index(recs))


def submission_timeline(submissions):
    """First/last submission year + whether classifications diverged over time."""
    dated = [s for s in submissions if s.get("date")]
    years = sorted(int(s["date"][:4]) for s in dated if (s.get("date") or "")[:4].isdigit())
    if not years:
        return None
    # Only submissions that actually CARRY a classification can disagree about one. An
    # empty string counted as a distinct call, so a variant with 4 unanimous Benign calls
    # and 43 submissions carrying no classification read "classifications have differed
    # over time" -- directly contradicting the "unanimous (4/4 Benign)" line above it.
    # 20,002 records said that on the strength of empty strings alone.
    calls = {(s.get("classification") or "").split("/")[0].strip().lower()
             for s in submissions if (s.get("classification") or "").strip()}
    # `n` is reported next to a year span those undated rows cannot support, so count the
    # same set the span is drawn from.
    return {"first": years[0], "last": years[-1], "n": len(dated),
            "stable": len(calls) <= 1}


_STAR_N = {"practice guideline": 4, "reviewed by expert panel": 3,
           "criteria provided, multiple submitters, no conflicts": 2,
           "criteria provided, single submitter": 1,
           "criteria provided, conflicting classifications": 1,
           "no assertion criteria provided": 0, "no classification provided": 0}


def review_stars(review_status):
    return _STAR_N.get((review_status or "").strip().lower(), 0)


# Named review-status tier (replaces the ★ rating metaphor — this is who reviewed
# the variant and how, not a quality score). label = short human name; cls = tier
# key for colour (rv4 = most authoritative … rv0 = unreviewed).
_REVIEW_LABEL = {
    "practice guideline": "Practice guideline",
    "reviewed by expert panel": "Expert panel",
    "criteria provided, multiple submitters, no conflicts": "Multiple submitters",
    "criteria provided, single submitter": "Single submitter",
    "criteria provided, conflicting classifications": "Conflicting submitters",
    "no assertion criteria provided": "No assertion criteria",
    "no classification provided": "Not classified",
}
_TIER_FALLBACK = {4: "Practice guideline", 3: "Expert panel", 2: "Multiple submitters",
                  1: "Single submitter", 0: "No assertion criteria"}


def review_tier(review_status):
    n = review_stars(review_status)
    label = _REVIEW_LABEL.get((review_status or "").strip().lower()) or _TIER_FALLBACK.get(n, "Unreviewed")
    return {"n": n, "label": label, "cls": f"rv{n}"}


def tier_label(n):
    """Short review-tier label from the numeric tier alone (for index-backed rows
    that carry only the tier, not the full review-status string)."""
    return _TIER_FALLBACK.get(n, "Unreviewed")


def plain_summary(rec):
    """Deterministic plain-language one-liner for patients (NOT an LLM). The
    confidence phrasing is CALIBRATED to classification strength + review stars +
    in-silico concordance (audit P2: don't flatten Likely-pathogenic, 1-star, and
    computationally-discordant calls into a bare 'disease-causing'). The condition
    is the VARIANT's own (audit P1: reconcile with the Summary)."""
    cls = (rec.get("classification") or "").lower()
    stars = review_stars(rec.get("review_status"))
    discordant = bool((rec.get("concordance") or {}).get("flags"))
    if "conflict" in cls:
        meaning = "of uncertain or conflicting significance (submitters disagree on it)"
    elif "likely pathogenic" in cls:
        meaning = "considered likely disease-causing"
    elif "pathogenic" in cls:
        if discordant:
            # 'flags' holds the single calibrated/weighted signal that dissents (e.g. AlphaMissense),
            # not the whole predictor set — REVEL/SaProt may still agree. Don't overstate as
            # 'predictors disagree' (benchmark 2026-07: CFTR R117H is 2/3 damaging).
            meaning = "reported as disease-causing, though the computational evidence is not fully concordant"
        elif stars >= 2:
            meaning = "considered disease-causing"
        else:
            meaning = "reported as disease-causing, but on limited review"
    elif "uncertain" in cls:
        # §8: never reclassify a VUS. State the uncertainty; the computational lean lives
        # in the concordance card, not here in the headline meaning.
        meaning = ("currently of uncertain significance — a definitive interpretation "
                   "has not yet been established")
    elif "benign" in cls:
        meaning = f"classified as {(rec.get('classification') or '').lower()} — not considered disease-causing"
    else:
        meaning = f"classified as {rec.get('classification')}"
    gene = rec.get("gene_symbol")
    n = rec.get("submitter_count") or 0
    who = (f", submitted by {n} submitter" + ("s" if n != 1 else "")) if n else ""
    cond = (rec.get("conditions") or [{}])[0].get("name")
    # ClinVar files the variant UNDER a condition; it does not say the variant causes
    # it. "linked to" read as a causal claim about the allele, and led the sentence
    # with one condition picked out of a record that may list several.
    link = f", and ClinVar files it under {cond}" if cond else ""
    return f"This is a change in the {gene} gene that is {meaning}{who}{link}."


def residue_hotspot(hgvs_p, position_index):
    """Other pathogenic ClinVar variants at the same residue, from a prebuilt
    {position: [labels]} index over the gene's P/LP set. Returns a dict or None."""
    pos = protein_position(hgvs_p)
    if pos is None or not position_index:
        return None
    here = [x for x in position_index.get(pos, []) if x.get("hgvs_p") != hgvs_p]
    if not here:
        return None
    return {"position": pos, "others": here}
