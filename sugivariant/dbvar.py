"""dbVar structural-variant corpus (prototype).

A separate corpus from the small-variant records. The entry key is the dbVar
NSSV accession, the location is an interval, and the source is biobtree dataset
826. dbVar carries no gene assignment; genes are found by overlapping the SV
interval with Ensembl gene coordinates.

Storage is one SQLite file, `sv.db`:

    sv            one row per NSSV (the record)
    sv_id         NSSV -> integer id (R-tree keys are integers)
    sv_interval   R-tree over start/end
    sv_alias      NSSV / nsv / VCV / chr:start-end -> NSSV
    sv_gene       gene -> NSSV overlaps (for gene hubs)

Read-only for serving; `build` is the only writer. This is deliberately separate
from records/<GENE>.pkl.gz and from the small-variant index: a CNV is not a VCV
missense record, and its predictors are not the SNV predictors.

CLI:
    python -m sugivariant.dbvar build --db /tmp/sv.db \
        --intervals 1:10001,22:19700000 --limit 200 --genes TMC1,CFTR --apply
    python -m sugivariant.dbvar lookup --db /tmp/sv.db --key NSSV16255736
    python -m sugivariant.dbvar overlap --db /tmp/sv.db --chrom 9 --start 72500000 --end 72900000
    python -m sugivariant.dbvar show --db /tmp/sv.db --nssv NSSV16255736
"""
from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
from urllib.parse import unquote

SCHEMA = "sugi-variant-sv/1"

# The four clinical dbVar VCFs are the gate. Within them, keep the same canonical
# germline classes the small-variant BUILD_CLASSES admits. Somatic/oncology/drug
# labels (evidence_only, risk factor, Tier I-III, drug response, Likely oncogenic,
# protective, ...) are not germline ACMG classes and would describe a different
# object than the rest of the site.
GATE_KEEP = {
    "pathogenic", "likely pathogenic", "pathogenic/likely pathogenic",
    "uncertain significance", "conflicting classifications of pathogenicity",
    "conflicting data from submitters", "benign", "likely benign",
    "benign/likely benign",
}


def should_build(rec):
    return (rec.get("significance") or "").strip().lower() in GATE_KEEP

DB_SCHEMA = """
CREATE TABLE IF NOT EXISTS sv(
  nssv TEXT PRIMARY KEY, nsv TEXT, chrom TEXT, start INTEGER, end INTEGER,
  svtype TEXT, svlen TEXT, significance TEXT, origin TEXT, somatic INTEGER,
  description TEXT, phenotypes TEXT, clinvar TEXT, source TEXT DEFAULT 'dbvar');
CREATE TABLE IF NOT EXISTS sv_id(nssv TEXT PRIMARY KEY, id INTEGER UNIQUE);
CREATE VIRTUAL TABLE IF NOT EXISTS sv_interval USING rtree(id, start, end);
CREATE TABLE IF NOT EXISTS sv_alias(key TEXT, nssv TEXT, PRIMARY KEY(key, nssv));
CREATE INDEX IF NOT EXISTS ix_sv_chrom ON sv(chrom);
CREATE TABLE IF NOT EXISTS sv_gene(gene TEXT, nssv TEXT, PRIMARY KEY(gene, nssv));
"""


def _txt(x):
    return unquote(str(x)).strip() if x is not None else ""


def _list(x):
    if isinstance(x, list):
        return [unquote(str(v)).strip() for v in x if str(v).strip()]
    if isinstance(x, str) and x.strip():
        return [unquote(v).strip() for v in x.split(",") if v.strip()]
    return []


def record_from_attrs(nssv, attrs):
    """Build an SV record from a biobtree dbvar entry's Attributes."""
    d = (attrs or {}).get("Dbvar") or (attrs or {})
    try:
        start, end = int(d.get("start")), int(d.get("end"))
    except (TypeError, ValueError):
        return None
    chrom = _txt(d.get("chromosome")) or _txt(d.get("seq_region"))
    if not chrom:
        return None
    return {
        "schema": SCHEMA,
        "nssv": nssv,
        "nsv": _txt(d.get("region_id")) or None,
        "chrom": chrom,
        "start": min(start, end),
        "end": max(start, end),
        "svtype": _txt(d.get("svtype")) or None,
        "svlen": _txt(d.get("svlen")) or None,
        "significance": _txt(d.get("clinical_significance")) or None,
        "origin": _txt(d.get("origin")) or None,
        "somatic": 1 if d.get("somatic") in (True, 1, "1", "true", "True") else 0,
        "description": _txt(d.get("description")) or None,
        "phenotypes": _list(d.get("phenotype_ids")),
        "clinvar": _list(d.get("clinvar_accessions")),
        "source": "dbvar",
    }


def collect(nssv):
    """Fetch one NSSV's full dbVar record, or None."""
    from sugibiobtree import entry
    attrs = (entry(nssv, "dbvar") or {}).get("Attributes") or {}
    return record_from_attrs(nssv, attrs)


def aliases(rec):
    """Every way a reader may ask for this SV."""
    keys = {rec["nssv"].lower()}
    if rec.get("nsv"):
        keys.add(rec["nsv"].lower())
    keys.add(f"{rec['chrom']}:{rec['start']}-{rec['end']}".lower())
    keys.add(f"{rec['chrom']}:{rec['start']}-{rec['end']}:{(rec.get('svtype') or '').lower()}"
             .lower())
    for a in rec.get("clinvar") or []:
        keys.add(a.lower())
        keys.add(a.split(".")[0].lower())   # VCV000059108.1 -> vcv000059108
        if a.upper().startswith("VCV"):
            num = a[3:].split(".")[0].lstrip("0") or "0"
            keys.add(num.lower())
    return {k for k in keys if k}


def _insert(conn, rec):
    cur = conn.cursor()
    src = rec.get("source") or "dbvar"
    row = cur.execute("SELECT id FROM sv_id WHERE nssv=?", (rec["nssv"],)).fetchone()
    if row:
        ident = row[0]
        cur.execute("DELETE FROM sv_interval WHERE id=?", (ident,))
        cur.execute("DELETE FROM sv_alias WHERE nssv=?", (rec["nssv"],))
        cur.execute("DELETE FROM sv_gene WHERE nssv=?", (rec["nssv"],))
    else:
        ident = (cur.execute("SELECT COALESCE(MAX(id),0)+1 FROM sv_id").fetchone()[0])
        cur.execute("INSERT INTO sv_id VALUES(?,?)", (rec["nssv"], ident))
    cur.execute(
        "INSERT OR REPLACE INTO sv VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (rec["nssv"], rec.get("nsv"), rec["chrom"], rec["start"], rec["end"],
         rec.get("svtype"), rec.get("svlen"), rec.get("significance"),
         rec.get("origin"), rec.get("somatic"), rec.get("description"),
         json.dumps(rec.get("phenotypes") or []),
         json.dumps(rec.get("clinvar") or []), src))
    cur.execute("INSERT INTO sv_interval VALUES(?,?,?)", (ident, rec["start"], rec["end"]))
    cur.executemany("INSERT OR IGNORE INTO sv_alias VALUES(?,?)",
                    [(k, rec["nssv"]) for k in aliases(rec)])
    return ident


def open_db(path):
    conn = sqlite3.connect(path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA busy_timeout=15000")
    conn.executescript(DB_SCHEMA)
    # Migration for a db built before ClinVar CNVs joined the corpus.
    try:
        conn.execute("ALTER TABLE sv ADD COLUMN source TEXT DEFAULT 'dbvar'")
    except sqlite3.OperationalError:
        pass
    return conn


def open_ro(path):
    conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def lookup(conn, key):
    """Rows for an NSSV / nsv / VCV / chr:start-end alias."""
    return [dict(r) for r in conn.execute(
        "SELECT s.* FROM sv_alias a JOIN sv s ON s.nssv=a.nssv WHERE a.key=? "
        "ORDER BY s.nssv", ((key or "").lower(),))]


def overlapping(conn, chrom, start, end, limit=None):
    """SVs whose interval overlaps [start, end] on a chromosome."""
    q = ("SELECT s.* FROM sv_interval i JOIN sv_id d ON d.id=i.id "
         "JOIN sv s ON s.nssv=d.nssv "
         "WHERE i.start<=? AND i.end>=? AND s.chrom=? ORDER BY s.start, s.nssv")
    args = [int(end), int(start), str(chrom).lstrip("chr")]
    if limit:
        q += " LIMIT ?"
        args.append(int(limit))
    return [dict(r) for r in conn.execute(q, args)]


def genes_for_sv(conn, nssv):
    return [r[0] for r in conn.execute(
        "SELECT gene FROM sv_gene WHERE nssv=? ORDER BY gene", (nssv,))]


_SIG_ORDER = """CASE lower(s.significance)
  WHEN 'pathogenic' THEN 0 WHEN 'pathogenic/likely pathogenic' THEN 1
  WHEN 'likely pathogenic' THEN 2 WHEN 'conflicting data from submitters' THEN 3
  WHEN 'conflicting classifications of pathogenicity' THEN 3
  WHEN 'uncertain significance' THEN 4 WHEN 'benign/likely benign' THEN 5
  WHEN 'likely benign' THEN 6 WHEN 'benign' THEN 7 ELSE 8 END"""


def gene_sv_count(conn, gene):
    return conn.execute("SELECT COUNT(*) FROM sv_gene WHERE gene=?",
                        (gene.upper(),)).fetchone()[0]


def gene_svs(conn, gene, limit=100):
    """SVs overlapping a gene, most clinically significant first, then by start."""
    rows = conn.execute(
        "SELECT s.* FROM sv_gene g JOIN sv s ON s.nssv=g.nssv WHERE g.gene=? "
        f"ORDER BY {_SIG_ORDER}, s.start, s.nssv LIMIT ?",
        (gene.upper(), int(limit)))
    return [dict(r) for r in rows]


def gene_coords(symbol):
    """(chrom, start, end) for a gene symbol via HGNC -> Ensembl, or None."""
    from sugibiobtree import entry, map_all
    from sugivariant.build import _hgnc_id
    h = _hgnc_id(symbol)
    if not h:
        return None
    rows = list(map_all(h, ">>hgnc>>ensembl", cap=1))
    if not rows:
        return None
    attrs = (entry(rows[0].get("id"), "ensembl") or {}).get("Attributes") or {}
    e = attrs.get("Ensembl") or {}
    try:
        return (str(e.get("seq_region")), int(e.get("start")), int(e.get("end")))
    except (TypeError, ValueError):
        return None


def annotate_genes(conn, genes, verbose=False):
    """Insert sv_gene rows for the given gene symbols. Returns (gene, n_svs) list."""
    out = []
    total = len(genes)
    for i, g in enumerate(genes, 1):
        c = gene_coords(g)
        if not c:
            out.append((g, 0))
            continue
        chrom, start, end = c
        n = 0
        for rec in overlapping(conn, chrom, start, end):
            conn.execute("INSERT OR IGNORE INTO sv_gene VALUES(?,?)", (g, rec["nssv"]))
            n += 1
        out.append((g, n))
        if verbose and (i % 500 == 0 or i == total):
            print(f"  annotated {i}/{total} genes", flush=True)
    conn.commit()
    return out


def build(db_path, intervals=None, nssvs_file=None, limit=200, genes=None,
          genes_file=None, apply=True, verbose=True):
    """Build an SV corpus from dbVar intervals, or from an explicit NSSV list."""
    from sugibiobtree import map_all
    nssvs = []
    if nssvs_file:
        with open(nssvs_file, encoding="utf-8") as f:
            nssvs = [ln.strip() for ln in f if ln.strip()]
    else:
        # Spread the sample across the supplied intervals instead of filling the limit
        # from the first one: a 1p36 interval alone can return hundreds of large CNVs.
        intervals = intervals or []
        per = max(1, limit // max(1, len(intervals))) if limit else None
        for coord in intervals:
            got = 0
            for r in map_all(coord, ">>dbvar", cap=None):
                nssv = r.get("id")
                if nssv and nssv not in nssvs:
                    nssvs.append(nssv)
                    got += 1
                if per and got >= per:
                    break
    nssvs = nssvs[:limit] if limit else nssvs
    genes = list(genes or [])
    if genes_file:
        with open(genes_file, encoding="utf-8") as f:
            genes += [ln.strip().upper() for ln in f if ln.strip()]
    genes = list(dict.fromkeys(genes))
    conn = open_db(db_path) if apply else None
    built = 0
    for nssv in nssvs:
        rec = collect(nssv)
        if not rec or not should_build(rec):
            continue
        built += 1
        if verbose and (built % 50 == 0):
            print(f"  collected {built}/{len(nssvs)}", flush=True)
        if conn:
            _insert(conn, rec)
    if conn:
        conn.commit()
        if genes:
            for g, n in annotate_genes(conn, genes, verbose=verbose):
                if verbose:
                    print(f"  {g}: {n} overlapping SVs")
        conn.close()
    if verbose:
        print(f"{'built' if apply else 'would build'} {built} SVs from "
              f"{len(intervals)} interval(s) -> {db_path}")
    return built


def source_view(rec):
    """How to name and link the corpus this page came from.

    A ClinVar CNV has no dbVar accession, so the page must not print one: the identity
    is the VCV, and the link goes to ClinVar. A dbVar NSSV keeps the archive link.
    """
    if (rec.get("source") or "dbvar") == "clinvar":
        vcv = next(iter(rec.get("clinvar") or [rec.get("nssv")]), rec.get("nssv"))
        num = str(vcv)[3:].lstrip("0") if str(vcv).upper().startswith("VCV") else ""
        return {"label": "ClinVar", "accession": vcv, "region": None,
                "url": "https://www.ncbi.nlm.nih.gov/clinvar/",
                "accession_url": (f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{num}/"
                                  if num else "https://www.ncbi.nlm.nih.gov/clinvar/")}
    return {"label": "dbVar", "accession": rec.get("nssv"), "region": rec.get("nsv"),
            "url": "https://www.ncbi.nlm.nih.gov/dbvar/",
            "accession_url": f"https://www.ncbi.nlm.nih.gov/dbvar/variants/{rec.get('nssv')}/"}


def render_md(rec, genes=None, release_line="", pop=None):
    size = ""
    try:
        size = f"{abs(int(rec['svlen'])):,} bp"
    except (TypeError, ValueError, KeyError):
        pass
    src = source_view(rec)
    L = [f"# {src['label']} {src['accession']} — {rec.get('svtype') or 'structural variant'}", ""]
    if release_line:
        L += [release_line, ""]
    L += [
         f"**{rec.get('svtype') or 'SV'}** at "
         f"chr{rec['chrom']}:{rec['start']}-{rec['end']}"
         + (f" ({size})" if size else "") + ".", ""]
    rows = [
        ("Type", rec.get("svtype")),
        ("Size", size),
        ("Location", f"chr{rec['chrom']}:{rec['start']}-{rec['end']} (GRCh38)"),
        ("Clinical significance", rec.get("significance")),
        ("Origin", rec.get("origin")),
        ("Somatic", "yes" if rec.get("somatic") else None),
        (f"{src['label']} region", src["region"]),
        ("ClinVar", ", ".join(rec.get("clinvar") or []) or None),
        ("Phenotypes", ", ".join(rec.get("phenotypes") or []) or None),
    ]
    # gnomAD-SV: an OVERLAPPING population SV, never this variant's frequency. The
    # match is same-type + >=80% reciprocal overlap; unchecked stays silent.
    if pop is not None:
        if pop.get("matched"):
            rows.append(("gnomAD-SV",
                         f"an overlapping population SV at {pop['af']}"
                         + (f" (grpmax {pop['grpmax']})" if pop.get("grpmax") else "")
                         + f" · {pop['overlap']} reciprocal overlap · {pop['id']}"
                         " — not this variant's frequency"))
        else:
            rows.append(("gnomAD-SV", "no overlapping population SV of the same type"))
    L += ["## Identity {#identity}", "", "| Field | Value |", "| --- | --- |"]
    L += [f"| {k} | {v} |" for k, v in rows if v]
    L += ["", "## Overlapping genes {#genes}", ""]
    if genes:
        L.append("Genes whose Ensembl span overlaps this interval: "
                 + ", ".join(f"[{g}](https://sugi.bio/atlas/gene/{g}/)" for g in genes) + ".")
    else:
        L.append("No gene overlap annotated in this prototype build.")
    if rec.get("description"):
        L += ["", f"## {src['label']} description", "", rec["description"]]
    L += ["", "## Interpretation", "",
          f"This page reports the {src['label']} record and its ClinVar accession. The "
          "small-variant in-silico predictors (AlphaMissense, REVEL, SaProt, "
          "SpliceAI) do not apply to a structural variant; no ACMG code is "
          "assigned here.", ""]
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--db", required=True)
    b.add_argument("--intervals",
                   help="comma-separated chr:pos points, e.g. 1:10001,22:19700000")
    b.add_argument("--nssvs-file", help="one NSSV accession per line (full build)")
    b.add_argument("--limit", type=int, default=200,
                   help="0 means all")
    b.add_argument("--genes", default="", help="comma-separated symbols to annotate")
    b.add_argument("--genes-file", help="one gene symbol per line to annotate")
    b.add_argument("--apply", action="store_true")
    for name in ("lookup", "overlap", "show"):
        p = sub.add_parser(name)
        p.add_argument("--db", required=True)
    s = sub.choices
    s["lookup"].add_argument("--key", required=True)
    s["overlap"].add_argument("--chrom", required=True)
    s["overlap"].add_argument("--start", type=int, required=True)
    s["overlap"].add_argument("--end", type=int, required=True)
    s["show"].add_argument("--nssv", required=True)
    a = ap.parse_args(argv)

    if a.cmd == "build":
        genes = [g.strip().upper() for g in a.genes.split(",") if g.strip()]
        intervals = [x.strip() for x in (a.intervals or "").split(",") if x.strip()]
        build(a.db, intervals=intervals, nssvs_file=a.nssvs_file,
              limit=a.limit, genes=genes, genes_file=a.genes_file,
              apply=a.apply)
        return 0

    conn = open_ro(a.db)
    if a.cmd == "lookup":
        rows = lookup(conn, a.key)
    elif a.cmd == "overlap":
        rows = overlapping(conn, a.chrom, a.start, a.end)
    else:
        rows = [dict(r) for r in conn.execute("SELECT * FROM sv WHERE nssv=?", (a.nssv,))]
    if not rows:
        print("no results")
        return 1
    if a.cmd == "show" and len(rows) == 1:
        rec = rows[0]
        for k in ("phenotypes", "clinvar"):
            try:
                rec[k] = json.loads(rec.get(k) or "[]")
            except Exception:
                rec[k] = []
        print(render_md(rec, genes_for_sv(conn, rec["nssv"])))
    else:
        print(json.dumps(rows, indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
