"""gnomAD-SV population layer: same type + >=80% reciprocal overlap, never a
loose "any overlap" match. A page says "an overlapping population SV", not the
frequency of this variant."""
import sqlite3

from sugivariant import sv_pop as SP


def test_recip_overlap_requires_both_intervals_to_be_contained():
    assert SP.recip_overlap(("1", 100, 200), ("1", 100, 200)) == 1.0
    # ours is 100bp inside a 1000bp population SV: intersection/ours = 1, but
    # intersection/theirs = 0.1 -> the smaller wins
    assert SP.recip_overlap(("1", 100, 200), ("1", 50, 1050)) == 0.1
    assert SP.recip_overlap(("1", 100, 200), ("1", 200, 300)) == 0.0
    assert SP.recip_overlap(("1", 100, 200), ("2", 100, 200)) == 0.0
    assert SP.recip_overlap(("1", 200, 100), ("1", 100, 200)) == 1.0   # reversed


def _sv(t="DEL"):
    return {"chrom": "1", "start": 1000, "end": 2000, "svtype": t}


def _row(**kw):
    r = {"id": "GNOMAD-SV_X", "chromosome": "1", "start": 1000, "end": 2000,
         "svtype": "DEL", "af": "0.001", "grpmax_af": "0.002"}
    r.update(kw)
    return r


def test_best_match_accepts_a_near_identical_same_type_sv():
    m = SP.best_match(_sv(), [_row()])
    assert m and m["id"] == "GNOMAD-SV_X" and m["overlap"] == 1.0


def test_best_match_rejects_half_overlap_and_other_types():
    assert SP.best_match(_sv(), [_row(start=1500, end=2500)]) is None   # 0.5
    assert SP.best_match(_sv(), [_row(svtype="DUP")]) is None
    assert SP.best_match(_sv("INV"), [_row()]) is None                  # no counterpart
    assert SP.best_match(_sv("BND"), [_row()]) is None                  # not interval-indexed


def test_best_match_prefers_the_tighter_match():
    m = SP.best_match(_sv(), [_row(start=900, end=2100), _row(id="B", start=1000, end=2000)])
    assert m["id"] == "B"


def test_format_pop_distinguishes_unchecked_from_unmatched():
    assert SP.format_pop(None) is None                       # not annotated
    assert SP.format_pop({"id": None}) == {"matched": False}  # checked, no overlap
    d = SP.format_pop({"id": "X", "af": 0.001, "grpmax": 0.002, "overlap": 0.92})
    assert d["matched"] and d["af"] == "0.1%" and d["grpmax"] == "0.2%" and d["overlap"] == "92%"


def test_build_writes_a_row_for_every_checked_sv(tmp_path, monkeypatch):
    svdb = tmp_path / "sv.db"
    c = sqlite3.connect(svdb)
    c.executescript(
        "CREATE TABLE sv(nssv TEXT PRIMARY KEY, chrom TEXT, start INT, end INT, svtype TEXT);"
        "CREATE TABLE sv_gene(gene TEXT, nssv TEXT);")
    c.execute("INSERT INTO sv VALUES('NSSV1','1',1000,2000,'DEL')")
    c.execute("INSERT INTO sv VALUES('NSSV2','1',5000,6000,'DUP')")
    c.execute("INSERT INTO sv_gene VALUES('GENE1','NSSV1')")
    c.execute("INSERT INTO sv_gene VALUES('GENE1','NSSV2')")
    c.commit(); c.close()

    import sugibiobtree
    monkeypatch.setattr(sugibiobtree, "map_all",
                        lambda g, c, cap=None: [_row()])          # matches NSSV1 only
    out = tmp_path / "sv_pop.db"
    assert SP.build(str(svdb), str(out)) == 2
    conn = sqlite3.connect(out)
    assert SP.lookup(conn, "NSSV1")["id"] == "GNOMAD-SV_X"
    assert SP.lookup(conn, "NSSV2")["id"] is None                  # checked, unmatched
    assert SP.lookup(conn, "NSSV9") is None                        # never checked
