"""Collector logic that shapes the page's primary condition + submitter metric.
Pure functions — no biobtree. Gate the benchmark-2026-07 fixes before any regen."""
from sugivariant.collect import _order_conditions


def _conds(*names):
    return [{"mondo_id": f"MONDO:{i}", "name": n} for i, n in enumerate(names)]


def test_order_conditions_leads_with_vcep_disease():
    # TP53 R248Q case: arbitrary MONDO order buries the VCEP disease at the end.
    conds = _conds("gastric cancer", "breast carcinoma", "Li-Fraumeni syndrome")
    vcep = [{"disease": "Li-Fraumeni syndrome", "assertion": "Pathogenic"}]
    out = _order_conditions(conds, vcep)
    assert out[0]["name"] == "Li-Fraumeni syndrome"
    # the rest keep their original relative order (stable)
    assert [c["name"] for c in out[1:]] == ["gastric cancer", "breast carcinoma"]


def test_order_conditions_case_insensitive_match():
    conds = _conds("gastric cancer", "li-fraumeni SYNDROME")
    vcep = [{"disease": "Li-Fraumeni syndrome"}]
    assert _order_conditions(conds, vcep)[0]["name"] == "li-fraumeni SYNDROME"


def test_order_conditions_noop_without_vcep():
    # Most genes have no VCEP → order is untouched (and somatic no-framing preserved).
    conds = _conds("acute myeloid leukemia", "myelodysplastic syndrome")
    assert _order_conditions(conds, []) == conds
    assert _order_conditions(conds, None) == conds


def test_order_conditions_single_or_empty():
    assert _order_conditions([], [{"disease": "x"}]) == []
    one = _conds("only one")
    assert _order_conditions(one, [{"disease": "other"}]) == one


# ── enumeration completeness guard ───────────────────────────────────────────
# map_all stops when a page yields no NEW ids, so a repeated cursor page ends the
# loop early and drops the tail silently. On 2026-12-04 TTN returned 41,301 of
# 41,545 rows on one run and the full set on the next; missing rows are missing
# clinical pages, so a short enumeration must be retried and then refused.
def _rows(n):
    return [{"id": str(i), "germline_classification": "Pathogenic", "name": f"v{i}"}
            for i in range(n)]


def test_enumerate_gene_retries_a_short_enumeration(monkeypatch):
    import sugivariant.collect as C
    calls = []
    def fake_map(ids, chain, cap=60):
        calls.append(cap)
        return _rows(2) if len(calls) == 1 else _rows(3)
    monkeypatch.setattr(C, "map_all", fake_map)
    monkeypatch.setattr(C, "_clinvar_edge_total", lambda h: 3)
    out = C.enumerate_gene("HGNC:1")
    assert len(out) == 3 and len(calls) == 2


def test_enumerate_gene_refuses_a_persistent_shortfall(monkeypatch):
    import pytest
    import sugivariant.collect as C
    monkeypatch.setattr(C, "map_all", lambda i, c, cap=60: _rows(2))
    monkeypatch.setattr(C, "_clinvar_edge_total", lambda h: 3)
    with pytest.raises(RuntimeError, match="enumeration incomplete"):
        C.enumerate_gene("HGNC:1")


def test_enumerate_gene_skips_the_guard_when_bounded_deliberately(monkeypatch):
    import sugivariant.collect as C
    calls = []
    def fake_map(ids, chain, cap=60):
        calls.append(cap); return _rows(2)
    monkeypatch.setattr(C, "map_all", fake_map)
    monkeypatch.setattr(C, "_clinvar_edge_total", lambda h: 3)
    assert len(C.enumerate_gene("HGNC:1", cap_pages=1)) == 2
    assert len(calls) == 1                      # no retry on a bounded smoke test


def test_enumerate_gene_skips_the_guard_without_a_published_total(monkeypatch):
    import sugivariant.collect as C
    monkeypatch.setattr(C, "map_all", lambda i, c, cap=60: _rows(2))
    monkeypatch.setattr(C, "_clinvar_edge_total", lambda h: None)
    assert len(C.enumerate_gene("HGNC:1")) == 2
