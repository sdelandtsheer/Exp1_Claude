"""The gates turn tables into verdicts by fixed rules; these tests pin the rules on synthetic tables."""
import json

import numpy as np
import pandas as pd
import pytest

from spaceclones import gates


@pytest.fixture(autouse=True)
def _tmp_results(tmp_path, monkeypatch):
    monkeypatch.setattr(gates, "RESULTS", tmp_path)          # gate files go to a temporary directory


def _fpr(rates: dict, n_sections: int = 3, generator: str = "transplant_D6") -> pd.DataFrame:
    """rates: {platform: {gene_class: rate}}; one row per section, 200 null clones x 100 genes each."""
    rows = []
    for plat, by in rates.items():
        for s in range(n_sections):
            for cls_, r in by.items():
                rej = np.full(200, int(round(r * 100)))
                rows.append({"platform": plat, "section": f"{plat}_{s}", "dataset": plat, "data_state": "as_released", "generator": generator, "size": 100,
                             "test": "T2", "gene_class": cls_, "n_tests": 20000, "fpr05": rej.sum() / 20000,
                             "rej_units": json.dumps(rej.tolist()), "tests_units": json.dumps([100] * 200)})
    return pd.DataFrame(rows)


def test_h2_supported_needs_two_platforms():
    f = _fpr({"A": {"foreign": 0.2, "foreign_score": 0.1, "intrinsic_high": 0.3, "intrinsic_low": 0.1}, "B": {"foreign": 0.1, "foreign_score": 0.2, "intrinsic_high": 0.3, "intrinsic_low": 0.1}})
    assert gates.g2(f, "done")["H2"] == "supported"
    f = _fpr({"A": {"foreign": 0.2, "intrinsic_high": 0.3, "intrinsic_low": 0.1}, "B": {"foreign": 0.1, "intrinsic_high": 0.3, "intrinsic_low": 0.1}})
    assert gates.g2(f, "done")["H2"] == "inconclusive"


def test_h2_refuted_and_not_evaluable():
    f = _fpr({"A": {"foreign": 0.05, "intrinsic_high": 0.3}, "B": {"foreign": 0.07, "intrinsic_high": 0.3}})
    g = gates.g2(f, "done")
    assert g["H2"] == "refuted" and g["branch"].startswith("E4 in reduced form")
    assert gates.g2(None, "failed")["H2"] == "not_evaluable"


def test_h2_uses_intrinsic_genes_only_where_no_foreign_class_exists():
    f = _fpr({"A": {"intrinsic_high": 0.3, "intrinsic_low": 0.05}})
    s = gates.h2_statistic(f, "A")
    assert s["gene_class"] == "intrinsic_high" and abs(s["rate"] - 0.3) < 1e-9


def test_interval_by_clone_bootstrap_with_fewer_than_three_sections():
    f = _fpr({"A": {"foreign": 0.2}}, n_sections=2)
    r, lo, hi, ns = gates._pooled(f)
    assert ns == 2 and lo <= r <= hi
    assert gates.interval_method(f) == "bootstrap over null clones within section"


def test_direction_rule_order():
    st = {"outcome": None, "verdicts": {"H2": "supported", "H3": "inconclusive"}, "flags": {"null_quality": "approximate", "corrections_sufficient": False}}
    assert gates.direction(st) == "B"
    st["verdicts"]["H3"] = "supported"
    assert gates.direction(st) == "A"
    st["flags"]["corrections_sufficient"] = True
    assert gates.direction(st) == "C"
    st["flags"]["null_quality"] = "none"
    assert gates.direction(st) == "W"
    st["verdicts"]["H2"] = "refuted"
    assert gates.direction(st) == "D"
    st["outcome"] = "F_E3"
    assert gates.direction(st) == "T"


def test_g3_maps_quality_to_h4():
    sel = {"null_quality": "approximate", "selected_null": "N2", "quality": {"N2": "approximate"}, "power20": {"N0": 0.5, "N2": 0.2}}
    g = gates.g3(sel)
    assert g["H4"] == "inconclusive" and g["selected_null"] == "N2"
    assert gates.g3(None)["H4"] == "not_evaluable"
    g4 = gates.g4(None, None, None, sel, {})
    assert g4["H5"] == "not_evaluable" and g4["too_conservative"] is True
