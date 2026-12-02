"""CCD port (apc/ccd.py) vs ALPACA's calculate_ccd."""

from __future__ import annotations

import math
import os
from pathlib import Path

import polars as pl
import pytest

from apc import ccd


def _cn(rows):
    return pl.DataFrame(rows, schema={"tumour_id": pl.String, "segment": pl.String, "clone": pl.String,
                                      "pred_CN_A": pl.Int64, "pred_CN_B": pl.Int64}, orient="row")


def test_max_pairwise_euclidean():
    cn = _cn([("T1", "1_0_10", "clone1", 1, 1), ("T1", "2_0_10", "clone1", 1, 1),
              ("T1", "1_0_10", "clone2", 2, 1), ("T1", "2_0_10", "clone2", 1, 1),
              ("T1", "1_0_10", "clone3", 1, 0), ("T1", "2_0_10", "clone3", 3, 1),
              ("T2", "1_0_10", "clone1", 1, 1)])
    out = ccd.ccd(cn)
    t1 = out.filter(pl.col("tumour_id") == "T1").row(0, named=True)
    # clone2 vs clone3: A (2,1) vs (1,3) -> 1, 4; B (1,1) vs (0,1) -> 1  => sqrt(1+4+1)
    assert math.isclose(t1["ccd"], math.sqrt(6)) and (t1["most_different_clone_1"], t1["most_different_clone_2"]) == ("clone2", "clone3")
    assert out.filter(pl.col("tumour_id") == "T2")["ccd"][0] == 0.0       # one clone


def test_corrected_vs_original():
    cn = _cn([("T1", "1_0_10", "clone1", 2, 2), ("T1", "1_0_10", "clone2", 2, 2)]).with_columns(
        pl.Series("pred_CN_A_original", [4, 2]), pl.Series("pred_CN_B_original", [2, 2]),
        pl.Series("corrected", [True, False]))
    r = ccd.ccd_corrected(cn).row(0, named=True)
    assert r["ccd"] == 0.0 and r["ccd_original"] == 2.0 and r["ccd_delta"] == -2.0 and r["tumour_corrected"]


def test_sex_chromosomes_accepted_and_unsanitised_rejected():
    cn = _cn([("T1", "X_0_10", "clone1", 1, 0), ("T1", "1_0_10", "clone1", 1, 1),
              ("T1", "X_0_10", "clone2", 2, 0), ("T1", "1_0_10", "clone2", 1, 1)])
    assert ccd.ccd(cn)["ccd"][0] == 1.0
    with pytest.raises(ValueError, match="canonical chromosome"):
        ccd.ccd(_cn([("T1", "chrX_0_10", "clone1", 1, 0)]))


ALPACA_SRC = Path(os.environ.get("ALPACA_SRC", "/tmp/alpaca_model"))
TX = Path(os.environ.get("TX_DATA_DIR", Path(__file__).resolve().parents[3] / "tx_data" / "data"))


@pytest.mark.skipif(not (ALPACA_SRC / "alpaca" / "analysis.py").is_file() or not (TX / "alpaca.parquet").is_file(),
                    reason="needs an ALPACA-model checkout (ALPACA_SRC) and a tx_data build (TX_DATA_DIR)")
def test_port_matches_alpaca_on_tx_data(tmp_path):
    import sys
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    sys.path.insert(0, str(ALPACA_SRC))
    from alpaca.analysis import calculate_ccd

    cn = pl.read_parquet(TX / "alpaca.parquet").select("tumour_id", "segment", "clone", "pred_CN_A", "pred_CN_B")
    f = tmp_path / "alpaca.csv"
    cn.write_csv(f)
    ref = pl.from_pandas(calculate_ccd(str(f))).rename({"CCD": "ref"})
    mine = ccd.ccd(cn).join(ref, on="tumour_id")
    assert mine.height == ref.height
    assert ((mine["ccd"] - mine["ref"]).abs() < 1e-9).all()
