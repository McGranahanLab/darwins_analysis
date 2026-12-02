"""Clone copy number diversity (CCD), a port of ALPACA's `calculate_ccd` (ALPACA-model
`alpaca/analysis.py`, `alpaca ccd`, commit 79cf12d).

Per tumour (chromosomes as sanitised by tx_data, incl. X/Y): each clone is a vector of its allele-specific copy numbers over all segments (sorted by
chromosome and start; all pred_CN_A values, then all pred_CN_B values). CCD = the largest Euclidean
distance between any two clones of the tumour. One clone -> 0. Segments are not length-weighted.

Added to the WGD pipeline after the post-hoc correction (Piotr, 2026-12-02) so CCD is computed on the
corrected copy number; the uncorrected value is kept alongside for comparison.
"""

from __future__ import annotations

import itertools

import numpy as np
import polars as pl

ALLELES = ("pred_CN_A", "pred_CN_B")
# Chromosome names come sanitised from tx_data (1-22, X, Y, MT; Piotr, 2026-12-02). ALPACA's own
# calculate_ccd casts the chromosome to int and so rejects X/Y; here they sort after 22. The order only
# decides how the vectors are laid out (the same for every clone), so the distance is unaffected.
CHR_ORDER = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}
SEGMENT_RE = r"^(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)_\d+_\d+$"


def _tumour_ccd(cn: pl.DataFrame, a: str, b: str) -> tuple[float, str | None, str | None]:
    cn = cn.with_columns(pl.col("segment").str.split("_").list.get(0).replace_strict(CHR_ORDER, return_dtype=pl.Int64)
                         .alias("_chr"),
                         pl.col("segment").str.split("_").list.get(1).cast(pl.Int64).alias("_start"))
    cn = cn.sort("_chr", "_start", "clone")
    clones = cn["clone"].unique(maintain_order=True).to_list()
    vec = {}
    for c in clones:
        sub = cn.filter(pl.col("clone") == c)
        vec[c] = np.concatenate([sub[a].to_numpy(), sub[b].to_numpy()]).astype(float)
    lengths = {len(v) for v in vec.values()}
    if len(lengths) > 1:
        raise ValueError(f"clones have different segment sets ({sorted(lengths)} values)")
    best, pair = 0.0, (None, None)
    for x, y in itertools.combinations(clones, 2):
        d = float(np.linalg.norm(vec[x] - vec[y]))
        if d > best:                         # strict >, as ALPACA: the first maximal pair wins
            best, pair = d, (x, y)
    return best, pair[0], pair[1]


def ccd(cn: pl.DataFrame, alleles: tuple[str, str] = ALLELES) -> pl.DataFrame:
    """One row per tumour: tumour_id, n_clones, ccd, most_different_clone_1/2."""
    bad = cn.filter(~pl.col("segment").str.contains(SEGMENT_RE))
    if bad.height:
        raise ValueError("segment must be 'chromosome_start_end' with a tx_data canonical chromosome (1-22, X, Y, MT), "
                         f"e.g. {bad['segment'][0]!r}")
    rows = []
    for (tid,), g in cn.group_by("tumour_id", maintain_order=True):
        d, c1, c2 = _tumour_ccd(g, *alleles)
        rows.append({"tumour_id": tid, "n_clones": g["clone"].n_unique(), "ccd": d,
                     "most_different_clone_1": c1, "most_different_clone_2": c2})
    return pl.DataFrame(rows, schema={"tumour_id": pl.String, "n_clones": pl.Int64, "ccd": pl.Float64,
                                      "most_different_clone_1": pl.String, "most_different_clone_2": pl.String}
                        ).sort("tumour_id")


def ccd_corrected(alpaca_corrected: pl.DataFrame) -> pl.DataFrame:
    """CCD on the corrected copy number, with the uncorrected (original ALPACA) value next to it.

    Columns: tumour_id, n_clones, ccd, ccd_original, ccd_delta (ccd - ccd_original), tumour_corrected,
    most_different_clone_1/2 (corrected data).
    """
    after = ccd(alpaca_corrected)
    before = ccd(alpaca_corrected, ("pred_CN_A_original", "pred_CN_B_original")).select(
        "tumour_id", pl.col("ccd").alias("ccd_original"))
    changed = alpaca_corrected.group_by("tumour_id").agg(pl.col("corrected").any().alias("tumour_corrected"))
    return (after.join(before, on="tumour_id").join(changed, on="tumour_id")
            .with_columns((pl.col("ccd") - pl.col("ccd_original")).alias("ccd_delta"))
            .select("tumour_id", "n_clones", "ccd", "ccd_original", "ccd_delta", "tumour_corrected",
                    "most_different_clone_1", "most_different_clone_2"))
