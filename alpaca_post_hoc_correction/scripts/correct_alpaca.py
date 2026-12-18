"""Correct ALPACA clone copy number with the agreed WGD calls (prototype).

Usage:
  pixi run correct --alpaca <alpaca.parquet|csv> --clone-proportions <clone_proportions.parquet|tsv> \
      --tree <alpaca_wgd_ratios.parquet|tsv> --wgd-calls <WGD output>/05_table/wgd_calls.tsv \
      --out <release dir> [--min-quality 0.3]

Every input and the output location are parameters (Piotr, 2026-11-13: nothing hardcoded; a
micropipeline will wire the modules together later). `--alpaca`: per (tumour, segment, clone)
pred_CN_A/B (tx_data `alpaca`). `--clone-proportions`: which clones have cells (tx_data
`clone_proportions`). `--tree`: clone -> parent (tx_data `alpaca_wgd_ratios`, or any table with
tumour_id, clone, parent). `--wgd-calls`: the WGD pipeline's step 05 wgd_calls.tsv.
Writes `<out>/`: alpaca_corrected.parquet (alpaca schema + pred_CN_*_original + corrected),
wgd_ratios_corrected.tsv (ALPACA's 12-column format), ratio_comparison.tsv, corrections.tsv
(one row per corrected clone), skipped.tsv, flags.tsv (ALPACA vs calls disagreements left after
correction: flagged, not fixed), ccd_corrected.tsv (ALPACA's clone copy number diversity per tumour on the
corrected copy number, plus the uncorrected value; apc/ccd.py), run.json (inputs and counts).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from apc import ccd, correct  # noqa: E402


def read_any(p: Path) -> pl.DataFrame:
    if p.suffix == ".parquet":
        return pl.read_parquet(p)
    return pl.read_csv(p, separator="\t" if p.suffix in (".tsv", ".txt") else ",", null_values=["NA"],
                       infer_schema_length=None)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alpaca", type=Path, required=True)
    ap.add_argument("--clone-proportions", type=Path, required=True)
    ap.add_argument("--tree", type=Path, required=True, help="table with tumour_id, clone, parent")
    ap.add_argument("--wgd-calls", type=Path, required=True)
    ap.add_argument("--min-quality", type=float, help="correct only tumours whose WGD call quality is at least this")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    alpaca = read_any(args.alpaca)
    res = correct.run(alpaca, read_any(args.clone_proportions), read_any(args.wgd_calls),
                      read_any(args.tree), args.min_quality)
    if alpaca.height and not res["wgd_ratios_corrected"].height:
        # 2026-12-18: every tumour skipped ("no tree": empty tx_data alpaca_wgd_ratios) wrote an empty
        # wgd_ratios_corrected.tsv and tx_data failed later with "empty CSV". Stop here with the reason.
        why = res["skipped"].group_by("reason").len().sort("len", descending=True)
        raise SystemExit(
            f"correction: 0 of {alpaca['tumour_id'].n_unique()} ALPACA tumours could be processed; "
            "nothing written. Skipped by reason:\n"
            + "\n".join(f"  {n:>5}  {r}" for r, n in why.iter_rows())
            + "\n  'no tree': --tree has none of these tumours (is tx_data alpaca_wgd_ratios empty?)"
            "\n  'no WGD calls': --wgd-calls has none of these tumour_ids")
    args.out.mkdir(parents=True, exist_ok=True)
    res["alpaca_corrected"].write_parquet(args.out / "alpaca_corrected.parquet")
    res["ccd_corrected"] = ccd.ccd_corrected(res["alpaca_corrected"])
    for k in ("wgd_ratios_corrected", "ratio_comparison", "corrections", "skipped", "flags", "ccd_corrected"):
        res[k].write_csv(args.out / f"{k}.tsv", separator="\t", null_value="NA")
    cn = res["alpaca_corrected"]
    run = {"inputs": {k: str(getattr(args, k)) for k in ("alpaca", "clone_proportions", "tree", "wgd_calls")},
           "min_quality": args.min_quality,
           "tumours": cn["tumour_id"].n_unique(), "tumours_corrected": res["corrections"]["tumour_id"].n_unique()
           if res["corrections"].height else 0,
           "clones_corrected": res["corrections"].height, "rows_changed": int(cn["corrected"].sum()),
           "skipped": res["skipped"].height,
           "ccd_changed": int((res["ccd_corrected"]["ccd_delta"] != 0).sum()),
           "flags": dict(res["flags"].group_by("flag").len().iter_rows()) if res["flags"].height else {}}
    (args.out / "run.json").write_text(json.dumps(run, indent=2) + "\n")
    print(json.dumps(run, indent=2))
    if res["corrections"].height:
        print(res["corrections"].select("tumour_id", "clone", "children_with_gd", "bp_fraction_changed",
                                        "ratio_A_before", "ratio_A_after", "children_ratio_before",
                                        "children_ratio_after"))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
