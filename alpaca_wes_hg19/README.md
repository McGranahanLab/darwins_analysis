# alpaca_wes_hg19

WES ALPACA pipeline for TRACERx 842, hg19 (Piotr, 2026-12-02). The code mirrors the pipeline in
`/nemo/project/proj-tracerx-lung/tctProjects/CN-CCF/tracerx800/hg19` (input generation + ALPACA run;
the `hg38` folder holds the same code with hg38 options).

- Inputs: `.../tracerx800/hg19/alpaca_input/tx842/default_run/<tumour_id>/` (standard ALPACA input).
- Outputs: `.../tracerx800/hg19/alpaca_output/tx842/default_run/` (`all_solutions`, `cohort_results`, `reports`, `tumour_results`).
- Problematic multi-tumour patients are blacklisted in `alpaca_input_generation/nextflow.config`.
- The results have no WGD calls and no post-WGD correction. Corrected values are in tx_data.

## After the run (to be added at the end of the pipeline)

1. tx_data build (reads the run via `alpaca_wes_input` / `alpaca_wes_output` in tx_data `catalog/_sources.yml`).
2. `WGD_pipeline/run.sh config.wes.toml`: PGDD → WGD calls → post-WGD correction → CCD on the corrected copy number.
3. tx_data build again (WGD calls, `alpaca_corrected`, `alpaca_ccd_corrected`).
4. Release links → the corrected tx_data tables.

Code: to be pushed by Piotr.
