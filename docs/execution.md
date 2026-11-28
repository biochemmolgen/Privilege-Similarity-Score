# Execution notes

## Aim 1

From the repository root, copy `config/aim1/tier1_config.example.yaml` to `config/aim1/tier1_config.local.yaml`, set actual file paths and choose an output directory separate from archived research results. The GCT readers expect the first two GCT header lines followed by a column header. The historical tier1 header reader expects an uncompressed text GCT. The tissue metadata must contain sample IDs and tissue labels. Example commands:

```powershell
python scripts/aim1/aim1_per_tissue.py config/aim1/tier1_config.local.yaml
python scripts/aim1/tier1_pipeline.py config/aim1/tier1_config.local.yaml
```

The two scripts calculate different summaries. Tier1 defaults to the first 200 samples unless selection is specified; detection is expression > 0. The per-tissue script uses the configured strict > threshold. The candidate integration script has hard-coded input paths and optional branches; inspect and adapt a separate working copy before running.

## Aim 2

The historical CellChat discovery driver supports `--scan-dirs`, `--file`, `--out-root` and `--mode list` for input discovery. Supply a new output location and explicitly review the default scan locations and automatic package installation settings.

`run_par_from_prepped_cellchat_v1.R` expects a prepared CellChat RDS, dataset identifier, pair identifier and output directory, optionally target gene, substitute gene, sender group, add/replace mode and quantile. It calls four neighboring R scripts. Its three mapping/template paths are hard-coded to the historical L: drive; point a separate working copy to the files under `config/aim2/`. Use a mapping specific to the input organ/dataset, not the lung example for every tissue. Use new output directories for each run. The standardizer requires eight positional arguments and writes an audit CSV.

The NicheNet workflow expects `PREPPED_ROOT`, `MAP_CSV`, `OUT_ROOT` and available ligand-target matrix and ligand-receptor network priors, with optional model directory or explicit RDS paths. The mapping must identify dataset, sender group, target and substitute genes. Run with explicit `key=value` arguments after inspecting the source. Input objects must include aligned expression and metadata. The preparation workflow and full mapping table are not included yet. Bootstrap and permutation options are disabled by default.

`build_PAR_vs_nnPAR_HKL.r` reads historical absolute paths to the two formal comparison tables and writes summaries. Those tables are not distributed. Inspect the input keys and resolve ambiguous repeated contexts before interpreting aggregate results. Adapt a working copy, not the archived source. No end-to-end R execution has been performed for this portfolio package.
