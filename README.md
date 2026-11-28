# Cross-organ expression and immune signaling modeling

**Selected research-development code | 2025–2026**

This repository contains selected computational methods developed during independent research and subsequent MSc thesis research in biotechnology at Johns Hopkins University. The research explored cross-organ surface-marker selection and computational evaluation of ligand substitutions in immune signaling networks.

## Scope

The collection is a methods portfolio, not a reproduction of the submitted thesis or a validated therapeutic prediction system. It includes historical source code, configuration examples, and a small synthetic-data software test. The privilege similarity score (PSS) implementation, tolerance-score analysis, thesis figures and biological result tables are excluded pending provenance review. The ligand panel is predefined for modeling purposes; this repository does not establish that it was selected by a validated scoring framework.

## Computational modules

| Module | Methods | Location |
| --- | --- | --- |
| Expression preprocessing | Chunked GTEx GCT reading, sample ID normalization, organ-level medians and detection fractions | `scripts/aim1/` |
| Candidate integration | Surface-protein filtering, tissue expression integration, deduplication and diagnostic outputs | `scripts/aim1/aim1_filter_and_merge.py` |
| Communication modeling | CellChat network inference, sparse matrices, in silico expression perturbation, logging | `scripts/aim2/` |
| Regulatory modeling | NicheNet ligand activity, expression-weighted regulatory support and NK/T receiver contexts | `scripts/aim2/aim2_nichenet_from_prepped_nkt_v1.5_FIXED_CLEAN.R` |
| Network summaries | Edge extraction, mapping, activity aggregation, baseline/post-perturbation ratios and cross-model comparison | `scripts/aim2/` |

## Workflow

1. Preprocess expression and metadata; integrate candidate annotations.
2. Supply prepared single-cell objects and explicit ligand mappings to the historical modeling workflows.
3. Extract and standardize CellChat edges using cell-type and pathway mappings.
4. Aggregate significant edge probabilities and calculate pathway/context PAR.
5. Use NicheNet priors and receiver programs to calculate custom expression-weighted nnPAR; compare direction across models.

PAR and nnPAR use a relative-change form, `1 - after / before`, when the baseline is nonzero. The underlying quantities differ between models. Neither metric establishes clinical efficacy or immune tolerance.

## Getting started

Python smoke test (from repository root):

```powershell
python -m pip install -r environment/requirements.txt
python tests/smoke_test_gtex.py
```

The test creates explicitly synthetic, deterministic data in a temporary directory and checks the two GTEx preprocessing scripts. It does not use or recreate thesis results.

For real data, review `config/aim1/tier1_config.example.yaml` and supply your own appropriately licensed inputs. See [execution notes](docs/execution.md) and [dependency inventory](environment/dependencies.md). Historical scripts retain their original machine-specific paths; full end-to-end execution is not presently portable. Prepared single-cell objects and the upstream preparation script are not included in this snapshot.

## Validation and limitations

See [validation status and limitations](docs/validation.md). Source-code review and arithmetic checks do not constitute biological validation. No biological result files are distributed. Original source files are preserved byte-for-byte; [source manifest](docs/source_manifest.csv) records their hashes. The example YAML, documentation and smoke test were prepared with AI assistance during portfolio curation, separately from the archived scripts. Original research code also used AI-assisted development; no claim of unaided authorship is made.

## Data and software sources

External inputs are not bundled: GTEx, Human Protein Atlas, UniProt, PaxDb, organ-integrated expression and single-cell atlases, CellChat and NicheNet model resources. Obtain these from their official providers under applicable terms. Record accessions, releases, citations and preprocessing details before running the workflows. The original GTEx configuration named v10; the release actually used for archived results remains unverified.

No open-source license has been selected. Confirm institutional, collaborator, dataset and intellectual-property permissions before public release or reuse.
