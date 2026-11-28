# Validation status and known limitations

## Scope of verification

The accompanying software test checks only the original GTEx scripts on deterministic artificial inputs. The other scripts are retained as historical research-development examples. A source manifest provides file-level provenance for this selected snapshot. The full biological pipeline, original environment, data releases and archived scientific conclusions have not been independently reproduced.

## Aim 1

- The per-tissue script uses a strict `>` threshold, whereas the written thesis describes `>=`. It strips Ensembl versions; downstream joins need explicit identifier alignment.
- Tier1 uses selected samples (first 200 by default), not a representative organ-level summary; its retry logic may append partially written output after a parser failure.
- Archived fallback detection indicators are binary thresholded median values, not sample-level detection frequencies. They are excluded.
- Candidate filtering can treat the presence of an HPA RNA or protein record as evidence under a protein-validation heuristic. This is not experimental confirmation of cell-surface protein expression. Cross-source expression measures may be on different scales.
- PSS and ImmPort tolerance analyses are excluded because provenance problems include synthetic scores and test fixtures in historical analysis files. This repository does not validate the PSS-derived candidate ranking.

## Aim 2

- The CellChat driver can fall back to a distinct ligand-receptor expression score. Fallback output must not be interpreted as CellChat probability output.
- In silico expression perturbations and regulatory-potential metrics are hypotheses, not experimental or clinical evidence. The two models use different scoring quantities and perturbation implementation details.
- Edge extraction relies on positional ligand-receptor metadata alignment. Duplicate mapping keys can inflate edge counts. The supplied pathway map includes legacy labels excluded by the standardizer; `other` is also excluded.
- Significant edge aggregation uses unadjusted edge p-values at the specified alpha; missing pathway activity is filled with zero. This assumes absence of an edge means zero observed modeled activity rather than unavailable data.
- PAR returns missing for zero baseline. Advancement requires a threshold, interval and concordance; missing support remains missing. The NicheNet score is a custom product of corrected AUPR, sender expression and receptor expression weights.
- The lung group map is dataset-specific and groups mature NKT cells with NK cells. It must not be reused indiscriminately.
- Archived comparison tables contain repeated lung matching keys with distinct baseline activity values. Their independence and origin are unresolved. Tiny floating-point values around zero can affect sign classification. Cross-model summary results are not distributed.
- The historical bootstrap comparison script is excluded, including a permutation procedure that does not change the mean of the permuted values.

## Remaining release work

Confirm permissions and licensing; review the selected original code for identifiers and confidential content; resolve portability, prepared-object dependencies and ambiguous matching keys; run an R environment smoke test and record versions. This is a curation snapshot, not a validated release.

## Portfolio packaging check (2026-11-28)

All three Python sources parsed successfully. The two GTEx scripts passed the bundled synthetic smoke test using Python 3.13.5, pandas 2.2.3, NumPy 2.3.5 and PyYAML 6.0.3. The candidate integration script was not executed in this packaging check. Rscript is unavailable in the packaging environment; R execution remains unverified.
