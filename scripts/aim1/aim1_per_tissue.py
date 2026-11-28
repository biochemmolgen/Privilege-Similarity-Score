# aim1_per_tissue.py — chunked, ID-normalized GTEx processing with diagnostics
import sys, yaml, re
import pandas as pd
from pathlib import Path

DEFAULT_ORGANS = {
    "Liver":  ["Liver"],
    "Kidney": ["Kidney"],   # matches "Kidney - Cortex"
    "Heart":  ["Heart"],    # LV + Atrial Appendage
    "Lung":   ["Lung"],
}

def load_config(p):
    with open(p, "r") as f:
        return yaml.safe_load(f)

def canon_id(x: str) -> str:
    """Canonicalize sample IDs so metadata and GCT columns align."""
    s = str(x).strip().upper()
    s = s.replace(".", "-")
    # collapse multiple hyphens, remove stray spaces
    s = re.sub(r"\s+", "", s)
    s = re.sub(r"-{2,}", "-", s)
    return s

def pick_cols_from_gct(gct_path):
    """Read just the header row (after 2 GCT header lines) to get column names."""
    hdr = pd.read_csv(gct_path, sep="\t", skiprows=2, nrows=0, low_memory=False)
    cols = list(hdr.columns)
    id_col = "Name" if "Name" in cols else cols[0]
    # Some GCTs also have a "Description" second column; we ignore it.
    return id_col, cols

def main(cfg_path):
    cfg = load_config(cfg_path)
    outdir = Path(cfg.get("output", {}).get("dir", cfg.get("out_dir", ".")))
    outdir.mkdir(parents=True, exist_ok=True)

    # --- Inputs from YAML ---
    tpm_path   = cfg["paths"]["gtex_tpm"]
    meta_key   = "gtex_samples" if "gtex_samples" in cfg["paths"] else ("gtex_meta" if "gtex_meta" in cfg["paths"] else None)
    if meta_key is None:
        raise RuntimeError("YAML 'paths' must contain 'gtex_samples' (or 'gtex_meta').")
    meta_path  = cfg["paths"][meta_key]
    organs_map = cfg.get("tissue_map", DEFAULT_ORGANS)
    detect_thr = float(cfg.get("thresholds", {}).get("ntpm_detect", 0.0))
    chunk_rows = int(cfg.get("chunk_rows", 1000))

    # --- Load metadata (samples + tissue labels) ---
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)
    # Sample ID column
    samp_col = "SAMPID" if "SAMPID" in meta.columns else meta.columns[0]
    # Tissue column (pick best available)
    tissue_col = next((c for c in ["SMTSD","SMTS","Tissue","tissue"] if c in meta.columns), None)
    if tissue_col is None:
        raise RuntimeError("Could not find a GTEx tissue column (SMTSD/SMTS/Tissue) in metadata.")

    # Canonicalize metadata sample IDs
    meta["_SAMP_CANON_"] = meta[samp_col].astype(str).map(canon_id)

    # --- GCT header -> sample columns ---
    id_col, gct_cols = pick_cols_from_gct(tpm_path)
    # Skip non-sample GCT columns
    gct_non_sample = {id_col, "Description"}
    gct_sample_cols = [c for c in gct_cols if c not in gct_non_sample]
    # Canon map: canonical -> actual GCT column name
    gct_canon_to_actual = {canon_id(c): c for c in gct_sample_cols}
    gct_canon_set = set(gct_canon_to_actual.keys())

    # --- Build organ -> canonical sample list from metadata ---
    organ_to_samples = {}
    for organ, keywords in organs_map.items():
        mask = meta[tissue_col].astype(str).str.contains("|".join(keywords), case=False, na=False)
        samp_canons = meta.loc[mask, "_SAMP_CANON_"].tolist()
        organ_to_samples[organ] = samp_canons

    # Intersect with available GCT columns (by canonical form)
    organ_to_gct_actual = {}
    for organ, samp_canons in organ_to_samples.items():
        actual = [gct_canon_to_actual[s] for s in samp_canons if s in gct_canon_set]
        organ_to_gct_actual[organ] = actual

    # Quick diagnostics
    needed = sorted({c for cols in organ_to_gct_actual.values() for c in cols})
    meta_total = sum(len(v) for v in organ_to_samples.values())
    meta_unique = len({x for v in organ_to_samples.values() for x in v})
    print(f"[diag] GCT sample columns: {len(gct_sample_cols)}")
    print(f"[diag] Metadata samples (total/unique): {meta_total}/{meta_unique}")
    print(f"[diag] Needed samples present in GCT: {len(needed)}")

    if len(needed) == 0:
        # Show a few examples to help debugging
        meta_any = next(iter(organ_to_samples.values()), [])
        meta_examples = list(meta_any)[:5]
        gct_examples = list(gct_canon_set)[:5]
        print("[diag] Example metadata sample IDs (canonicalized):", meta_examples)
        print("[diag] Example GCT column IDs (canonicalized):", gct_examples)
        raise RuntimeError("No overlapping sample IDs between metadata and GCT columns for selected organs (after normalization).")

    # --- Chunked read over genes (rows) for the selected columns only ---
    usecols = [id_col] + needed
    dtypes = {c: "float32" for c in needed}
    dtypes[id_col] = "string"

    med_parts, det_parts = [], []
    reader = pd.read_csv(
        tpm_path,
        sep="\t",
        skiprows=2,
        usecols=usecols,
        dtype=dtypes,
        chunksize=chunk_rows,
        low_memory=False,
    )

    for i, chunk in enumerate(reader, start=1):
        # index by gene id (strip Ensembl version)
        chunk[id_col] = chunk[id_col].astype(str).str.replace(r"\.\d+$", "", regex=True)
        chunk = chunk.set_index(id_col)

        organ_meds = {}
        organ_dets = {}
        for organ, actual_cols in organ_to_gct_actual.items():
            if not actual_cols:
                continue
            sub = chunk[actual_cols]
            organ_meds[organ] = sub.median(axis=1)
            organ_dets[organ] = (sub.gt(detect_thr)).sum(axis=1) / float(len(actual_cols))

        if organ_meds:
            med_parts.append(pd.DataFrame(organ_meds))
            det_parts.append(pd.DataFrame(organ_dets))

        if i % 25 == 0:
            print(f"[aim1] processed ~{i*chunk_rows:,} rows…")

    med_df = pd.concat(med_parts).sort_index()
    det_df = pd.concat(det_parts).sort_index()
    med_df.index.name = "gene"
    det_df.index.name = "gene"

    med_path = outdir / "gtex_tissue_medians.csv"
    det_path = outdir / "gtex_tissue_detectfrac.csv"
    med_df.to_csv(med_path)
    det_df.to_csv(det_path)

    print(f"[aim1] wrote tissue medians: {med_path}")
    print(f"[aim1] wrote detection fractions: {det_path}")
    for organ, cols in organ_to_gct_actual.items():
        print(f"[aim1] {organ}: {len(cols)} samples used; detect_thr={detect_thr}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python aim1_per_tissue.py tier1_config.yaml")
        sys.exit(1)
    main(sys.argv[1])
