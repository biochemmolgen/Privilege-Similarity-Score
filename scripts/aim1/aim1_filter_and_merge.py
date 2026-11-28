# aim1_filter_and_merge.py
# Build + filter an Aim 1 candidate matrix:
# surface-only (UniProt) â†’ organ expression (Organ-integrated .txt, organ .h5ad optional, HPA optional)
# â†’ immune profiling (HPA immune optional) â†’ PaxDb boosts (optional)
# Now with: HPA "protein present" validation, organ-common flag, de-duplication, and plot-ready outputs.

import os, sys
import pandas as pd
import numpy as np
try:
    import matplotlib.pyplot as plt
    _HAS_MPL = True
except Exception:
    _HAS_MPL = False

from pathlib import Path

HERE = Path(__file__).resolve().parent

# -----------------------------
# MODE & thresholds
# -----------------------------
MODE = "immunogenic"    # "immunogenic" or "tolerogenic"

# Floors/caps
MIN_ORGAN_NTPM   = 1.0     # min organ RNA (bulk/h5ad/HPA)
MAX_IMMUNE_NTPM  = 1.0     # tolerogenic mode: upper cap for immune tissues
MIN_GTEX_TPM     = 0.25    # GTEx overall median TPM floor
COMMON_MIN_ORGANS = 3      # how many organs to count as "common"

# Immunogenic soft boosts (not hard filters)
IMMUNE_SOFT_MIN = 0.5      # HPA immune median threshold for a boost
PAX_SOFT_MIN    = 0.5      # PaxDb organ ppm threshold for a boost

# Protein validation mode using HPA files
#   "off":   do nothing
#   "soft":  add +1 score if HPA RNA/Protein record exists for the gene
#   "strict": require presence of HPA record for pass_all
PROTEIN_VALIDATION = "soft"

ORGAN_LIST = ["liver", "kidney", "heart", "lung"]

# -----------------------------
# Region-aware tissue expressions for HPA/PaxDb matching
# -----------------------------
TISSUE_MAP = {
    "liver": [
        "liver", "hepatic", ("liver","left"), ("liver","right"),
        ("liver","lobe"), ("liver","duct"), ("liver","bile"), ("hepatic","artery"),
    ],
    "kidney": [
        "kidney", "renal",
        ("kidney","cortex"), ("renal","cortex"),
        ("kidney","medulla"), ("renal","medulla"),
        ("kidney","papilla"), ("renal","papilla"),
        ("kidney","glomerul"), ("renal","glomerul"),
        ("kidney","tubule"), ("renal","tubule"),
        ("proximal","tubule"), ("distal","tubule"),
    ],
    "heart": [
        "heart", "cardiac", "myocard",
        ("heart","atri"), ("heart","ventric"),
        ("cardiac","atri"), ("cardiac","ventric"),
        ("atrial","appendage"),
        ("coronary","artery"), ("coronary","vein"),
        ("heart","muscle"),
    ],
    "lung": [
        "lung", "pulmon", "respirat",
        ("lung","alveol"), ("lung","bronch"), ("lung","bronchiol"),
        ("lung","airway"), ("lung","parenchyma"),
        "bronchus", "bronchi", "alveoli", "trachea"
    ],
    "immune": [
        "spleen", "lymph node", "lymphnode", "lymphoid", "tonsil", "thymus",
        "bone marrow", "marrow",
        "leukocyte", "lymphocyte", "monocyte", "granulocyte",
        "blood", "whole blood", "peripheral blood", "pbmc"
    ],
}

# -----------------------------
# Organ â€œintegratedâ€ text files (primary organ evidence)
# -----------------------------
ORGAN_BULK_FILES = {
    "liver":  r"F:\ResearchProjects\hlae_biomod\data\9606-LIVER-integrated.txt",
    "heart":  r"F:\ResearchProjects\hlae_biomod\data\9606-HEART-integrated.txt",
    "lung":   r"F:\ResearchProjects\hlae_biomod\data\9606-LUNG-integrated.txt",
    "kidney": r"F:\ResearchProjects\hlae_biomod\data\9606-KIDNEY-integrated.txt",
}

# -----------------------------
# Optional: organ-level single-cell atlases (.h5ad)
# We summarize per-gene median across ALL cells in each file.
# -----------------------------
ORGAN_H5AD_FILES = {
    "kidney": r"F:\ResearchProjects\hlae_biomod\data\Kidney_TSP1_30_version2d_10X_smartseq_scvi_Nov122024.h5ad",
    "heart":  r"F:\ResearchProjects\hlae_biomod\data\Heart_TSP1_30_version2d_10X_smartseq_scvi_Nov122024.h5ad",
    "liver":  r"F:\ResearchProjects\hlae_biomod\data\Liver_TSP1_30_version2d_10X_smartseq_scvi_Nov122024.h5ad",
    "lung":   r"F:\ResearchProjects\hlae_biomod\data\Lung_TSP1_30_version2d_10X_smartseq_scvi_Nov122024.h5ad",
}

# -----------------------------
# Helpers
# -----------------------------
def _read_csv(path, **kw):
    """Wrapper around pd.read_csv that avoids passing low_memory to the Python engine."""
    engine = kw.get("engine", "c")
    if engine != "c" and "low_memory" in kw:
        kw = {k: v for k, v in kw.items() if k != "low_memory"}
    return pd.read_csv(path, **kw)

def _norm(s: str) -> str:
    return str(s).lower().replace("_"," ").replace("-"," ").strip()

def _col_matches_expr(col: str, expr) -> bool:
    c = _norm(col)
    if isinstance(expr, (tuple, list)):
        return all(term in c for term in [t.lower() for t in expr])
    else:
        return expr.lower() in c

def _match_cols_expr(cols, exprs):
    out = []
    for col in cols:
        if any(_col_matches_expr(col, e) for e in exprs):
            out.append(col)
    return sorted(set(out))

def _best_by_groups(df_pivot, groups):
    out = {}
    for g, exprs in groups.items():
        cols = _match_cols_expr(df_pivot.columns, exprs)
        out[g] = df_pivot[cols].median(axis=1) if cols else pd.Series(index=df_pivot.index, dtype="float64")
    return out

# -------- Organ integrated text readers (FIXED + DEDUP) --------
def _read_organ_bulk_file(path: str) -> pd.Series:
    """Robust reader; first col=gene; rest numeric; median across columns; dedup genes by median."""
    df = None
    strategies = [
        {"sep": "\t", "engine": "c", "low_memory": False},
        {"sep": ",",  "engine": "c", "low_memory": False},
        {"sep": "\t", "engine": "python"},
        {"sep": ",",  "engine": "python"},
        {"sep": None, "engine": "python"},
    ]
    last_err = None
    for args in strategies:
        try:
            df = _read_csv(path, on_bad_lines="skip", **args)
            if df.shape[1] >= 2:
                break
        except Exception as e:
            last_err = e
            df = None
    if df is None:
        raise last_err if last_err else RuntimeError(f"Could not parse organ file: {path}")

    gene_col = df.columns[0]
    df[gene_col] = df[gene_col].astype(str).str.strip()
    df = df[df[gene_col].ne("") & df[gene_col].ne("nan")]

    num = df.drop(columns=[gene_col]).apply(pd.to_numeric, errors="coerce")
    med = num.median(axis=1, skipna=True)

    idx = df[gene_col].astype(str).str.split(".", n=1).str[0].str.strip()
    s = pd.Series(med.values, index=idx)

    dup_counts = idx.value_counts()
    n_dup = int((dup_counts > 1).sum())
    if n_dup:
        print(f"[organ-bulk] collapsed {n_dup} duplicated gene labels in {Path(path).name}")
    s = s.groupby(s.index).median()

    s.index = pd.Index(s.index, name="gene_symbol")
    return s

def _read_organ_bulk_files(files_map: dict) -> pd.DataFrame:
    out = {}
    for organ, path in files_map.items():
        try:
            if path and Path(path).exists():
                print(f"[organ-bulk] reading {organ}: {path}")
                s = _read_organ_bulk_file(path)
                out[organ] = s
            else:
                print(f"[organ-bulk] SKIP missing: {organ} ({path})")
        except Exception as e:
            print(f"[organ-bulk] WARNING for {organ}: {e}")
    if not out:
        return pd.DataFrame(columns=["gene_symbol"])
    df = pd.concat(out, axis=1)
    if isinstance(df.columns, pd.MultiIndex):
        df.columns = df.columns.droplevel(0)
    df.index.name = "gene_symbol"
    return df.reset_index()

# -------- h5ad readers (LAYER-AWARE + GENE-SUBSET + CHUNKED) --------
def _pick_gene_names_frame(var):
    cands = [c for c in ["gene_symbol","gene_symbols","symbol","features","gene","gene_id"] if c in var.columns]
    if cands:
        s = var[cands[0]].astype(str)
    else:
        s = var.index.astype(str)
    return s.str.split(".", n=1).str[0]

def _build_gene_index(var_names_clean, target_genes):
    var_upper = var_names_clean.str.upper().to_list()
    pos = {}
    for i, gn in enumerate(var_upper):
        pos.setdefault(gn, i)
    idx = []
    out_names = []
    for g in target_genes:
        gu = str(g).split(".", 1)[0].upper()
        if gu in pos:
            idx.append(pos[gu])
            out_names.append(g)
    return idx, out_names

def _read_organ_h5ad_file_subset(path: str, target_genes, chunk_size=5000) -> pd.Series:
    try:
        import anndata as ad
        import numpy as np
        from scipy import sparse
    except Exception as e:
        raise RuntimeError(f"Missing packages to read .h5ad: {e}")

    # Try backed mode
    try:
        adata = ad.read_h5ad(path, backed="r")
        var_names_clean = _pick_gene_names_frame(adata.var)
        idx, out_names = _build_gene_index(var_names_clean, list(target_genes))
        if not idx:
            return pd.Series(dtype="float64", name="gene_symbol")

        n_cells = adata.n_obs
        g = len(idx)
        import numpy as np
        blocks = []
        for start in range(0, n_cells, chunk_size):
            stop = min(start + chunk_size, n_cells)
            X = adata.X[start:stop, idx]
            if hasattr(X, "toarray"):
                X = X.toarray()
            blocks.append(X)
        if not blocks:
            return pd.Series(dtype="float64", name="gene_symbol")
        M = np.vstack(blocks)
        med = np.median(M, axis=0)
        s = pd.Series(med, index=[str(n).split(".", 1)[0] for n in out_names])
        s.index.name = "gene_symbol"
        return s
    except Exception:
        # Fall back to full read (subset columns before summarizing)
        adata = ad.read_h5ad(path)
        var_names_clean = _pick_gene_names_frame(adata.var)
        idx, out_names = _build_gene_index(var_names_clean, list(target_genes))
        if not idx:
            return pd.Series(dtype="float64", name="gene_symbol")
        X = adata.X[:, idx]
        if hasattr(X, "toarray"):
            X = X.toarray()
        import numpy as np
        med = np.median(X, axis=0)
        s = pd.Series(med, index=[str(n).split(".", 1)[0] for n in out_names])
        s.index.name = "gene_symbol"
        return s

def _read_organ_h5ad_files(files_map: dict, target_genes) -> pd.DataFrame:
    out = {}
    for organ, path in files_map.items():
        try:
            if path and Path(path).exists():
                print(f"[organ-h5ad] reading {organ}: {path}")
                s = _read_organ_h5ad_file_subset(path, target_genes)
                if not s.empty:
                    out[organ] = s
            else:
                print(f"[organ-h5ad] SKIP missing: {organ} ({path})")
        except Exception as e:
            print(f"[organ-h5ad] WARNING for {organ}: {e}")
    if not out:
        return pd.DataFrame(columns=["gene_symbol"])
    df = pd.DataFrame(out)
    df.index.name = "gene_symbol"
    return df.reset_index()
# -------- Antigen feature loader (IEDB-derived) --------
from math import log10

def _first_existing(*paths):
    for p in paths:
        if p and Path(p).exists():
            return Path(p)
    return None

def _normalize01(x: pd.Series) -> pd.Series:
    s = pd.to_numeric(x, errors="coerce").fillna(0.0)
    m = float(s.max()) if len(s) else 0.0
    return (s / m) if m > 0 else s

def _load_antigen_features(wd: Path) -> pd.DataFrame:
    """
    Prefer antigen_pressure_by_gene.csv; fall back to iedb_antigen_features_gene_total.csv;
    if neither exists, return empty DF.
    """
    # Try both ../data/derived and ./data/derived (depending how you invoke main())
    # --- inside _load_antigen_features(wd) ---
    # Try both ../data/derived, ./data/derived, and the sibling "Aim 2/data/derived"
    candidates = [
        wd / "data" / "derived" / "antigen_pressure_by_gene.csv",
        wd.parent / "data" / "derived" / "antigen_pressure_by_gene.csv",
        wd.parent / "Aim 2" / "data" / "derived" / "antigen_pressure_by_gene.csv",
        wd / "data" / "derived" / "iedb_antigen_features_gene_total.csv",
        wd.parent / "data" / "derived" / "iedb_antigen_features_gene_total.csv",
        wd.parent / "Aim 2" / "data" / "derived" / "iedb_antigen_features_gene_total.csv",
    ]

    p = _first_existing(*candidates)
    if not p:
        print("[antigen] No antigen feature table found; continuing without.")
        return pd.DataFrame({"gene_symbol": pd.Series(dtype="object")})

    df = pd.read_csv(p)
    # normalize column names we care about
    if "gene_symbol" not in df.columns:
        if "gene" in df.columns:
            df = df.rename(columns={"gene": "gene_symbol"})
        else:
            print(f"[antigen] Table lacks gene column: {p}")
            return pd.DataFrame({"gene_symbol": pd.Series(dtype="object")})

    # Keep only the useful columns if present
    keep = [c for c in [
        "gene_symbol","n_peptides","n_eluted","n_strong","n_weak",
        "ic50_min","ic50_mean","allele_count","classI_promiscuity",
        "classII_promiscuity","antigen_pressure"
    ] if c in df.columns]
    df = df[keep].copy()
    df["gene_symbol"] = df["gene_symbol"].astype(str).str.split(".", n=1).str[0].str.upper()

    # Create antigen_pressure if missing (simple composite)
    if "antigen_pressure" not in df.columns:
        z_parts = []
        for c in ("n_eluted","n_strong","allele_count"):
            if c in df.columns:
                z_parts.append(_normalize01(df[c]))
        df["antigen_pressure"] = sum(z_parts) if z_parts else 0.0

    # Convenience for Cytoscape
    if "ic50_min" in df.columns:
        s = pd.to_numeric(df["ic50_min"], errors="coerce")
        df["neglog10_ic50min"] = s.apply(lambda v: -log10(v) if (pd.notna(v) and v > 0) else pd.NA)

    print(f"[antigen] Loaded {p.name} (rows={len(df)})")
    return df
# -----------------------------
# Main
# -----------------------------
def main(
    workdir: str = None,
    xref_surface_csv: str = "id_xref_surface_only.csv",
    xref_gtex_map_csv: str = "id_xref_for_gtex.csv",
    gtex_summary_csv: str = "gtex_summary.csv",
    hpa_rna_csv: str = "hpa_rna_samples.csv",   # optional (validation + immune)
    paxdb_csv: str = "paxdb_protein.csv",       # optional
    hpa_protein_csv: str = "hpa_protein.csv",   # optional (protein presence validation),
    outdir: str = None,                         # <— NEW
):

    if workdir:
        os.chdir(workdir)
    wd = Path.cwd()
# Where to write outputs
    DEFAULT_OUTDIR = os.environ.get("AIM1_OUTDIR")
    OUT = Path(outdir or DEFAULT_OUTDIR or wd).expanduser()
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"[aim1] outputs → {OUT}", flush=True)

# Where to write outputs
    DEFAULT_OUTDIR = os.environ.get("AIM1_OUTDIR")
    OUT = Path(outdir or DEFAULT_OUTDIR or wd).expanduser()
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"[aim1] outputs → {OUT}", flush=True)

    # ---------- 1) Base candidate set ----------
    xref = _read_csv(wd / xref_surface_csv)
    xref["gene_symbol"] = xref["gene_symbol"].astype(str)
    xref["ensembl_gene_id"] = xref["ensembl_gene_id"].astype(str)
    candidate_genes = set(xref["gene_symbol"].str.split(".", n=1).str[0])

    # Bridge ENSGâ†’symbol (for GTEx join)
    br = _read_csv(wd / xref_gtex_map_csv)
    bridge = br.drop_duplicates(subset=["ensembl_gene_id"]).set_index("ensembl_gene_id")

    # ---------- 2) GTEx medians ----------
    gtex = _read_csv(wd / gtex_summary_csv).rename(columns={"gene": "ensembl_gene_id"})
    if "ensembl_gene_id" not in gtex.columns:
        gtex = _read_csv(wd / gtex_summary_csv, index_col=0).reset_index().rename(columns={"index":"ensembl_gene_id"})
    gtex = gtex.drop_duplicates(subset=["ensembl_gene_id"])

    # ---------- 3) Organ integrated text (primary) ----------
    organ_bulk = _read_organ_bulk_files(ORGAN_BULK_FILES)
    have_bulk = organ_bulk.shape[0] > 0 and any(c in organ_bulk.columns for c in ORGAN_LIST)

    # ---------- 4) Organ single-cell h5ad (augment/backup; candidate-gene subset) ----------
    organ_h5ad = _read_organ_h5ad_files(ORGAN_H5AD_FILES, candidate_genes)
    have_h5ad = organ_h5ad.shape[0] > 0 and any(c in organ_h5ad.columns for c in ORGAN_LIST)

    # ---------- 5) HPA RNA (fallback organ + immune; optional) ----------
    hpa_org = pd.DataFrame(columns=["gene_symbol"] + ORGAN_LIST)
    hpa_immune = pd.Series(name="hpa_immune_ntpm", dtype="float64")
    has_hpa_rna_record = pd.Series(dtype=bool)
    try:
        rna_path = wd / hpa_rna_csv
        rna = _read_csv(rna_path)
        rna.columns = [c.strip() for c in rna.columns]
        lowmap = {c.lower(): c for c in rna.columns}

        def col_like(*options):
            for o in options:
                if o in lowmap:
                    return lowmap[o]
            for c in rna.columns:
                lc = c.lower()
                if any(o in lc for o in options):
                    return c
            return None

        # We will use this file for two things:
        # (a) if it has gene/tissue/value â†’ compute organ medians/immune
        # (b) regardless, mark "has_hpa_rna_record" if gene appears at all
        gene_col_any = col_like("gene","gene name","genename","symbol")
        if gene_col_any:
            has_hpa_rna_record = (
                rna[gene_col_any].astype(str).str.split(".", n=1).str[0]
                                   .str.upper().dropna().unique().tolist()
            )
            has_hpa_rna_record = pd.Series(True, index=has_hpa_rna_record)

        gene_col   = col_like("gene","gene name","genename","symbol")
        tissue_col = col_like("tissue","organ","sample","smtsd","smts")
        value_col  = col_like("value","ntpm","ntpms","rpkm","tpm","expression")

        if gene_col and tissue_col and value_col:
            rna = rna.rename(columns={gene_col:"gene", tissue_col:"tissue", value_col:"value"})
            rna["gene"] = rna["gene"].astype(str)
            rna["tissue"] = rna["tissue"].astype(str)
            rna["value"] = pd.to_numeric(rna["value"], errors="coerce")
            hpiv = (
                rna.groupby(["gene","tissue"], as_index=False)["value"]
                   .median()
                   .pivot(index="gene", columns="tissue", values="value")
                   .fillna(0.0)
            )
            groups = {
                "liver":  TISSUE_MAP["liver"],
                "kidney": TISSUE_MAP["kidney"],
                "heart":  TISSUE_MAP["heart"],
                "lung":   TISSUE_MAP["lung"],
                "immune": TISSUE_MAP["immune"],
            }
            gs = _best_by_groups(hpiv, groups)
            hpa_org = pd.DataFrame({k: gs[k] for k in ["liver","kidney","heart","lung"]})
            hpa_org["gene_symbol"] = hpa_org.index.str.split(".", n=1).str[0]
            hpa_immune = gs["immune"].rename("hpa_immune_ntpm")
        else:
            print("[hpa] Columns seen:", list(rna.columns))
            raise ValueError("HPA RNA could not be normalized to gene/tissue/value.")
    except Exception as e:
        print(f"[hpa] WARNING: {e} â€” proceeding without HPA RNA organ/immune medians. "
              "We'll still use gene presence for protein validation if available.")

    # ---------- 6) HPA ProteinAtlas (optional protein presence validation) ----------
    has_hpa_protein_record = pd.Series(dtype=bool)
    try:
        hp = _read_csv(wd / hpa_protein_csv)
        # First column is gene in our tier1 dump
        hp_gene = hp.iloc[:,0].astype(str).str.split(".", n=1).str[0].str.upper()
        has_hpa_protein_record = pd.Series(True, index=hp_gene.dropna().unique().tolist())
    except Exception:
        # silent: optional
        pass

    # ---------- 7) PaxDb protein (optional) ----------
    try:
        pax = _read_csv(wd / paxdb_csv)
        pax = pax.rename(columns={pax.columns[0]: "gene"}).copy()
        for c in pax.columns[1:]:
            pax[c] = pd.to_numeric(pax[c], errors="coerce")
        ppiv = pax.set_index("gene").fillna(0.0)
        pax_groups = {
            "pax_liver_ppm":  TISSUE_MAP["liver"],
            "pax_kidney_ppm": TISSUE_MAP["kidney"],
            "pax_heart_ppm":  TISSUE_MAP["heart"],
            "pax_lung_ppm":   TISSUE_MAP["lung"],
        }
        pax_cols = {}
        for outcol, exprs in pax_groups.items():
            cols = _match_cols_expr(ppiv.columns, exprs)
            pax_cols[outcol] = ppiv[cols].median(axis=1) if cols else pd.Series(index=ppiv.index, dtype="float64")
        pax_org = pd.DataFrame(pax_cols)
        pax_org["gene_symbol"] = pax_org.index
    except Exception as e:
        print(f"[paxdb] WARNING: {e} â€” proceeding without PaxDb organ support.")
        pax_org = pd.DataFrame({"gene_symbol": pd.Series(dtype="object")})

    # ---------- 8) Assemble ----------
    df = xref.merge(bridge.reset_index(), on="ensembl_gene_id", how="left", suffixes=("","_br"))
    df["gene_symbol"] = df["gene_symbol"].fillna(df["gene_symbol_br"])
    df = df.drop(columns=[c for c in ["gene_symbol_br"] if c in df.columns])

    df = df.merge(gtex, on="ensembl_gene_id", how="left")

    # Merge organ integrated text first (primary)
    if have_bulk:
        df = df.merge(organ_bulk, on="gene_symbol", how="left", suffixes=("","_bulk"))

    # Merge organ h5ad next (augment/backup; already subset to candidate genes)
    if have_h5ad:
        df = df.merge(organ_h5ad, on="gene_symbol", how="left", suffixes=("","_h5ad"))

    # Merge HPA organs (augment/backup)
    if not hpa_org.empty:
        df = df.merge(hpa_org, on="gene_symbol", how="left", suffixes=("","_hpa"))

    # For each organ, take max across available sources (bulk, h5ad, hpa)
    for organ in ORGAN_LIST:
        candidates = []
        for suffix in ["", "_bulk", "_h5ad", "_hpa"]:
            col = organ + suffix
            if col in df.columns:
                candidates.append(pd.to_numeric(df[col], errors="coerce"))
        df[organ] = pd.concat(candidates, axis=1).max(axis=1, skipna=True).fillna(0.0) if candidates else 0.0

    # HPA immune
    if hpa_immune is not None and not hpa_immune.empty:
        df = df.merge(hpa_immune.rename_axis("gene_symbol").reset_index(), on="gene_symbol", how="left")
    if "hpa_immune_ntpm" not in df.columns:
        df["hpa_immune_ntpm"] = 0.0
    df["hpa_immune_ntpm"] = pd.to_numeric(df["hpa_immune_ntpm"], errors="coerce").fillna(0.0)

    # PaxDb organ medians
    if not pax_org.empty and "gene_symbol" in pax_org.columns:
        df = df.merge(pax_org, on="gene_symbol", how="left")
    for c in ["pax_liver_ppm","pax_kidney_ppm","pax_heart_ppm","pax_lung_ppm"]:
        if c not in df.columns:
            df[c] = 0.0
        df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0.0)
    
       # ---------- 8b) Antigen features (IEDB-derived; optional) ----------
    antigen = _load_antigen_features(wd)
    have_antigen = not antigen.empty and "gene_symbol" in antigen.columns
    if have_antigen:
        df = df.merge(antigen, on="gene_symbol", how="left", suffixes=("", "_ant"))
        ap   = _normalize01(df.get("antigen_pressure", pd.Series(index=df.index, dtype="float64")))
        nstr = _normalize01(df.get("n_strong",           pd.Series(index=df.index, dtype="float64")))
        alle = _normalize01(df.get("allele_count",       pd.Series(index=df.index, dtype="float64")))
        df["antigen_boost"] = (0.7 * ap + 0.2 * nstr + 0.1 * alle).fillna(0.0)
    else:
        df["antigen_boost"] = 0.0

           # ---------- 9) Protein validation flags ----------
    print("[aim1] stage 9: protein validation flags...")
    gs_upper = df["gene_symbol"].astype(str).str.split(".", n=1).str[0].str.upper()

    if not has_hpa_rna_record.empty:
        s = gs_upper.map(has_hpa_rna_record).fillna(False)
        df["has_hpa_rna_record"] = s.astype("bool", copy=False)
    else:
        df["has_hpa_rna_record"] = False

    if not has_hpa_protein_record.empty:
        s = gs_upper.map(has_hpa_protein_record).fillna(False)
        df["has_hpa_protein_record"] = s.astype("bool", copy=False)
    else:
        df["has_hpa_protein_record"] = False

    df["protein_validated"] = df["has_hpa_rna_record"] | df["has_hpa_protein_record"]

    # ensure protein_boost exists before scoring
    if PROTEIN_VALIDATION.lower() == "soft":
        df["protein_boost"] = df["protein_validated"].astype(int)
    else:
        df["protein_boost"] = 0

    # write a tiny checkpoint so we know we got here
    (OUT / "zz_checkpoint_after_stage9.csv").write_text(
    "n_rows," + str(len(df)) + "\n", encoding="utf-8"
)

    print("[aim1] stage 9 OK â†’ rows:", len(df))


        # ---------- 10) Filters & scores ----------
    print("[aim1] stage 10: scoring/filters...", flush=True)

    # Ensure organ columns are numeric, compute organ max
    organ_cols = [c for c in ORGAN_LIST if c in df.columns]
    for c in organ_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0.0)
    df["hpa_organ_max_ntpm"] = df[organ_cols].max(axis=1, skipna=True) if organ_cols else 0.0

    # Core pass flags
    df["pass_surface"] = df["is_surface"].fillna(False).astype(bool)
    df["median_tpm"]   = pd.to_numeric(df.get("median_tpm", 0), errors="coerce").fillna(0.0)
    df["pass_gtex"]    = (df["median_tpm"] >= MIN_GTEX_TPM)

    # Organ hits/common
    if organ_cols:
        df["organ_hits"] = (df[organ_cols] >= MIN_ORGAN_NTPM).sum(axis=1, skipna=True)
    else:
        df["organ_hits"] = 0
    df["organ_common"] = (df["organ_hits"] >= COMMON_MIN_ORGANS)

    # Mode-specific pass logic
    if MODE.lower() == "tolerogenic":
        df["pass_organ_expr"] = (df["hpa_organ_max_ntpm"] >= MIN_ORGAN_NTPM) if organ_cols else df["pass_gtex"]
        df["hpa_immune_ntpm"] = pd.to_numeric(df.get("hpa_immune_ntpm", 0), errors="coerce").fillna(0.0)
        df["pass_immune_low"] = (df["hpa_immune_ntpm"] <= MAX_IMMUNE_NTPM)
        base_pass = df["pass_surface"] & df["pass_gtex"] & df["pass_organ_expr"] & df["pass_immune_low"]
    else:
        df["pass_organ_expr"] = (df["hpa_organ_max_ntpm"] >= MIN_ORGAN_NTPM) if organ_cols else df["pass_gtex"]
        base_pass = df["pass_surface"] & df["pass_gtex"] & df["pass_organ_expr"]

    # Protein validation integration
    if PROTEIN_VALIDATION.lower() == "strict":
        df["pass_all"] = base_pass & df["protein_validated"]
    else:
        df["pass_all"] = base_pass

        # --- Scoring (robust) ---
    df["aim1_score"] = 0  # ensure the column exists

    if MODE.lower() == "tolerogenic":
        df["organ_hits"]      = pd.to_numeric(df.get("organ_hits", 0), errors="coerce").fillna(0)
        df["pass_immune_low"] = df.get("pass_immune_low", False).astype(bool)
        df["pass_gtex"]       = df.get("pass_gtex", False).astype(bool)

        df["aim1_score"] = (
            df["organ_hits"].astype(int)
            + df["pass_immune_low"].astype(int)
            + df["pass_gtex"].astype(int)
        )
    else:
        # immune boost
        df["hpa_immune_ntpm"] = pd.to_numeric(df.get("hpa_immune_ntpm", 0), errors="coerce").fillna(0.0)
        df["immune_boost"]    = (df["hpa_immune_ntpm"] >= IMMUNE_SOFT_MIN).astype(int)

        # pax boost
        for c in ["pax_liver_ppm","pax_kidney_ppm","pax_heart_ppm","pax_lung_ppm"]:
            df[c] = pd.to_numeric(df.get(c, 0), errors="coerce").fillna(0.0)
        df["pax_boost"] = (
            df[["pax_liver_ppm","pax_kidney_ppm","pax_heart_ppm","pax_lung_ppm"]]
              .max(axis=1, skipna=True) >= PAX_SOFT_MIN
        ).astype(int)

        # protein + other components
        df["protein_boost"] = pd.to_numeric(df.get("protein_boost", 0), errors="coerce").fillna(0).astype(int)
        df["organ_hits"]    = pd.to_numeric(df.get("organ_hits", 0), errors="coerce").fillna(0).astype(int)
        df["pass_gtex"]     = df.get("pass_gtex", False).astype(bool)
        antigen             = pd.to_numeric(df.get("antigen_boost", 0.0), errors="coerce").fillna(0.0)

        base_score = (
            df["organ_hits"]
            + df["immune_boost"]
            + df["pax_boost"]
            + df["protein_boost"]
            + df["pass_gtex"].astype(int)
        )
        df["aim1_score"] = (base_score + antigen).fillna(0)

    if "aim1_score" not in df.columns:
        df["aim1_score"] = 0

    print("[aim1] stage 10 OK", flush=True)

        # ---------- 10b) why_failed ----------
    print("[aim1] stage 10b: why_failed...", flush=True)

    def why(row):
        reasons = []
        if not bool(row.get("pass_surface", False)):
            reasons.append("not_surface")
        if not bool(row.get("pass_gtex", False)):
            reasons.append("low_gtex")
        if not bool(row.get("pass_organ_expr", False)):
            reasons.append("no_organ_evidence")
        if PROTEIN_VALIDATION.lower() == "strict" and (not bool(row.get("protein_validated", False))):
            reasons.append("no_hpa_protein_record")
        if "pass_immune_low" in row and pd.notna(row["pass_immune_low"]):
            try:
                if not bool(row["pass_immune_low"]):
                    reasons.append("immune_high")
            except Exception:
                pass
        if not bool(row.get("organ_common", False)):
            reasons.append(f"not_common_{COMMON_MIN_ORGANS}+")
        return ";".join(reasons) if reasons else ""

    df["why_failed"] = df.apply(why, axis=1)
    # Tiny checkpoint
    df.head(1).to_csv(OUT / "zz_after10b.csv", index=False)

    # ---------- 11) De-duplication (one row per gene_symbol) ----------
    print("[aim1] stage 11: dedup & sorting...", flush=True)
    sort_keys = [
        df["ensembl_gene_id"].ne("").astype(int),
        df["pass_all"].astype(int),
        df["organ_common"].astype(int),
        df["organ_hits"].fillna(0),
        df["protein_validated"].astype(int),
        df["aim1_score"].fillna(0),
    ]
    df_sorted = (
        df.assign(_k1=sort_keys[0], _k2=sort_keys[1], _k3=sort_keys[2],
                  _k4=sort_keys[3], _k5=sort_keys[4], _k6=sort_keys[5])
          .sort_values(["_k1","_k2","_k3","_k4","_k5","_k6"], ascending=False)
    )
    df_dedup = df_sorted.groupby("gene_symbol", as_index=False).first().drop(
        columns=[c for c in df_sorted.columns if c.startswith("_k")]
    )

    # ---------- 12) Optional: Immunogenicity environment (MHC) ----------
    try:
        # Build an organ-level MHC “environment” table using whatever organ columns we have.
        organs_avail = [c for c in ORGAN_LIST if c in df.columns]
        # We don’t recompute raw HLA expression here (needs separate sources);
        # instead, we record per-organ expression context available in df for transparency.
        mhc_env = pd.DataFrame({
            "organ": organs_avail,
            "organ_ntpm_max": [pd.to_numeric(df[o], errors="coerce").fillna(0.0).max() for o in organs_avail],
            "organ_ntpm_median": [pd.to_numeric(df[o], errors="coerce").fillna(0.0).median() for o in organs_avail],
        })
        mhc_env.to_csv(OUT / "aim1_mhc_environment.csv", index=False)

        # If you have a precomputed PSS file and a per-gene Immunogenicity Index elsewhere,
        # you can merge/plot here. Otherwise, skip gracefully.
        pss_path = None
        for candidate in [
            OUT / "aim1_top_by_pss.csv",
            Path.cwd() / "aim1_top_by_pss.csv",
        ]:
            if candidate.exists():
                pss_path = candidate
                break
        if pss_path is None:
            print("[aim1] No PSS file found - skipping Immunogenicity vs PSS plotting.")
        else:
            # Example merge skeleton (left commented until an Immunogenicity Index table is provided)
            # pss_df = pd.read_csv(pss_path)
            # plot_df = pss_df.merge(immunogenicity_index_df, on="gene_symbol", how="left")
            # plot_df.to_csv(OUT / "aim1_candidates_with_immunogenicity.csv", index=False)
            # import matplotlib.pyplot as plt
            # fig = plt.figure()
            # ... build scatter of ImmunogenicityIndex vs PSS ...
            # fig.savefig(OUT / "aim1_immunogenicity_vs_pss.png", dpi=160)
            pass
    except Exception as e:
        print(f"[aim1] MHC block skipped due to error: {e}")

    # ---------- 13) Outputs ----------
    out_all      = OUT / "aim1_candidates_stage1.csv"
    out_filtered = OUT / "aim1_candidates_stage1_filtered.csv"
    out_dedup    = OUT / "aim1_candidates_stage1_dedup.csv"
    out_top      = OUT / "aim1_top_for_plot.csv"

    front = [
        "gene_symbol","ensembl_gene_id",
        "uniprot_acc","uniprot_entry","is_surface",
        "median_tpm","det_frac",
        "liver","kidney","heart","lung","hpa_organ_max_ntpm","hpa_immune_ntpm",
        "pax_liver_ppm","pax_kidney_ppm","pax_heart_ppm","pax_lung_ppm",
        "organ_hits","organ_common","immune_boost","pax_boost","protein_boost",
        "pass_surface","pass_organ_expr","pass_gtex","pass_all","aim1_score",
        "protein_validated","has_hpa_rna_record","has_hpa_protein_record",
        "surface_evidence","string_protein_id","why_failed",
        "antigen_pressure","n_eluted","n_strong","n_weak",
        "allele_count","ic50_min","ic50_mean","neglog10_ic50min",
        "classI_promiscuity","classII_promiscuity","antigen_boost",
    ]
    present = [c for c in front if c in df.columns]
    rest    = [c for c in df.columns if c not in present]
    df = df[present + rest]

    df.to_csv(out_all, index=False)
    (
        df[df["pass_all"]]
          .sort_values(
              ["organ_common","aim1_score","organ_hits","hpa_organ_max_ntpm","median_tpm"],
              ascending=[False, False, False, False, False]
          )
          .to_csv(out_filtered, index=False)
    )
    df_dedup.to_csv(out_dedup, index=False)

    top = (
        df[df["pass_all"]]
          .sort_values(
              ["organ_common","aim1_score","organ_hits","hpa_organ_max_ntpm","median_tpm"],
              ascending=[False, False, False, False, False]
          )
          .head(50)
    )
    top.to_csv(out_top, index=False)

    n_all    = len(df)
    n_pass   = int(df["pass_all"].sum())
    n_common = int(df.loc[df["pass_all"], "organ_common"].sum()) if "organ_common" in df.columns else 0

    print(f"[aim1] mode={MODE.lower()} | wrote {out_all}  ({n_all} rows)", flush=True)
    print(f"[aim1] wrote {out_filtered}  ({n_pass} pass filters; {n_common} marked common>={COMMON_MIN_ORGANS})", flush=True)
    print(f"[aim1] wrote {out_dedup}  (one row per gene_symbol)", flush=True)
    print(f"[aim1] wrote {out_top}    (top set for plotting)", flush=True)
    if n_pass == 0:
        print("[aim1] NOTE: zero passed - check inputs and consider tuning thresholds.", flush=True)
    print("[aim1] done.", flush=True)

# ---- entrypoint ----
if __name__ == "__main__":
    workdir = sys.argv[1] if len(sys.argv) > 1 else None
    outdir  = sys.argv[2] if len(sys.argv) > 2 else os.environ.get("AIM1_OUTDIR")
    main(workdir, outdir=outdir)
