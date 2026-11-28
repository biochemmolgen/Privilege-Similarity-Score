# tier1_pipeline.py — streaming GTEx (chunked), overall medians, HPA/PaxDb IO
import os, sys, json, yaml, re
import pandas as pd
from pathlib import Path

# ---------------------------
# Generic helpers
# ---------------------------

def robust_read_table(path):
    strategies = [
        {"sep": "\t", "comment": "#", "engine": "c"},
        {"sep": "\t", "comment": "#", "engine": "python"},
        {"sep": ",",  "comment": "#", "engine": "c"},
        {"sep": None, "engine": "python"},
        {"delim_whitespace": True, "engine": "python"},
    ]
    last_err = None
    for args in strategies:
        try:
            df = pd.read_csv(path, low_memory=False, **args)
            if df.shape[1] >= 2:
                return df, args
        except Exception as e:
            last_err = e
    raise last_err if last_err else ValueError(f"Could not read table: {path}")

def load_config(cfg_path):
    with open(cfg_path, "r") as f: return yaml.safe_load(f)

def ensure_outdir(path):
    Path(path).mkdir(parents=True, exist_ok=True)

# ---------------------------
# GTEx helpers (streaming, no metadata required)
# ---------------------------

def peek_gct_columns(gct_path):
    with open(gct_path, "r", encoding="utf-8", errors="ignore") as f:
        _ver = f.readline()
        _dims = f.readline()
        header = f.readline()
    return header.rstrip("\n").split("\t")

def choose_gtex_columns(gct_header, keep_list_path=None, sample_regex=None, n_samples=None):
    id_cols = [c for c in ("Name", "Description") if c in gct_header]
    data_cols = [c for c in gct_header if c not in id_cols]

    # selection policy: keep-list > regex > first N (default 200)
    if keep_list_path and Path(keep_list_path).exists():
        wanted = [ln.strip() for ln in Path(keep_list_path).read_text(encoding="utf-8").splitlines() if ln.strip()]
        wanted_set = set(wanted)
        chosen = [c for c in data_cols if c in wanted_set]
        reason = f"keep-list ({len(wanted)} requested)"
    elif sample_regex:
        pat = re.compile(sample_regex)
        chosen = [c for c in data_cols if pat.search(c)]
        reason = f"regex '{sample_regex}'"
    else:
        cap = int(n_samples) if n_samples else 200
        chosen = data_cols[:cap]
        reason = f"first {cap} columns"

    if not chosen:
        raise RuntimeError("No GTEx columns selected. Check your keep list or regex.")
    print(f"[gtex] column selection: {reason}; chosen {len(chosen)} / {len(data_cols)}", flush=True)
    return id_cols + chosen

def stream_gct_summary(gct_path, usecols, out_csv, chunksize=2000):
    """
    Stream the GCT in row chunks, compute per-gene median and detection fraction,
    and append to out_csv. Never loads full matrix into memory.
    """
    # write header once
    out_path = Path(out_csv)
    if out_path.exists():
        out_path.unlink()
    header_written = False

    # first try C engine; if OOM/tokenizer fails, retry with python engine
    for engine in ("c", "python"):
        try:
            reader = pd.read_csv(
                gct_path,
                sep="\t",
                skiprows=2,
                usecols=usecols,
                chunksize=chunksize,
                low_memory=False,
                dtype={c: "float32" for c in usecols if c not in ("Name", "Description")},
                engine=engine,
                memory_map=False
            )
            for chunk in reader:
                # normalize id columns
                if "Name" in chunk.columns:
                    chunk = chunk.rename(columns={"Name": "gene"})
                else:
                    chunk = chunk.rename(columns={chunk.columns[0]: "gene"})
                if "Description" in chunk.columns:
                    chunk = chunk.drop(columns=["Description"])

                # index and strip Ensembl versions
                chunk = chunk.set_index("gene")
                chunk.index = chunk.index.astype(str).str.replace(r"\.\d+$", "", regex=True)
                chunk.index.name = "gene"

                # numeric-only
                chunk_num = chunk.apply(pd.to_numeric, errors="coerce")
                numeric_cols = chunk_num.columns.tolist()
                if not numeric_cols:
                    continue

                # per-gene stats in this chunk
                med = chunk_num.median(axis=1)
                det = (chunk_num > 0).sum(axis=1) / float(len(numeric_cols))

                out = pd.DataFrame({"gene": med.index, "median_tpm": med.values, "det_frac": det.values})
                out.to_csv(out_path, mode="a", index=False, header=not header_written)
                header_written = True

            print(f"[gtex] wrote: {out_path}", flush=True)
            return str(out_path)
        except Exception as e:
            print(f"[gtex] '{engine}' engine failed ({type(e).__name__}): {e}", flush=True)
            # try next engine
            continue
    raise RuntimeError("Both C and Python parsers failed on the GCT file.")

def process_gtex(gtex_tpm_path, outdir, keep_list_path=None, sample_regex=None, n_samples=None, chunksize=2000):
    print(">>> process_gtex: streaming, metadata-free, overall medians <<<", flush=True)
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)

    header = peek_gct_columns(gtex_tpm_path)
    usecols = choose_gtex_columns(header, keep_list_path, sample_regex, n_samples)

    out_summary = outdir / "gtex_summary.csv"
    stream_gct_summary(gtex_tpm_path, usecols, out_summary, chunksize=chunksize)
    return {"gtex_summary": str(out_summary)}

# ---------------------------
# HPA / PaxDb
# ---------------------------

def process_hpa(rna_samples_path, proteinatlas_path, paxdb_path, outdir):
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)

    rna, rna_args = robust_read_table(rna_samples_path)
    rna = rna.rename(columns={rna.columns[0]: "gene"})
    if "Tissue" in rna.columns: rna = rna.rename(columns={"Tissue": "tissue"})
    if "nTPM" in rna.columns:   rna = rna.rename(columns={"nTPM": "value"})
    if "value" in rna.columns:  rna["value"] = pd.to_numeric(rna["value"], errors="coerce")
    rna_out = outdir / "hpa_rna_samples.csv"; rna.to_csv(rna_out, index=False)
    print(f"[hpa] RNA loaded with {rna_args}, wrote: {rna_out}")

    prot, prot_args = robust_read_table(proteinatlas_path)
    prot = prot.rename(columns={prot.columns[0]: "gene"})
    prot_out = outdir / "hpa_protein.csv"; prot.to_csv(prot_out, index=False)
    print(f"[hpa] ProteinAtlas loaded with {prot_args}, wrote: {prot_out}")

    pax, pax_args = robust_read_table(paxdb_path)
    pax = pax.rename(columns={pax.columns[0]: "gene"})
    for c in pax.columns[1:]:
        pax[c] = pd.to_numeric(pax[c], errors="coerce")
    pax_out = outdir / "paxdb_protein.csv"; pax.to_csv(pax_out, index=False)
    print(f"[paxdb] loaded with {pax_args}, wrote: {pax_out}")

    return {"hpa_rna": str(rna_out), "hpa_protein": str(prot_out), "paxdb": str(pax_out)}

# ---------------------------
# Main
# ---------------------------

def main(cfg_path):
    cfg = load_config(cfg_path)
    outdir = cfg["output"]["dir"]; ensure_outdir(outdir)
    print(f"[tier1] config: {cfg_path}")
    print(f"[tier1] output dir: {outdir}")

    # GTEx options (all optional)
    keep_list = cfg["paths"].get("gtex_keep_samples")
    sample_regex = cfg["paths"].get("gtex_sample_regex")
    n_samples = cfg["paths"].get("gtex_n_samples")
    chunksize = cfg["paths"].get("gtex_chunksize", 2000)

    outputs = {}
    outputs["gtex"] = process_gtex(
        cfg["paths"]["gtex_tpm"], outdir,
        keep_list_path=keep_list,
        sample_regex=sample_regex,
        n_samples=n_samples,
        chunksize=chunksize
    )

    outputs["hpa"] = process_hpa(
        cfg["paths"]["hpa_rna_samples"],
        cfg["paths"]["proteinatlas"],
        cfg["paths"]["paxdb"],
        outdir
    )

    manifest_path = Path(outdir) / "tier1_manifest.json"
    with open(manifest_path, "w") as f:
        json.dump(outputs, f, indent=2)
    print(f"[tier1] wrote manifest: {manifest_path}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python tier1_pipeline.py tier1_config.yaml")
        sys.exit(1)
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    main(sys.argv[1])
