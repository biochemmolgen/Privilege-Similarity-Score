"""New deterministic synthetic test; not biological data or thesis reproduction."""
from pathlib import Path
import subprocess
import sys
import tempfile
import pandas as pd
import yaml
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix="synthetic_gtex_test_") as tmp:
    d = Path(tmp)
    (d / "synthetic.gct").write_text(
        "#1.2\n2\t4\nName\tDescription\tTEST-A\tTEST-B\tTEST-C\tTEST-D\n"
        "ENSG000001.1\tArtificial1\t0\t2\t1\t3\n"
        "ENSG000002.2\tArtificial2\t1\t1\t0\t0\n"
    )
    (d / "samples.tsv").write_text("SAMPID\tSMTSD\ntest.a\tLiver\nTEST-B\tLiver\nTEST-C\tLung\nTEST-D\tLung\n")
    (d / "rna.tsv").write_text("Gene\tTissue\tnTPM\nArtificial1\tLiver\t2\n")
    (d / "protein.tsv").write_text("Gene\tProtein\nArtificial1\tPresent\n")
    (d / "pax.tsv").write_text("Gene\tLiver\nArtificial1\t1\n")
    cfg = {"paths": {"gtex_tpm": str(d / "synthetic.gct"), "gtex_samples": str(d / "samples.tsv"), "hpa_rna_samples": str(d / "rna.tsv"), "proteinatlas": str(d / "protein.tsv"), "paxdb": str(d / "pax.tsv"), "gtex_n_samples": 4, "gtex_chunksize": 1}, "chunk_rows": 1, "thresholds": {"ntpm_detect": 1}, "tissue_map": {"liver": ["Liver"], "lung": ["Lung"]}, "output": {"dir": str(d / "output")}}
    path = d / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    for script in ["aim1_per_tissue.py", "tier1_pipeline.py"]:
        subprocess.run([sys.executable, str(ROOT / "scripts/aim1" / script), str(path)], check=True)
    out = d / "output"
    med = pd.read_csv(out / "gtex_tissue_medians.csv").set_index("gene")
    det = pd.read_csv(out / "gtex_tissue_detectfrac.csv").set_index("gene")
    assert list(med.index) == ["ENSG000001", "ENSG000002"]
    np.testing.assert_allclose(med[["liver", "lung"]], [[1, 2], [1, 0]])
    np.testing.assert_allclose(det[["liver", "lung"]], [[.5, .5], [0, 0]])
    overall = pd.read_csv(out / "gtex_summary.csv").set_index("gene")
    np.testing.assert_allclose(overall[["median_tpm", "det_frac"]], [[1.5, .75], [.5, .5]])
    for f in ["hpa_rna_samples.csv", "hpa_protein.csv", "paxdb_protein.csv", "tier1_manifest.json"]:
        assert (out / f).is_file() and (out / f).stat().st_size > 0
print("PASS: both original GTEx scripts; artificial test inputs only.")
