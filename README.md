# RSV G selection patterns are consistent with CX3C/cystine-noose constraint and mucin-region diversification

Reproducible pipeline and data for the manuscript by Zahid Ayomide Nassoro-Ally
(Independent Researcher, Chicago, IL, USA; ORCID
[0009-0002-0550-5115](https://orcid.org/0009-0002-0550-5115)).

**Revision for EVB-26-0191 (PDFs built 17 November 2026).** The current manuscript source is `papers/RSV_G_SELECTION_PAPER.tex`. The clean and blue-marked revised PDFs are in `papers/revision/`; both include the completed second-pass checks and 160 validated sequence-to-FEL calibration fits. The originally submitted PDF in `papers/RSV_G_Selection_Paper.pdf` is preserved. Private journal correspondence is excluded from this repository.

The site-count enrichment test remains null, and no RSV diversifying FEL/MEME site survives BH-FDR. The RSV-A CCR-versus-mucin rate shift is small-to-moderate (rank-biserial -0.264) and exploratory: block-permutation p = 0.0120–0.0157, circular-shift p = 0.0590. RSV-B remains non-significant. Excluding the two divergent taxa and refitting FEL retains the modest shift on both the pruned topology (-0.285) and a freshly re-inferred topology (-0.283). Spatial checks remain conditional on fitted rates and do not propagate shared-tree or rate-estimation uncertainty.

The revision also reports the missing Fisher comparisons; adds exact conditional site-count power curves and a separate model-dependent sequence-to-FEL calibration; corrects canonical RSV-B tail mapping after deletion of A2 residues 285–288; and distinguishes unmappable alignment columns from missing reference residues. A fresh GenBank audit confirms all 223 archived sequences and corrects collection dates to 2007–2025 where available (four RSV-B dates missing). See `papers/revision/REVISION_README.md` for reproduction and a point-by-point file map.

## Repository structure

```
.
|-- code/            analysis scripts (Python) + PyMOL render script
|-- data/            input sequences (FASTA/GenBank) and structure coordinates (PDB 5WN9)
|-- results/         alignments, ML trees, FEL/MEME outputs, per-site/region tables (JSON/CSV)
|-- figures/         publication figures (PNG)
|-- notes/           lab_notebook.txt (narrative + SHA256 checksums) and accession lists
`-- papers/          manuscript source (LaTeX), compiled PDF, and reproducibility note
```

## Data and code availability

All sequence accessions (`notes/*_accessions.tsv`), alignments (`results/*_aligned*.fasta`),
maximum-likelihood trees (`results/*_iqtree.treefile` and IQ-TREE reports), FEL outputs
(`results/*_fel.json`, `results/*_fel_sites.csv`), MEME outputs (`results/meme/`),
analysis scripts (`code/`), figures (`figures/`), and a lab notebook with SHA256
checksums (`notes/lab_notebook.txt`) are included in this repository. Structure
coordinates are from the RCSB PDB, accession **5WN9** (`data/5WN9.pdb`).

Important reproducibility caveat: the RSV FASTA/accession files are frozen inputs.
The lab notebook records that the exact original RSV Entrez query text and random
seed were not captured, so the RSV download step is not byte-for-byte reproducible
from the current script. The analysis from the archived FASTA files forward is
reproducible from repository files.

## Requirements

**Python** (see `requirements.txt`):

```
pip install -r requirements.txt
```

- Python >= 3.11
- Biopython 1.87, NumPy, SciPy, Matplotlib

**External tools** (invoked outside the Python scripts; versions used in this study):

| Tool | Version | Step |
|---|---|---|
| MAFFT | 7.526 | codon-aware / protein alignment |
| IQ-TREE | 3.1.3 | maximum-likelihood phylogeny + ModelFinder |
| HyPhy (FEL/MEME) | 2.5.100 (Docker `quay.io/biocontainers/hyphy:2.5.100--h74d3ee0_0`) | pervasive and episodic site-wise selection |
| PyMOL (open-source) | 3.1.0 | structure rendering |

Best-fit substitution models selected by ModelFinder: **TVM+F+I+R2** (influenza H3 HA),
**TN+F+I+R2** (RSV-A and RSV-B G).

## Reproducing the analysis

The pipeline runs in the following order. Alignment (MAFFT), tree inference (IQ-TREE),
and selection (HyPhy FEL/MEME) are external steps; their inputs and outputs are in
`data/` and `results/`.

1. `code/download_sequences.py` - scripted influenza HA retrieval. RSV files are frozen inputs.
2. `code/extract_cds.py` - extract the G / HA coding regions.
3. `code/codon_align.py` - build codon alignments from protein alignments.
4. **MAFFT** - protein/codon alignment (external).
5. **IQ-TREE** - maximum-likelihood tree with ModelFinder (external).
6. **HyPhy FEL** - per-codon pervasive dN/dS (external).
7. `code/parse_fel.py` - parse FEL JSON and list positively selected sites.
8. `code/map_numbering.py`, `code/map_numbering_rsv.py` - map alignment columns to reference coordinates (H3 HA1; RSV-A2 M11486) via the reference added with MAFFT `--add --keeplength`.
9. `code/functional_regions.py` - literature-defined regions (CCR 157-198, CX3C 182-186, mucin 199-298; H3 antigenic sites A-E). The original notebook records these targets; the first public commit already includes selected-site results, so public history does not establish prospective specification.
10. `code/enrichment_test.py` - primary one-sided enrichment permutation test (10,000 permutations, seed 42).
11. `code/posthoc_mucin_enrichment.py` - exploratory mucin-domain enrichment.
12. `code/region_selection_analysis.py` - threshold-free region-level dN-dS test (Kruskal-Wallis + directional Mann-Whitney with rank-biserial effect sizes). Writes `results/*_region_selection.json` and per-codon CSVs.
13. **HyPhy MEME** - secondary episodic site-wise sensitivity analysis (external).
14. `code/parse_meme.py` - parse MEME JSON, map RSV sites to RSV-A2 coordinates, and write FEL/MEME comparison summaries under `results/meme/`.
15. `code/apply_fdr.py` - Benjamini-Hochberg FDR q-values for FEL and MEME site-wise p-values (`results/summary_fdr_qvalues.csv`); FDR controlled at q <= 0.05.
16. **HyPhy GARD** - recombination screen (`code/run_gard.sh`; runs Docker/MPI + `TOLERATE_NUMERICAL_ERRORS=1`). Writes `results/*_gard.json`.
17. `code/make_figures.py` - permutation-null histograms, site lollipop, trees, and summary tables.
18. `code/region_selection_figure.py` - per-codon dN-dS distribution figure.
19. `code/structure_figure.py` - Matplotlib structure figure; also writes the B-factor-encoded PDB.
20. `code/render_ccd_pymol.pml` (open-source PyMOL) + `code/compose_structure_figure.py` - ray-traced structure panel with colorbar.
21. `code/graphical_abstract.py` - the graphical-abstract summary figure (`figures/graphical_abstract.png`).

Example (region-level test):

```
python code/region_selection_analysis.py ^
    --fel-json results/rsv_a_fel.json ^
    --aln-with-A2 results/rsv_a_prot_aligned_with_A2.fasta ^
    --label rsv_a
```

Example (MEME parser from raw JSON):

```
python code/parse_meme.py --p-cutoff 0.05 --out-dir results/meme
```

## Key outputs

| Output | File |
|---|---|
| Enrichment summary (primary) | `results/summary_enrichment.md`, `results/summary_enrichment.csv` |
| Region-level selection (threshold-free companion) | `results/summary_region_selection.csv`, `results/*_region_selection.json` |
| Selected-site list | `results/summary_selected_sites.csv` |
| MEME episodic sensitivity | `results/meme/*_meme.json`, `results/meme/summary_fel_meme_sites.csv`, `results/meme/summary_meme_region_counts.csv` |
| FDR-adjusted q-values (FEL + MEME) | `results/summary_fdr_qvalues.csv` |
| Recombination screen (GARD) | `results/rsv_a_gard.json`, `results/rsv_b_gard.json`, `results/*_gard_console.log` |
| Graphical abstract | `figures/graphical_abstract.png` |
| Reproducibility note | `papers/reproducibility_note.md` |
| Region-level dN-dS figure | `figures/rsv_region_selection_dnds.png` |
| Structure panel (PyMOL) | `figures/rsv_g_ccd_structure_pymol.png` |
| Full narrative + checksums | `notes/lab_notebook.txt` |
| Manuscript source (LaTeX) | `papers/RSV_G_SELECTION_PAPER.tex` |
| Original submitted manuscript (PDF; preserved baseline) | `papers/RSV_G_Selection_Paper.pdf` |

## License

This project uses a split license:

- **Code** (`code/`): MIT License — see [`LICENSE`](LICENSE).
- **Manuscript text, figures, tables, and derived data**: Creative Commons
  Attribution 4.0 International (CC BY 4.0) — see
  [`LICENSE_DATA_MANUSCRIPT`](LICENSE_DATA_MANUSCRIPT).

Third-party structure coordinates (PDB 5WN9) are redistributed under the
original RCSB PDB terms and are not covered by the licenses above. Input
sequences are public GenBank records; see the accession lists in `notes/`.

## Citation

If you use this pipeline or data, please cite the manuscript
(`papers/RSV_G_SELECTION_PAPER.tex` / `papers/RSV_G_Selection_Paper.pdf`):

> Nassoro-Ally ZA. RSV G selection patterns are consistent with CX3C/cystine-noose
> constraint and mucin-region diversification. Revised 2026.
> GitHub: https://github.com/zahid-bio/rsv-g-selection-analysis

Structure coordinates: RCSB PDB 5WN9.
