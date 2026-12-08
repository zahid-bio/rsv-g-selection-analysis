# RSV G revision analysis package

The current source is `papers/RSV_G_SELECTION_PAPER.tex`. The revised PDFs were rebuilt and visually checked on 17 November 2026, including the completed second-pass analyses. The original submitted PDF and original FEL/MEME/GARD raw JSON remain unchanged from baseline commit `7e99fbf`.

## Current manuscript files

- `RSV_G_Revision_Clean.pdf`: revised manuscript with supplementary tables and figures.
- `RSV_G_Revision_Marked.pdf`: changed prose and replacement tables in blue; revised figure content is identified in captions. This marks additions/changes, not deletion strikeouts.
- `RSV_G_Revision_Marked.tex`: generated marked source.
- `region_table.tex` and `supplement_tables.tex`: generated manuscript tables.

Reviewer correspondence and the cover letter are private local files and are excluded from the public repository. The default build produces the clean and marked manuscripts; `--include-letters` additionally builds locally held correspondence when present. The original submitted PDF is `papers/RSV_G_Selection_Paper.pdf` and is not the revised manuscript.

## Main findings of the new checks

| Check | Result and scope |
|---|---|
| Original RSV-A spatial robustness | Block sizes 5/10/20: p=0.0120/0.0127/0.0157; all-offset circular shift p=0.0590. All are exploratory and conditional on fitted rates. |
| RSV-B spatial robustness | All p>0.05 (0.0563–0.1012). |
| Exclude KC297324.1 / KU955276.1 | Fresh annotations and RefSeq blastn support RSV-A G identity. Refitted FEL gives rbc=-0.285 on the pruned topology and -0.283 on a freshly re-inferred topology, versus -0.264 originally. Circular-shift p=0.0342 in both exclusions. |
| Missing Fisher comparison | RSV-A OR=1.795, p=0.2579; RSV-B OR=1.162, p=0.5028. Exploratory and unadjusted. |
| Structural limits | Three negative values clipped by [-3,+3]; no positive value clipped. Metric is beta-alpha, not beta. |
| Mapping/eligibility | 24 unmappable alignment columns in A; 42 in B. A2 residues 285–288 are absent in B; tail labels restored. Eligible A2 residues: 298/294. |
| Accession audit | 108/115 records; all frozen sequences match current accession versions. Collection years 2007–2025 for dated records; four B dates missing. |
| Quantitative power | Exact conditional site-count power plus a separate 160-fit model-dependent AliSim-to-FEL calibration on the observed phylogenies. All 160 fits are complete and validated; no sampling, alignment, or topology uncertainty is simulated. |
| Occupancy / rate scale | Full 24-comparison grid retained. Raw 90%-occupancy circular-shift p=0.0776 (A), 0.1786 (B); changing the rate metric can change the conditional spatial-test outcome. |
| H3 coordinate control | Fixed U26830.1 reference uniquely aligns to curated UniProt P03437 without indels; original mature-HA1 mappings are unchanged. |

The unchanged original dataset remains the main analysis; the excluded pair is a sensitivity analysis. Modest effect sizes, spatial-null dependence, no RSV diversifying site surviving FDR, and unresolved shared-tree/site-estimation uncertainty are explicit throughout. Block-size results are not cherry-picked. Neither the companion nor revision analyses are presented as externally preregistered.

## Reproduce

Use Python 3.11; `requirements-revision.txt` pins the direct dependencies used here. Tectonic 0.15.0 builds the PDFs; a standard LaTeX installation can also build the main source from repository root with an appropriate output directory. Source-built HyPhy 2.5.100 (tag source commit `8a119b719d7cc06e07113286681954895db004bf`) was used for pair exclusion. The existing full-dataset fits remain the archived Docker outputs.

From repository root:

```bash
python -m venv .venv
.venv/bin/pip install -r requirements-revision.txt
.venv/bin/python code/revision_metadata.py
.venv/bin/python code/revision_blast_check.py
.venv/bin/python code/revision_robustness.py
.venv/bin/python code/revision_outlier_sensitivity.py --hyphy /path/to/hyphy --libpath /path/to/hyphy/res
.venv/bin/python code/parse_meme.py
.venv/bin/python code/region_selection_analysis.py --fel-json results/rsv_b_fel.json --aln-with-A2 results/rsv_b_prot_aligned_with_A2.fasta --label rsv_b
.venv/bin/python code/enrichment_test.py results/rsv_b_selected_a2.csv rsv_b
.venv/bin/python code/enrichment_test.py results/rsv_b_selected_a2.csv rsv_b_cx3c
.venv/bin/python code/make_figures.py
.venv/bin/python code/region_selection_figure.py
.venv/bin/python code/compose_structure_figure.py
.venv/bin/python code/graphical_abstract.py
.venv/bin/python code/revision_figures.py
.venv/bin/python code/revision_rate_sensitivity.py
.venv/bin/python code/revision_h3_coordinate_audit.py
.venv/bin/python code/revision_reference_audit.py
.venv/bin/python code/revision_manuscript_tables.py
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python code/revision_build.py --tectonic /path/to/tectonic
.venv/bin/python code/revision_checksums.py --verify
```

`revision_metadata.py` reads the archived fresh GenBank records by default; `--fetch` retrieves missing batches. `revision_blast_check.py` parses archived XML by default; `--submit` explicitly submits new public-sequence BLAST queries, and a later invocation retrieves ready results. Remote RIDs expire; archived XML is the audit record. Retrieval follows the NCBI service's asynchronous workflow and is not a tight polling loop.

Pair exclusion takes longer than parsing/checks. It preserves 322 alignment columns, prunes the original topology, and lets HyPhy re-optimize its global GTR/MG94 fits. A separate analysis independently re-infers a tree with IQ-TREE 3.1.3 and ModelFinder, then refits FEL; its commands are below. The original GARD analysis was audited, not rerun; `code/run_gard.sh` now contains executable documented Docker/MPI commands.

The fresh-tree exclusion can be reproduced from repository root (use pinned tool versions):

```bash
/path/to/iqtree3 -s results/revision/rsv_a_exclude_pair_codon.fasta -m MFP -seed 711001 -T 1 --prefix results/revision/rsv_a_exclude_pair_reinferred_gcc
OMP_NUM_THREADS=1 /path/to/hyphy LIBPATH=/path/to/hyphy/res fel --alignment results/revision/rsv_a_exclude_pair_codon.fasta --tree results/revision/rsv_a_exclude_pair_reinferred_gcc.treefile --branches All --srv Yes --pvalue 0.05 --resample 0 --ci No --output results/revision/rsv_a_exclude_pair_reinferred_fel.json
.venv/bin/python code/region_selection_analysis.py --fel-json results/revision/rsv_a_exclude_pair_reinferred_fel.json --aln-with-A2 results/rsv_a_prot_aligned_with_A2.fasta --label revision/rsv_a_exclude_pair_reinferred
```

Both topology-exclusion spatial summaries use the same `revision_robustness.spatial` function and declared seeds as the original fits. Source commits and build differences are in `results/revision/second_pass_provenance.json`; the IQ-TREE log records the exact inference command. Build labels in filenames do not denote different scientific models.

The sequence calibration is a longer computation. Its config fixes all four scenarios and twenty replicates per subtype before formal fitting:

```bash
.venv/bin/python code/revision_sequence_power.py --iqtree /path/to/iqtree3 --hyphy /path/to/hyphy --libpath /path/to/hyphy/res --replicates 20 --workers 12
.venv/bin/python code/revision_simulation_validation.py
.venv/bin/python code/revision_sequence_power_figure.py
.venv/bin/python code/revision_manuscript_tables.py
```

Existing completed `result.json` files are reused for an interrupted run; the configuration must match. Preserve the archived run and use a separate checkout to regenerate it independently. `summary.csv` reports every scenario against both targets, with exact binomial confidence intervals; `replicates.csv`, raw alignments, truth sets, FEL JSON and console logs are retained. Fixed nucleotide-tree branch lengths are converted to codon-state units with scale 3. Any non-ACGT codon is wholly missing. These implementation choices are explicit, and development unit/mask checks are documented in `notes/simulation_development.md`.

`revision_build.py` uses immutable commit `7e99fbf` to identify changed lines for the blue-marked manuscript and temporary root-level TeX inputs so Tectonic resolves relative figure paths correctly. Temporary files are removed. Rendering QA checks the final PDFs, including the reformatted Table 2 and supplemental eligibility ranges.

## Reviewer-to-evidence map

| Comment | Principal evidence / change |
|---|---|
| R1.1 | `results/revision/spatial_robustness.csv`, `spatial_autocorrelation.csv`; Methods 2.7, Results 3.6, Table S3, Figure S6; exploratory framing throughout. |
| R1.2 | `results/revision/fisher_purifying.csv`; Results 3.6 and generated Table 3. |
| R1.3 | Revised title/Abstract/Discussion/Conclusion; explicit conditional-null results. |
| R1.4 | `results/revision/sources/*_blast.xml`, `*_genbank_*.gb`; outlier annotation audit; pair-exclusion raw FEL, region summaries, Table S4. |
| R1.5 | `results/revision/structure_window_values.csv`; Figure 4 legend and composite figure. |
| R1.6 | Discussion and primary citation DOI 10.1371/journal.pone.0319437; qualitative coordinate convergence, not identical-site validation. |
| R1.7 | CCR used consistently; CCD defined at structural Methods. |
| R1.8 | Redesigned Table 2 with separate RSV/control panels. |
| R1.9 | Small-to-moderate RSV-A shift and assumption dependence attached to restatements. |
| R1.10 | `results/revision/hyphy_settings.json`; Site-wise selection Methods. |
| R1.11 | `codon_eligibility.csv`, `missing_reference_residues.csv`; Table S5; canonical mapper regression checks. |
| R1.12 | `conditional_enrichment_power.csv`, all 160 fits in `power_simulation/`, Table S7 and Figures S7–S8; exact confidence intervals and explicit model scope. |
| R1.13 | AICc sign/relative-support interpretation and softened recombination wording. |
| R1.14 | `accession_metadata_audit.csv`, `accession_metadata_summary.json`; corrected dates, missing dates retained. |
| R1.15 | Retained verified core citations; added primary Ahmad citation. |
| R2 | All statistical framing and robustness changes above. |

## Remaining scientific limits

The package does not claim to have solved shared-tree/site-rate uncertainty, performed a comprehensive topology/realignment sensitivity analysis, demonstrated sequencing accuracy, excluded recombination, or measured sampling/topology-averaged FEL power. These are substantive limits, not pending computed results. The revision addresses them through explicitly scoped checks and weaker claims. Acceptance remains the editor's decision.

## Completed sequence calibration

With 3 true CCR positives, CCR enrichment was recovered in 0/20 replicates per subtype (exact 95% CI 0–16.8%). With 12 true CCR positives: 2/20 RSV-A (10%, CI 1.2–31.7%) and 1/20 RSV-B (5%, CI 0.13–24.9%). With 3 true CX3C positives: CX3C recovery was 6/20 RSV-A (30%, CI 11.9–54.3%) and 4/20 RSV-B (20%, CI 5.7–43.7%). The no-positive scenarios gave 0/20 target rejections. Every target/scenario is retained in the CSV and table. The null simulations have mean pairwise nucleotide divergence 3.38% / 3.80% versus observed 2.95% / 3.44%; the generator is a stated approximation, not an exact empirical model.
