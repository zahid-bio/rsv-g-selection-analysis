# Simulation implementation checks

The initial development run restored non-ACGT symbols base by base. A HyPhy input check identified an artificial TAR stop produced by combining simulated bases with an archived ambiguous symbol. The run was stopped before scientific summaries were reported; it is not part of the formal calibration. Development outputs were moved out of the repository.

The final implementation treats any archived codon with a non-ACGT base as wholly missing (---), verifies all translated simulated sequences have no stops, and then calls FEL. This preserves observed codon availability rather than claiming to retain the partial information in every IUPAC-coded codon. All final replicates use the same rule, declared in config.json and Methods.

A subsequent generator check showed that directly feeding nucleotide-tree branch lengths into the codon-state simulator reduced nucleotide divergence by approximately threefold. The calibration was restarted using a fixed factor of three to express these lengths in codon-state units, before using rejection frequencies as scientific results. A 30,000-nt generator check verifies divergence of the observed order. The discarded unit-check run is not pooled with final runs. These are implementation corrections, not changes chosen to obtain a preferred selection-test outcome.
