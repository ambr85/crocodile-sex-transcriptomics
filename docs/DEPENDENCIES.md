# Dependencies and recorded environments

The original study used more than one R environment. The profiles below are read from saved execution manifests, not inferred from the current machine.

| Profile | R | DESeq2 | WGCNA | mixOmics | glmnet | Used for |
| --- | --- | --- | --- | --- | --- | --- |
| Native Colab | 4.6.1 | 1.52.0 | 1.74 | 6.36.0 | 5.2 | Approved all-age native-v2 shards, final all-age, dedicated adult and mature controllers |
| Consolidated Linux | 4.4.3 | 1.46.0 | 1.74 | 6.30.0 | 5.0 | Covariate, pooled, captive-holdout and repeated-split runs |

The consolidated Linux manifest also records filelock 1.0.3, jsonlite 2.0.0 and dplyr 1.2.1. Juvenile runs record R 4.4.3; see the machine-readable run environment file for their recorded glmnet field. Baseline/figure/annotation packages have additional requirements.

`provenance/run_source_checks.json` records the environment fields associated with each checked run. An environment recorded in a manifest is evidence of that execution record; it is not a tested installer or proof that historical packages remain available from current repositories.

## Installation

Use R/Bioconductor branches compatible with the intended profile. The optional `tools/install_r_dependencies.R` installs missing packages available for the chosen R version, but intentionally does not claim to restore a historical lockfile. No exact renv lockfile was fabricated. Different glmnet/BLAS versions can affect tiny coefficients, intercept-only classification and tied probabilities; retain the final reporting convention and verify numerical agreement.

Core R dependencies: DESeq2, WGCNA, mixOmics, glmnet, filelock, jsonlite, dplyr and pROC. Descriptive/figure dependencies include vegan, permute, ggplot2, tidyr, stringr, patchwork, ggrepel, scales, svglite and the additional declarations in `environment/dependency_inventory.json`. Functional annotation also requires clusterProfiler, AnnotationDbi, org.Hs.eg.db, GO.db, KEGGREST and related Bioconductor dependencies.

Python scripts require Python 3 with numpy, pandas, matplotlib and Pillow; the combined-PDF exporter additionally uses pypdf. `environment/requirements.txt` lists these dependencies without pretending to be the historical environment. Standard-library modules in the import inventory need no pip installation.

Arial is requested by the manuscript figure scripts. Install it legally or record any font substitution. Cairo/vector-export support and a working compiler/Fortran toolchain may be required by R packages. The upstream FASTQ workflow has separate FastQC, trimming, STAR, HTSeq, Qualimap and other dependencies documented in the original repository.

## Annotation versions

The final functional-analysis package records org.Hs.eg.db 3.20.0 and GO.db 3.20.0. Use the supplied historical pathway candidate snapshot and KEGG snapshot for exact replay, and consult the private annotation version table for the remaining entries. Human symbol mappings are annotation proxies, not validated crocodilian orthologues.

## Checks

```bash
Rscript --vanilla tools/check_environment.R models
Rscript --vanilla tools/check_environment.R functional
Rscript --vanilla tools/check_environment.R figures
```

These checks report installed packages and versions. Passing establishes availability, not equivalence to the original numerical environment.
