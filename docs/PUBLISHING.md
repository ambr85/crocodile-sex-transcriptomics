# Publishing the code-only repository

The public code repository is https://github.com/ambr85/crocodile-sex-transcriptomics. Review the README and verification limits before publishing updates.

Repository name: `crocodile-sex-transcriptomics`.

Upload only this repository folder or its code-only ZIP. Do not upload its parent `outputs/` directory, the separate review folder, private bindings, source data or a materialized private replay workspace.

Before committing additional files, run `python3 -B tools/verify_repository.py` and review `git status --short` and `git diff --cached --stat`. A `.gitignore` does not remove previously tracked files or erase repository history. Start the new repository from this clean code-only payload rather than from a copy of a private analysis directory.

Use the approved manuscript title in the repository description. Link to the earlier RNA-seq repository and explain the division of scope. The earlier paper's repository and DOI remain separate. After the code and documentation are reviewed, create an article-linked release and archive that version with a new persistent identifier. Update the manuscript's code-availability statement to that verified URL/identifier; do not insert an uncreated release URL or DOI.

Do not claim that the package is self-contained with raw counts only: the preserved controllers use additional archived input objects. The README and input contract document that boundary. A future raw-count-only refactor should be released separately after equivalence testing.
