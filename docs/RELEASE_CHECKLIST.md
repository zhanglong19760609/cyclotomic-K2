# Before the final submission release

This is a repository release candidate corresponding to manuscript v2.53.

1. Review Supplement S1–S4 and the mathematical/literature prerequisites in the paper. The supplement records the arguments used by the supplied certificates; arithmetic replay alone is not a proof of the cited theorems.
2. Choose and add a code/data license with both authors' approval. No license is assigned by this package. Review the historical records for publication permissions. The source archive is retained privately; the public copy of its full Ubuntu log replaces the local workspace prefix with `[local-workspace]`.
3. In the repository root, create a clean virtual environment, install dependencies, and run:

   ```bash
   sha256sum -c SHA256SUMS
   python -VV
   python -m pip freeze
   set -o pipefail
   python -u verify_all.py 2>&1 | tee verify_all_final.log
   ```

   Record the actual Python/SymPy/NumPy versions and operating system. Check both the exit code and the final unified PASS line. Copy the new log to `logs/` under a version-specific filename. Do not substitute a coverage-only run. Do not run generation modes on the release inputs.
4. Update the README and MANIFEST to state the scope of the new log, then refresh SHA256SUMS for the changed documentation and new log. Do not include replay-generated summary files in the fixed-input checksum list.
5. Create the repository, upload the contents of `certificates/` as its root, and tag a fixed release. If a DOI is obtained, add it to CITATION.cff and the manuscript. Insert the actual URL in Data and code availability; update Table 6 if desired using the exact degree-eight file names in README.md.

No remote repository has been created or published by the preparation of this package.
