# Snapshot validation

Checked on November 30, 2026 before publishing the initial snapshot.

* All 17 existing numerical checks passed.
* The short run completed one configuration in each of five studies, with
  20 replicates per configuration.
* The six appendix figures, pilot table, and numerical exports were regenerated
  successfully from the included published summaries.
* All included Python source files passed syntax parsing.
* All included R source files passed syntax parsing.
* The Papalexi shell launcher passed shell syntax checking.
* The simulation runner and numerical checks match the source versions in the
  research snapshot exactly. The figure exporter differs only in its default
  input and output paths; its numerical calculations are unchanged.

These checks do not rerun the full 2000 replicate suite, the original R
experiments, or the biological preprocessing pipeline. See the root README
for environment instructions and the published manifests for full run provenance.
