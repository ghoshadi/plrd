This folder contains replication files for the plrd paper.

The simulation and WGAN `tables` modes check that output blocks have unique
setting/dataset, replicate, and method keys, with replicate IDs in `1:reps` and
one row per method for each observed replicate. Overlapping blocks, unexpected
IDs, and missing method rows stop aggregation. Rows recording failed fits must
be retained; their existing treatment in the summary metrics is unchanged.
Partial runs with whole replicates or datasets/settings still pending print
interim summaries and exit with status 1. Final table CSVs are written only when
all requested keys are present.

Run the aggregation regression checks from any directory with
`Rscript /path/to/plrd/Experiments/tests/test_replication_validation.R`.
They use synthetic result CSVs and base R, without generating WGAN samples or
fitting any estimators.
