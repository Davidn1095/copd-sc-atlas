# pipeline_py/inputs/

Every curated table the pipeline, the figures and the explorer read. Lines starting with `#` describe a file and are
skipped when it is read.

| File | Content | Read by |
|---|---|---|
| `analysis_set.tsv` | the 14 cohorts, with the inclusion criteria and the donors per group | step 00, figures |
| `ingest_cohorts.tsv` | how each cohort's deposit is read and its cells annotated | step 00 |
| `meta/<cohort>/` | samples, donors, conditions and clinical data of each cohort | step 00, step 05 |
| `subclusters_<tissue>.tsv`, `manual_annotation_<tissue>.tsv` | clusters split again and the label of each cluster | step 03 |
| `comparisons.tsv`, `comparison_donors.tsv` | the comparisons and the donors of each arm | steps 05 to 10, figures |
| `review/cohorts.tsv` | study, publication and accessions of each cohort | figures, explorer |
| `review/search_log.tsv`, `search_log_v2.tsv` | the literature searches: query, date and records found | supplementary tables of the manuscript |
| `review/records.tsv`, `records_v2.tsv` | the literature records of the two searches | PRISMA figure |
| `review/screening.tsv`, `flow.tsv`, `repository_dataset_outcomes.tsv` | the screening decisions and the counts of each step | PRISMA figure, cohort labels |
| `review/audit_verified.tsv` | the audit of the published methods | audit figure |
| `review/refs_manual.tsv` | references of datasets without a publication | PRISMA figure |
