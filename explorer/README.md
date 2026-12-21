# Explorer

Results explorer of the study: https://davidn1095.github.io/copd-sc-atlas/. The built page and its data are published on the `gh-pages` branch.

- `index.html`, `js/`, `css/`: the page, in plain HTML, CSS and JavaScript.
- `figure_meta.R`: the comparisons, labels, order and colours of the figures, as `figure_meta.json`.
- `build_data.py`: the data the page reads, copied from the outputs of the pipeline: per tissue a subsample of 50,000 cells with their UMAP coordinates, the expression of every gene and the differential expression results, and for all tissues the gene set and composition results.

## Build

After steps 00 to 10 of `pipeline_py/`, from the root of the repository and in the container:

    export PROJECT_ROOT=$PWD EXPLORER_TISSUES=$PWD/data/pipeline_py/py/tissues EXPLORER_BUILD=$PWD/explorer/data/_parts
    mkdir -p $EXPLORER_BUILD
    Rscript explorer/figure_meta.R
    for part in expression results names meta; do python explorer/build_data.py $part; done

It writes `explorer/data/`. The page has to be served by a web server that answers HTTP range requests, since it reads the expression of one gene at a time.
