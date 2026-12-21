#!/usr/bin/env bash
# Writes the image's locks to the folder given (default /locks): R.tsv (every installed R package), pip.txt (pip freeze of
# /opt/venv), dpkg.tsv (Ubuntu packages), system.txt and tag.txt. Run in the image; the files are kept in
# container/locks/, after which every build of that tag must reproduce them.
set -euo pipefail
OUT=${1:-/locks}; mkdir -p "$OUT"
Rscript -e 'ip <- installed.packages(fields = "RemoteSha")
  write.table(data.frame(Package = ip[, "Package"], Version = ip[, "Version"], LibPath = ip[, "LibPath"],
                         Priority = ifelse(is.na(ip[, "Priority"]), "", ip[, "Priority"]),
                         Repository = vapply(ip[, "Package"], function(p) { r <- packageDescription(p)$Repository; if (is.null(r)) "" else r }, ""),
                         RemoteSha = ifelse(is.na(ip[, "RemoteSha"]), "", ip[, "RemoteSha"])),
              file.path(commandArgs(TRUE)[1], "R.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)' "$OUT"
pip freeze --all > "$OUT/pip.txt"
dpkg-query -W -f '${Package}\t${Version}\n' > "$OUT/dpkg.tsv"
{ python --version; R --version | head -1; grep PRETTY_NAME /etc/os-release; } > "$OUT/system.txt"
echo "${PULMONARY_TAG:?the image sets PULMONARY_TAG}" > "$OUT/tag.txt"   # the tag of the build that wrote these locks
ls -la "$OUT"
