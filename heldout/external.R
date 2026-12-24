# Usage tables of other tools from the SG-NEx expression file: transcripts x (run|method), normEst values.
#   Rscript heldout/external.R combinedExpressionDataTranscript_19June2023.rds OUT_DIR LINE[,LINE...]
library(data.table)
a <- commandArgs(TRUE)
lines <- strsplit(a[3], ",")[[1]]
x <- setDT(readRDS(a[1]))
x <- x[tolower(cellLine) %in% tolower(lines) & substr(tx_name, 1, 4) == "ENST" &
       protocol %in% c("Illumina", "directRNA", "PacBio-SMRTcell") &
       method %in% c("salmon_sr", "rsem_sr", "NanoCount_lr", "bambu_lr")]
fwrite(unique(x[, .(runname, method, protocol, cellLine)]), file.path(a[2], "runs.tsv"), sep = "\t")
x[, id := paste(runname, method, sep = "|")]
fwrite(dcast(x, tx_name ~ id, value.var = "normEst", fun.aggregate = sum), file.path(a[2], "expr.tsv.gz"), sep = "\t")
