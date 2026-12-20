# Canonical byte representation of all columns, including unused variables.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
version <- packageDescription("survival")$Version
if (!identical(version, "3.8-6")) stop("Expected survival 3.8-6, found ", version)
out <- file(args[1], "wb")
write.table(survival::lung, out, sep = ",", quote = FALSE, row.names = FALSE,
            na = "NA", dec = ".", eol = "\n")
close(out)
