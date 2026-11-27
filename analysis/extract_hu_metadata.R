args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the checked RDS path and a local metadata CSV path.")
object <- readRDS(args[[1L]])
metadata <- attr(object, "meta.data", exact = TRUE)
if (!is.data.frame(metadata)) stop("Expected a Seurat metadata frame.")
required <- c("sample", "GC.call")
if (!all(required %in% names(metadata))) stop("The expected metadata schema changed.")
write.csv(data.frame(cell = rownames(metadata), metadata[required]), args[[2L]],
          row.names = FALSE, fileEncoding = "UTF-8")
