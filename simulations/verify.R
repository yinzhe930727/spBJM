# Optional check after unzipping. Run before editing the supplied files.
# Generated results, installed libraries and your own files are ignored.
index <- read.csv("checksums.csv", stringsAsFactors = FALSE)
missing <- !file.exists(index$file)
if (any(missing)) stop("Missing file: ", index$file[which(missing)[1]])
observed <- unname(tools::md5sum(index$file))
changed <- is.na(observed) | observed != index$md5
if (any(changed)) stop("File differs from the distributed copy: ", index$file[which(changed)[1]])
message("Verified ", nrow(index), " files.")
