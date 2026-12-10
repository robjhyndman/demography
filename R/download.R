# Download an item from the HMD or HFD, keeping a copy in the session's
# temporary directory so the same data are downloaded only once per session.
read_hmdhfd <- function(database = c("hmd", "hfd"), country, item, username,
                        password, fixup = TRUE) {
  database <- match.arg(database)
  file <- file.path(
    download_cache(),
    paste0(database, "_", country, "_", item, if (!fixup) "_raw", ".rds")
  )
  if (file.exists(file)) {
    return(readRDS(file))
  }
  reader <- switch(database,
    hmd = HMDHFDplus::readHMDweb,
    hfd = HMDHFDplus::readHFDweb
  )
  x <- reader(country,
    item = item, username = username, password = password, fixup = fixup
  )
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  saveRDS(x, file)
  x
}

download_cache <- function() {
  file.path(tempdir(), "demography")
}
