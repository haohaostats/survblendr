survblendr_example_data_path <- function() {
  system.file("extdata", "survblendr_demo.csv",
              package = "survblendr", mustWork = TRUE)
}

survblendr_read_csv <- function(file,
                          time_col = "time",
                          status_col = "status",
                          id_col = NULL,
                          event_value = 1) {
  df <- utils::read.csv(file, check.names = FALSE)
  if (!time_col %in% names(df) || !status_col %in% names(df)) {
    stop("Columns `", time_col, "` and `", status_col, "` must exist in the CSV.")
  }
  id <- if (!is.null(id_col) && id_col %in% names(df)) df[[id_col]] else seq_len(nrow(df))
  time <- suppressWarnings(as.numeric(df[[time_col]]))
  status_raw <- df[[status_col]]
  status <- as.integer(status_raw == event_value)

  if (any(!is.finite(time) | time < 0)) stop("Non-finite or negative times found.")
  if (any(!status %in% c(0L, 1L))) stop("Status could not be coerced to 0/1.")

  out <- data.frame(id = as.integer(id), time = time, status = status)
  out$time <- pmax(out$time, .Machine$double.eps)
  out
}
