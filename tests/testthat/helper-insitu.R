make_casts <- function() {
  casts <- data.frame(
    cast = c(1, 2, 3),
    lat = c(79, 79.05, 80),
    lon = c(2, 2, 5),
    time = as.POSIXct(c("2020-07-01 12:00", "2020-07-02 12:00",
                        "2020-07-01 12:00"), tz = "UTC")
  )
  depths <- c(5, 10, 20, 50)
  d <- casts[rep(seq_len(nrow(casts)), each = length(depths)), ]
  d$depth <- rep(depths, nrow(casts))
  d$temp <- d$depth + 10 * d$cast
  rownames(d) <- NULL
  d
}
