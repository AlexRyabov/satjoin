# Escape braces so user-supplied text is not interpolated by cli/glue.
cli_escape <- function(x) {
  gsub("}", "}}", gsub("{", "{{", x, fixed = TRUE), fixed = TRUE)
}
