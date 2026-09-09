# tidytargets 0.0.14+ keeps steps in `$targets` and writes `{store}.R` from
# the object; earlier versions used a flat named list and a script that grew
# with each step. These helpers read whichever layout is present.

hpc_target_names <- function(pipeline) {
  brmDE:::pipeline_target_names(pipeline)
}

hpc_step <- function(pipeline, name) {
  brmDE:::pipeline_step(pipeline, name)
}

hpc_script_lines <- function(pipeline) {
  store <- pipeline$initialisation$store
  readLines(brmDE:::hpc_script_path(pipeline))
}

hpc_n_units <- function(pipeline, name) {
  step <- hpc_step(pipeline, name)
  if (!is.null(step$n_units)) {
    return(as.integer(step$n_units)[[1L]])
  }
  qs2::qs_read(file.path(pipeline$initialisation$store, paste0(name, "_data.qs"))) |>
    length()
}
