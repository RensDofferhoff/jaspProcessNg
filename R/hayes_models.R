# Hard-coded Hayes (2022) conditional process model configurations (50 models).
# Uses compact edge specifications so every configuration is readable, verifiable,
# and produces identical relationship lists to Classic `jaspProcess`.

.proc_hardcoded_model_numbers <- function() {
  c(
    1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L, 14L, 15L, 16L, 17L, 18L,
    21L, 22L, 28L, 29L, 58L, 59L, 60L, 61L, 62L, 63L, 64L, 65L, 66L, 67L, 68L, 70L,
    72L, 75L, 76L, 80L, 81L, 82L, 83L, 84L, 85L, 86L, 87L, 88L, 89L, 90L, 91L, 92L
  )
}

.proc_var_encoding <- function() {
  list(
    Y = "JaspProcess_Dependent_Encoded",
    X = "JaspProcess_Independent_Encoded",
    W = "JaspProcess_ModeratorW_Encoded",
    Z = "JaspProcess_ModeratorZ_Encoded",
    M = "JaspProcess_Mediator_Encoded"
  )
}

.proc_decode_placeholder_names <- function(var_names) {
  encoding <- .proc_var_encoding()
  out <- as.character(var_names)
  for (nm in names(encoding)) {
    out <- gsub(encoding[[nm]], nm, out, fixed = TRUE)
  }
  out
}

.proc_rel <- function(dep, indep, type, var = "") {
  list(
    process_dependent   = dep,
    process_independent = indep,
    process_type        = type,
    process_variable    = var
  )
}

.proc_encode_path_placeholders <- function(path) {
  enc <- .proc_var_encoding()
  encode_tok <- function(v) {
    if (!nzchar(v) || v %in% c("mediators", "moderators", "confounders", "directs")) return(v)
    if (grepl("^M[0-9]*$", v)) return(sub("^M", enc[["M"]], v))
    if (v %in% names(enc)) return(enc[[v]])
    v
  }
  list(
    process_dependent   = encode_tok(path$process_dependent),
    process_independent = encode_tok(path$process_independent),
    process_type        = path$process_type,
    process_variable    = encode_tok(path$process_variable)
  )
}

.proc_gen_rels_4 <- function(k) {
  k <- max(as.integer(k), 1L)
  lapply(seq_len(k), function(i) .proc_rel("Y", "X", "mediators", paste0("M", i)))
}

.proc_gen_rels_5 <- function(k) {
  c(.proc_gen_rels_4(k), list(.proc_rel("Y", "X", "moderators", "W")))
}

.proc_gen_rels_6 <- function(k) {
  k <- max(as.integer(k), 2L)
  rels <- list(
    .proc_rel("Y", "X", "mediators", "M1"),
    .proc_rel("Y", "X", "mediators", "M2"),
    .proc_rel("M2", "M1", "directs", "")
  )
  if (k > 2L) {
    for (i in 3:k) {
      rels[[length(rels) + 1L]] <- .proc_rel("Y", "X", "mediators", paste0("M", i))
      for (j in seq_len(i - 1L)) {
        rels[[length(rels) + 1L]] <- .proc_rel(paste0("M", i), paste0("M", j), "directs", "")
      }
    }
  }
  rels
}

.proc_gen_rels_80 <- function(k) {
  k <- max(as.integer(k), 2L)
  rels <- list(
    .proc_rel("Y", "X", "mediators", "M1"),
    .proc_rel("Y", "X", "mediators", paste0("M", k)),
    .proc_rel(paste0("M", k), "M1", "directs", "")
  )
  if (k > 2L) {
    for (i in 2:(k - 1L)) {
      rels[[length(rels) + 1L]] <- .proc_rel("Y", "X", "mediators", paste0("M", i))
      rels[[length(rels) + 1L]] <- .proc_rel(paste0("M", k), paste0("M", i), "directs", "")
    }
  }
  rels
}

.proc_gen_rels_81 <- function(k) {
  k <- max(as.integer(k), 2L)
  rels <- list(
    .proc_rel("Y", "X", "mediators", "M1"),
    .proc_rel("Y", "X", "mediators", "M2"),
    .proc_rel("M2", "M1", "directs", "")
  )
  if (k > 2L) {
    for (i in 3:k) {
      rels[[length(rels) + 1L]] <- .proc_rel("Y", "X", "mediators", paste0("M", i))
      rels[[length(rels) + 1L]] <- .proc_rel(paste0("M", i), "M1", "directs", "")
    }
  }
  rels
}

.proc_get_hardcoded_model <- function(number, k = 1L) {
  number <- as.integer(number)
  k <- as.integer(k)

  med <- function(d = "Y", x = "X", m = "M") .proc_rel(d, x, "mediators", m)
  mod <- function(d, x, v) .proc_rel(d, x, "moderators", v)

  serial2 <- list(med("Y", "X", "M1"), med("Y", "X", "M2"), med("Y", "M1", "M2"))

  rels <- switch(
    as.character(number),
    "1"  = list(mod("Y", "X", "W")),
    "2"  = list(mod("Y", "X", "W"), mod("Y", "X", "Z")),
    "3"  = list(mod("Y", "X", "W"), mod("Y", "W", "Z")),
    "4"  = .proc_gen_rels_4(k),
    "5"  = .proc_gen_rels_5(k),
    "6"  = .proc_gen_rels_6(k),
    "7"  = list(med(), mod("M", "X", "W")),
    "8"  = list(med(), mod("M", "X", "W"), mod("Y", "X", "W")),
    "9"  = list(med(), mod("M", "X", "W"), mod("M", "X", "Z")),
    "10" = list(med(), mod("M", "X", "W"), mod("Y", "X", "W"), mod("M", "X", "Z"), mod("Y", "X", "Z")),
    "11" = list(med(), mod("M", "X", "W"), mod("M", "W", "Z")),
    "12" = list(med(), mod("M", "X", "W"), mod("Y", "X", "W"), mod("M", "W", "Z"), mod("Y", "W", "Z")),
    "13" = list(med(), mod("M", "X", "W"), mod("Y", "X", "W"), mod("M", "W", "Z")),
    "14" = list(med(), mod("Y", "M", "W")),
    "15" = list(med(), mod("Y", "M", "W"), mod("Y", "X", "W")),
    "16" = list(med(), mod("Y", "M", "W"), mod("Y", "M", "Z")),
    "17" = list(med(), mod("Y", "M", "W"), mod("Y", "X", "W"), mod("Y", "M", "Z"), mod("Y", "X", "Z")),
    "18" = list(med(), mod("Y", "M", "W"), mod("Y", "W", "Z")),
    "21" = list(med(), mod("M", "X", "W"), mod("Y", "M", "Z")),
    "22" = list(med(), mod("M", "X", "W"), mod("Y", "X", "W"), mod("Y", "M", "Z")),
    "28" = list(med(), mod("M", "X", "W"), mod("Y", "M", "Z"), mod("Y", "X", "Z")),
    "29" = list(med(), mod("M", "X", "W"), mod("Y", "X", "W"), mod("Y", "M", "Z"), mod("Y", "X", "Z")),
    "58" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W")),
    "59" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "X", "W")),
    "60" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("M", "X", "Z")),
    "61" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "X", "W"), mod("M", "X", "Z")),
    "62" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("M", "X", "Z"), mod("Y", "X", "Z")),
    "63" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "X", "W"), mod("M", "X", "Z"), mod("Y", "X", "Z")),
    "64" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "M", "Z")),
    "65" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "X", "W"), mod("Y", "M", "Z")),
    "66" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "M", "Z"), mod("Y", "X", "Z")),
    "67" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "X", "W"), mod("Y", "M", "Z"), mod("Y", "X", "Z")),
    "68" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("M", "W", "Z")),
    "70" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "W", "Z")),
    "72" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "W", "Z"), mod("M", "W", "Z")),
    "75" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("M", "X", "Z"), mod("Y", "M", "Z")),
    "76" = list(med(), mod("M", "X", "W"), mod("Y", "M", "W"), mod("Y", "X", "W"), mod("M", "X", "Z"), mod("Y", "M", "Z"), mod("Y", "X", "Z")),
    "80" = .proc_gen_rels_80(k),
    "81" = .proc_gen_rels_81(k),
    "82" = list(
      med("Y", "X", "M1"), med("Y", "X", "M2"), med("Y", "X", "M3"), med("Y", "X", "M4"),
      med("Y", "M1", "M2"), med("Y", "M3", "M4")
    ),
    "83" = c(serial2, list(mod("M1", "X", "W"))),
    "84" = c(serial2, list(mod("M1", "X", "W"), mod("M2", "X", "W"))),
    "85" = c(serial2, list(mod("M1", "X", "W"), mod("M2", "X", "W"), mod("Y", "X", "W"))),
    "86" = c(serial2, list(mod("M1", "X", "W"), mod("Y", "X", "W"))),
    "87" = c(serial2, list(mod("Y", "M2", "W"))),
    "88" = c(serial2, list(mod("Y", "M1", "W"), mod("Y", "M2", "W"))),
    "89" = c(serial2, list(mod("Y", "M1", "W"), mod("Y", "M2", "W"), mod("Y", "X", "W"))),
    "90" = c(serial2, list(mod("Y", "M2", "W"), mod("Y", "X", "W"))),
    "91" = c(serial2, list(mod("M2", "M1", "W"))),
    "92" = c(serial2, list(
      mod("M1", "X", "W"), mod("M2", "X", "W"), mod("Y", "X", "W"),
      mod("M2", "M1", "W"), mod("Y", "M1", "W"), mod("Y", "M2", "W")
    )),
    NULL
  )

  if (is.null(rels)) return(NULL)
  lapply(rels, .proc_encode_path_placeholders)
}
