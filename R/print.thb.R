print.thb <- function(x, digits = 3L, comparisons = TRUE, ..., details = TRUE) {
  level <- attr(x, "conf.level", exact = TRUE)
  if (is.null(level)) level <- 0.95
  level_label <- paste0(format(100 * level, trim = TRUE), "%")
  table_lines <- function(values, label, p_values = FALSE, groups = NULL) {
    cells <- matrix(formatC(as.vector(values), format = "f", digits = digits),
                    nrow = nrow(values), ncol = ncol(values))
    if (p_values) {
      last <- ncol(values)
      p <- values[, last]
      cells[, last] <- ifelse(p < 0.0001, "<0.0001",
                              formatC(p, format = "f", digits = 4L))
    }
    cells[is.na(values)] <- "-"
    rows <- rbind(c(label, colnames(values)), cbind(rownames(values), cells))
    for (j in seq_len(ncol(rows))) {
      rows[, j] <- format(rows[, j], justify = if (j == 1L) "left" else "right")
    }
    lines <- apply(rows, 1L, paste, collapse = "  ")
    if (is.null(groups)) return(lines)

    unlist(lapply(seq_along(groups), function(i) {
      c(if (i > 1L) "", paste0("* ", names(groups)[i]),
        lines[1L], lines[groups[[i]] + 1L])
    }), use.names = FALSE)
  }

  labels <- c(
    THBr = "Total hazard burden ratio (thbr)",
    THBd = "Total hazard burden difference (thbd)",
    THBtr = "Transformed total hazard burden ratio",
    THBtd = "Transformed total hazard burden difference"
  )
  overall <- x$overall[, c("estimate", "std.error", "lower", "upper",
                           "p.value"), drop = FALSE]
  rownames(overall) <- unname(labels[rownames(overall)])
  colnames(overall) <- c("Estimate", "SE", "Lower", "Upper", "p-value")
  sections <- list(c(
    paste0("Overall treatment effects (", level_label,
           " confidence intervals)"),
    table_lines(overall, "Measure", p_values = TRUE)
  ))

  if (details) {
    endpoint <- do.call(rbind, unname(x$endpoint[names(labels)]))
    colnames(endpoint) <- c("Estimate", "SE", "Lower", "Upper")
    groups <- split(seq_len(nrow(endpoint)),
                    rep(seq_along(labels), each = nrow(x$endpoint[[1L]])))
    names(groups) <- c(
      "Total hazard burden ratio",
      "Total hazard burden difference",
      "Transformed total hazard burden ratio",
      "Transformed total hazard burden difference"
    )
    sections[[length(sections) + 1L]] <- c(
      paste0("Endpoint-specific treatment effects (", level_label,
             " confidence intervals)"),
      table_lines(endpoint, "Endpoint", groups = groups)
    )
  }

  if (comparisons) {
    ichl <- x$ichl
    cox <- x$cox$overall
    other <- rbind(
      "ICH_L" =
        unname(ichl[c("estimate", "lower", "upper", "p.value")]),
      "Cox" =
        unname(cox[c("hazard.ratio", "lower", "upper", "p.value")]),
      "Log-rank" =
        c(NA_real_, NA_real_, NA_real_, x$logrank$pval_lr)
    )
    if (!is.null(x$win_ratio)) {
      wr <- x$win_ratio
      other <- rbind(other, "Win ratio" = c(wr$wr, wr$ci_wr, wr$pval_wr))
    }
    colnames(other) <- c("Estimate", "Lower", "Upper", "p-value")
    sections[[length(sections) + 1L]] <- c(
      paste0("Other analyses (", level_label,
             " confidence intervals where applicable)"),
      table_lines(other, "Method", p_values = TRUE)
    )
  }

  for (i in seq_along(sections)) {
    sections[[i]][1L] <- paste0(i, ". ", sections[[i]][1L])
  }
  info <- c(
    paste0("Endpoints: ", paste(rownames(x$burden$control), collapse = ", ")),
    paste0("Truncation time: ", format(attr(x, "trpn"), digits = digits))
  )
  width <- max(nchar(c(info, unlist(sections)), type = "width"))
  border <- strrep("=", width)
  rule <- strrep("-", width)
  title <- "Total Hazard Burden"
  title <- paste0(strrep(" ", (width - nchar(title)) %/% 2L), title)
  cat(border, title, border, info, sep = "\n")
  for (section in sections) {
    cat(rule, section[1L], "", section[-1L], sep = "\n")
  }
  cat(border, "\n", sep = "")
  invisible(x)
}
