QC_comp <- function(fcs, alpha_comp = "",
                    slot_in = "clean",
                    slot_out = "clean") {
  fcs[[slot_out]] <- lapply(fcs[[slot_in]], function(panel) {
    lapply(panel, function(tube) {
      fsApply(tube, function(elem) {
        compensate(elem, elem@description$SPILL)
      })
    })
  })
  return(fcs)
}

#' Remove saturated values
#'
#' @param fcs A diagnFCS object
#' @param cutoff 1-q Quantile used for thresholding
#' @param channels Channels to threshold
#' @param slot_in diagnFCS slot to use data from
#' @param slot_out diagnFCS slot to output data to
#'
#' @return A diagnFCS object
#' @export
#'
QC_sat <- function(fcs, cutoff = 1e-3,
                   channels = c("FSC.A", "SSC.A"),
                   slot_in = "clean",
                   slot_out = "clean") {
  # Construct matrix for filter object

  if (channels == "all_channels") {
    lookupmatrix <- create_lookup_matrix(fcs[[slot_in]])
    channels <- lookupmatrix[lookupmatrix$tube == "fluorophore", -1] %>%
      as.character()
  }
  message(paste(
    "Removing saturated values from:",
    paste(channels, collapse = ", ")
  ))

  saturated_filter <- matrix(262144 - cutoff * 262144,
                             nrow = 2, ncol = length(channels)
  )

  colnames(saturated_filter) <- channels
  saturated_filter[1, ] <- -Inf

  fcs$filt$obj$sat <- rectangleGate(
    filterId = "QC_sat",
    saturated_filter
  )
  rm(channels, saturated_filter)

  fcs[[slot_out]] <-
    future_lapply(fcs[[slot_in]], function(panel) {
      lapply(panel, function(tube) {
        # Does this work?
        Subset(tube, fcs$filt$obj$sat)
      })
    })
  return(fcs)
}

singlets <- function(rawdata, alpha = c(
  1 - 1e-3,
  1 - 5e-3,
  1 - 1e-2
)) {
  # Calculate threshold from raw data
  # We could also use ratio and transform
  ratios <-
    c(exprs(rawdata)[, c("FSC.A")]) %>%
    `-`(exprs(rawdata)[, c("FSC.H")]) %>%
    `^`(2)

  cutoff_doub <- ratios %>%
    stats::quantile(probs = alpha, type = 7) %>%
    mean()

  # Return FilterObject
  # Using rlang::exec to use quasi-quotation of channel name
  rawdata[ratios < cutoff_doub, ]
}

QC_doub <- function(fcs, alpha_doub = 0.8) {
  fcs$data <- future_lapply(fcs$data, function(panel) {
    lapply(panel, function(tube) {
      fsApply(tube, singlets, alpha_doub)
    })
  })
  return(fcs)
}

QC_doub2 <- function(fcs, alpha_doub2 = 0.99) {
  fcs$filt$obj$doub2 <- future_lapply(fcs$data, function(panel) {
    lapply(panel, function(tube) {
      fsApply(tube, flowStats::gate_singlet, "FSC.A", "FSC.H",
              # sidescatter = "SSC.A",
              prediction_level = alpha_doub2
      )
    })
  })

  fcs$data <- future_lapply(
    1:length(fcs$filt$obj$doub2),
    future.seed = TRUE,
    function(panel) {
      lapply(1:length(fcs$filt$obj$doub2[[panel]]), function(tube) {
        lapply(1:length(fcs$filt$obj$doub2[[panel]][[tube]]), function(i) {
          Subset(
            fcs$data[[panel]][[tube]][[i]],
            fcs$filt$obj$doub2[[panel]][[tube]][[i]]
          )
        }) %>%
          flowSet()
      })
    }
  )
  return(fcs)
}

QC_debris <- function(fcs, alpha_debris = 0.5e5) {
  fcs$filt$obj$debris <<- lapply(fcs$data, function(panel) {
    lapply(panel, function(tube) {
      fsApply(tube, openCyto::gate_mindensity, "FSC.A",
              gate_range = c(0, alpha_debris)
      )
    })
  })

  fcs$data <- future_lapply(
    1:length(fcs$filt$obj$debris),
    future.seed = TRUE,
    function(panel) {
      lapply(1:length(fcs$filt$obj$debris[[panel]]), function(tube) {
        lapply(
          1:length(fcs$filt$obj$debris[[panel]][[tube]]),
          function(i) {
            Subset(
              fcs$data[[panel]][[tube]][[i]],
              fcs$filt$obj$debris[[panel]][[tube]][[i]]
            )
          }
        ) %>%
          flowSet()
      })
    }
  )
  return(fcs)
}

#' Title
#'
#' @param fcs A diagnFCS object
#' @param alpha_transf Transformation
#'
#' @return A diagnFCS object
#' @export
QC_transf <- function(fcs, alpha_transf = "log") {
  if (alpha_transf == "logicle") {
    fcs$data <- lapply(fcs$data, function(panel) {
      lapply(panel, function(tube) {
        transform(tube, transformList(
          fsApply(tube, function(elem) parameters(elem)$name) %>%
            as.data.frame() %>%
            unique() %>%
            as.character() %>%
            subset(.data, !is.na(.data)),
          logicleTransform()
        ))
      })
    })
  } else if (alpha_transf == "boxcox") {
    fcs$data <- lapply(fcs$data, function(panel) {
      lapply(panel, function(tube) {
        fsApply(
          tube,
          function(elem) {
            apply(exprs(elem), 2, function(co) {
              co[co < 0] <- 0
              co <- co + 0.01
              bo <- MASS::boxcox(co ~ 1)
              flowClust::box(co, bo$x[which.max(bo$y)])
            })
          }
        )
      })
    })
  } else if (alpha_transf == "estlogicle") {
    fcs$data <- lapply(fcs$data, function(panel) {
      lapply(panel, function(tube) {
        fsApply(
          tube,
          function(elem) {
            transform(
              elem,
              estimateLogicle(
                elem,
                parameters(elem)$name %>%
                  as.character() %>%
                  subset(.data, !is.na(.data))
              )
            )
          }
        )
      })
    })
  } else if (alpha_transf == "biexp") {
    fcs$data <- lapply(fcs$data, function(panel) {
      lapply(panel, function(tube) {
        transform(tube, transformList(
          fsApply(
            tube, function(elem) {
              {
                parameters(elem)$name
              } %>%
                as.data.frame() %>%
                unique() %>%
                as.character() %>%
                subset(.data, !is.na(.data))
            },
            biexponentialTransform()
          )
        ))
      })
    })
  } else {
    fcs$data <- lapply(fcs$data, function(panel) {
      lapply(panel, function(tube) {
        transform(tube, transformList(
          fsApply(tube, function(elem) parameters(elem)$name) %>%
            as.data.frame() %>%
            unique() %>%
            as.character() %>%
            subset(.data, !is.na(.data)),
          alpha_transf
        ))
      })
    })
  }
  return(fcs)
}

#' Title
#' Ugly, but the best way to transform the gates etc the same way
#' @param val Numeric Vector
#' @param transf Transform? Logical
#' @param transf_meth Transformation Method, Character Vector
#'
#' @return Numeric Vector
#' @export
#'
transf_val <- function(val, transf = TRUE,
                       transf_meth = "logicleTransform") {
  if (transf) {
    x <- matrix(val)
    colnames(x) <- "value"
    flowFrame(x) %>%
      transform(transformList(
        "value",
        do.call(transf_meth, list())
      )) %>%
      exprs() %>%
      as.numeric()
  } else {
    val
  }
}
