# Functions take fcs$data and returns fcs$clean
QC_sat <- function(data, alpha_sat = 1e-3){
  # Construct matrix for filter object
  channels <- data[[1]][[1]][[1]]@description[
    str_detect(names(data[[1]][[1]][[1]]@description), "^\\$P\\dN$")
  ] %>%
    as.character() %>%
    str_replace_all("-", ".")

  saturated_filter <- matrix(262144 - alpha_sat*262144,
                             nrow = 2, ncol = length(channels))

  colnames(saturated_filter) <- channels
  saturated_filter[1,] <- -Inf

  filt$obj$sat <<- rectangleGate(filterId = "QC_sat", saturated_filter)
  rm(channels, saturated_filter)

  future_lapply(data, function(panel){
    lapply(panel, function(tube){
      Subset(tube, filt$obj$sat)
    })
  }) %>%
    return()
}

QC_sat2 <- function(data, alpha_sat2 = 1e-3){
  # Construct matrix for filter object
  channels <- lapply(data, function(panel){
    outp <- lapply(panel, function(tube){
      outp <- fsApply(tube, function(elem){parameters(elem)$name}) %>%
        unique() %>%
        as_tibble()
      # message(paste(outp, collapse = " "))
      if(nrow(outp) != 1) stop(paste(
        "Channels not homogeneous, check",
        "fsApply(tube, function(elem){parameters(elem)$name})"))
      return(outp)
    }) %>%
      bind_rows() %>%
      unique()
    return(outp)
  }) %>%
    bind_rows() %>%
    unique()

  channels <- channels %>%
    as.character() %>%
    unique() %>%
    subset(., !is.na(.)) %>%
    stringr::str_subset("(FSC|SSC)")
  message(paste("Removing saturated values from:",
                paste(channels, collapse = ", ")))

  saturated_filter <- matrix(262144 - alpha_sat2*262144,
                             nrow = 2, ncol = length(channels))

  colnames(saturated_filter) <- channels
  saturated_filter[1,] <- -Inf

  filt$obj$sat <<- rectangleGate(filterId = "QC_sat",
                                 .gate = saturated_filter)
  rm(channels, saturated_filter)

  future_lapply(data, function(panel){
    lapply(panel, function(tube){
      Subset(tube, filt$obj$sat)
    })
  }) %>%
    return()
}

singlets <- function(rawdata, alpha = c(1-1e-3,
                                        1-5e-3,
                                        1-1e-2)){
  # Calculate threshold from raw data
  # We could also use flowCore::ratio and transform
  ratios <-
    c(flowCore::exprs(rawdata)[, c("FSC.A")]) %>%
    `-`(flowCore::exprs(rawdata)[, c("FSC.H")]) %>%
    `^`(2)

  filt$obj$cutoff_doub <<- ratios %>%
    quantile(probs = alpha, type = 7) %>%
    mean()

  # Return FilterObject
  # Using rlang::exec to use quasi-quotation of channel name
  rawdata[ratios < filt$obj$cutoff_doub,]
}

QC_doub <- function(data, alpha_doub = 0.8){
  future_lapply(data, function(panel){
    lapply(panel, function(tube){
      fsApply(tube, singlets, alpha_doub)
    })
  }) %>%
    return()
}

QC_doub2 <- function(data, alpha_doub2 = 0.99){
  filt$obj$doub2 <<- future_lapply(data, function(panel){
    lapply(panel, function(tube){
      fsApply(tube, gate_singlet, "FSC.A", "FSC.H", #sidescatter = "SSC.A",
              prediction_level = alpha_doub2
      )
    })
  })

  future_lapply(1:length(filt$obj$doub2), future.seed=TRUE,
                function(panel){
                  lapply(1:length(filt$obj$doub2[[panel]]), function(tube){
                    lapply(1:length(filt$obj$doub2[[panel]][[tube]]), function(i){
                      Subset(data[[panel]][[tube]][[i]],
                             filt$obj$doub2[[panel]][[tube]][[i]])
                    }) %>%
                      flowSet()
                  })
                }) %>%
    return()
}

QC_debris <- function(data, alpha_debris = 0.5e5){
  filt$obj$debris <<- lapply(data, function(panel){
    lapply(panel, function(tube){
      fsApply(tube, gate_mindensity, "FSC.A", gate_range = c(0, alpha_debris))
    })
  })

  future_lapply(1:length(filt$obj$debris), future.seed=TRUE,
                function(panel){
                  lapply(1:length(filt$obj$debris[[panel]]), function(tube){
                    lapply(1:length(filt$obj$debris[[panel]][[tube]]),
                           function(i){
                             Subset(data[[panel]][[tube]][[i]],
                                    filt$obj$debris[[panel]][[tube]][[i]])
                           }) %>%
                      flowSet()
                  })
                }) %>%
    return()
}

# Wrapper for transform
QC_transf <- function(data, alpha_transf = "log"){
  if(alpha_transf == "logicle"){
    lapply(data, function(panel){
      lapply(panel, function(tube){
        transform(tube, transformList(
          fsApply(tube, function(elem)parameters(elem)$name) %>%
            as.data.frame() %>%
            unique() %>%
            as.character() %>%
            subset(., !is.na(.)),
          logicleTransform()))
      })
    }) %>%
      return()
  } else if(alpha_transf == "boxcox"){
    lapply(data, function(panel){
      lapply(panel, function(tube){
        fsApply(tube,
                function(elem){
                  apply(exprs(elem), 2, function(co){
                    co[co < 0] <- 0
                    co <- co + 0.01
                    bo <- MASS::boxcox(co~1)
                    flowClust::box(co, bo$x[which.max(bo$y)])
                  })
                })
      })
    }) %>%
      return()
  } else if(alpha_transf == "estlogicle"){
    i <<- 1
    lapply(data, function(panel){
      lapply(panel, function(tube){
        fsApply(tube,
                function(elem){
                  message(i)
                  i <<- i + 1
                  transform(elem,
                            estimateLogicle(
                              elem,
                              parameters(elem)$name %>%
                                as.character() %>%
                                subset(., !is.na(.))
                            ))}
        )
      })
    }) %>%
      return()
  } else if(alpha_transf == "biexp"){
    lapply(data, function(panel){
      lapply(panel, function(tube){
        transform(tube, transformList(
          fsApply(tube, function(elem){parameters(elem)$name} %>%
                    as.data.frame() %>%
                    unique() %>%
                    as.character() %>%
                    subset(., !is.na(.)),
                  biexponentialTransform())))
      })
    }) %>%
      return()
  }else{
    lapply(data, function(panel){
      lapply(panel, function(tube){
        transform(tube, transformList(
          fsApply(tube, function(elem)parameters(elem)$name) %>%
            as.data.frame() %>%
            unique() %>%
            as.character() %>%
            subset(., !is.na(.)),
          alpha_transf))
      })
    }) %>%
      return()
  }
}

QC_comp <- function(data, alpha_comp = ""){
  lapply(data, function(panel){
    lapply(panel, function(tube){
      fsApply(tube, function(elem){
        compensate(elem, elem@description$SPILL)
      })
    })
  }) %>%
    return()
}

# Ugly, but the best way to transform the gates etc the same way
transf_val <- function(val, transf = TRUE,
                       transf_meth = "logicleTransform"){
  if(transf){
    x <- matrix(val)
    colnames(x) <- "value"
    flowFrame(x) %>%
      transform(transformList("value",
                              do.call(transf_meth, list()))) %>%
      exprs() %>%
      as.numeric()
  } else{
    val
  }
}
