.datatable.aware <- TRUE

#' Clustering function
#'
#' @param fcs diagnFCS object with non-empty slot "clean"
#' @param directory character(1), path to save output to, checked for existence,
#'   defaults to `file.path(fcs$dir, fcs$id$preprocess)`
#' @param id Folder name of output folder, folder generated if not existent,
#'   defaults to `cluster`, saved to `fcs$id$gate` concatenated with the
#'   parameters passed to [flowPeaks::flowPeaks()]
#' @param subset_cells Subset cells in each tube to the significant clusters
#'   (see Details).
#' @param save logical(1), Save to `file.path(fcs$dir, fcs$id$preprocess, id)`
#'   Y/N
#' @param load logical(1), Load data from `file.path(fcs$dir, fcs$id$preprocess,
#'   id)` if it exists Y/N
#' @param verbose logical(1), Display progress messages Y/N
#' @param slot_in Use FlowSets saved in diagnFCS slot slot_in
#' @param stained_tubes Which tubes are stained? Only those are
#'   concatenated and used for clustering. Defaults to `
#'   apply(fcs$lookup_matrix, 1, \(x) !all(is.na(x)))`.
#' @param cluster_params named list with parameters for `flowPeaks::flowPeaks()`
#'   (slots tol, h0, h) and `flowPeaks::assign.flowPeaks()` (slots tol_assign,
#'   fc)
#' @param filter_clusters Choose relevant cluster Y/N, defaults to TRUE
#'
#' @details Merged cell populations by tube and condition are saved in
#'   `fcs$cluster$allcells`, a lookup table for each of these cells in
#'   `fcs$cluster$cell2individual`, the clustering objects in
#'   `fcs$cluster$flowpeaks`, all cluster proportions in
#'   `fcs$cluster$proportion$raw`, and signficant cluster proportions with a T
#'   statistic over 0.5 in `fcs$cluster$proportion$clean`,
#'
#'   if `subset_cells` is TRUE, all cells in clusters deemed relevant for
#'   differentiating between the labels are subset and saved in
#'   `fcs$filt$tubes`.
#'
#'   The folder specified in id can be identical to the one specified in
#'   [preprocess()], which might be a good idea to keep a clear folder
#'   structure. The wrapper [run_diagnFlow()] implements this.
#'
#' @return diagnFCS object
#' @import data.table
#' @export
cluster <- function(fcs, cluster_params = list(tol=0.1,
                                               h0=1,
                                               h=1.5),
                    directory = NULL, id = NULL,
                    subset_cells = FALSE, verbose = TRUE,
                    load = TRUE, save = TRUE, slot_in = "clean",
                    stained_tubes = NULL, filter_clusters = TRUE){

  if(!require(flowPeaks)){
    stop("Please install flowPeaks to use clustering in diagnFlow.")}

  cond_vec <- as.character(unique(fcs$metadata$Condition))
  if(is.null(stained_tubes)){
    stained_tubes <- apply(fcs$lookup_matrix, 1, \(x) !all(is.na(x)))}

  fcs$cluster <- list()

  # --------------------- Checking the output folder -------------------------
  # Bare minimum of bad value handling
  # Directory

  if (!is.null(directory)) {
    stopifnot(length(directory) == 1)
    stopifnot(dir.exists(directory))
    directory <- path.expand(directory)
  } else if (!is.null(fcs$dir) & !is.null(fcs$id$preprocess)) {
    directory <- file.path(fcs$dir, fcs$id$preprocess)
  } else {
    directory <- "nodirectory"
  }

  # ID
  id_param_col <- params2string(c(X1 = ifelse(subset_cells,
                                              "subset_cells",
                                              ""),
                                  cluster_params,
                                  X2 = ifelse(filter_clusters,
                                              "filter_clusters",
                                              "")))
  output_dir <- NULL

  if (!is.null(id)) {
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$gate <- file.path(id, id_param_col)
  } else {
    fcs$id$gate <- file.path(id_param_col)

    if(load | save){
      fcs$id$gate <- create_id(id_string = fcs$id$gate,
                               directory = directory,
                               category = "gate",
                               verbose = verbose)
    }
  }
  # ----------- Create directory for downstream output  -----------
  output_dir <- file.path(directory, fcs$id$gate)

  if((load | save) & !is.null(output_dir)){
    folder_exists <- dir.exists(file.path(output_dir))
    file_exists <- file.exists(file.path(output_dir, "cluster.RDS"))
  } else {
    folder_exists <- FALSE
    file_exists <- FALSE
  }

  if (save & !folder_exists) {
    dir.create(file.path(output_dir), recursive = TRUE)
  }

  if (load & file_exists) {
    if (verbose) message("- Reading in previously saved clustering")
    fcs$cluster <- readRDS(file.path(output_dir, "cluster.RDS"))
  } else {

    # ------- Conjoin all cells for clustering in slot allcells  -----
    if(verbose) message("Conjoin all cells for clustering")
    fcs$cluster$allcells <- lapply(
      cond_vec,
      function(condition){
        mapply(function(tubeno, condition){
          ff <- fcs[[slot_in]][[tubeno]][
            fcs$metadata$Condition == condition
          ][[1]]
          ff@exprs <- do.call(rbind,
                              mapply(
                                function(ff) ff@exprs,
                                fcs[[slot_in]][[tubeno]][
                                  fcs$metadata$Condition == condition
                                ],
                                SIMPLIFY = FALSE
                              )
          )
          return(ff)
        },
        seq(fcs[[slot_in]])[stained_tubes],
        condition = condition)
      })
    names(fcs$cluster$allcells) <- cond_vec


    if(!"individual_no" %in% colnames(fcs$metadata)){
      fcs$metadata$individual_no <- seq(nrow(fcs$metadata))
    }

    # ------- Lookup for cell to individual_no in slot cell2individual -------
    if(verbose) message("Create lookup cell > sample")
    fcs$cluster$cell2individual <- lapply(
      cond_vec,
      function(condition){
        mapply(function(tubeno, condition){
          mapply(function(ff, individual) rep(individual, nrow(ff)),
                 fcs[[slot_in]][[tubeno]][
                   fcs$metadata$Condition == condition
                 ], fcs$metadata$individual_no[
                   fcs$metadata$Condition == condition
                 ], SIMPLIFY = FALSE) |>
            unlist()
        },
        seq(fcs[[slot_in]])[stained_tubes],
        MoreArgs = list(condition = condition),
        SIMPLIFY = FALSE)
      })
    names(fcs$cluster$cell2individual) <- cond_vec

    # Sanity Check
    for(condition in cond_vec){
      for(tubeno in seq(fcs$cluster$allcells[[condition]]))
      {
        if(
          length(fcs$cluster$cell2individual[[condition]][[tubeno]]) !=
          nrow(fcs$cluster$allcells[[condition]][[tubeno]])
        ){
          stop("Length cell2individual ", condition, " tube ", tubeno, ": ",
               length(fcs$cluster$cell2individual[[condition]][[tubeno]]),
               "\nRows: ",
               nrow(fcs$cluster$allcells[[condition]][[tubeno]]))
        }
      }
    }
    rm(condition, tubeno)

    # ------- Run flowPeaks::flowPeaks for allcells -------
    if(verbose) message("Run clustering")
    time_clustering <- system.time({
      fcs$cluster$flowpeaks <- lapply(
        cond_vec,
        function(condition, cluster_params1){
          future.apply::future_mapply(function(ff, cluster_params2){
            flowPeaks::flowPeaks(ff@exprs,
                                 tol = ifelse(is.null(cluster_params2$tol),
                                              0.1, cluster_params2$tol),
                                 h0 = ifelse(is.null(cluster_params2$h0),
                                             1, cluster_params2$h0),
                                 h = ifelse(is.null(cluster_params2$h),
                                            1.5, cluster_params2$h))
          }, fcs$cluster$allcells[[condition]],
          MoreArgs = list(cluster_params2 = cluster_params1),
          SIMPLIFY = FALSE)
        }, cluster_params1 = cluster_params)
    })
    if(verbose) message("Time stats clustering:\n", time_clustering[["elapsed"]])

    names(fcs$cluster$flowpeaks) <- cond_vec

    # Another sanity check
    for(condition in cond_vec){
      for(tubeno in seq(fcs$allcells[[condition]]))
      {
        stopifnot(nrow(fcs$allcells[[condition]][[tubeno]]) ==
                    length(fcs$cluster$flowpeaks[[condition]][[tubeno]]$peaks.cluster))
      }
    }
    rm(condition, tubeno)

    # Assign clusters for other condition
    if(verbose) message("Assign cluster identities")
    time_assign <- system.time({
      fcs$cluster$flowpeaks2 <- lapply(
        cond_vec,
        function(condition, cond_vec, cluster_params1){
          future.apply::future_mapply(function(ff, cluster_obj,
                                               cluster_params2){
            flowPeaks::assign.flowPeaks(
              cluster_obj,
              ff@exprs,
              tol = ifelse(is.null(cluster_params2$tol_assign),
                           0, cluster_params2$tol_assign),
              fc = ifelse(is.null(cluster_params2$fc),
                          0, cluster_params2$fc))
          }, fcs$cluster$allcells[[condition]],
          fcs$cluster$flowpeaks[[cond_vec[
            cond_vec != condition]]],
          MoreArgs = list(cluster_params2 = cluster_params1),
          SIMPLIFY = FALSE)
        }, cond_vec = cond_vec,
        cluster_params1 = cluster_params)
    })
    if(verbose) message("Time stats assigning to clusters:\n",
                        time_assign[["elapsed"]])

    names(fcs$cluster$flowpeaks2) <- cond_vec

    # ------- Calculate cluster proportions -------
    if(verbose) message("Calculate cluster proportions")
    time_proportions <- system.time({
      fcs$cluster$proportion$raw <- lapply(
        cond_vec,
        function(condition){
          future.apply::future_mapply(function(cell2ind,
                                               cluster_obj,
                                               cluster_obj2,
                                               allcells_part,
                                               tubeno,
                                               condition,
                                               cond_vec,
                                               metadata,
                                               verbose){
            df <- tibble::tibble(
              individual_no = cell2ind,
              Cluster = cluster_obj$peaks.cluster) |>
              # dplyr version
              dplyr::group_by(individual_no) |>
              dplyr::mutate(Cell_Count = dplyr::n()) |>
              dplyr::ungroup() |>
              dplyr::group_by(individual_no, Cluster) |>
              dplyr::reframe(Proportion = dplyr::n()/Cell_Count) |>
              # faster data.table version
              # df[, data.table::`:=`(Cell_Count = .N), by = list(individual_no)]
              # df[,data.table::`:=`(Proportion = .N/Cell_Count),
              #    by=list(individual_no, Cluster)]
              #
              # df <- df[,c("individual_no", "Cluster", "Proportion")] |>
              unique() |>
              data.table::as.data.table() |>
              data.table::dcast(formula = individual_no ~ Cluster,
                                fill = 0, value.var = "Proportion")
            colnames(df)[-1] <- paste0(condition,  ".", colnames(df)[-1])

            df2 <- tibble::tibble(
              individual_no = cell2ind,
              Cluster = cluster_obj2)

            if(verbose & any(df2$Cluster < 1)){
              message("Excluding clusters for ", condition, " in tube ", tubeno)}

            df2 <- df2[df2$Cluster > 0,] |>
              # dplyr version
              dplyr::group_by(individual_no) |>
              dplyr::mutate(Cell_Count = dplyr::n()) |>
              dplyr::ungroup() |>
              dplyr::group_by(individual_no, Cluster) |>
              dplyr::reframe(Proportion = dplyr::n()/Cell_Count) |>
              # faster data.table version
              # df2[, data.table::`:=`(Cell_Count = .N), by = list(individual_no)]
              # df2[, data.table::`:=`(Proportion = .N/Cell_Count),
              #     by=list(individual_no, Cluster)]
              # df2 <- df2[,c("individual_no", "Cluster", "Proportion")]
              unique() |>
              data.table::as.data.table() |>
              data.table::dcast(formula = individual_no ~ Cluster,
                                fill = 0, value.var = "Proportion")

            colnames(df2)[-1] <- paste0(
              cond_vec[
                cond_vec != condition], ".",
              colnames(df2)[-1])

            df <- merge(metadata[metadata$Condition == condition,
                                 "individual_no"], df,
                        by = "individual_no", all = TRUE) |>
              merge(df2, by = "individual_no", all = TRUE)
            colnames(df)[-1] <- paste0(tubeno, ".", colnames(df)[-1])
            return(df[match(metadata$individual_no[metadata$Condition == condition],
                            df$individual_no), -1])

          }, fcs$cluster$cell2individual[[condition]],
          fcs$cluster$flowpeaks[[condition]],
          fcs$cluster$flowpeaks2[[condition]],
          fcs$cluster$allcells[[condition]],
          seq(fcs$cluster$cell2individual[[condition]]),
          MoreArgs = list(condition = condition,
                          metadata = fcs$metadata[
                            ,c("individual_no", "Condition")] |>
                            data.table::as.data.table(),
                          cond_vec = cond_vec,
                          verbose = verbose),
          SIMPLIFY = FALSE) |>
            do.call(cbind, args = _)
        }) |>
        do.call(dplyr::bind_rows, args = _)
    })
    if(verbose) message("Time stats calculating proportions:\n",
                        time_proportions[["elapsed"]])

    # Sanity check 1
    stopifnot(nrow(fcs$cluster$proportion$raw) ==
                nrow(fcs$metadata))

    # Sanity check 2
    stopifnot(
      fcs$metadata$individual_no ==
        (sapply(cond_vec,
                \(x) fcs$metadata$individual_no[fcs$metadata$Condition == x]) |>
           unlist())[
             sapply(cond_vec,
                    \(x) fcs$metadata$individual_no[fcs$metadata$Condition == x]) |>
               unlist() |>
               match(fcs$metadata$individual_no, table = _)
           ]
    )

    # -------  Align to fcs$metadata -------
    fcs$cluster$proportion$raw <- fcs$cluster$proportion$raw[
      sapply(cond_vec,
             \(x) fcs$metadata$individual_no[fcs$metadata$Condition == x]) |>
        unlist() |>
        match(fcs$metadata$individual_no, table = _),]

    # ------- Check NA -------
    if(verbose){
      conditions_NA <- vctrs::vec_count(fcs$metadata$Condition[
        apply(fcs$cluster$proportion$raw, 1,  \(x) sum(is.na(x))) != 0])

      message("No cells for ",
              paste0(conditions_NA$count, " samples with condition ",
                     '"', conditions_NA$key,'"')
              |> paste(collapse = " / "),
              ". Affected clusters:\n",
              colnames(fcs$cluster$proportion$raw)[
                sapply(fcs$cluster$proportion$raw,  \(x) sum(is.na(x))) != 0] |>
                paste(collapse = " / ")
      )
    }

    # ------- Replace NA with 0 -------
    fcs$cluster$proportion$raw <- fcs$cluster$proportion$raw |>
      apply(2, tidyr::replace_na, 0)

    # ------- Filter clusters using T-Test -------
    if(subset_cells & !filter_clusters){
      warning("Setting filter_clusters TRUE as subset_cells is TRUE.")
    }

    if(filter_clusters){
      ttest <- mapply(
        function(co, group1) t.test(co[group1], co[!group1])$statistic,
        as.list(as.data.frame(fcs$cluster$proportion$raw)),
        MoreArgs = list(group1 = fcs$metadata$Condition ==
                          fcs$metadata$Condition[[1]]),
        SIMPLIFY = TRUE)

      fcs$cluster$proportion$clean <-
        tibble::as_tibble(fcs$cluster$proportion$raw)[, (abs(ttest) > 0.5)]
    } else {
      fcs$cluster$proportion$clean <-
        tibble::as_tibble(fcs$cluster$proportion$raw)
    }

    if (save) {
      if (verbose) message("Saving Clustering")
      # Excluding allcells
      saveRDS(fcs$cluster[c("cell2individual",
                            "flowpeaks",
                            "flowpeaks2",
                            "proportion")],
              file = file.path(output_dir, "cluster.RDS"))
    }
  }

  # ------- Subset Cells for significant clusters -------
  if(subset_cells){
    if(is.null(fcs$filt)) fcs$filt <- list()

    if(is.null(fcs$cluster$subset_table)){

      # -------  Choose cluster -------
      tubes <- colnames(fcs$cluster$proportion$clean) |>
        gsub("\\..*$", "", x = _) |>
        as.numeric()
      conditions <- colnames(fcs$cluster$proportion$clean) |>
        gsub("^[^\\.]+\\.", "", x = _) |>
        gsub("\\.[^\\.]*$", "", x = _)
      clusters <- colnames(fcs$cluster$proportion$clean) |>
        gsub("^.*\\.", "", x = _) |>
        as.numeric()
      stopifnot(length(tubes) == length(conditions))
      stopifnot(length(tubes) == length(clusters))

      # -------  Generate vector for subsetting -------

      fcs$cluster$subset_table <- lapply(
        unique(tubes), function(tube){
          df <- mapply(function(condition, tube){
            tibble::tibble(
              subset = (
                fcs$cluster$flowpeaks[[condition]][[tube]]$peaks.cluster %in%
                  clusters[tubes == tube & conditions == condition]) |
                (fcs$cluster$flowpeaks2[[condition]][[tube]] %in%
                   clusters[tubes == tube & conditions == condition]),
              individual_no =
                fcs$cluster$cell2individual[[condition]][[tube]],
              tube = rep(tube, length(individual_no)))
          },
          condition = unique(conditions[tubes == tube]),
          MoreArgs = list(tube = tube),
          SIMPLIFY = FALSE) |>
            do.call(dplyr::bind_rows, args = _) |>
            dplyr::arrange(individual_no)
          split(df, df$individual_no)
        })
    }


    # ------- Subset samples -------

    fcs$filt$tubes <- future.apply::future_mapply(
      function(fs, subset_tables){
        mapply(function(ff, subset_table){
          ff[subset_table$subset,]
        }, fs, subset_tables,
        SIMPLIFY = FALSE
        ) |> as("flowSet")
      }, fcs[[slot_in]][which(stained_tubes)[unique(tubes)]],
      fcs$cluster$subset_table,
      SIMPLIFY = FALSE)

    # Add control tube if present
    if(any(!stained_tubes)){
      fcs$filt$tubes <- c(
        fcs[[slot_in]][which(!stained_tubes)[[1]]],
        fcs$filt$tubes
      )
    }
  }

  return(fcs)
}


#' Subset diagnFCS object using flowPeaks cluster object
#'
#' @param fcs A diagnFCS object
#' @param cluster_objs A flowPeaks object
#' @param cluster_subset_cells Subset cells to clusters mentioned in cluster_IDs
#' @param cluster_IDs Character vector of cells to subset to
#' @param tubes A numeric vector with tubes
#' @param conditions A character vector with two different values, same length as tubes
#' @param clusters A numeric value with clusters to subset, same length as tubes
#' @param cluster_params Passed to flowPeaks::assign.flowPeaks
#' @param slot_in Slot the data is in
#' @param verbose Progress messages Y/N
#'
#' @return a diagnFCS object with subset tubes in slot filt$tubes
reapply_clustering <- function(fcs, cluster_objs,
                               cluster_IDs,
                               cluster_subset_cells = FALSE,
                               cluster_params = list(tol = 0.1, h0 = 1, h = 1.5,
                                                     tol_assign = 0.01,
                                                     fc = 0.8),
                               slot_in = "clean",
                               verbose = TRUE){
  # First prototype

  tubes <- cluster_IDs |>
    gsub("\\..*$", "", x = _) |>
    as.numeric()
  conditions <- cluster_IDs |>
    gsub("^[^\\.]+\\.", "", x = _) |>
    gsub("\\.[^\\.]*$", "", x = _)
  clusters <- cluster_IDs |>
    gsub("^.*\\.", "", x = _) |>
    as.numeric()

  stopifnot(length(tubes) == length(conditions))
  stopifnot(length(tubes) == length(clusters))

  cond_vec <- names(cluster_objs)
  stopifnot(length(cond_vec) == 2)
  stopifnot(length(unique(conditions)) == 2)
  stopifnot(all(cond_vec %in% unique(conditions)))

  tube_vec <- sort(unique(tubes))
  stopifnot(length(tube_vec) <= length(fcs[[slot_in]]))

  # Assign clusters for both conditions
  if(verbose) message("Assign cluster identities")
  time_assign <- system.time({
    # Over cond_vec
    cluster_ident <- future.apply::future_mapply(function(ff, cluster_obj1,
                                                          cluster_obj2,
                                                          conditions_tube,
                                                          clusters_tube,
                                                          cluster_params){
      # -------------------- ...................................
      flowPeaks::assign.flowPeaks(
        cluster_obj1,
        ff@exprs,
        tol = ifelse(is.null(cluster_params$tol_assign),
                     0, cluster_params$tol_assign),
        fc = ifelse(is.null(cluster_params$fc),
                    0, cluster_params$fc))
      flowPeaks::assign.flowPeaks(
        cluster_obj2,
        ff@exprs,
        tol = ifelse(is.null(cluster_params$tol_assign),
                     0, cluster_params$tol_assign),
        fc = ifelse(is.null(cluster_params$fc),
                    0, cluster_params$fc))
      # ................................... --------------------
    }, fcs[[slot_in]][tube_vec],
    cluster_objs[[cond_vec[[1]]]][tube_vec],
    cluster_objs[[cond_vec[[2]]]][tube_vec],
    conditions_tube = lapply(tube_vec, \(x) conditions[tubes == x]),
    clusters_tube = lapply(tube_vec, \(x) clusters[tubes == x]),
    MoreArgs = list(cluster_params = cluster_params),
    SIMPLIFY = FALSE)
  })
  if(verbose) message("Time stats assigning to clusters:\n",
                      time_assign[["elapsed"]])


  if(verbose) message("Create subset vectors")
  subset_table <- lapply(
    unique(tubes), function(tube){
      df <- mapply(function(condition, tube){
        tibble::tibble(
          subset = (
            fcs$cluster$flowpeaks[[condition]][[tube]]$peaks.cluster %in%
              clusters[tubes == tube & conditions == condition]) |
            (fcs$cluster$flowpeaks2[[condition]][[tube]] %in%
               clusters[tubes == tube & conditions == condition]),
          individual_no =
            fcs$cluster$cell2individual[[condition]][[tube]],
          tube = rep(tube, length(individual_no)))
      },
      condition = unique(conditions[tubes == tube]),
      MoreArgs = list(tube = tube),
      SIMPLIFY = FALSE) |>
        do.call(dplyr::bind_rows, args = _) |>
        dplyr::arrange(individual_no)
      split(df, df$individual_no)
    })

  if(verbose) message("Subset flowFrames")
  if(is.null(fcs$filt)) fcs$filt <- list()
  fcs$filt$tubes <- future.apply::future_mapply(
    function(fs, subset_tables){
      mapply(function(ff, subset_table){
        ff[subset_table$subset,]
      }, fs, subset_tables,
      SIMPLIFY = FALSE
      ) |> as("flowSet")
    }, fcs[[slot_in]][which(stained_tubes)[unique(tubes)]],
    fcs$cluster$subset_table,
    SIMPLIFY = FALSE)
}


#' Prototype for your own gating function
#'
#' @param fcs diagnFCS object with non-empty slot "clean"
#' @param gate_method Gating Function evaluated by [thresh()]
#' @param ... Parameters passed to [thresh()],
#' @param directory character(1), path to save output to, checked for existence,
#'   defaults to `file.path(fcs$dir, fcs$id$preprocess)`
#' @param id Folder name of output folder, folder generated if not existent,
#'   defaults to `gate_method`, saved to `fcs$id$gate` concatenated with the
#'   parameters passed to [thresh()]
#' @param return_ident Save subset vectors over cells for all gated channels and
#'   samples to `fcs$filt$ident`
#' @param quadgate_fun If specified passed to openCyto::gate_quad_sequential
#' @param save logical(1), Saved to `file.path(fcs$dir, fcs$id$preprocess, id)`
#'   Y/N
#' @param load logical(1), Load data from `file.path(fcs$dir, fcs$id$preprocess,
#'   id)` if it exists Y/N
#' @param verbose logical(1), Display progress messages Y/N
#' @param progressbar logical(1), Display a progress bar Y/N
#'
#' @details Gated subpopulations are saved in `fcs$filt$tubes` and
#'   `fcs$filt$pos`, filter objects in `fcs$filt$obj`
#'
#'   The folder specified in id can be identical to the one specified in
#'   [preprocess()], which might be a good idea to keep a clear folder
#'   structure. The wrapper [run_diagnFlow()] implements this.
#'
#' @return diagnFCS object
#' @export
gate_LNdata <- function(fcs, gate_method = NULL, ...,
                        directory = NULL, id = NULL,
                        return_ident = FALSE, quadgate_fun = NULL,
                        verbose = TRUE, progressbar = FALSE,
                        load = TRUE, save = TRUE) {

  # Gating modality
  if(is.null(gate_method)){
    gate_method <- "none"
  } else if (gate_method != "none") {
    if (length(gate_method) != 1 |
        !gate_method[[1]] %in% c(
          "quantile", "norm2", "mindens", "rangeGate",
          "tail", "mindens2", "flowclust1d",
          "tailstained"
        )) {
      stop(paste0(
        "'",
        paste0(gate_method, collapse = "', '"),
        "'", " is not a valid gating method."
      ))
    }
    if (verbose) message("- Using gating method \"", gate_method, "\"")
  }

  # Checking the output folder
  # Bare minimum of bad value handling
  # Directory
  if (!is.null(directory)) {
    stopifnot(length(directory) == 1)
    stopifnot(dir.exists(directory))
    directory <- path.expand(directory)
  } else {
    stopifnot(!is.null(fcs$dir), !is.null(fcs$id$preprocess))
    directory <- file.path(fcs$dir, fcs$id$preprocess)
  }

  # ID
  id_param_col <- params2string(rlang::dots_list(...))

  if (!is.null(id)) {
    if (is.numeric(id)) id <- as.character(id)
    stopifnot(is.character(id) && length(id) == 1)
    fcs$id$gate <- file.path(id, id_param_col)

    if(gate_method == "none") fcs$id$gate <- "none"
  } else {
    fcs$id$gate <- file.path(gate_method, id_param_col)

    if(gate_method == "none") fcs$id$gate <- "none"

    if(load | save) {
      fcs$id$gate <- create_id(id_string = fcs$id$gate,
                               directory = directory,
                               category = "gate",
                               verbose = verbose)
    }
  }

  # Create directory for downstream output
  output_dir <- file.path(directory, fcs$id$gate)

  if (save & !dir.exists(file.path(output_dir))) {
    dir.create(file.path(output_dir), recursive = TRUE)
  }

  # --------- Finally exiting if no gate_method was NULL intially ------
  if(gate_method == "none"){
    message("- Not gating data as gate_method is NULL")
    return(fcs)
  } else {
    # --------------- Load data if available ------------------
    if (load & file.exists(file.path(output_dir, "filt.RDS"))) {
      if (verbose) message("- Reading in previously saved gated data")
      fcs$filt <- readRDS(file.path(output_dir, "filt.RDS"))
    } else if (!load | !file.exists(file.path(output_dir, "filt.RDS"))) {
      # -------------- Generate and Apply Gates ------------------------
      if (!file.exists(file.path(output_dir, "filt.RDS"))) {
        message("- No previously saved gated data")
      } else if (!load) {
        message("- Not loading previously saved gated data")
      }

      # Calling handler for thresh() warnings
      thresh_warnings <- NULL
      warn_handler <- function(w) {
        thresh_warnings <<- c(thresh_warnings, list(w))
        invokeRestart("muffleWarning")
      }

      # ------------------------ Tube 1 -------------------------------
      if (verbose) message("- Gating for CD19 in tube 1")

      # Generate slots
      if (is.null(fcs$filt$obj$tubes)) {
        fcs$filt$obj$tubes <- list()
        fcs$filt$obj$tubes[[2]] <- list()
        fcs$filt$obj$tubes[[3]] <- list()
      }
      if(is.null(fcs$filt$ident) & return_ident) fcs$filt$ident <- list()
      if(is.null(fcs$filt$ident$tubes) & return_ident){
        fcs$filt$ident$tubes <- list()
        fcs$filt$ident$tubes[[1]] <- TRUE
      }

      # Generate filter object for CD19
      if (verbose) message("-- Creating Filter Object")
      fcs$filt$obj$tubes[[2]]$CD19 <- withCallingHandlers(
        {
          mapply(function(sample_names, rawdata, data, lookup_matrix) {
            thresh(
              marker = "CD19",
              lookup_matrix = lookup_matrix,
              tube_position = 2,
              ...,
              gate_method = gate_method,
              rawdata = rawdata,
              data = data
            ) %>%
              return()
          },
          flowCore::sampleNames(fcs$clean[[1]]),
          rawdata = fcs$clean[[1]],
          data = fcs$clean[[2]],
          MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
          SIMPLIFY = FALSE
          )
        },
        warning = warn_handler
      )

      # Apply filter object
      if (verbose) message("-- Applying Filter Object")
      fcs$filt$tubes <- lapply(rep("list", length(fcs$clean)), new)

      fcs$filt$tubes[[1]] <- fcs$clean[[1]]

      fcs$filt$tubes[[2]] <- flowCore::Subset(fcs$clean[[2]],
                                              fcs$filt$obj$tubes[[2]]$CD19)


      if(return_ident){
        fcs$filt$ident$tubes[[2]] <-
          flowCore::filter(fcs$clean[[2]],
                           fcs$filt$obj$tubes[[2]]$CD19)
        fcs$filt$ident$tubes[[2]] <- sapply(fcs$filt$ident$tubes[[2]],
                                            function(elem) elem@subSet)
      }

      if (is.null(fcs$filt$amount)) {
        fcs$filt$amount <- tibble::tibble(.rows = length(fcs$clean[[2]]))
      }
      if (is.null(fcs$filt$perc)) {
        fcs$filt$perc <- tibble::tibble(.rows = length(fcs$clean[[2]]))
      }

      fcs$filt$amount[, "cd19"] <- mapply(function(pos, al) nrow(pos),
                                          pos = fcs$filt$tubes[[2]],
                                          al = fcs$clean[[2]], USE.NAMES = FALSE
      )
      fcs$filt$perc[, "cd19"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                        pos = fcs$filt$tubes[[2]],
                                        al = fcs$clean[[2]], USE.NAMES = FALSE
      )


      # Generate filter objects for Lambda and Kappa
      if (verbose) message("- Gating for LC")

      # Call openCyto::gate_quad_sequential if quadgate_fun is specified
      if (verbose) message("-- Creating Filter Object")
      use_quadgating <- !is.null(quadgate_fun)
      if(use_quadgating){
        withCallingHandlers(
          {
            chan1 <- lookup_chan(antibody = "Lambda", tube_position = 2)
            chan2 <- lookup_chan(antibody = "Kappa", tube_position = 2)
            fcs$filt$obj$tubes[[2]]$LC <- mapply(function(sample_names, data) {
              openCyto::gate_quad_sequential(fr = data,
                                             channels = c(chan1, chan2),
                                             gFunc = quadgate_fun)
            },
            flowCore::sampleNames(fcs$clean[[1]]),
            data = fcs$filt$tubes[[2]],
            SIMPLIFY = FALSE
            )
            rm(chan1, chan2)
          },
          warning = warn_handler
        )
      }

      # Create filter object for Lambda
      fcs$filt$obj$tubes[[2]]$Lambda <- withCallingHandlers(
        {
          if(use_quadgating){
            lapply(fcs$filt$obj$tubes[[2]]$LC,
                   function(elem) elem[[1]])
          } else {
            mapply(function(sample_names, rawdata, data, lookup_matrix) {
              thresh(
                marker = "Lambda",
                lookup_matrix = lookup_matrix,
                tube_position = 2,
                ...,
                gate_method = gate_method,
                rawdata = rawdata,
                data = data
              )
            },
            flowCore::sampleNames(fcs$clean[[1]]),
            rawdata = fcs$clean[[1]],
            data = fcs$filt$tubes[[2]],
            MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
            SIMPLIFY = FALSE
            )}
        },
        warning = warn_handler
      )

      # Create filter object for Kappa
      fcs$filt$obj$tubes[[2]]$Kappa <-
        withCallingHandlers(
          {
            if(use_quadgating){
              lapply(fcs$filt$obj$tubes[[2]]$LC,
                     function(elem) elem[[3]])
            } else {
              mapply(function(sample_names, rawdata, data, lookup_matrix) {
                thresh(
                  marker = "Kappa",
                  lookup_matrix = lookup_matrix,
                  tube_position = 2,
                  ...,
                  gate_method = gate_method,
                  rawdata = rawdata,
                  data = data
                )
              },
              flowCore::sampleNames(fcs$clean[[1]]),
              rawdata = fcs$clean[[1]],
              data = fcs$filt$tubes[[2]],
              MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
              SIMPLIFY = FALSE
              )}
          },
          warning = warn_handler
        )



      # Apply filter object for lambda
      if (verbose) message("-- Applying Filter Object")
      fcs$filt$pos$lambda <-
        flowCore::Subset(
          fcs$filt$tubes[[2]],
          mapply(function(filt, filt2) filt & !filt2,
                 fcs$filt$obj$tubes[[2]]$Lambda,
                 fcs$filt$obj$tubes[[2]]$Kappa,
                 SIMPLIFY = FALSE))


      fcs$filt$amount[, "lambda"] <- mapply(function(pos, al) nrow(pos),
                                            pos = fcs$filt$pos$lambda,
                                            al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
      )
      fcs$filt$perc[, "lambda"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                          pos = fcs$filt$pos$lambda,
                                          al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
      )

      #### fcs$filter CD19+/Lambda-/Kappa+

      fcs$filt$pos$kappa <-
        flowCore::Subset(
          fcs$filt$tubes[[2]],
          mapply(function(filt, filt2) !filt & filt2,
                 fcs$filt$obj$tubes[[2]]$Lambda,
                 fcs$filt$obj$tubes[[2]]$Kappa,
                 SIMPLIFY = FALSE))

      fcs$filt$amount[, "kappa"] <- mapply(function(pos, al) nrow(pos),
                                           pos = fcs$filt$pos$kappa,
                                           al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
      )
      fcs$filt$perc[, "kappa"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                         pos = fcs$filt$pos$kappa,
                                         al = fcs$filt$tubes[[2]], USE.NAMES = FALSE
      )


      ### CD3 in tube 2
      if (verbose) message("- Gating for CD3 in tube 2")

      ## ----loop-build-threshold-CD3----------------------------------------------------------------------------

      if (verbose) message("-- Creating Filter Object")
      fcs$filt$obj$tubes[[3]]$CD19 <- withCallingHandlers(
        {
          mapply(function(sample_names, rawdata, data, lookup_matrix) {
            thresh(
              marker = "CD19",
              lookup_matrix = lookup_matrix,
              tube_position = 3,
              ...,
              gate_method = gate_method,
              rawdata = rawdata,
              data = data
            ) %>%
              return()
          },
          flowCore::sampleNames(fcs$clean[[1]]),
          rawdata = fcs$clean[[1]],
          data = fcs$clean[[3]],
          MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
          SIMPLIFY = FALSE
          )
        },
        warning = warn_handler
      )

      fcs$filt$obj$tubes[[3]]$CD3 <-
        withCallingHandlers(
          {
            mapply(function(sample_names, rawdata, data, lookup_matrix) {
              thresh(
                marker = "CD3",
                lookup_matrix = lookup_matrix,
                tube_position = 3,
                ...,
                gate_method = gate_method,
                rawdata = rawdata,
                data = data
              ) %>%
                return()
            },
            flowCore::sampleNames(fcs$clean[[1]]),
            rawdata = fcs$clean[[1]],
            data = fcs$clean[[3]],
            MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
            SIMPLIFY = FALSE
            )
          },
          warning = warn_handler
        )

      # -------------- Stained Tube 2 --------------------
      # Create filter object for CD3
      if (verbose) message("-- Applying Filter Object")

      if(return_ident){
        fcs$filt$ident$tubes[[3]] <-
          flowCore::filter(fcs$clean[[3]],
                           fcs$filt$obj$tubes[[3]]$CD3)
        fcs$filt$ident$tubes[[3]] <- sapply(fcs$filt$ident$tubes[[3]],
                                            function(elem) elem@subSet)
      }

      fcs$filt$tubes[[3]] <- flowCore::Subset(fcs$clean[[3]],
                                              fcs$filt$obj$tubes[[3]]$CD3)

      fcs$filt$amount[, "cd3"] <- mapply(function(pos, al) nrow(pos),
                                         pos = fcs$filt$tubes[[3]],
                                         al = fcs$clean[[3]], USE.NAMES = FALSE
      )
      fcs$filt$perc[, "cd3"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                       pos = fcs$filt$tubes[[3]],
                                       al = fcs$clean[[3]], USE.NAMES = FALSE
      )


      # Create filter objects for CD4 / CD8
      if (verbose) message("- Gating for CD4/CD8")
      if (verbose) message("-- Creating Filter Object")
      # Call openCyto::gate_quad_sequential if quadgate_fun is specified
      use_quadgating <- "quadgate_fun" %in% rlang::dots_list(...)
      if(use_quadgating){
        withCallingHandlers(
          {
            chan1 <- lookup_chan(antibody = "CD4", tube_position = 3)
            chan2 <- lookup_chan(antibody = "CD8", tube_position = 3)
            fcs$filt$obj$tubes[[3]]$CD4_CD8 <-
              mapply(function(sample_names, data) {
                openCyto::gate_quad_sequential(fr = data,
                                               channels = c(chan1, chan2),
                                               gFunc = quadgate_fun)
              },
              flowCore::sampleNames(fcs$clean[[1]]),
              data = fcs$filt$tubes[[3]],
              SIMPLIFY = FALSE
              )
            rm(chan1, chan2)
          },
          warning = warn_handler
        )
      }

      fcs$filt$obj$tubes[[3]]$CD4 <- withCallingHandlers(
        {
          if(use_quadgating){
            lapply(fcs$filt$obj$tubes[[3]]$CD4_CD8,
                   function(elem) elem[[1]])
          } else {
            mapply(function(sample_names, rawdata, data, lookup_matrix) {
              thresh(
                marker = "CD4",
                lookup_matrix = lookup_matrix,
                tube_position = 3,
                ...,
                gate_method = gate_method,
                rawdata = rawdata,
                data = data
              )
            },
            flowCore::sampleNames(fcs$clean[[1]]),
            rawdata = fcs$clean[[1]],
            data = fcs$filt$tubes[[3]],
            MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
            SIMPLIFY = FALSE
            )}
        },
        warning = warn_handler
      )



      # Create Filter Object CD8
      fcs$filt$obj$tubes[[3]]$CD8 <- withCallingHandlers(
        {
          if(use_quadgating){
            lapply(fcs$filt$obj$tubes[[3]]$CD4_CD8,
                   function(elem) elem[[3]])
          } else {
            mapply(function(sample_names, rawdata, data, lookup_matrix) {
              thresh(
                marker = "CD8",
                lookup_matrix = lookup_matrix,
                tube_position = 3,
                ...,
                gate_method = gate_method,
                rawdata = rawdata,
                data = data
              ) %>%
                return()
            },
            flowCore::sampleNames(fcs$clean[[1]]),
            rawdata = fcs$clean[[1]],
            data = fcs$filt$tubes[[3]],
            MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
            SIMPLIFY = FALSE
            )}
        },
        warning = warn_handler
      )



      # Appyl filter objects for CD4
      if (verbose) message("-- Applying Filter Object")
      fcs$filt$pos$cd4 <- flowCore::Subset(
        fcs$filt$tubes[[3]],
        mapply(function(filt, filt2) filt & !filt2,
               fcs$filt$obj$tubes[[3]]$CD4,
               fcs$filt$obj$tubes[[3]]$CD8,
               SIMPLIFY = FALSE))


      fcs$filt$amount[, "cd4"] <- mapply(function(pos, al) nrow(pos),
                                         pos = fcs$filt$pos$cd4,
                                         al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
      )
      fcs$filt$perc[, "cd4"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                       pos = fcs$filt$pos$cd4,
                                       al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
      )

      # Apply filter object for CD8
      fcs$filt$pos$cd8 <- flowCore::Subset(
        fcs$filt$tubes[[3]],
        mapply(function(filt, filt2) !filt & filt2,
               fcs$filt$obj$tubes[[3]]$CD4,
               fcs$filt$obj$tubes[[3]]$CD8,
               SIMPLIFY = FALSE))


      fcs$filt$amount[, "cd8"] <- mapply(function(pos, al) nrow(pos),
                                         pos = fcs$filt$pos$cd8,
                                         al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
      )
      fcs$filt$perc[, "cd8"] <- mapply(function(pos, al) nrow(pos) / nrow(al),
                                       pos = fcs$filt$pos$cd8,
                                       al = fcs$filt$tubes[[3]], USE.NAMES = FALSE
      )

      if (length(fcs$clean) == 8) {
        if (verbose) message("- Gating for CD19 in tube 3-6")
        fcs$filt$tubes[[4]] <- fcs$clean[[4]]

        for (j in (3:6 + 2)) {
          if (length(fcs$filt$obj$tubes) < j) fcs$filt$obj$tubes[[j]] <- list()
          if (verbose) message("-- Creating Filter Object")
          fcs$filt$obj$tubes[[j]]$CD19 <- withCallingHandlers(
            {
              mapply(function(sample_names, rawdata, data, lookup_matrix) {
                thresh(
                  marker = "CD19",
                  lookup_matrix = lookup_matrix,
                  tube_position = j,
                  ...,
                  gate_method = gate_method,
                  rawdata = rawdata,
                  data = data
                ) %>%
                  return()
              },
              flowCore::sampleNames(fcs$clean[[4]]),
              rawdata = fcs$clean[[4]],
              data = fcs$clean[[j]],
              MoreArgs = list(lookup_matrix = fcs$lookup_matrix),
              SIMPLIFY = FALSE
              )
            },
            warning = warn_handler
          )

          if (verbose) message("-- Applying Filter Object")

          if(return_ident){
            fcs$filt$ident$tubes[[j]] <-
              flowCore::filter(fcs$clean[[j]],
                               fcs$filt$obj$tubes[[j]]$CD19)
            fcs$filt$ident$tubes[[j]] <- sapply(fcs$filt$ident$tubes[[j]],
                                                function(elem) elem@subSet)
          }
          fcs$filt$tubes[[j]] <- flowCore::Subset(fcs$clean[[j]],
                                                  fcs$filt$obj$tubes[[j]]$CD19)
        }
      }

      if(return_ident){
        fcs$filt$ident$tubes[[1]] <- NULL
      }

      # Naming
      names(fcs$filt$tubes) <- 1:length(fcs$filt$tubes)

      for (i in 1:length(fcs$filt$tubes)) {
        flowCore::sampleNames(fcs$filt$tubes[[i]]) <-
          flowCore::sampleNames(fcs$clean[[i]])
      }

      # Summarise warnings
      if (!is.null(thresh_warnings)) {
        thesh_warning_messages <-
          sapply(thresh_warnings, function(wn) wn$message) %>%
          vctrs::vec_count()
        message(
          "! The calls to diagnFlow::thresh() produced ",
          length(thresh_warnings),
          " warnings !\n",
          apply(
            thesh_warning_messages, 1,
            function(ro) {
              paste0(ro[["count"]], " with message: ", "\"", ro[["key"]], "\"\n")
            }
          ), "\n",
          "Please refer to fcs$warnings$thresh for all original messages."
        )
        fcs$warnings$thresh <- c(fcs$warnings$thresh, thresh_warnings)
      }
      if (save) {
        if (verbose) message("Saving gated data")
        saveRDS(fcs$filt, file = file.path(output_dir, "filt.RDS"))
      }
    } else {
      stop(
        "An unexpected error occurred checking ",
        "whether the data can be loaded from file."
      )
    }

    # QC
    ## Check that there are no NULL tubes
    nulltubes_no <- sapply(fcs$filt$tubes, function(tube) {
      flowCore::fsApply(tube, nrow) %>%
        is.null() %>%
        sum()
    }) %>% sum()
    if (nulltubes_no != 0) {
      warning(ifelse(nulltubes_no == 1, "One tube is NULL",
                     paste(nulltubes_no, "tubes are NULL")
      ))
    }

    ## Check that there are no empty tubes
    emptytubes_no <- sapply(fcs$filt$tubes, function(tube) {
      (flowCore::fsApply(tube, nrow) == 0) %>% sum()
    }) %>% sum()
    if (emptytubes_no != 0) {
      warning(ifelse(emptytubes_no == 1, "One flowFrame has no cells left.",
                     paste(emptytubes_no, "flowFrames have no cells left.")
      ))
    }

    return(fcs)
  }
}
