# # Generation of data/binning_grid.Rdata
# binning_grid <- expand.grid(
#   QC_comp = TRUE,
#
#   use_binning = TRUE,
#   binning_dims = list(
#     1, 2, 3, 1:2#, 1:3, 2:3
#   ),
#   binning_bins = list(10, 100),
#
#   model_methods = c("glmnet", "e1071", "nnet"),
#   # Passed to glmnet::cv.glmnet()
#   glmnet_family = "binomial",
#   glmnet_alpha = 1,
#   glmnet_standardize = TRUE,
#   glmnet_type.measure = "class",
#   glmnet_nfolds = 10,
#   # Passed to e1071::svm()
#   e1071_scale = TRUE,
#   e1071_type = "C-classification",
#   e1071_kernel = "radial",
#   e1071_cost = 100,
#   e1071_gamma = 1,
#   # Passed to nnet::nnet()
#   nnet_size = 100,
#   nnet_softmax = TRUE,
#   nnet_maxit = 100
# )
#
# usethis::use_data(binning_grid,
#                   overwrite = TRUE)

library(flowCore)
library(magrittr)

fcs <- readRDS(
  "/g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines/full.RDS"
)

lookup_matrix <- sapply(fcs[["data"]], function(tube) {

  # Get descriptions and count unique combinations
  desc <- fsApply(tube, function(elem){
    pData(elem@parameters)$desc}) %>%
    vctrs::vec_count()

  # Handle heterogeneous channel descriptions
  if(nrow(desc) > 1) {
    if(TRUE) message("Channel descriptions not homogeneous, ",
                        "the descriptions of ",
                        length(tube) - desc[[2]][[1]],
                        " sample(s) will be adjusted")
  }

  desc[1,1] %>%
    as.character() %>%
    return()}) %>%
  as.data.frame()

# Make sure the channel names align over all tubes and samples
# TODO Too rough a prerequisite?
stopifnot(all(1 ==
                sapply(fcs[["data"]], function(tube) {
                  nrow(
                    fsApply(tube, function(elem){
                      pData(elem@parameters)$name
                    }) %>%
                      vctrs::vec_count()
                  )
                })))
rownames(lookup_matrix) <- pData(fcs[["data"]][[1]][[1]]@parameters)$name


usethis::use_data(lookup_matrix, internal = TRUE, overwrite = TRUE)
