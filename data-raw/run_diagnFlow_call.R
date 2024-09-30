preprocessing <- c(
  # "outlier",
  # "sat",
  # "transf",
  # "debris"
)

# TODO Establish in WEb App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
all_markers <- fcs$lookup_matrix %>% unlist() %>% as.character() %>% unique()
# all_markers <- all_markers[!grepl(" (Log|Lin)$", all_markers)]

scatter_channels <- c("FSC.A", "SSC.A")
# scatter_channels <- c("FS Lin", "SS Log")

fcs <- run_diagnFlow(fcs = fcs,
                     directory = file.path(tempdir()),
                     preprocess_method = c("comp",
                                           preprocessing
                     ),
                     preprocess_params = list(

                       outlier_lower_quantile_fluor = 1e-3,
                       outlier_upper_quantile_fluor = 1 - 1e-3,
                       # TODO Establish in Web App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                       outlier_scatter_channels = scatter_channels,

                       sat_cutoff = 262144 - 1e-5 * 262144,
                       # TODO Establish in Web App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                       sat_channels = scatter_channels,

                       transf_fun_scatter = "arcsinhTransform",
                       transf_discard_ssc_under = 4e3, # = sinh(9)
                       transf_discard_fsc_under = 4e3, # = sinh(9)
                       transf_fun_fluor = "flowWorkspace::flowjo_biexp",
                       # TODO Establish in Web App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                       transf_scatter_channels = scatter_channels,
                       # TODO Establish in Web App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                       normalise_markers = all_markers,

                       debris_modality = "flowStats::lymphGate",
                       # TODO Establish in Web App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                       debris_scatter_channels = scatter_channels,
                       debris_scale = ifelse(
                         "transf" %in% preprocessing, 10, 5),
                       debris_preselection =
                         # TODO Establish in Web App !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                         list("FSC.A" = c(
                           ifelse(
                             "transf" %in% preprocessing,
                             asinh(5e4), 5e4), Inf
                         ))
                     ),
                     # NULL, "flowclust1d", "rangegate"
                     custom_gate_wrapper = "gate_LNdata",
                     gate_method = "flowclust1d",
                     gate_params = NULL,
                     # metrics, binning
                     generate_mat_methods = "metrics",
                     generate_mat_params = list(
                       metrics_methods = "ks"
                     ),
                     # glmnet, caret
                     classify_method = "glmnet",
                     classify_params = list(
                       # caret_method = ""
                       relax = FALSE,
                       folds = 10,
                       cv_repeats = 10
                     ),
                     transform_mat_params = NULL,
                     id_prefix = NULL, id = NULL, id_suffix = NULL,
                     verbose = TRUE, progressbar = FALSE,
                     load = FALSE, save = FALSE, only_return_id = FALSE)
