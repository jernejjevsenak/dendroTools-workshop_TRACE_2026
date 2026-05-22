# rTG workshop exercises
# Basic examples for XPSgrowth(): xylem/phloem and dendrometer data

library(dplyr)
library(ggplot2)
library(rTG)

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

rmse <- function(observed, predicted) {
  sqrt(mean((observed - predicted)^2, na.rm = TRUE))
}

r2_score <- function(observed, predicted) {
  keep <- !is.na(observed) & !is.na(predicted)
  observed <- observed[keep]
  predicted <- predicted[keep]
  1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
}

get_fitted <- function(simulation) {
  if (!is.null(simulation$fitted)) simulation$fitted else simulation[[1]]
}

clean_added_zeros <- function(x) {
  if ("note" %in% names(x)) {
    x$width <- ifelse(x$note == "added zero", NA, x$width)
  }
  x
}

relabel_methods <- function(x) {
  x %>%
    mutate(
      method = recode(
        method,
        "brnn" = "BRNN",
        "gam" = "GAM",
        "gompertz" = "Gompertz",
        "double_gompertz" = "Double Gompertz",
        .default = method
      )
    )
}

ID_vars_tree <- c("Species", "Tissue", "Site", "Year", "Tree")

# -------------------------------------------------------------------------
# Exercise 1. Fit seasonal xylem/phloem growth curves
# -------------------------------------------------------------------------

data(data_trees)
data(parameters)

# Make sure joining columns have the same type
data_trees <- data_trees %>%
  mutate(across(all_of(ID_vars_tree), as.character))

parameters <- parameters %>%
  mutate(across(all_of(ID_vars_tree), as.character))

example_ids <- data_trees %>%
  distinct(across(all_of(ID_vars_tree))) %>%
  group_by(Species, Tissue) %>%
  slice(1) %>%
  ungroup()

data_trees_ex1 <- data_trees %>%
  semi_join(example_ids, by = ID_vars_tree)

parameters_ex1 <- parameters %>%
  semi_join(example_ids, by = ID_vars_tree)

simulation_1 <- XPSgrowth(
  data_trees = data_trees_ex1,
  parameters = parameters_ex1,
  ID_vars = ID_vars_tree,
  fitting_method = c("brnn", "gam", "gompertz"),
  search_initial_gom = TRUE,
  fitted_save = FALSE,
  add_zeros = TRUE,
  add_zeros_before = 75,
  post_process = TRUE
)

plot(simulation_1) + theme_bw() + theme(legend.position = "bottom")
summary(simulation_1)

fit_1 <- get_fitted(simulation_1) %>%
  clean_added_zeros() %>%
  relabel_methods() %>%
  mutate(Species = factor(Species, levels = c("FASY", "QUPU", "PCAB")))

p1 <- ggplot(fit_1, aes(x = doy, y = width_pred, group = key)) +
  geom_line() +
  geom_point(aes(y = width), alpha = 0.35) +
  facet_grid(Species + Tissue ~ method, scales = "free_y") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    panel.background = element_rect(
      fill = "gray97", colour = "gray80", linewidth = 0.5
    )
  ) +
  ylab("Width [µm] / cell number") +
  xlab("Day of year")

p1

ggsave(
  file.path("figures", "exercise_1_xylem_phloem_fit.png"),
  plot = p1,
  width = 10,
  height = 8
)

metrics_1 <- fit_1 %>%
  filter(!is.na(width)) %>%
  group_by(Tissue, Species, method) %>%
  summarise(
    RMSE = rmse(width, width_pred),
    rRMSE = RMSE / mean(width, na.rm = TRUE) * 100,
    R2 = r2_score(width, width_pred),
    .groups = "drop"
  ) %>%
  arrange(Tissue, Species, RMSE)

metrics_1

# Inspect Gompertz model parameters
simulation_1$gompertz_model_parameters

# Tasks:
# 1. Which method has the lowest RMSE for each species and tissue?
# 2. Does the ranking change when you compare RMSE, rRMSE, and R2?
# 3. Remove the example_ids filtering and run the same analysis on all curves.


# -------------------------------------------------------------------------
# Exercise 2. Effect of added zeros and post-processing
# -------------------------------------------------------------------------

one_tree <- data_trees %>%
  filter(Species == "QUPU", Tissue == "XYLEM", Tree == "2")

one_tree_parameters <- parameters %>%
  semi_join(
    one_tree %>% distinct(across(all_of(ID_vars_tree))),
    by = ID_vars_tree
  )

run_zero_post_example <- function(add_zeros, post_process, label) {
  sim <- XPSgrowth(
    data_trees = one_tree,
    parameters = one_tree_parameters,
    ID_vars = ID_vars_tree,
    fitting_method = c("brnn", "gam"),
    fitted_save = FALSE,
    unified_parameters = FALSE,
    add_zeros = add_zeros,
    add_zeros_before = 75,
    post_process = post_process
  )
  
  get_fitted(sim) %>%
    mutate(label = label)
}

fit_2 <- bind_rows(
  run_zero_post_example(FALSE, FALSE, "No correction"),
  run_zero_post_example(TRUE,  FALSE, "Added zeros"),
  run_zero_post_example(TRUE,  TRUE,  "Added zeros + post-processing")
) %>%
  clean_added_zeros() %>%
  relabel_methods() %>%
  mutate(
    label = factor(
      label,
      levels = c(
        "No correction",
        "Added zeros",
        "Added zeros + post-processing"
      )
    )
  )

p2 <- ggplot(fit_2, aes(x = doy, y = width_pred)) +
  geom_line() +
  geom_point(aes(y = width), alpha = 0.35) +
  facet_grid(label ~ method) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(
      fill = "gray97", colour = "gray80", linewidth = 0.5
    )
  ) +
  ylab("Xylem width [µm]") +
  xlab("Day of year")

p2

ggsave(
  file.path("figures", "exercise_2_added_zeros_postprocess.png"),
  plot = p2,
  width = 10,
  height = 8
)

# Tasks:
# 1. What happens at the beginning of the fitted curves when zeros are added?
# 2. What does post-processing change?
# 3. Try add_zeros_before = 50, 75, and 100.


# -------------------------------------------------------------------------
# Exercise 3. Double Gompertz on one curve
# -------------------------------------------------------------------------

sim_double_gompertz <- XPSgrowth(
  data_trees = one_tree,
  parameters = one_tree_parameters,
  ID_vars = ID_vars_tree,
  fitting_method = "double_gompertz",
  search_initial_double_gom = TRUE,
  fitted_save = FALSE,
  add_zeros = TRUE,
  add_zeros_before = 75,
  post_process = TRUE)

fit_double_gompertz <- get_fitted(sim_double_gompertz) %>%
  clean_added_zeros() %>%
  relabel_methods()

p3 <- ggplot(fit_double_gompertz, aes(x = doy)) +
  geom_line(aes(y = width_pred)) +
  geom_point(aes(y = width), alpha = 0.35) +
  facet_wrap(~ method) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(
      fill = "gray97", colour = "gray80", linewidth = 0.5
    )
  ) +
  ylab("Xylem width [µm]") +
  xlab("Day of year")

p3

ggsave(
  file.path("figures", "exercise_3_double_gompertz_optional.png"),
  plot = p3,
  width = 7,
  height = 5
)

# Inspect model parameters
sim_double_gompertz$double_gompertz_model_parameters


# Tasks:
# 1. Compare Double Gompertz with the Gompertz curve from Exercise 1.
# 2. Does the extra flexibility improve the fit for this curve?
# 3. Try another tree and check whether the model still fits reliably.


# -------------------------------------------------------------------------
# Exercise 4. Dendrometer data and post-processing
# -------------------------------------------------------------------------

data(data_dendrometers)

sim_dendro_post <- XPSgrowth(
  data_trees = data_dendrometers,
  unified_parameters = TRUE,
  ID_vars = c("site", "species", "year", "tree"),
  fitting_method = c("brnn", "gam", "gompertz"),
  brnn_neurons = 2,
  gam_k = 9,
  gam_sp = 0.5,
  search_initial_gom = TRUE,
  add_zeros = FALSE,
  post_process = TRUE
)

sim_dendro_no_post <- XPSgrowth(
  data_trees = data_dendrometers,
  unified_parameters = TRUE,
  ID_vars = c("site", "species", "year", "tree"),
  fitting_method = c("brnn", "gam", "gompertz"),
  brnn_neurons = 2,
  gam_k = 9,
  gam_sp = 0.5,
  search_initial_gom = TRUE,
  add_zeros = FALSE,
  post_process = FALSE
)

fit_4 <- bind_rows(
  get_fitted(sim_dendro_post) %>%
    mutate(label = "With post-processing"),
  get_fitted(sim_dendro_no_post) %>%
    mutate(label = "Without post-processing")
) %>%
  relabel_methods() %>%
  mutate(
    label = factor(
      label,
      levels = c("Without post-processing", "With post-processing")
    )
  )

p4 <- ggplot(fit_4, aes(x = doy)) +
  geom_point(aes(y = width), alpha = 0.35) +
  geom_line(aes(y = width_pred)) +
  facet_grid(species + label ~ method, scales = "free_y") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    panel.background = element_rect(
      fill = "gray97", colour = "gray80", linewidth = 0.5
    )
  ) +
  ylab("Dendrometer-derived width") +
  xlab("Day of year")

p4

ggsave(
  file.path("figures", "exercise_4_dendrometer_postprocess.png"),
  plot = p4,
  width = 10,
  height = 8
)

# Tasks:
# 1. Which methods produce unrealistic fitted values without post-processing?
# 2. Does post-processing affect all methods equally?
# 3. Try changing brnn_neurons, gam_k, and gam_sp.