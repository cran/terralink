test_that("terralink_vector returns corridors and networks", {
  skip_if_not_installed("sf")

  p1 <- sf::st_polygon(list(rbind(c(0, 0), c(0, 10), c(10, 10), c(10, 0), c(0, 0))))
  p2 <- sf::st_polygon(list(rbind(c(30, 0), c(30, 10), c(40, 10), c(40, 0), c(30, 0))))
  patches <- sf::st_sf(id = 1:2, geometry = sf::st_sfc(p1, p2), crs = 32618)

  result <- terralink_vector(
    patches = patches,
    budget = 10,
    min_patch_size = 0.001,
    min_corridor_width = 5,
    max_search_distance = 100,
    units = "metric"
  )

  expect_true(inherits(result, "terralink_result"))
  expect_true(inherits(result$corridors, "sf") || is.null(result$corridors) || is.data.frame(result$corridors))
  expect_true(inherits(result$networks, "sf") || is.null(result$networks))
  expect_true(is.list(result$summary))
})

test_that("synthetic vector fixture completes across TerraLink 1.8 strategies", {
  skip_if_not_installed("sf")

  vec <- terralink_sample_data("synthetic_vector")
  obs <- terralink_sample_data("synthetic_obstacle")
  expect_true(length(vec) == 1)
  expect_true(file.exists(vec))

  runs <- list(
    most_connected_networks = terralink_vector(
      patches = vec,
      obstacle_layers = obs,
      budget = 18,
      min_patch_size = 0.01,
      min_corridor_width = 60,
      max_search_distance = 900,
      units = "metric",
      strategy = "most_connected_networks"
    ),
    largest_single_network = terralink_vector(
      patches = vec,
      obstacle_layers = obs,
      budget = 18,
      min_patch_size = 0.01,
      min_corridor_width = 60,
      max_search_distance = 900,
      units = "metric",
      strategy = "largest_single_network"
    ),
    landscape_fluidity = terralink_vector(
      patches = vec,
      obstacle_layers = obs,
      budget = 18,
      min_patch_size = 0.01,
      min_corridor_width = 60,
      max_search_distance = 900,
      units = "metric",
      strategy = "landscape_fluidity"
    )
  )

  for (name in names(runs)) {
    result <- runs[[name]]
    expect_equal(result$summary$strategy, name)
    expect_true(inherits(result$corridors, "sf"))
    expect_gt(result$summary$corridors_used, 0)
    expect_lte(result$summary$corridors_used, 10)
    expect_gt(result$summary$budget_used, 0)
    expect_lte(result$summary$budget_used, 18)

    corridor_df <- as.data.frame(result$corridors)
    expect_true(all(c("patch1", "patch2") %in% names(corridor_df)))
    expect_false(anyNA(corridor_df$patch1))
    expect_false(anyNA(corridor_df$patch2))
    expect_true(all(corridor_df$patch1 != corridor_df$patch2))

    expect_true(is.finite(result$metrics$total_connected_habitat_area_post))
    expect_true(is.finite(result$metrics$largest_network_area_post))
    expect_true(is.finite(result$metrics$mean_effective_resistance_pre))
    expect_true(is.finite(result$metrics$mean_effective_resistance_post))
    expect_true(is.finite(result$metrics$landscape_fluidity_pre))
    expect_true(is.finite(result$metrics$landscape_fluidity_post))
    expect_gt(result$metrics$total_connected_habitat_area_post, 0)
    expect_gt(result$metrics$largest_network_area_post, 0)
    expect_lte(result$metrics$mean_effective_resistance_post, result$metrics$mean_effective_resistance_pre)
    expect_gte(result$metrics$landscape_fluidity_post, result$metrics$landscape_fluidity_pre)
    expect_false(anyNA(row.names(result$corridors)))
  }
})
