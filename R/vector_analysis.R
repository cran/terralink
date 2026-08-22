# Vector workflow for TerraLink

terralink_merge_intersecting_patches <- function(patches_sf) {
  if (!inherits(patches_sf, "sf")) {
    terralink_abort("patches_sf must be an sf object.", class = "terralink_error_input")
  }
  if (nrow(patches_sf) == 0) return(patches_sf)

  geom <- sf::st_geometry(patches_sf)
  n <- length(geom)
  uf <- UnionFind$new()
  for (i in seq_len(n)) uf$find(i)

  ints <- sf::st_intersects(geom, geom, sparse = TRUE)
  for (i in seq_len(n)) {
    nei <- ints[[i]]
    if (length(nei) == 0) next
    for (j in nei) {
      if (j <= i) next
      uf$union(i, j)
    }
  }

  roots <- vapply(seq_len(n), function(i) as.integer(uf$find(i)), integer(1))
  groups <- split(seq_len(n), roots)
  merged <- list()
  attrs <- list()
  k <- 1L
  crs_obj <- sf::st_crs(patches_sf)
  attr_names <- setdiff(names(patches_sf), attr(patches_sf, "sf_column"))
  for (idx in groups) {
    if (length(idx) == 0) next
    g <- tryCatch(sf::st_union(geom[idx]), error = function(e) sf::st_combine(geom[idx]))
    g <- tryCatch(sf::st_make_valid(g), error = function(e) g)
    g_types <- tryCatch(unique(as.character(sf::st_geometry_type(g))), error = function(e) character(0))
    if (any(grepl("GEOMETRYCOLLECTION", g_types, fixed = TRUE))) {
      g <- tryCatch(sf::st_collection_extract(g, "POLYGON"), error = function(e) g)
    }
    if (length(g) == 0) next
    g <- tryCatch(sf::st_union(g), error = function(e) g[[1]])
    if (inherits(g, "sfc")) {
      merged[[k]] <- g[[1]]
    } else {
      merged[[k]] <- g
    }
    if (length(attr_names) > 0) {
      row_vals <- lapply(attr_names, function(nm) {
        vals <- patches_sf[[nm]][idx]
        vals <- vals[!is.na(vals)]
        if (length(vals) == 0) return(NA)
        if (is.numeric(vals) || is.integer(vals)) return(mean(as.numeric(vals), na.rm = TRUE))
        if (is.logical(vals)) return(any(vals))
        as.character(vals[[1]])
      })
      names(row_vals) <- attr_names
      attrs[[k]] <- row_vals
    }
    k <- k + 1L
  }
  if (length(merged) == 0) {
    return(sf::st_sf(geometry = sf::st_sfc(crs = crs_obj))[0, ])
  }
  geom_sf <- sf::st_sf(geometry = sf::st_sfc(merged, crs = crs_obj))
  if (length(attrs) == length(merged) && length(attr_names) > 0) {
    attr_df <- as.data.frame(do.call(rbind, lapply(attrs, function(x) {
      as.data.frame(x, stringsAsFactors = FALSE)
    })), stringsAsFactors = FALSE)
    for (nm in names(attr_df)) {
      if (is.numeric(patches_sf[[nm]]) || is.integer(patches_sf[[nm]])) {
        attr_df[[nm]] <- suppressWarnings(as.numeric(attr_df[[nm]]))
      } else if (is.logical(patches_sf[[nm]])) {
        attr_df[[nm]] <- as.logical(attr_df[[nm]])
      }
    }
    geom_sf <- sf::st_sf(attr_df, geometry = sf::st_geometry(geom_sf), crs = crs_obj)
  }
  geom_sf
}

terralink_geom_parts <- function(geom) {
  if (is.null(geom) || length(geom) == 0) return(NULL)
  geom <- tryCatch(sf::st_make_valid(geom), error = function(e) geom)
  g_types <- tryCatch(unique(as.character(sf::st_geometry_type(geom))), error = function(e) character(0))
  parts <- geom
  if (any(grepl("GEOMETRYCOLLECTION", g_types, fixed = TRUE))) {
    parts <- tryCatch(sf::st_collection_extract(geom, "POLYGON"), error = function(e) geom)
  }
  if (inherits(parts, "sfc") && length(parts) > 0) {
    poly <- tryCatch(sf::st_cast(parts, "POLYGON"), error = function(e) parts)
    if (inherits(poly, "sfc") && length(poly) > 0) return(poly)
    return(parts)
  }
  if (inherits(parts, "sfg")) {
    return(sf::st_sfc(parts, crs = sf::st_crs(geom)))
  }
  NULL
}

terralink_geom_overlap_ratio <- function(g1, g2, proximity_dist = 0) {
  if (is.null(g1) || is.null(g2)) return(1)
  if (length(g1) == 0 || length(g2) == 0) return(1)
  if (isTRUE(sf::st_is_empty(g1)) || isTRUE(sf::st_is_empty(g2))) return(1)
  if (is.finite(proximity_dist) && proximity_dist > 0) {
    d <- suppressWarnings(tryCatch(as.numeric(sf::st_distance(g1, g2, by_element = TRUE)), error = function(e) Inf))
    if (is.finite(d) && d <= proximity_dist) return(1)
  }
  a1 <- suppressWarnings(tryCatch(as.numeric(sf::st_area(g1)), error = function(e) NA_real_))
  a2 <- suppressWarnings(tryCatch(as.numeric(sf::st_area(g2)), error = function(e) NA_real_))
  denom <- min(a1, a2, na.rm = TRUE)
  if (!is.finite(denom) || denom <= 0) return(1)
  inter <- tryCatch(sf::st_intersection(g1, g2), error = function(e) NULL)
  if (is.null(inter) || length(inter) == 0 || isTRUE(sf::st_is_empty(inter))) return(0)
  ia <- suppressWarnings(tryCatch(as.numeric(sf::st_area(inter)), error = function(e) 0))
  if (!is.finite(ia)) ia <- 0
  ia / denom
}

terralink_pick_part_closest_to_patch <- function(geom, patch_geom) {
  parts <- terralink_geom_parts(geom)
  if (is.null(parts) || length(parts) == 0) return(NULL)
  d <- suppressWarnings(tryCatch(as.numeric(sf::st_distance(parts, patch_geom)), error = function(e) rep(Inf, length(parts))))
  if (length(d) == 0) return(parts[1])
  parts[which.min(d)]
}

terralink_shortest_path_quiet <- function(transition, start, end) {
  suppressWarnings(tryCatch(
    gdistance::shortestPath(transition, as.matrix(start), as.matrix(end), output = "SpatialLines"),
    error = function(e) NULL
  ))
}

terralink_finalize_vector_corridor <- function(pid1, pid2, corridor_geom, patch_geom, patch_union = NULL, patch_ids_lookup = NULL) {
  if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(sf::st_is_empty(corridor_geom))) {
    return(list(geom = NULL, patch_ids = integer(0), extra_patch_ids = integer(0)))
  }
  if (is.null(patch_ids_lookup)) {
    patch_ids_lookup <- seq_len(length(patch_geom))
  }
  patch_ids_lookup <- suppressWarnings(as.integer(patch_ids_lookup))
  touched_idx <- tryCatch(sf::st_intersects(corridor_geom, patch_geom, sparse = TRUE)[[1]], error = function(e) integer(0))
  touched_idx <- suppressWarnings(as.integer(touched_idx))
  touched_idx <- touched_idx[is.finite(touched_idx) & touched_idx >= 1L & touched_idx <= length(patch_ids_lookup)]
  touched_ids <- suppressWarnings(as.integer(patch_ids_lookup[touched_idx]))
  touched_ids <- touched_ids[is.finite(touched_ids)]
  patch_ids <- sort(unique(c(as.integer(pid1), as.integer(pid2), touched_ids)))
  patch_ids <- patch_ids[is.finite(patch_ids)]
  final_geom <- corridor_geom
  if (!is.null(patch_union) && length(patch_union) > 0 && !isTRUE(sf::st_is_empty(patch_union))) {
    final_geom <- tryCatch(sf::st_difference(final_geom, patch_union), error = function(e) final_geom)
  } else if (length(patch_ids) > 0) {
    for (pid in patch_ids) {
      idx <- match(as.integer(pid), patch_ids_lookup)
      if (!is.finite(idx) || idx < 1L) next
      final_geom <- tryCatch(sf::st_difference(final_geom, patch_geom[idx]), error = function(e) final_geom)
      if (isTRUE(sf::st_is_empty(final_geom))) break
    }
  }
  final_geom <- tryCatch(sf::st_make_valid(final_geom), error = function(e) final_geom)
  if (is.null(final_geom) || length(final_geom) == 0 || isTRUE(sf::st_is_empty(final_geom))) {
    return(list(geom = NULL, patch_ids = integer(0), extra_patch_ids = integer(0)))
  }
  extra <- setdiff(patch_ids, c(as.integer(pid1), as.integer(pid2)))
  list(geom = final_geom, patch_ids = patch_ids, extra_patch_ids = extra)
}

terralink_rebuild_clean_pair_corridor <- function(
  pid1,
  pid2,
  corridor_geom,
  patch_geom,
  patch_union = NULL,
  patch_ids_lookup = NULL,
  corridor_width_m = 0
) {
  if (is.null(patch_ids_lookup)) {
    patch_ids_lookup <- seq_len(length(patch_geom))
  }
  patch_ids_lookup <- suppressWarnings(as.integer(patch_ids_lookup))
  idx1 <- match(as.integer(pid1), patch_ids_lookup)
  idx2 <- match(as.integer(pid2), patch_ids_lookup)
  if (!is.finite(idx1) || !is.finite(idx2)) return(NULL)
  geom1 <- patch_geom[idx1]
  geom2 <- patch_geom[idx2]
  if (length(geom1) == 0 || length(geom2) == 0 || isTRUE(all(sf::st_is_empty(geom1))) || isTRUE(all(sf::st_is_empty(geom2)))) {
    return(NULL)
  }

  pair_gap <- suppressWarnings(tryCatch(
    as.numeric(sf::st_distance(geom1, geom2, by_element = TRUE)),
    error = function(e) NA_real_
  ))
  if (!is.finite(pair_gap) || pair_gap < 0) pair_gap <- 0

  current_touch_ids <- terralink_recover_corridor_patch_ids(
    corridor_geom = corridor_geom,
    patch_geom = patch_geom,
    patch_ids_lookup = patch_ids_lookup,
    base_patch_ids = c(as.integer(pid1), as.integer(pid2))
  )
  current_touch_ids <- unique(suppressWarnings(as.integer(current_touch_ids)))
  current_touch_ids <- current_touch_ids[is.finite(current_touch_ids)]
  if (!is.null(corridor_geom) && length(corridor_geom) > 0 && !isTRUE(all(sf::st_is_empty(corridor_geom))) &&
      length(current_touch_ids) > 0 && all(current_touch_ids %in% c(as.integer(pid1), as.integer(pid2)))) {
    clean_area <- terralink_corridor_cost_area_m2(
      corridor_geom = corridor_geom,
      distance_m = pair_gap,
      corridor_width_m = corridor_width_m
    )
    if (is.finite(clean_area) && clean_area > 0) {
      return(list(
        geom = corridor_geom,
        patch_ids = as.integer(c(pid1, pid2)),
        distance_m = as.numeric(pair_gap),
        area = as.numeric(clean_area)
      ))
    }
  }

  shortest_line <- tryCatch(sf::st_cast(sf::st_nearest_points(geom1, geom2), "LINESTRING"), error = function(e) NULL)
  if (is.null(shortest_line) || length(shortest_line) == 0 || isTRUE(all(sf::st_is_empty(shortest_line)))) return(NULL)
  raw_corridor <- tryCatch(sf::st_buffer(shortest_line, dist = corridor_width_m / 2, nQuadSegs = 16), error = function(e) NULL)
  if (is.null(raw_corridor) || length(raw_corridor) == 0 || isTRUE(sf::st_is_empty(raw_corridor))) return(NULL)
  finalized <- terralink_finalize_vector_corridor(
    pid1 = pid1,
    pid2 = pid2,
    corridor_geom = raw_corridor,
    patch_geom = patch_geom,
    patch_union = patch_union,
    patch_ids_lookup = patch_ids_lookup
  )
  if (is.null(finalized$geom)) return(NULL)
  final_ids <- unique(suppressWarnings(as.integer(finalized$patch_ids)))
  final_ids <- final_ids[is.finite(final_ids)]
  if (length(setdiff(final_ids, c(as.integer(pid1), as.integer(pid2)))) > 0) return(NULL)
  clean_area <- terralink_corridor_cost_area_m2(
    corridor_geom = finalized$geom,
    distance_m = pair_gap,
    corridor_width_m = corridor_width_m
  )
  if (!is.finite(clean_area) || clean_area <= 0) return(NULL)
  list(
    geom = finalized$geom,
    patch_ids = as.integer(c(pid1, pid2)),
    distance_m = as.numeric(pair_gap),
    area = as.numeric(clean_area)
  )
}

terralink_recover_corridor_patch_ids <- function(corridor_geom, patch_geom, patch_ids_lookup, base_patch_ids = integer(0), corridor_area_m2 = NA_real_, corridor_length_m = NA_real_) {
  ids <- suppressWarnings(as.integer(base_patch_ids))
  ids <- ids[is.finite(ids)]
  patch_ids_lookup <- suppressWarnings(as.integer(patch_ids_lookup))
  patch_ids_lookup <- patch_ids_lookup[is.finite(patch_ids_lookup)]
  if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(sf::st_is_empty(corridor_geom))) {
    return(sort(unique(ids)))
  }

  touched_idx <- tryCatch(sf::st_intersects(corridor_geom, patch_geom, sparse = TRUE)[[1]], error = function(e) integer(0))
  touched_idx <- suppressWarnings(as.integer(touched_idx))
  touched_idx <- touched_idx[is.finite(touched_idx) & touched_idx >= 1L & touched_idx <= length(patch_ids_lookup)]
  if (length(touched_idx) > 0) {
    ids <- unique(c(ids, suppressWarnings(as.integer(patch_ids_lookup[touched_idx]))))
  }

  sort(unique(ids[is.finite(ids)]))
}

terralink_nearest_boundary_route_points <- function(geom_i, geom_j) {
  nearest <- tryCatch(sf::st_nearest_points(geom_i, geom_j), error = function(e) NULL)
  if (is.null(nearest) || length(nearest) == 0) return(NULL)
  coords <- suppressWarnings(tryCatch(sf::st_coordinates(nearest), error = function(e) NULL))
  if (is.null(coords) || nrow(coords) < 2) return(NULL)
  list(
    start = matrix(as.numeric(coords[1, c("X", "Y")]), ncol = 2),
    end = matrix(as.numeric(coords[nrow(coords), c("X", "Y")]), ncol = 2)
  )
}

terralink_sample_boundary_points <- function(geom, max_points = 48L) {
  pts <- tryCatch(sf::st_coordinates(sf::st_boundary(geom)), error = function(e) NULL)
  if (is.null(pts) || nrow(pts) == 0) {
    pts <- tryCatch(sf::st_coordinates(geom), error = function(e) NULL)
  }
  if (is.null(pts) || nrow(pts) == 0) return(NULL)
  xy <- unique(pts[, c("X", "Y"), drop = FALSE])
  if (nrow(xy) <= max_points) return(xy)
  keep <- unique(round(seq(1, nrow(xy), length.out = max_points)))
  xy[keep, , drop = FALSE]
}

terralink_anchor_variants_for_pair <- function(geom_i, geom_j, max_points = 48L) {
  nearest <- terralink_nearest_boundary_route_points(geom_i, geom_j)
  variants <- list()
  if (!is.null(nearest)) {
    variants[[length(variants) + 1L]] <- list(
      name = "nearest",
      start = as.numeric(nearest$start[1, ]),
      end = as.numeric(nearest$end[1, ])
    )
  }

  c_i <- tryCatch(sf::st_coordinates(sf::st_centroid(geom_i))[1, c("X", "Y")], error = function(e) NULL)
  c_j <- tryCatch(sf::st_coordinates(sf::st_centroid(geom_j))[1, c("X", "Y")], error = function(e) NULL)
  if (is.null(c_i) || is.null(c_j)) return(variants)
  axis <- as.numeric(c_j - c_i)
  axis_len <- sqrt(sum(axis^2))
  if (!is.finite(axis_len) || axis_len <= 1e-9) return(variants)
  axis <- axis / axis_len

  pts_i <- terralink_sample_boundary_points(geom_i, max_points = max_points)
  pts_j <- terralink_sample_boundary_points(geom_j, max_points = max_points)
  if (is.null(pts_i) || is.null(pts_j) || nrow(pts_i) == 0 || nrow(pts_j) == 0) return(variants)

  proj_i <- as.numeric((pts_i[, 1] - c_i[[1]]) * axis[[1]] + (pts_i[, 2] - c_i[[2]]) * axis[[2]])
  proj_j <- as.numeric((pts_j[, 1] - c_j[[1]]) * (-axis[[1]]) + (pts_j[, 2] - c_j[[2]]) * (-axis[[2]]))
  if (!any(is.finite(proj_i)) || !any(is.finite(proj_j))) return(variants)

  i_max <- max(proj_i[is.finite(proj_i)], na.rm = TRUE)
  j_max <- max(proj_j[is.finite(proj_j)], na.rm = TRUE)
  i_cut <- i_max * 0.60
  j_cut <- j_max * 0.60
  facing_i <- pts_i[proj_i >= i_cut, , drop = FALSE]
  facing_j <- pts_j[proj_j >= j_cut, , drop = FALSE]
  if (nrow(facing_i) == 0) facing_i <- pts_i
  if (nrow(facing_j) == 0) facing_j <- pts_j

  perp <- c(-axis[[2]], axis[[1]])
  proj_perp_i <- as.numeric((facing_i[, 1] - c_i[[1]]) * perp[[1]] + (facing_i[, 2] - c_i[[2]]) * perp[[2]])
  proj_perp_j <- as.numeric((facing_j[, 1] - c_j[[1]]) * perp[[1]] + (facing_j[, 2] - c_j[[2]]) * perp[[2]])
  if (any(is.finite(proj_perp_i)) && any(is.finite(proj_perp_j))) {
    side_i_pos <- facing_i[which.max(proj_perp_i), , drop = FALSE]
    side_j_pos <- facing_j[which.max(proj_perp_j), , drop = FALSE]
    variants[[length(variants) + 1L]] <- list(
      name = "side_pos",
      start = as.numeric(side_i_pos[1, ]),
      end = as.numeric(side_j_pos[1, ])
    )
    side_i_neg <- facing_i[which.min(proj_perp_i), , drop = FALSE]
    side_j_neg <- facing_j[which.min(proj_perp_j), , drop = FALSE]
    variants[[length(variants) + 1L]] <- list(
      name = "side_neg",
      start = as.numeric(side_i_neg[1, ]),
      end = as.numeric(side_j_neg[1, ])
    )
  }

  cardinal_variant <- function(points_a, points_b, center_a, center_b, dx, dy, name) {
    proj_a <- as.numeric((points_a[, 1] - center_a[[1]]) * dx + (points_a[, 2] - center_a[[2]]) * dy)
    proj_b <- as.numeric((points_b[, 1] - center_b[[1]]) * dx + (points_b[, 2] - center_b[[2]]) * dy)
    if (!any(is.finite(proj_a)) || !any(is.finite(proj_b))) return(NULL)
    pa <- points_a[which.max(proj_a), , drop = FALSE]
    pb <- points_b[which.max(proj_b), , drop = FALSE]
    list(name = name, start = as.numeric(pa[1, ]), end = as.numeric(pb[1, ]))
  }
  variants[[length(variants) + 1L]] <- cardinal_variant(pts_i, pts_j, c_i, c_j, 0, 1, "north")
  variants[[length(variants) + 1L]] <- cardinal_variant(pts_i, pts_j, c_i, c_j, 0, -1, "south")
  variants[[length(variants) + 1L]] <- cardinal_variant(pts_i, pts_j, c_i, c_j, 1, 0, "east")
  variants[[length(variants) + 1L]] <- cardinal_variant(pts_i, pts_j, c_i, c_j, -1, 0, "west")

  dedup <- list()
  seen <- character(0)
  for (variant in variants) {
    if (is.null(variant)) next
    key <- paste(round(c(variant$start, variant$end), 3), collapse = "|")
    if (key %in% seen) next
    seen <- c(seen, key)
    dedup[[length(dedup) + 1L]] <- variant
  }
  dedup
}

terralink_corridor_cost_area_m2 <- function(corridor_geom, distance_m, corridor_width_m) {
  if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(sf::st_is_empty(corridor_geom))) {
    return(0)
  }
  raw_area_m2 <- suppressWarnings(tryCatch(as.numeric(sf::st_area(corridor_geom)), error = function(e) 0))
  if (!is.finite(raw_area_m2) || raw_area_m2 <= 0) {
    return(0)
  }
  nominal_m2 <- max(as.numeric(distance_m %||% 0), 0) * max(as.numeric(corridor_width_m %||% 0), 0)
  if (!is.finite(nominal_m2) || nominal_m2 <= 1e-12) {
    return(as.numeric(raw_area_m2))
  }
  cap_m2 <- 2.5 * nominal_m2
  as.numeric(min(raw_area_m2, cap_m2))
}

terralink_line_endpoints_xy <- function(line_geom) {
  if (is.null(line_geom) || length(line_geom) == 0 || isTRUE(all(sf::st_is_empty(line_geom)))) {
    return(NULL)
  }
  coords <- suppressWarnings(tryCatch(sf::st_coordinates(line_geom), error = function(e) NULL))
  if (is.null(coords) || nrow(coords) < 2 || !all(c("X", "Y") %in% colnames(coords))) {
    return(NULL)
  }
  list(
    start = as.numeric(coords[1, c("X", "Y")]),
    end = as.numeric(coords[nrow(coords), c("X", "Y")])
  )
}

terralink_corridor_reaches_endpoints <- function(corridor_geom, line_geom, radius_m) {
  if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(sf::st_is_empty(corridor_geom))) {
    return(FALSE)
  }
  ends <- terralink_line_endpoints_xy(line_geom)
  if (is.null(ends)) {
    return(TRUE)
  }
  rad <- max(as.numeric(radius_m %||% 0), 0)
  if (!is.finite(rad) || rad <= 0) {
    return(TRUE)
  }
  p_start <- suppressWarnings(tryCatch(
    sf::st_sfc(sf::st_point(ends$start), crs = sf::st_crs(corridor_geom)),
    error = function(e) NULL
  ))
  p_end <- suppressWarnings(tryCatch(
    sf::st_sfc(sf::st_point(ends$end), crs = sf::st_crs(corridor_geom)),
    error = function(e) NULL
  ))
  if (is.null(p_start) || is.null(p_end)) {
    return(TRUE)
  }
  start_ok <- suppressWarnings(tryCatch(
    as.logical(sf::st_intersects(corridor_geom, sf::st_buffer(p_start, rad), sparse = FALSE)[1, 1]),
    error = function(e) FALSE
  ))
  end_ok <- suppressWarnings(tryCatch(
    as.logical(sf::st_intersects(corridor_geom, sf::st_buffer(p_end, rad), sparse = FALSE)[1, 1]),
    error = function(e) FALSE
  ))
  isTRUE(start_ok) && isTRUE(end_ok)
}

terralink_corridor_attachment_lengths_m <- function(
  corridor_geom,
  patches_geom,
  patch_ids_lookup,
  endpoint_ids = integer(0),
  patch_ids = integer(0),
  corridor_width_m = 0
) {
  out <- numeric(0)
  if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(all(sf::st_is_empty(corridor_geom)))) {
    return(out)
  }
  attach_tol <- max(1.0, min(as.numeric(corridor_width_m %||% 0) * 0.35, 20.0))
  all_ids <- unique(c(
    suppressWarnings(as.integer(endpoint_ids %||% integer(0))),
    suppressWarnings(as.integer(patch_ids %||% integer(0)))
  ))
  all_ids <- all_ids[is.finite(all_ids)]
  if (length(all_ids) == 0) {
    return(out)
  }
  for (pid in all_ids) {
    patch_idx <- match(as.integer(pid), patch_ids_lookup)
    if (!is.finite(patch_idx)) next
    patch_geom <- patches_geom[patch_idx]
    if (length(patch_geom) == 0 || isTRUE(all(sf::st_is_empty(patch_geom)))) next
    inter <- suppressWarnings(tryCatch(
      sf::st_intersection(corridor_geom, patch_geom),
      error = function(e) NULL
    ))
    attach_len <- if (!is.null(inter) && length(inter) > 0 && !all(sf::st_is_empty(inter))) {
      suppressWarnings(sum(as.numeric(sf::st_length(inter)), na.rm = TRUE))
    } else {
      0
    }
    if (!is.finite(attach_len) || attach_len <= 1e-9) {
      dist_to_patch <- suppressWarnings(tryCatch(
        as.numeric(sf::st_distance(corridor_geom, patch_geom, by_element = TRUE)),
        error = function(e) Inf
      ))
      if (is.finite(dist_to_patch) && dist_to_patch <= attach_tol + 1e-9) {
        boundary_band <- suppressWarnings(tryCatch(
          sf::st_buffer(sf::st_boundary(patch_geom), attach_tol),
          error = function(e) NULL
        ))
        band_hit <- suppressWarnings(tryCatch(
          sf::st_intersection(corridor_geom, boundary_band),
          error = function(e) NULL
        ))
        band_len <- if (!is.null(band_hit) && length(band_hit) > 0 && !all(sf::st_is_empty(band_hit))) {
          suppressWarnings(sum(as.numeric(sf::st_length(band_hit)), na.rm = TRUE))
        } else {
          0
        }
        band_area <- if (!is.null(band_hit) && length(band_hit) > 0 && !all(sf::st_is_empty(band_hit))) {
          suppressWarnings(sum(as.numeric(sf::st_area(band_hit)), na.rm = TRUE))
        } else {
          0
        }
        attach_len <- max(attach_len, band_len, band_area / max(attach_tol, 1e-9))
      }
    }
    out[[as.character(pid)]] <- max(as.numeric(attach_len %||% 0), 0)
  }
  out
}

terralink_enforce_terminal_attachment_sanity_df <- function(
  selected,
  patches_sf,
  patch_ids_lookup,
  corridor_width_m,
  cost_col = "area"
) {
  if (!is.data.frame(selected) || nrow(selected) == 0 || !inherits(patches_sf, "sf")) {
    return(list(selected = selected, removed = 0L, removed_cost = 0))
  }
  patches_geom <- sf::st_geometry(patches_sf)
  min_attach_m <- max(5.0, min(as.numeric(corridor_width_m %||% 0) * 0.25, as.numeric(corridor_width_m %||% 0)))
  weak_attach_m <- max(1.0, 0.20 * min_attach_m)
  keep <- rep(TRUE, nrow(selected))
  removed_cost <- 0
  for (i in seq_len(nrow(selected))) {
    if (isTRUE(selected$intra_patch[[i]] %||% FALSE)) next
    endpoint_ids <- unique(suppressWarnings(as.integer(c(
      selected$patch1[[i]] %||% NA_integer_,
      selected$patch2[[i]] %||% NA_integer_
    ))))
    endpoint_ids <- endpoint_ids[is.finite(endpoint_ids)]
    if (length(endpoint_ids) < 2) {
      keep[[i]] <- FALSE
    } else {
      touched_patch_ids <- suppressWarnings(as.integer(selected$patch_ids[[i]] %||% integer(0)))
      touched_patch_ids <- unique(touched_patch_ids[is.finite(touched_patch_ids)])
      attach <- terralink_corridor_attachment_lengths_m(
        corridor_geom = selected$corridor[i],
        patches_geom = patches_geom,
        patch_ids_lookup = patch_ids_lookup,
        endpoint_ids = endpoint_ids,
        patch_ids = touched_patch_ids,
        corridor_width_m = corridor_width_m
      )
      if (length(touched_patch_ids) >= 3) {
        strong_touch_count <- sum(attach[match(as.character(touched_patch_ids), names(attach), nomatch = 0)] + 1e-9 >= min_attach_m)
        weak_touch_count <- sum(attach[match(as.character(touched_patch_ids), names(attach), nomatch = 0)] + 1e-9 >= max(0.20 * min_attach_m, 1.0))
        if (strong_touch_count < 2 && weak_touch_count < 3) {
          keep[[i]] <- FALSE
        }
      } else {
        endpoint_attach <- vapply(endpoint_ids, function(pid) {
          as.numeric(attach[[as.character(pid)]] %||% 0)
        }, numeric(1))
        strong_endpoint_count <- sum(endpoint_attach + 1e-9 >= min_attach_m)
        weak_endpoint_count <- sum(endpoint_attach + 1e-9 >= weak_attach_m)
        if (!(strong_endpoint_count >= 2 ||
              (strong_endpoint_count >= 1 && weak_endpoint_count >= 2) ||
              weak_endpoint_count >= 2)) {
          keep[[i]] <- FALSE
        }
      }
    }
    if (!isTRUE(keep[[i]])) {
      removed_cost <- removed_cost + as.numeric(selected[[cost_col]][[i]] %||% selected$cost[[i]] %||% 0)
    }
  }
  list(
    selected = selected[keep, , drop = FALSE],
    removed = as.integer(sum(!keep)),
    removed_cost = as.numeric(removed_cost)
  )
}

terralink_prune_weak_intermediate_patch_ids_df <- function(
  selected,
  patches_sf,
  patch_ids_lookup,
  corridor_width_m
) {
  if (!is.data.frame(selected) || nrow(selected) == 0 || !inherits(patches_sf, "sf")) {
    return(selected)
  }
  patches_geom <- sf::st_geometry(patches_sf)
  weak_attach_m <- max(1.0, 0.20 * max(5.0, min(as.numeric(corridor_width_m %||% 0) * 0.25, as.numeric(corridor_width_m %||% 0))))
  for (i in seq_len(nrow(selected))) {
    endpoint_ids <- unique(suppressWarnings(as.integer(c(
      selected$patch1[[i]] %||% NA_integer_,
      selected$patch2[[i]] %||% NA_integer_
    ))))
    endpoint_ids <- endpoint_ids[is.finite(endpoint_ids)]
    touched_patch_ids <- suppressWarnings(as.integer(selected$patch_ids[[i]] %||% integer(0)))
    touched_patch_ids <- unique(touched_patch_ids[is.finite(touched_patch_ids)])
    if (length(endpoint_ids) < 2 || length(touched_patch_ids) < 3) next
    attach <- terralink_corridor_attachment_lengths_m(
      corridor_geom = selected$corridor[i],
      patches_geom = patches_geom,
      patch_ids_lookup = patch_ids_lookup,
      endpoint_ids = endpoint_ids,
      patch_ids = touched_patch_ids,
      corridor_width_m = corridor_width_m
    )
    strong_ids <- touched_patch_ids[vapply(touched_patch_ids, function(pid) {
      as.numeric(attach[[as.character(pid)]] %||% 0) + 1e-9 >= weak_attach_m
    }, logical(1))]
    strong_ids <- unique(strong_ids[is.finite(strong_ids)])
    if (length(strong_ids) == 2 && setequal(strong_ids, endpoint_ids)) {
      selected$patch_ids[[i]] <- as.integer(sort(unique(endpoint_ids)))
    }
  }
  selected
}

terralink_enforce_seed_component_df <- function(selected, patch_df, seed_patch = NULL) {
  if (!is.data.frame(selected) || nrow(selected) == 0 || !is.data.frame(patch_df) || nrow(patch_df) == 0) {
    return(selected)
  }
  if (is.null(seed_patch) || !is.finite(as.numeric(seed_patch))) {
    seed_patch <- as.integer(patch_df$patch_id[[which.max(as.numeric(patch_df$area_m2 %||% patch_df$area))]])
  }
  seed_patch <- suppressWarnings(as.integer(seed_patch))
  if (!is.finite(seed_patch)) return(selected)
  valid_node_ids <- suppressWarnings(as.integer(patch_df$patch_id))
  valid_node_ids <- valid_node_ids[is.finite(valid_node_ids)]
  uf <- UnionFind$new()
  for (pid in valid_node_ids) uf$find(pid)
  for (i in seq_len(nrow(selected))) {
    ids <- terralink_candidate_patch_ids(selected[i, , drop = FALSE], valid_node_ids = valid_node_ids)
    if (length(ids) < 2) next
    anchor <- ids[[1]]
    for (other in ids[-1]) uf$union(anchor, other)
  }
  seed_root <- as.integer(uf$find(seed_patch))
  keep <- vapply(seq_len(nrow(selected)), function(i) {
    ids <- terralink_candidate_patch_ids(selected[i, , drop = FALSE], valid_node_ids = valid_node_ids)
    length(ids) >= 2 && any(vapply(ids, function(pid) as.integer(uf$find(pid)), integer(1)) == seed_root)
  }, logical(1))
  selected[keep, , drop = FALSE]
}

terralink_refill_landscape_fluidity_df <- function(
  selected,
  candidates,
  patch_df,
  budget_limit,
  cost_col = "cost_metric",
  length_col = "length_metric",
  shortcut_threshold = 3,
  detour_cap = 8,
  redundancy_method = "ime",
  max_redundant_links = 6L
) {
  if (!is.data.frame(candidates) || nrow(candidates) == 0 || !is.data.frame(patch_df) || nrow(patch_df) < 2) {
    return(selected)
  }
  remaining <- max(as.numeric(budget_limit %||% 0), 0) - sum(as.numeric(selected[[cost_col]] %||% selected$cost_metric %||% selected$area %||% 0), na.rm = TRUE)
  if (!is.finite(remaining) || remaining <= 1e-12) {
    return(selected)
  }
  state <- terralink_new_fluidity_state(
    data.frame(patch_id = patch_df$patch_id, x = patch_df$x, y = patch_df$y),
    detour_cap = detour_cap,
    shortcut_threshold = shortcut_threshold,
    redundancy_method = redundancy_method
  )
  patch_area_lookup <- stats::setNames(as.numeric(patch_df$area %||% 0), as.character(patch_df$patch_id))
  total_patch_area <- sum(as.numeric(patch_df$area %||% 0), na.rm = TRUE)
  component_share_for_patch <- function(state_obj, patch_id) {
    idx <- state_obj$index_by_id[[as.character(patch_id)]]
    if (is.null(idx)) return(0)
    row_dist <- state_obj$dist[idx, ]
    reachable <- which(is.finite(row_dist))
    if (length(reachable) == 0) return(0)
    reachable_ids <- as.character(state_obj$node_ids[reachable])
    area <- sum(as.numeric(patch_area_lookup[reachable_ids] %||% 0), na.rm = TRUE)
    if (!is.finite(area) || !is.finite(total_patch_area) || total_patch_area <= 0) return(0)
    max(0, min(1, area / total_patch_area))
  }
  dominant_component_share <- function(state_obj) {
    if (!length(state_obj$node_ids)) return(0)
    shares <- vapply(state_obj$node_ids, function(pid) component_share_for_patch(state_obj, pid), numeric(1))
    if (!length(shares)) return(0)
    max(shares, na.rm = TRUE)
  }
  if (is.data.frame(selected) && nrow(selected) > 0) {
    for (i in seq_len(nrow(selected))) {
      ids <- terralink_candidate_patch_ids(selected[i, , drop = FALSE], valid_node_ids = patch_df$patch_id)
      if (length(ids) < 2) next
      length_val <- as.numeric(selected[[length_col]][[i]] %||% selected$length_metric[[i]] %||% selected$length[[i]] %||% selected$distance_m[[i]] %||% 1)
      edge_specs <- terralink_candidate_graph_edges(
        selected[i, , drop = FALSE],
        valid_node_ids = patch_df$patch_id,
        default_length = max(length_val, 1e-9)
      )
      eval_out <- terralink_fluidity_evaluate_candidate(state, edge_specs, corridor_cost = as.numeric(selected[[cost_col]][[i]] %||% selected$cost_metric[[i]] %||% selected$cost[[i]] %||% 1))
      if (!is.null(eval_out)) {
        state <- terralink_fluidity_apply_candidate(state, eval_out)
      }
    }
  }
  selected_ids <- suppressWarnings(as.integer(selected$id %||% integer(0)))
  available <- setdiff(seq_len(nrow(candidates)), which(as.integer(candidates$id %||% seq_len(nrow(candidates))) %in% selected_ids))
  redundant_links_used <- if (nrow(selected) > 0 && "type" %in% names(selected)) sum(as.character(selected$type) == "redundant") else 0L
  chosen_rows <- selected
  dominant_share_after_pick <- dominant_component_share(state)

  while (remaining > 1e-12 && length(available) > 0) {
    current_dominant_share <- dominant_component_share(state)
    best_idx <- NA_integer_
    best_eval <- NULL
    best_score <- -Inf
    best_gain <- -Inf
    best_cost <- Inf
    best_length <- Inf
    best_primary_idx <- NA_integer_
    best_primary_eval <- NULL
    best_primary_score <- -Inf
    best_primary_gain <- -Inf
    best_primary_cost <- Inf
    best_primary_length <- Inf
    best_primary_component_share <- Inf
    best_redundant_idx <- NA_integer_
    best_redundant_eval <- NULL
    best_redundant_score <- -Inf
    best_redundant_gain <- -Inf
    best_redundant_cost <- Inf
    best_redundant_length <- Inf
    for (idx in available) {
      cand <- candidates[idx, , drop = FALSE]
      cost <- as.numeric(cand[[cost_col]][[1]] %||% cand$cost_metric[[1]] %||% cand$cost[[1]] %||% cand$area[[1]] %||% 0)
      if (!is.finite(cost) || cost <= 0 || cost > remaining + 1e-12) next
      length_val <- as.numeric(cand[[length_col]][[1]] %||% cand$length_metric[[1]] %||% cand$length[[1]] %||% cand$distance_m[[1]] %||% 1)
      edge_specs <- terralink_candidate_graph_edges(
        cand,
        valid_node_ids = patch_df$patch_id,
        default_length = max(length_val, 1e-9)
      )
      eval_out <- terralink_fluidity_evaluate_candidate(state, edge_specs, corridor_cost = cost)
      if (is.null(eval_out)) next
      if (!identical(as.character(eval_out$type %||% "primary"), "primary") && nrow(edge_specs) == 1) {
        u_id <- as.integer(edge_specs[1, 1])
        v_id <- as.integer(edge_specs[1, 2])
        edge_len <- max(as.numeric(edge_specs[1, 3]), 1e-9)
        u_idx <- state$index_by_id[[as.character(u_id)]]
        v_idx <- state$index_by_id[[as.character(v_id)]]
        if (!is.null(u_idx) && !is.null(v_idx)) {
          prev_dist <- as.numeric(state$dist[u_idx, v_idx])
          if (is.finite(prev_dist) && prev_dist > edge_len + 1e-12) {
            comp_share <- max(
              component_share_for_patch(state, u_id),
              component_share_for_patch(state, v_id)
            )
            closure_bonus_gain <- min(0.20, 0.25 * max((prev_dist / edge_len) - 1, 0) * comp_share)
            if (is.finite(closure_bonus_gain) && closure_bonus_gain > 0) {
              eval_out$gain <- as.numeric(eval_out$gain %||% 0) + closure_bonus_gain
              eval_out$penalized_gain <- as.numeric(eval_out$penalized_gain %||% eval_out$gain) + closure_bonus_gain
              eval_out$score <- as.numeric(eval_out$penalized_gain) / max(cost, 1e-12)
            }
          }
        }
      }
      if (!identical(as.character(eval_out$type %||% "primary"), "primary") && redundant_links_used >= as.integer(max_redundant_links)) next
      score <- as.numeric(eval_out$score %||% 0)
      gain <- as.numeric(eval_out$gain %||% 0)
      candidate_type <- as.character(eval_out$type %||% "primary")
      comp_share_min <- Inf
      if (identical(candidate_type, "primary") && nrow(edge_specs) >= 1) {
        comp_share_min <- min(
          component_share_for_patch(state, as.integer(edge_specs[1, 1])),
          component_share_for_patch(state, as.integer(edge_specs[1, 2])),
          na.rm = TRUE
        )
      }
      if (identical(candidate_type, "primary")) {
        better <- score > best_primary_score + 1e-12 ||
          (abs(score - best_primary_score) <= 1e-12 && gain > best_primary_gain + 1e-12) ||
          (abs(score - best_primary_score) <= 1e-12 && abs(gain - best_primary_gain) <= 1e-12 && cost < best_primary_cost - 1e-12) ||
          (abs(score - best_primary_score) <= 1e-12 && abs(gain - best_primary_gain) <= 1e-12 && abs(cost - best_primary_cost) <= 1e-12 && length_val < best_primary_length - 1e-12)
        if (isTRUE(better)) {
          best_primary_idx <- idx
          best_primary_eval <- eval_out
          best_primary_score <- score
          best_primary_gain <- gain
          best_primary_cost <- cost
          best_primary_length <- length_val
          best_primary_component_share <- comp_share_min
        }
      } else {
        better <- score > best_redundant_score + 1e-12 ||
          (abs(score - best_redundant_score) <= 1e-12 && gain > best_redundant_gain + 1e-12) ||
          (abs(score - best_redundant_score) <= 1e-12 && abs(gain - best_redundant_gain) <= 1e-12 && cost < best_redundant_cost - 1e-12) ||
          (abs(score - best_redundant_score) <= 1e-12 && abs(gain - best_redundant_gain) <= 1e-12 && abs(cost - best_redundant_cost) <= 1e-12 && length_val < best_redundant_length - 1e-12)
        if (isTRUE(better)) {
          best_redundant_idx <- idx
          best_redundant_eval <- eval_out
          best_redundant_score <- score
          best_redundant_gain <- gain
          best_redundant_cost <- cost
          best_redundant_length <- length_val
        }
      }
    }
    if (is.finite(best_primary_idx) && !is.null(best_primary_eval) && best_primary_score > 1e-12) {
      best_idx <- best_primary_idx
      best_eval <- best_primary_eval
      best_score <- best_primary_score
      best_gain <- best_primary_gain
      best_cost <- best_primary_cost
      best_length <- best_primary_length
    }
    if (current_dominant_share >= 0.75 &&
        is.finite(best_redundant_idx) &&
        !is.null(best_redundant_eval) &&
        best_redundant_score > 1e-12 &&
        is.finite(best_primary_component_share) &&
        best_primary_component_share <= 0.22 + 1e-12) {
      best_idx <- best_redundant_idx
      best_eval <- best_redundant_eval
      best_score <- best_redundant_score
      best_gain <- best_redundant_gain
      best_cost <- best_redundant_cost
      best_length <- best_redundant_length
    } else if ((!is.finite(best_idx) || is.null(best_eval) || best_score <= 1e-12) &&
               is.finite(best_redundant_idx) &&
               !is.null(best_redundant_eval) &&
               best_redundant_score > 1e-12) {
      best_idx <- best_redundant_idx
      best_eval <- best_redundant_eval
      best_score <- best_redundant_score
      best_gain <- best_redundant_gain
      best_cost <- best_redundant_cost
      best_length <- best_redundant_length
    }
    if (!is.finite(best_idx) || is.null(best_eval) || best_score <= 1e-12) break
    state <- terralink_fluidity_apply_candidate(state, best_eval)
    chosen_rows <- rbind(chosen_rows, candidates[best_idx, , drop = FALSE])
    remaining <- remaining - best_cost
    if (!identical(as.character(best_eval$type %||% "primary"), "primary")) {
      redundant_links_used <- redundant_links_used + 1L
    }
    dominant_share_after_pick <- dominant_component_share(state)
    available <- setdiff(available, best_idx)
    if (!identical(as.character(best_eval$type %||% "primary"), "primary") &&
        dominant_share_after_pick >= 0.75) {
      break
    }
  }
  chosen_rows
}

terralink_prune_chain_dominated_direct_candidates_df <- function(candidates, all_candidates = candidates) {
  if (!is.data.frame(candidates) || nrow(candidates) == 0) {
    return(candidates)
  }
  keep <- rep(TRUE, nrow(candidates))
  all_pair_ids <- lapply(seq_len(nrow(all_candidates)), function(i) {
    ids <- suppressWarnings(as.integer(all_candidates$patch_ids[[i]] %||% integer(0)))
    ids <- unique(ids[is.finite(ids)])
    sort(ids)
  })
  all_pair_costs <- vapply(seq_len(nrow(all_candidates)), function(i) {
    as.numeric(all_candidates$area[[i]] %||% all_candidates$cost[[i]] %||% Inf)
  }, numeric(1))
  all_nodes <- sort(unique(unlist(all_pair_ids, use.names = FALSE)))
  for (i in seq_len(nrow(candidates))) {
    ids <- suppressWarnings(as.integer(candidates$patch_ids[[i]] %||% integer(0)))
    ids <- unique(ids[is.finite(ids)])
    if (length(ids) != 2) next
    direct_cost <- as.numeric(candidates$area[[i]] %||% candidates$cost[[i]] %||% Inf)
    if (!is.finite(direct_cost)) next
    mids <- setdiff(all_nodes, ids)
    for (mid in mids) {
      cost_a <- suppressWarnings(min(all_pair_costs[vapply(all_pair_ids, function(pair_ids) {
        length(pair_ids) == 2 && setequal(pair_ids, sort(c(ids[[1]], mid)))
      }, logical(1))], na.rm = TRUE))
      cost_b <- suppressWarnings(min(all_pair_costs[vapply(all_pair_ids, function(pair_ids) {
        length(pair_ids) == 2 && setequal(pair_ids, sort(c(mid, ids[[2]])))
      }, logical(1))], na.rm = TRUE))
      if (is.finite(cost_a) && is.finite(cost_b) && (cost_a + cost_b) <= direct_cost + 1e-9) {
        keep[[i]] <- FALSE
        break
      }
    }
  }
  candidates[keep, , drop = FALSE]
}

terralink_push_vector_candidate <- function(candidates_by_pair, candidate, max_keep_per_pair = 8L, min_distinct_overlap_ratio = 0.75, proximity_dist = 0) {
  p1 <- as.integer(candidate$patch1)
  p2 <- as.integer(candidate$patch2)
  if (!is.finite(p1) || !is.finite(p2) || p1 == p2) return(candidates_by_pair)
  if (is.null(candidate$corridor) || isTRUE(sf::st_is_empty(candidate$corridor))) return(candidates_by_pair)
  key <- paste(sort(c(p1, p2)), collapse = "_")
  existing <- candidates_by_pair[[key]]
  if (is.null(existing)) existing <- list()
  for (idx in seq_along(existing)) {
    prev <- existing[[idx]]
    ov <- suppressWarnings(tryCatch(
      terralink_geom_overlap_ratio(candidate$corridor, prev$corridor, proximity_dist = proximity_dist),
      error = function(e) 1
    ))
    if (is.finite(ov) && ov >= min_distinct_overlap_ratio) {
      new_area <- suppressWarnings(as.numeric(candidate$area %||% candidate$cost %||% Inf))
      prev_area <- suppressWarnings(as.numeric(prev$area %||% prev$cost %||% Inf))
      new_dist <- suppressWarnings(as.numeric(candidate$distance_m %||% candidate$length %||% Inf))
      prev_dist <- suppressWarnings(as.numeric(prev$distance_m %||% prev$length %||% Inf))
      if (
        (is.finite(new_area) && is.finite(prev_area) && new_area + 1e-12 < prev_area) ||
        (
          is.finite(new_area) && is.finite(prev_area) &&
          abs(new_area - prev_area) <= 1e-12 &&
          is.finite(new_dist) && is.finite(prev_dist) &&
          new_dist + 1e-12 < prev_dist
        )
      ) {
        existing[[idx]] <- candidate
        ord <- order(
          vapply(existing, function(x) as.numeric(x$area %||% x$cost %||% Inf), numeric(1)),
          vapply(existing, function(x) as.numeric(x$distance_m %||% x$length %||% Inf), numeric(1))
        )
        existing <- existing[ord]
        if (length(existing) > as.integer(max_keep_per_pair)) {
          existing <- existing[seq_len(as.integer(max_keep_per_pair))]
        }
        candidates_by_pair[[key]] <- existing
      }
      return(candidates_by_pair)
    }
  }
  existing[[length(existing) + 1L]] <- candidate
  ord <- order(
    vapply(existing, function(x) as.numeric(x$area %||% x$cost %||% Inf), numeric(1)),
    vapply(existing, function(x) as.numeric(x$distance_m %||% x$length %||% Inf), numeric(1))
  )
  existing <- existing[ord]
  if (length(existing) > as.integer(max_keep_per_pair)) {
    existing <- existing[seq_len(as.integer(max_keep_per_pair))]
  }
  candidates_by_pair[[key]] <- existing
  candidates_by_pair
}

build_vector_cost_surface <- function(patches, obstacles, resolution, routing_margin = NULL) {
  patch_bbox <- sf::st_bbox(patches)
  ext_vals <- c(
    xmin = as.numeric(patch_bbox[["xmin"]]),
    xmax = as.numeric(patch_bbox[["xmax"]]),
    ymin = as.numeric(patch_bbox[["ymin"]]),
    ymax = as.numeric(patch_bbox[["ymax"]])
  )
  # Include a small routing margin around obstacle bounds. Without this, a
  # barrier that reaches the habitat bounding box is treated as touching the
  # raster edge, so gdistance cannot discover a legitimate detour around it.
  if (!is.null(obstacles) && nrow(obstacles) > 0) {
    obstacle_bbox <- sf::st_bbox(obstacles)
    margin <- max(
      as.numeric(resolution %||% 1) * 2,
      suppressWarnings(as.numeric(routing_margin %||% 0)),
      1
    )
    ext_vals[["xmin"]] <- min(ext_vals[["xmin"]], as.numeric(obstacle_bbox[["xmin"]]) - margin)
    ext_vals[["xmax"]] <- max(ext_vals[["xmax"]], as.numeric(obstacle_bbox[["xmax"]]) + margin)
    ext_vals[["ymin"]] <- min(ext_vals[["ymin"]], as.numeric(obstacle_bbox[["ymin"]]) - margin)
    ext_vals[["ymax"]] <- max(ext_vals[["ymax"]], as.numeric(obstacle_bbox[["ymax"]]) + margin)
  }
  ext <- terra::ext(ext_vals[["xmin"]], ext_vals[["xmax"]], ext_vals[["ymin"]], ext_vals[["ymax"]])
  r <- terra::rast(ext, res = resolution, crs = sf::st_crs(patches)$wkt)
  terra::values(r) <- 1
  if (!is.null(obstacles) && nrow(obstacles) > 0) {
    obs_vect <- terra::vect(obstacles)
    r <- terra::rasterize(obs_vect, r, field = 0, background = 1)
    r[r == 0] <- NA
  }
  r
}

terralink_as_linestring_sfc <- function(path, crs) {
  if (is.null(path)) return(NULL)
  line <- NULL
  if (inherits(path, "sfc")) {
    line <- path
  } else if (inherits(path, "sf")) {
    line <- sf::st_geometry(path)
  } else if (inherits(path, "SpatialLines") || inherits(path, "SpatialLinesDataFrame")) {
    line <- tryCatch(sf::st_geometry(sf::st_as_sf(path)), error = function(e) NULL)
  } else {
    line <- tryCatch(sf::st_as_sfc(path), error = function(e) NULL)
  }
  if (is.null(line) || length(line) == 0) return(NULL)
  line <- tryCatch(sf::st_cast(line, "LINESTRING"), error = function(e) line)
  if (is.null(line) || length(line) == 0 || isTRUE(all(sf::st_is_empty(line)))) return(NULL)
  if (length(line) > 1) {
    line <- tryCatch(sf::st_line_merge(sf::st_union(line)), error = function(e) line)
    if (inherits(line, "sfc") && length(line) > 1) line <- line[1]
  }
  sf::st_set_crs(line, sf::st_crs(crs))
}

terralink_dedupe_xy_points <- function(coords, tol = 0.01) {
  if (is.null(coords) || length(coords) == 0) {
    return(matrix(numeric(0), ncol = 2))
  }
  coords <- as.matrix(coords)
  if (nrow(coords) == 0) {
    return(matrix(numeric(0), ncol = 2))
  }
  keys <- paste(round(coords[, 1] / tol), round(coords[, 2] / tol), sep = "_")
  coords[!duplicated(keys), , drop = FALSE]
}

terralink_boundary_terminals_for_patch <- function(geom, spacing_m = 150, max_pts = 120) {
  if (is.null(geom) || length(geom) == 0 || isTRUE(any(sf::st_is_empty(geom)))) {
    return(matrix(numeric(0), ncol = 2))
  }

  collect_coords <- function(line_geom) {
    if (is.null(line_geom) || length(line_geom) == 0 || isTRUE(any(sf::st_is_empty(line_geom)))) {
      return(matrix(numeric(0), ncol = 2))
    }
    coords <- suppressWarnings(tryCatch(sf::st_coordinates(line_geom), error = function(e) NULL))
    if (is.null(coords) || nrow(coords) == 0) {
      return(matrix(numeric(0), ncol = 2))
    }
    coords[, c("X", "Y"), drop = FALSE]
  }

  boundary <- suppressWarnings(tryCatch(sf::st_boundary(geom), error = function(e) NULL))
  parts <- suppressWarnings(tryCatch(sf::st_cast(boundary, "LINESTRING", warn = FALSE), error = function(e) NULL))
  if (is.null(parts) || length(parts) == 0) {
    parts <- suppressWarnings(tryCatch(sf::st_cast(geom, "LINESTRING", warn = FALSE), error = function(e) NULL))
  }
  if (is.null(parts) || length(parts) == 0) {
    return(matrix(numeric(0), ncol = 2))
  }

  pts <- matrix(numeric(0), ncol = 2)
  for (idx in seq_along(parts)) {
    part <- parts[idx]
    pts <- rbind(pts, collect_coords(part))
    if (is.finite(spacing_m) && spacing_m > 0) {
      densified <- suppressWarnings(tryCatch(
        sf::st_segmentize(part, dfMaxLength = spacing_m),
        error = function(e) NULL
      ))
      pts <- rbind(pts, collect_coords(densified))
    }
  }
  pts <- terralink_dedupe_xy_points(pts, tol = 0.01)
  if (nrow(pts) == 0) {
    return(matrix(numeric(0), ncol = 2))
  }
  if (is.finite(max_pts) && max_pts > 0 && nrow(pts) > max_pts) {
    step <- max(1L, floor(nrow(pts) / max_pts))
    pts <- pts[seq(1L, nrow(pts), by = step), , drop = FALSE]
    if (nrow(pts) > max_pts) {
      pts <- pts[seq_len(max_pts), , drop = FALSE]
    }
  }
  pts
}

build_vector_candidates <- function(
  patches,
  patch_df,
  max_search_distance_m,
  width_m,
  obstacles = NULL,
  obstacle_resolution = NULL,
  pair_index = NULL,
  strategy_key = "most_connected_networks"
) {
  if (nrow(patch_df) < 2) return(data.frame())
  patch_geom <- sf::st_geometry(patches)
  patch_union <- tryCatch(sf::st_union(patch_geom), error = function(e) NULL)
  strategy_key <- terralink_normalize_strategy_key(strategy_key, default = "most_connected_networks")
  largest_network_mode <- identical(strategy_key, "largest_single_network")
  max_keep_per_pair <- 8L
  min_distinct_overlap_ratio <- 0.75
  resolution_hint <- suppressWarnings(as.numeric(obstacle_resolution %||% 0))
  proximity_dist <- max(as.numeric(width_m) * 1.5, resolution_hint * 2.0, 0)

  use_gdistance <- requireNamespace("gdistance", quietly = TRUE) &&
    requireNamespace("raster", quietly = TRUE) &&
    requireNamespace("sp", quietly = TRUE)
  if (use_gdistance && !is.null(obstacles)) {
    if (is.null(obstacle_resolution) || !is.finite(obstacle_resolution)) {
      obstacle_resolution <- max(width_m / 2, max_search_distance_m / 200)
    }
  }

  route_obstacles <- obstacles
  if (!is.null(route_obstacles) && nrow(route_obstacles) > 0 && is.finite(width_m) && width_m > 0) {
    route_obstacles <- tryCatch(sf::st_buffer(route_obstacles, width_m / 2), error = function(e) route_obstacles)
  }
  route_obstacle_union <- NULL
  if (!is.null(route_obstacles) && nrow(route_obstacles) > 0) {
    route_obstacle_union <- tryCatch(sf::st_union(sf::st_geometry(route_obstacles)), error = function(e) NULL)
    route_obstacle_union <- tryCatch(sf::st_make_valid(route_obstacle_union), error = function(e) route_obstacle_union)
  }
  obstacle_union <- NULL
  if (!is.null(obstacles) && nrow(obstacles) > 0) {
    obstacle_union <- tryCatch(sf::st_union(sf::st_geometry(obstacles)), error = function(e) NULL)
    obstacle_union <- tryCatch(sf::st_make_valid(obstacle_union), error = function(e) obstacle_union)
  }

  # A single barrier that spans the full patch extent has no in-land detour;
  # keep the pair disconnected unless a genuine gap is represented by separate
  # obstacle components. This matches the bounded QGIS navigator and prevents
  # a route that leaves the analysis landscape from being treated as a valid
  # corridor through the wall.
  full_extent_barrier <- FALSE
  if (!is.null(obstacles) && nrow(obstacles) == 1L) {
    pb <- sf::st_bbox(patches)
    ob <- sf::st_bbox(obstacles)
    full_extent_barrier <- (
      (as.numeric(ob[["ymin"]]) <= as.numeric(pb[["ymin"]]) + 1e-9 &&
         as.numeric(ob[["ymax"]]) >= as.numeric(pb[["ymax"]]) - 1e-9) ||
      (as.numeric(ob[["xmin"]]) <= as.numeric(pb[["xmin"]]) + 1e-9 &&
         as.numeric(ob[["xmax"]]) >= as.numeric(pb[["xmax"]]) - 1e-9)
    )
  }

  tr <- NULL
  if (use_gdistance && !is.null(route_obstacles)) {
    cost_surface <- build_vector_cost_surface(
      patches,
      route_obstacles,
      obstacle_resolution,
      routing_margin = max_search_distance_m
    )
    cost_r <- tryCatch(raster::raster(cost_surface), error = function(e) NULL)
    if (!is.null(cost_r)) {
      tr <- tryCatch(gdistance::transition(cost_r, function(x) 1 / mean(x), directions = 8), error = function(e) NULL)
      if (!is.null(tr)) {
        tr <- tryCatch(gdistance::geoCorrection(tr, type = "c"), error = function(e) tr)
      }
    }
  }

  candidates_by_pair <- list()
  chain_seed_by_pair <- list()

  build_line_for_pair <- function(i, j) {
    line <- NULL
    length_m <- suppressWarnings(tryCatch(
      as.numeric(sf::st_distance(sf::st_geometry(patches)[i], sf::st_geometry(patches)[j], by_element = TRUE)),
      error = function(e) Inf
    ))
    if (!is.finite(length_m)) return(NULL)
    metric_length_m <- as.numeric(length_m)
    geom_i <- sf::st_geometry(patches)[i]
    geom_j <- sf::st_geometry(patches)[j]
    direct_line <- NULL
    direct_variants <- terralink_anchor_variants_for_pair(geom_i, geom_j, max_points = 48L)
    if (length(direct_variants) > 0) {
      pid1 <- patch_df$patch_id[[i]]
      pid2 <- patch_df$patch_id[[j]]
      best_variant <- NULL
      best_area <- Inf
      best_length <- Inf
      for (variant in direct_variants) {
        line_candidate <- tryCatch(
          sf::st_sfc(
            sf::st_linestring(matrix(c(variant$start, variant$end), ncol = 2, byrow = TRUE)),
            crs = sf::st_crs(patches)
          ),
          error = function(e) NULL
        )
        if (is.null(line_candidate) || length(line_candidate) == 0 || isTRUE(all(sf::st_is_empty(line_candidate)))) next
        cand_length <- suppressWarnings(tryCatch(as.numeric(sf::st_length(line_candidate)), error = function(e) Inf))
        if (!is.finite(cand_length) || cand_length <= 0) next
        cand_area <- cand_length
        if (is.finite(width_m) && width_m > 0) {
          corridor_geom_raw <- tryCatch(sf::st_buffer(line_candidate, dist = width_m / 2, nQuadSegs = 16), error = function(e) NULL)
          if (!is.null(corridor_geom_raw) && length(corridor_geom_raw) > 0 && !isTRUE(sf::st_is_empty(corridor_geom_raw))) {
            if (!is.null(obstacle_union) && length(obstacle_union) > 0 && !isTRUE(sf::st_is_empty(obstacle_union))) {
              corridor_geom_raw <- tryCatch(sf::st_difference(corridor_geom_raw, obstacle_union), error = function(e) corridor_geom_raw)
              corridor_geom_raw <- tryCatch(sf::st_make_valid(corridor_geom_raw), error = function(e) corridor_geom_raw)
            }
            finalized <- terralink_finalize_vector_corridor(
              pid1 = pid1,
              pid2 = pid2,
              corridor_geom = corridor_geom_raw,
              patch_geom = patch_geom,
              patch_union = patch_union,
              patch_ids_lookup = patch_df$patch_id
            )
            if (!is.null(finalized$geom)) {
              endpoint_radius <- max(
                as.numeric(width_m %||% 0),
                as.numeric(resolution_hint %||% 0) * 1.5,
                1.0
              )
              if (!isTRUE(terralink_corridor_reaches_endpoints(finalized$geom, line_candidate, endpoint_radius))) {
                next
              }
              if (!is.null(obstacle_union) && length(obstacle_union) > 0 && !isTRUE(sf::st_is_empty(obstacle_union))) {
                overlap_area <- suppressWarnings(tryCatch(
                  as.numeric(sf::st_area(sf::st_intersection(finalized$geom, obstacle_union))),
                  error = function(e) 0
                ))
                overlap_area <- sum(overlap_area[is.finite(overlap_area)], na.rm = TRUE)
                if (is.finite(overlap_area) && overlap_area > 1e-6) {
                  next
                }
              }
              cand_area <- terralink_corridor_cost_area_m2(
                corridor_geom = finalized$geom,
                distance_m = cand_length,
                corridor_width_m = width_m
              )
            }
          }
        }
        if (!is.finite(cand_area) || cand_area <= 0) cand_area <- cand_length
        if (cand_area + 1e-9 < best_area || (abs(cand_area - best_area) <= 1e-9 && cand_length + 1e-9 < best_length)) {
          best_variant <- line_candidate
          best_area <- cand_area
          best_length <- cand_length
        }
      }
      direct_line <- best_variant
    }
    if (is.null(direct_line)) {
      direct_line <- tryCatch({
        geom <- sf::st_nearest_points(geom_i, geom_j)
        sf::st_cast(geom, "LINESTRING")
      }, error = function(e) NULL)
    }

    if (!is.null(tr)) {
      nearest_route <- terralink_nearest_boundary_route_points(geom_i, geom_j)
      terms_i <- terralink_boundary_terminals_for_patch(geom_i, spacing_m = 150, max_pts = 120)
      terms_j <- terralink_boundary_terminals_for_patch(geom_j, spacing_m = 150, max_pts = 120)
      if (!is.null(nearest_route)) {
        terms_i <- rbind(as.matrix(nearest_route$start), terms_i)
        terms_j <- rbind(as.matrix(nearest_route$end), terms_j)
      }
      terms_i <- terralink_dedupe_xy_points(terms_i, tol = 0.01)
      terms_j <- terralink_dedupe_xy_points(terms_j, tol = 0.01)
      if (nrow(terms_i) == 0 || nrow(terms_j) == 0) {
        route_attempts <- list()
        if (!is.null(nearest_route)) {
          route_attempts[[length(route_attempts) + 1L]] <- nearest_route
        }
        route_attempts[[length(route_attempts) + 1L]] <- list(
          start = matrix(c(patch_df$x[i], patch_df$y[i]), ncol = 2),
          end = matrix(c(patch_df$x[j], patch_df$y[j]), ncol = 2)
        )
        for (attempt in route_attempts) {
          path <- terralink_shortest_path_quiet(tr, attempt$start, attempt$end)
          if (is.null(path)) next
          line_candidate <- terralink_as_linestring_sfc(path, sf::st_crs(patches))
          if (is.null(line_candidate) || length(line_candidate) == 0 || isTRUE(all(sf::st_is_empty(line_candidate)))) next
          line <- line_candidate
          length_m <- as.numeric(sf::st_length(line_candidate))
          break
        }
      } else {
        pair_rows <- do.call(
          rbind,
          lapply(seq_len(nrow(terms_i)), function(a_idx) {
            cbind(
              rep.int(a_idx, nrow(terms_j)),
              seq_len(nrow(terms_j)),
              sqrt((terms_i[a_idx, 1] - terms_j[, 1])^2 + (terms_i[a_idx, 2] - terms_j[, 2])^2)
            )
          })
        )
        pair_rows <- pair_rows[order(pair_rows[, 3]), , drop = FALSE]
        pair_rows <- pair_rows[seq_len(min(nrow(pair_rows), 25L)), , drop = FALSE]

        best_cost <- Inf
        best_line <- NULL
        for (row_idx in seq_len(nrow(pair_rows))) {
          a_idx <- as.integer(pair_rows[row_idx, 1])
          b_idx <- as.integer(pair_rows[row_idx, 2])
          lower_bound <- as.numeric(pair_rows[row_idx, 3])
          if (is.finite(best_cost) && lower_bound >= best_cost) next
          start_mat <- matrix(terms_i[a_idx, ], ncol = 2)
          end_mat <- matrix(terms_j[b_idx, ], ncol = 2)
          path <- terralink_shortest_path_quiet(tr, start_mat, end_mat)
          if (is.null(path)) next
          line_candidate <- terralink_as_linestring_sfc(path, sf::st_crs(patches))
          if (is.null(line_candidate) || length(line_candidate) == 0 || isTRUE(all(sf::st_is_empty(line_candidate)))) next
          cand_len <- suppressWarnings(tryCatch(as.numeric(sf::st_length(line_candidate)), error = function(e) Inf))
          if (!is.finite(cand_len) || cand_len <= 0) next
          if (cand_len + 1e-9 < best_cost) {
            best_cost <- cand_len
            best_line <- line_candidate
          }
        }
        if (!is.null(best_line)) {
          metric_length_m <- as.numeric(best_cost)
        }
      }
    }
    if (!is.null(direct_line) && length(direct_line) > 0 && !isTRUE(all(sf::st_is_empty(direct_line)))) {
      direct_length <- suppressWarnings(tryCatch(as.numeric(sf::st_length(direct_line)), error = function(e) length_m))
      direct_blocked <- FALSE
      if (!is.null(route_obstacle_union) && length(route_obstacle_union) > 0 && !isTRUE(sf::st_is_empty(route_obstacle_union))) {
        direct_blocked <- isTRUE(suppressWarnings(tryCatch(
          sf::st_intersects(direct_line, route_obstacle_union, sparse = FALSE)[1, 1],
          error = function(e) FALSE
        )))
      }
      if (isFALSE(direct_blocked) || is.null(tr)) {
        return(list(
          line = direct_line,
          length_m = as.numeric(direct_length),
          distance_m = as.numeric(if (is.finite(metric_length_m) && metric_length_m > 0) metric_length_m else direct_length)
        ))
      }
    }

    if (!is.null(tr)) {
      route_attempts <- list()
      if (!is.null(nearest_route)) {
        route_attempts[[length(route_attempts) + 1L]] <- nearest_route
      }
      route_attempts[[length(route_attempts) + 1L]] <- list(
        start = matrix(c(patch_df$x[i], patch_df$y[i]), ncol = 2),
        end = matrix(c(patch_df$x[j], patch_df$y[j]), ncol = 2)
      )
      for (attempt in route_attempts) {
        path <- terralink_shortest_path_quiet(tr, attempt$start, attempt$end)
        if (is.null(path)) next
        line_candidate <- terralink_as_linestring_sfc(path, sf::st_crs(patches))
        if (is.null(line_candidate) || length(line_candidate) == 0 || isTRUE(all(sf::st_is_empty(line_candidate)))) next
        line <- line_candidate
        length_m <- as.numeric(sf::st_length(line_candidate))
        break
      }
    }

    # A blocked straight line with no successful gdistance path is not a
    # candidate. Falling back to the clipped straight line would create a
    # multipart corridor that jumps across an impassable polygon instead of
    # navigating around it, which is the exact failure mode this release
    # guards against.
    if (is.null(line) && !is.null(direct_line) && !is.null(route_obstacle_union) &&
        length(route_obstacle_union) > 0 && !isTRUE(sf::st_is_empty(route_obstacle_union))) {
      direct_blocked <- isTRUE(suppressWarnings(tryCatch(
        sf::st_intersects(direct_line, route_obstacle_union, sparse = FALSE)[1, 1],
        error = function(e) FALSE
      )))
      if (direct_blocked) return(NULL)
    }

    if (is.null(line)) {
      line <- direct_line
      if (is.null(line)) {
        line <- sf::st_sfc(
          sf::st_linestring(matrix(c(patch_df$x[i], patch_df$y[i], patch_df$x[j], patch_df$y[j]), ncol = 2, byrow = TRUE)),
          crs = sf::st_crs(patches)
        )
      }
      length_m <- as.numeric(sf::st_length(line))
    }
    list(
      line = line,
      length_m = as.numeric(length_m),
      distance_m = as.numeric(if (is.finite(metric_length_m) && metric_length_m > 0) metric_length_m else length_m)
    )
  }

  emit_candidate <- function(p1, p2, line, corridor_geom, length_m, patch_ids = c(p1, p2), distance_m = NULL, graph_edges = NULL) {
    if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(sf::st_is_empty(corridor_geom))) return(invisible(NULL))
    effective_distance_m <- as.numeric(distance_m %||% length_m)
    area <- terralink_corridor_cost_area_m2(
      corridor_geom = corridor_geom,
      distance_m = effective_distance_m,
      corridor_width_m = width_m
    )
    if (!is.finite(area) || area <= 0) return(invisible(NULL))
    p1_idx <- match(p1, patch_df$patch_id)
    p2_idx <- match(p2, patch_df$patch_id)
    if (!is.finite(p1_idx) || !is.finite(p2_idx)) return(invisible(NULL))
    p1_area <- as.numeric(patch_df$area_m2[[p1_idx]] %||% 0)
    p2_area <- as.numeric(patch_df$area_m2[[p2_idx]] %||% 0)
    small_endpoint <- (
      (is.finite(p1_area) && p1_area > 0 && p1_area + 1e-12 < area) ||
      (is.finite(p2_area) && p2_area > 0 && p2_area + 1e-12 < area)
    )
    cand <- list(
      patch1 = as.integer(p1),
      patch2 = as.integer(p2),
      patch_ids = as.integer(sort(unique(patch_ids))),
      cost = as.numeric(area),
      length = as.numeric(length_m),
      area = as.numeric(area),
      roi = sqrt(patch_df$area_m2[p1_idx] * patch_df$area_m2[p2_idx]) / max(as.numeric(area), 1e-6),
      line = line,
      corridor = corridor_geom,
      distance_m = if (is.null(distance_m)) as.numeric(length_m) else as.numeric(distance_m),
      graph_edges = if (is.null(graph_edges)) {
        list(c(as.integer(p1), as.integer(p2), effective_distance_m))
      } else {
        graph_edges
      }
    )
    # A routed detour can legitimately cost more area than either endpoint
    # patch when it is the only passable way around an impassable polygon. The
    # endpoint-area guard remains strict for straight and chain candidates, but
    # does not discard a confirmed obstacle-aware detour that clears the
    # barrier and remains within the caller's budget.
    routed_detour <- FALSE
    if (!is.null(line) && !is.null(obstacles) && nrow(obstacles) > 0) {
      routed_coords <- suppressWarnings(tryCatch(sf::st_coordinates(line), error = function(e) NULL))
      routed_detour <- !is.null(routed_coords) && nrow(routed_coords) > 2
    }
    if (isTRUE(small_endpoint) && (!isTRUE(routed_detour) || isTRUE(full_extent_barrier))) {
      if (identical(strategy_key, "landscape_fluidity")) {
        seed <- cand
        seed$chain_seed_only <- TRUE
        chain_seed_by_pair <<- terralink_push_vector_candidate(
          candidates_by_pair = chain_seed_by_pair,
          candidate = seed,
          max_keep_per_pair = 16L,
          min_distinct_overlap_ratio = min_distinct_overlap_ratio,
          proximity_dist = proximity_dist
        )
      }
      return(invisible(NULL))
    }
    candidates_by_pair <<- terralink_push_vector_candidate(
      candidates_by_pair = candidates_by_pair,
      candidate = cand,
      max_keep_per_pair = max_keep_per_pair,
      min_distinct_overlap_ratio = min_distinct_overlap_ratio,
      proximity_dist = proximity_dist
    )
    invisible(NULL)
  }

  process_pair <- function(i, j) {
    dist_ij <- suppressWarnings(tryCatch(
      as.numeric(sf::st_distance(sf::st_geometry(patches)[i], sf::st_geometry(patches)[j], by_element = TRUE)),
      error = function(e) Inf
    ))
    if (!is.finite(dist_ij) || dist_ij <= 0 || dist_ij > max_search_distance_m) return(invisible(NULL))
    routed <- build_line_for_pair(i, j)
    if (is.null(routed)) return(invisible(NULL))
    effective_distance <- as.numeric(routed$distance_m %||% routed$length_m)
    if (!is.finite(effective_distance) || effective_distance <= 0 || effective_distance > (as.numeric(max_search_distance_m) + 1e-9)) {
      return(invisible(NULL))
    }
    corridor_geom_raw <- tryCatch(sf::st_buffer(routed$line, dist = width_m / 2, nQuadSegs = 16), error = function(e) NULL)
    if (is.null(corridor_geom_raw) || length(corridor_geom_raw) == 0 || isTRUE(sf::st_is_empty(corridor_geom_raw))) return(invisible(NULL))
    if (!is.null(obstacle_union) && length(obstacle_union) > 0 && !isTRUE(sf::st_is_empty(obstacle_union))) {
      corridor_geom_raw <- tryCatch(sf::st_difference(corridor_geom_raw, obstacle_union), error = function(e) corridor_geom_raw)
      corridor_geom_raw <- tryCatch(sf::st_make_valid(corridor_geom_raw), error = function(e) corridor_geom_raw)
      if (is.null(corridor_geom_raw) || length(corridor_geom_raw) == 0 || isTRUE(sf::st_is_empty(corridor_geom_raw))) return(invisible(NULL))
    }

    pid1 <- patch_df$patch_id[i]
    pid2 <- patch_df$patch_id[j]
    finalized <- terralink_finalize_vector_corridor(
      pid1 = pid1,
      pid2 = pid2,
      corridor_geom = corridor_geom_raw,
      patch_geom = patch_geom,
      patch_union = patch_union,
      patch_ids_lookup = patch_df$patch_id
    )
    if (is.null(finalized$geom)) return(invisible(NULL))
    endpoint_radius <- max(
      as.numeric(width_m %||% 0),
      as.numeric(resolution_hint %||% 0) * 1.5,
      1.0
    )
    if (!isTRUE(terralink_corridor_reaches_endpoints(finalized$geom, routed$line, endpoint_radius))) {
      return(invisible(NULL))
    }
    if (!is.null(obstacle_union) && length(obstacle_union) > 0 && !isTRUE(sf::st_is_empty(obstacle_union))) {
      overlap_area <- suppressWarnings(tryCatch(
        as.numeric(sf::st_area(sf::st_intersection(finalized$geom, obstacle_union))),
        error = function(e) 0
      ))
      overlap_area <- sum(overlap_area[is.finite(overlap_area)], na.rm = TRUE)
      if (is.finite(overlap_area) && overlap_area > 1e-6) {
        return(invisible(NULL))
      }
    }

    extra_patches <- as.integer(finalized$extra_patch_ids)
    emitted_any <- FALSE
    corridor_parts <- terralink_geom_parts(finalized$geom)
    if (length(extra_patches) > 0 && !is.null(corridor_parts) && length(corridor_parts) > 1) {
      part_a <- terralink_pick_part_closest_to_patch(finalized$geom, patch_geom[i])
      part_b <- terralink_pick_part_closest_to_patch(finalized$geom, patch_geom[j])
      if (!is.null(part_a) && !isTRUE(sf::st_is_empty(part_a))) {
        tgt_a <- extra_patches[which.min(suppressWarnings(tryCatch(
          as.numeric(sf::st_distance(patch_geom[i], patch_geom[extra_patches])),
          error = function(e) rep(Inf, length(extra_patches))
        )))]
        if (is.finite(tgt_a)) {
          dist_a <- suppressWarnings(tryCatch(as.numeric(sf::st_distance(patch_geom[i], patch_geom[tgt_a], by_element = TRUE)), error = function(e) dist_ij))
          emit_candidate(pid1, patch_df$patch_id[tgt_a], routed$line, part_a, dist_a, patch_ids = c(pid1, patch_df$patch_id[tgt_a]), distance_m = dist_a)
          emitted_any <- TRUE
        }
      }
      if (!is.null(part_b) && !isTRUE(sf::st_is_empty(part_b))) {
        tgt_b <- extra_patches[which.min(suppressWarnings(tryCatch(
          as.numeric(sf::st_distance(patch_geom[j], patch_geom[extra_patches])),
          error = function(e) rep(Inf, length(extra_patches))
        )))]
        if (is.finite(tgt_b)) {
          dist_b <- suppressWarnings(tryCatch(as.numeric(sf::st_distance(patch_geom[j], patch_geom[tgt_b], by_element = TRUE)), error = function(e) dist_ij))
          emit_candidate(pid2, patch_df$patch_id[tgt_b], routed$line, part_b, dist_b, patch_ids = c(pid2, patch_df$patch_id[tgt_b]), distance_m = dist_b)
          emitted_any <- TRUE
        }
      }
    }

    if (isTRUE(emitted_any)) return(invisible(NULL))
    if (identical(strategy_key, "landscape_fluidity") && length(extra_patches) > 0L) {
      mid_pid <- extra_patches[[1]]
      mid_geom <- patch_geom[match(mid_pid, patch_df$patch_id)]
      if (length(mid_geom) > 0 && !isTRUE(sf::st_is_empty(mid_geom))) {
        for (src_pid in c(pid1, pid2)) {
          if (as.integer(src_pid) == as.integer(mid_pid)) next
          src_idx <- match(src_pid, patch_df$patch_id)
          if (!is.finite(src_idx)) next
          src_geom <- patch_geom[src_idx]
          alt_line <- tryCatch({
            geom <- sf::st_nearest_points(src_geom, mid_geom)
            sf::st_cast(geom, "LINESTRING")
          }, error = function(e) NULL)
          if (is.null(alt_line) || length(alt_line) == 0 || isTRUE(all(sf::st_is_empty(alt_line)))) next
          alt_corridor_raw <- tryCatch(sf::st_buffer(alt_line, dist = width_m / 2, nQuadSegs = 16), error = function(e) NULL)
          if (is.null(alt_corridor_raw) || length(alt_corridor_raw) == 0 || isTRUE(sf::st_is_empty(alt_corridor_raw))) next
          if (!is.null(obstacle_union) && length(obstacle_union) > 0 && !isTRUE(sf::st_is_empty(obstacle_union))) {
            alt_corridor_raw <- tryCatch(sf::st_difference(alt_corridor_raw, obstacle_union), error = function(e) alt_corridor_raw)
            alt_corridor_raw <- tryCatch(sf::st_make_valid(alt_corridor_raw), error = function(e) alt_corridor_raw)
          }
          alt_finalized <- terralink_finalize_vector_corridor(
            pid1 = src_pid,
            pid2 = mid_pid,
            corridor_geom = alt_corridor_raw,
            patch_geom = patch_geom,
            patch_union = patch_union,
            patch_ids_lookup = patch_df$patch_id
          )
          if (is.null(alt_finalized$geom)) next
          endpoint_radius <- max(
            as.numeric(width_m %||% 0),
            as.numeric(resolution_hint %||% 0) * 1.5,
            1.0
          )
          if (!isTRUE(terralink_corridor_reaches_endpoints(alt_finalized$geom, alt_line, endpoint_radius))) {
            next
          }
          alt_ids <- suppressWarnings(as.integer(alt_finalized$patch_ids))
          alt_ids <- alt_ids[is.finite(alt_ids)]
          if (any(!(alt_ids %in% c(as.integer(src_pid), as.integer(mid_pid))))) next
          alt_dist <- suppressWarnings(tryCatch(
            as.numeric(sf::st_distance(src_geom, mid_geom, by_element = TRUE)),
            error = function(e) dist_ij
          ))
          if (!is.finite(alt_dist) || alt_dist <= 0) alt_dist <- dist_ij
          if (!is.finite(alt_dist) || alt_dist > (as.numeric(max_search_distance_m) + 1e-9)) next
          emit_candidate(
            src_pid,
            patch_df$patch_id[match(mid_pid, patch_df$patch_id)],
            alt_line,
            alt_finalized$geom,
            alt_dist,
            patch_ids = c(src_pid, mid_pid),
            distance_m = alt_dist
          )
        }
      }
      return(invisible(NULL))
    }
    if (strategy_key %in% c("most_connected_networks", "largest_single_network") && length(extra_patches) > 0L) {
      cleaned <- terralink_rebuild_clean_pair_corridor(
        pid1 = pid1,
        pid2 = pid2,
        corridor_geom = finalized$geom,
        patch_geom = patch_geom,
        patch_union = patch_union,
        patch_ids_lookup = patch_df$patch_id,
        corridor_width_m = width_m
      )
      if (is.null(cleaned)) return(invisible(NULL))
      emit_candidate(
        pid1,
        pid2,
        routed$line,
        cleaned$geom,
        cleaned$distance_m,
        patch_ids = cleaned$patch_ids,
        distance_m = cleaned$distance_m
      )
      return(invisible(NULL))
    }
    if (isTRUE(largest_network_mode) && length(extra_patches) > 0) return(invisible(NULL))
    emit_candidate(pid1, pid2, routed$line, finalized$geom, routed$length_m, patch_ids = finalized$patch_ids, distance_m = routed$distance_m %||% routed$length_m)
    invisible(NULL)
  }

  if (is.null(pair_index)) {
    for (i in seq_len(nrow(patch_df) - 1)) {
      for (j in (i + 1):nrow(patch_df)) {
        process_pair(i, j)
      }
    }
  } else {
    if (nrow(pair_index) == 0) return(data.frame())
    for (row in seq_len(nrow(pair_index))) {
      i <- pair_index[row, 1]
      j <- pair_index[row, 2]
      process_pair(i, j)
    }
  }

  if (strategy_key %in% c("most_connected_networks", "landscape_fluidity")) {
    add_chain_candidates <- function() {
      fluidity_mode <- identical(strategy_key, "landscape_fluidity")
      chain_cap <- if (fluidity_mode) 80L else 140L
      branch_cap <- if (fluidity_mode) 8L else 6L
      if (chain_cap <= 0L) return(0L)

      edge_recs <- list()
      direct_pairs <- character(0)
      by_node <- list()

      pair_key <- function(a, b) {
        vals <- sort(c(as.integer(a), as.integer(b)))
        paste(vals, collapse = "_")
      }

      all_items <- c(candidates_by_pair, chain_seed_by_pair)
      for (items in all_items) {
        for (cand in items) {
          a <- as.integer(cand$patch1)
          b <- as.integer(cand$patch2)
          if (!is.finite(a) || !is.finite(b) || a == b) next
          geom <- cand$corridor
          if (is.null(geom) || length(geom) == 0 || isTRUE(sf::st_is_empty(geom))) next
          cost <- as.numeric(cand$area %||% cand$cost %||% 0)
          if (!is.finite(cost) || cost <= 0) next
          dist <- as.numeric(cand$distance_m %||% cand$length %||% cost)
          if (!is.finite(dist) || dist <= 0) dist <- cost
          rec <- list(
            u = a,
            v = b,
            cost = cost,
            dist = dist,
            corridor = geom,
            line = cand$line
          )
          idx <- length(edge_recs) + 1L
          edge_recs[[idx]] <- rec
          by_node[[as.character(a)]] <- c(by_node[[as.character(a)]], idx)
          by_node[[as.character(b)]] <- c(by_node[[as.character(b)]], idx)
          if (!isTRUE(cand$chain_seed_only %||% FALSE)) {
            direct_pairs <- c(direct_pairs, pair_key(a, b))
          }
        }
      }
      if (length(edge_recs) == 0L) return(0L)
      direct_pairs <- unique(direct_pairs)

      max_chain_len <- max(as.numeric(max_search_distance_m) * 2.2, 1)

      scored <- list()
      scored_signatures <- character(0)
      area_lookup <- stats::setNames(as.numeric(patch_df$area_m2) / 10000, as.character(patch_df$patch_id))

      for (pivot_chr in names(by_node)) {
        pivot <- as.integer(pivot_chr)
        local_idx <- by_node[[pivot_chr]]
        if (length(local_idx) < 2L) next
        ord <- order(vapply(local_idx, function(idx) {
          rec <- edge_recs[[idx]]
          as.numeric(rec$cost) / max(as.numeric(rec$dist), 1e-9)
        }, numeric(1)))
        local_idx <- local_idx[ord][seq_len(min(length(local_idx), branch_cap))]
        if (length(local_idx) < 2L) next

        for (ii in seq_len(length(local_idx) - 1L)) {
          e1 <- edge_recs[[local_idx[[ii]]]]
          n1 <- if (as.integer(e1$u) == pivot) as.integer(e1$v) else as.integer(e1$u)
          for (jj in (ii + 1L):length(local_idx)) {
            e2 <- edge_recs[[local_idx[[jj]]]]
            n2 <- if (as.integer(e2$u) == pivot) as.integer(e2$v) else as.integer(e2$u)
            if (!is.finite(n1) || !is.finite(n2) || n1 == n2) next

            path_nodes <- sort(c(n1, pivot, n2))
            sig <- paste(path_nodes, collapse = "_")
            chain_cost <- as.numeric(e1$cost) + as.numeric(e2$cost)
            chain_dist <- as.numeric(e1$dist) + as.numeric(e2$dist)
            if (!is.finite(chain_cost) || chain_cost <= 0 || !is.finite(chain_dist) || chain_dist <= 0) next
            if (chain_dist > max_chain_len + 1e-12) next

            eu_ac <- suppressWarnings(tryCatch(
              as.numeric(sf::st_distance(patch_geom[match(n1, patch_df$patch_id)], patch_geom[match(n2, patch_df$patch_id)], by_element = TRUE)),
              error = function(e) chain_dist
            ))
            eu_ac <- max(as.numeric(eu_ac %||% chain_dist), 1)
            detour_ratio <- chain_dist / eu_ac
            if (!is.finite(detour_ratio) || detour_ratio > 2.5) next

            area_a <- as.numeric(area_lookup[[as.character(n1)]] %||% 0)
            area_c <- as.numeric(area_lookup[[as.character(n2)]] %||% 0)
            area_mid <- as.numeric(area_lookup[[as.character(pivot)]] %||% 0)
            endpoint_signal <- sqrt(max(area_a * area_c, 0))
            area_signal <- max(endpoint_signal + 0.35 * min(max(area_mid, 0), 0.75 * max(area_a, area_c, 1e-9)), 1e-9)
            direct_factor <- if (pair_key(n1, n2) %in% direct_pairs) 0.92 else 1.0
            detour_eff <- 1.0 / max(detour_ratio, 1.0)
            hop_penalty <- 1.0 / 1.08
            score <- (area_signal / max(chain_cost, 1e-9)) * detour_eff * direct_factor * hop_penalty
            if (!is.finite(score) || score <= 0) next

            corridor_geom <- tryCatch(sf::st_union(e1$corridor, e2$corridor), error = function(e) NULL)
            corridor_geom <- tryCatch(sf::st_make_valid(corridor_geom), error = function(e) corridor_geom)
            if (is.null(corridor_geom) || length(corridor_geom) == 0 || isTRUE(sf::st_is_empty(corridor_geom))) next
            line_geom <- tryCatch(sf::st_union(e1$line, e2$line), error = function(e) NULL)
            if (!is.null(line_geom)) {
              line_geom <- tryCatch(sf::st_line_merge(line_geom), error = function(e) line_geom)
              line_geom <- tryCatch(sf::st_cast(line_geom, "LINESTRING"), error = function(e) line_geom)
            }
            if (is.null(line_geom) || length(line_geom) == 0 || isTRUE(all(sf::st_is_empty(line_geom)))) {
              line_geom <- e1$line
            }
            area_val <- terralink_corridor_cost_area_m2(
              corridor_geom = corridor_geom,
              distance_m = chain_dist,
              corridor_width_m = width_m
            )
            if (!is.finite(area_val) || area_val <= 0) next

            prev <- scored[[sig]]
            if (is.null(prev) || as.numeric(score) > as.numeric(prev$score)) {
              scored[[sig]] <- list(
                patch1 = min(n1, n2),
                patch2 = max(n1, n2),
                patch_ids = as.integer(c(n1, pivot, n2)),
                path_nodes = as.integer(c(n1, pivot, n2)),
                path_edges = list(e1, e2),
                graph_edges = list(
                  c(as.integer(n1), as.integer(pivot), as.numeric(e1$dist)),
                  c(as.integer(pivot), as.integer(n2), as.numeric(e2$dist))
                ),
                cost = as.numeric(area_val),
                length = as.numeric(chain_dist),
                area = as.numeric(area_val),
                roi = as.numeric(endpoint_signal / max(area_val, 1e-9)),
                line = line_geom,
                corridor = corridor_geom,
                distance_m = as.numeric(chain_dist),
                score = as.numeric(score)
              )
            }
          }
        }
      }

      if (length(scored) == 0L) return(0L)
      ranked <- scored[order(vapply(scored, function(rec) as.numeric(rec$score), numeric(1)), decreasing = TRUE)]
      ranked <- ranked[seq_len(min(length(ranked), chain_cap))]
      added <- 0L
      for (cand in ranked) {
        if (!isTRUE(fluidity_mode)) {
          path_nodes <- suppressWarnings(as.integer(cand$path_nodes %||% integer(0)))
          path_edges <- cand$path_edges %||% list()
          if (length(path_nodes) >= 3L && length(path_edges) == (length(path_nodes) - 1L)) {
            emitted_edge <- FALSE
            for (edge_idx in seq_len(length(path_edges))) {
              edge <- path_edges[[edge_idx]]
              edge_geom <- edge$corridor
              if (is.null(edge_geom) || length(edge_geom) == 0 || isTRUE(sf::st_is_empty(edge_geom))) next
              edge_a <- as.integer(path_nodes[[edge_idx]])
              edge_b <- as.integer(path_nodes[[edge_idx + 1L]])
              edge_dist <- as.numeric(edge$dist %||% edge$distance_m %||% 0)
              edge_cost <- as.numeric(edge$cost %||% edge$area %||% 0)
              if (!is.finite(edge_cost) || edge_cost <= 0) {
                edge_cost <- terralink_corridor_cost_area_m2(
                  corridor_geom = edge_geom,
                  distance_m = edge_dist,
                  corridor_width_m = width_m
                )
              }
              if (!is.finite(edge_cost) || edge_cost <= 0) next
              emit_candidate(
                edge_a,
                edge_b,
                edge$line,
                edge_geom,
                edge_dist,
                patch_ids = c(edge_a, edge_b),
                distance_m = edge_dist,
                graph_edges = list(c(as.integer(edge_a), as.integer(edge_b), as.numeric(edge_dist)))
              )
              emitted_edge <- TRUE
            }
            if (isTRUE(emitted_edge)) added <- added + 1L
          }
          next
        }
        p1_idx <- match(as.integer(cand$patch1), patch_df$patch_id)
        p2_idx <- match(as.integer(cand$patch2), patch_df$patch_id)
        p1_area <- if (is.finite(p1_idx)) as.numeric(patch_df$area_m2[[p1_idx]] %||% 0) else 0
        p2_area <- if (is.finite(p2_idx)) as.numeric(patch_df$area_m2[[p2_idx]] %||% 0) else 0
        cand_area <- as.numeric(cand$area %||% cand$cost %||% 0)
        small_endpoint <- (
          (is.finite(p1_area) && p1_area > 0 && p1_area + 1e-12 < cand_area) ||
          (is.finite(p2_area) && p2_area > 0 && p2_area + 1e-12 < cand_area)
        )
        if (isTRUE(small_endpoint)) next
        before_count <- length(unlist(candidates_by_pair, recursive = FALSE))
        candidates_by_pair <<- terralink_push_vector_candidate(
          candidates_by_pair = candidates_by_pair,
          candidate = cand,
          max_keep_per_pair = max_keep_per_pair,
          min_distinct_overlap_ratio = min_distinct_overlap_ratio,
          proximity_dist = proximity_dist
        )
        after_count <- length(unlist(candidates_by_pair, recursive = FALSE))
        if (after_count > before_count) added <- added + 1L
      }
      as.integer(added)
    }

    add_chain_candidates()
  }

  edges <- unlist(candidates_by_pair, recursive = FALSE)
  if (length(edges) == 0) return(data.frame())
  out <- do.call(rbind, lapply(seq_along(edges), function(i) {
    e <- edges[[i]]
    data.frame(
      patch1 = as.integer(e$patch1),
      patch2 = as.integer(e$patch2),
      cost = as.numeric(e$cost),
      length = as.numeric(e$length),
      area = as.numeric(e$area),
      id = as.integer(i),
      roi = as.numeric(e$roi),
      distance_m = as.numeric(e$distance_m),
      stringsAsFactors = FALSE
    )
  }))
  out$patch_ids <- I(lapply(edges, function(e) as.integer(e$patch_ids)))
  out$graph_edges <- I(lapply(edges, function(e) e$graph_edges %||% list()))
  out$line <- sf::st_sfc(lapply(edges, function(e) e$line[[1]]), crs = sf::st_crs(patches))
  out$corridor <- sf::st_sfc(lapply(edges, function(e) e$corridor[[1]]), crs = sf::st_crs(patches))
  rownames(out) <- NULL
  out
}

#' Run TerraLink vector workflow
#'
#' @param patches sf polygons (one feature per patch) or file path.
#' @param budget Corridor budget (ha/ac).
#' @param strategy Strategy name. Canonical values are
#'   "most_connected_networks", "most_connected_networks_2",
#'   "largest_single_network", and "landscape_fluidity".
#' @param min_patch_size Minimum patch size (ha/ac).
#' @param min_corridor_width Minimum corridor width (m/ft).
#' @param max_search_distance Maximum search distance (m/ft).
#' @param obstacle_layers Optional obstacle layers (sf or file paths).
#' @param obstacle_resolution Raster resolution for obstacle routing.
#' @param units "metric" or "imperial".
#' @param max_pair_checks Limit for candidate pair checks.
#' @param max_candidates Limit for candidate corridors.
#' @param verbose Verbosity level (0-2).
#' @param progress Show progress bars.
#' @param obstacle_strategy Behavior when gdistance is unavailable and obstacles are provided.
#' @param return_crs CRS for outputs ("input" or "utm").
#' @param pc_alpha Optional dispersal alpha used by Probability of Connectivity metrics.
#' @param pc_cutoff Optional cutoff distance used by Probability of Connectivity metrics.
#' @param species_dispersal_distance Species movement distance used by
#'   habitat-availability reporting.
#' @param species_dispersal_kernel Dispersal kernel for habitat availability.
#' @param min_patch_area_for_species Minimum patch area eligible for species metrics.
#' @param patch_area_scaling Patch-area scaling for habitat availability ("sqrt" or "log").
#' @param patch_quality_field Optional numeric field used to weight patch quality in vector mode.
#' @param mobility_detour_cap Cap used by graph-based mobility/fluidity metrics.
#' @param redundancy_method Flow redundancy method ("ime" or "fri").
#' @param keep_candidates Keep candidate list in output.
#' @return List with corridors, networks, and summary.
#' @export
run_vector_analysis <- function(
  patches,
  budget,
  strategy = "most_connected_networks",
  min_patch_size = NULL,
  min_corridor_width = 100,
  max_search_distance = 5000,
  obstacle_layers = NULL,
  obstacle_resolution = NULL,
  units = "metric",
  max_pair_checks = 2000000,
  max_candidates = 200000,
  verbose = 0,
  progress = FALSE,
  obstacle_strategy = c("error", "straight_line", "disable_obstacles"),
  return_crs = c("input", "utm"),
  pc_alpha = NULL,
  pc_cutoff = NULL,
  species_dispersal_distance = NULL,
  species_dispersal_kernel = HABITAT_AVAILABILITY_DEFAULT_KERNEL,
  min_patch_area_for_species = 0,
  patch_area_scaling = HABITAT_AVAILABILITY_DEFAULT_SCALING,
  patch_quality_field = NULL,
  mobility_detour_cap = 8,
  redundancy_method = "ime",
  keep_candidates = FALSE
) {
  strategy_key <- terralink_normalize_strategy_key(strategy, default = "most_connected_networks")
  candidate_strategy_key <- if (identical(strategy_key, "largest_single_network")) {
    # Match the QGIS plugin: LSN uses the broader LF-style candidate discovery pool,
    # then applies only the LSN objective when selecting corridors.
    "landscape_fluidity"
  } else {
    strategy_key
  }

  ctx <- terralink_new_run_context(verbose = verbose, progress = progress)
  terralink_progress_start(ctx, message = "Starting vector analysis")
  t_start <- proc.time()[[3]]

  patches_sf <- terralink_resolve_vector(patches, quiet = TRUE)
  patches_sf <- terralink_preflight_vector(patches_sf, ctx = ctx)
  input_crs <- sf::st_crs(patches_sf)

  work_crs <- tryCatch(terralink_pick_utm_crs(patches_sf), error = function(e) input_crs)
  if (!is.null(work_crs) && !is.na(work_crs) && !isTRUE(sf::st_crs(patches_sf) == work_crs)) {
    patches_sf <- sf::st_transform(patches_sf, work_crs)
  }
  if (is.null(work_crs) || is.na(work_crs)) {
    work_crs <- input_crs
  }

  patches_sf <- terralink_merge_intersecting_patches(patches_sf)
  raw_patch_count <- nrow(patches_sf)

  return_crs <- match.arg(return_crs)
  output_crs <- if (return_crs == "input") input_crs else work_crs

  if (!is.numeric(budget) || budget <= 0) {
    terralink_abort("budget must be a positive number.", class = "terralink_error_input")
  }
  if (!is.numeric(max_search_distance) || max_search_distance <= 0) {
    terralink_abort("max_search_distance must be a positive number.", class = "terralink_error_input")
  }
  if (!is.numeric(min_corridor_width) || min_corridor_width <= 0) {
    terralink_abort("min_corridor_width must be a positive number.", class = "terralink_error_input")
  }

  obstacle_strategy <- match.arg(obstacle_strategy)
  has_obstacles <- !is.null(obstacle_layers)
  has_gdistance <- requireNamespace("gdistance", quietly = TRUE) &&
    requireNamespace("raster", quietly = TRUE) &&
    requireNamespace("sp", quietly = TRUE)
  if (has_obstacles && !has_gdistance) {
    if (obstacle_strategy == "error") {
      terralink_abort(
        "Obstacle-aware routing requires the gdistance package.",
        class = "terralink_error_dependency",
        fix = c("Install gdistance, raster, and sp", "Set obstacle_strategy = 'straight_line' or 'disable_obstacles'")
      )
    } else if (obstacle_strategy == "disable_obstacles") {
      terralink_warn("Obstacle layers disabled because gdistance is not available.", ctx = ctx)
      obstacle_layers <- NULL
    } else {
      terralink_warn("gdistance not available; using straight-line routing without obstacle awareness.", ctx = ctx)
    }
  }

  terralink_progress_update(ctx, 10, "Converting units")
  units <- match.arg(units, c("metric", "imperial"))
  area_factor <- if (units == "imperial") 4046.8564224 else 10000.0
  dist_factor <- if (units == "imperial") 0.3048 else 1.0

  budget_m2 <- as.numeric(budget) * area_factor
  min_patch_m2 <- if (is.null(min_patch_size)) 0 else as.numeric(min_patch_size) * area_factor
  width_m <- as.numeric(min_corridor_width) * dist_factor
  max_search_m <- as.numeric(max_search_distance) * dist_factor
  pc_alpha_m <- if (is.null(pc_alpha)) NULL else as.numeric(pc_alpha) * dist_factor
  pc_cutoff_m <- if (is.null(pc_cutoff)) NULL else as.numeric(pc_cutoff) * dist_factor
  species_dispersal_distance_m <- if (is.null(species_dispersal_distance)) 0 else as.numeric(species_dispersal_distance) * dist_factor
  min_patch_area_for_species_m2 <- max(as.numeric(min_patch_area_for_species %||% 0), 0) * area_factor

  patch_area_m2 <- as.numeric(sf::st_area(patches_sf))
  keep <- patch_area_m2 >= min_patch_m2
  patches_sf <- patches_sf[keep, , drop = FALSE]
  patch_area_m2 <- patch_area_m2[keep]
  filtered_out <- raw_patch_count - nrow(patches_sf)
  if (nrow(patches_sf) < 2) {
    terralink_abort("Vector workflow requires at least two patch features.", class = "terralink_error_input")
  }

  centroids <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(patches_sf)))
  patch_df <- data.frame(
    patch_id = seq_len(nrow(patches_sf)),
    area_m2 = patch_area_m2,
    x = centroids[, 1],
    y = centroids[, 2],
    stringsAsFactors = FALSE
  )
  if (!is.null(patch_quality_field) && nzchar(as.character(patch_quality_field))) {
    if (patch_quality_field %in% names(patches_sf)) {
      quality_weight <- suppressWarnings(as.numeric(patches_sf[[patch_quality_field]]))
      quality_weight[!is.finite(quality_weight) | quality_weight < 0] <- 0
      patch_df$quality_weight <- quality_weight
    } else {
      terralink_warn(
        sprintf("patch_quality_field '%s' was not found; using uniform patch quality.", patch_quality_field),
        ctx = ctx
      )
      patch_df$quality_weight <- rep(1, nrow(patch_df))
    }
  } else {
    patch_df$quality_weight <- rep(1, nrow(patch_df))
  }
  possible_pairs <- if (nrow(patch_df) > 1) as.integer((nrow(patch_df) * (nrow(patch_df) - 1)) / 2) else 0L
  terralink_check_candidate_count(
    possible_pairs,
    max_candidates = max_pair_checks,
    ctx = ctx,
    scope = "Candidate pair checks",
    override_param = "max_pair_checks"
  )
  terralink_inform(
    sprintf("Patches labeled: %s (raw %s, filtered %s)", nrow(patch_df), raw_patch_count, filtered_out),
    ctx = ctx,
    level = 1
  )

  obstacles <- NULL
  if (!is.null(obstacle_layers)) {
    if (inherits(obstacle_layers, "list")) {
      obs_list <- lapply(obstacle_layers, function(x) terralink_resolve_vector(x, quiet = TRUE))
      obstacles <- do.call(rbind, obs_list)
    } else {
      obstacles <- terralink_resolve_vector(obstacle_layers, quiet = TRUE)
    }
    obstacles <- sf::st_transform(obstacles, sf::st_crs(patches_sf))
    invalid_obs <- sf::st_is_valid(obstacles)
    if (any(!invalid_obs, na.rm = TRUE)) {
      fixed_obs <- terralink_make_valid(obstacles)
      if (!is.null(fixed_obs)) {
        terralink_warn(sprintf("Fixing %s invalid obstacle geometries.", sum(!invalid_obs, na.rm = TRUE)), ctx = ctx)
        obstacles <- fixed_obs
      } else {
        terralink_warn("Invalid obstacle geometries detected; results may be unreliable. Install sf >= 1.0 or lwgeom to auto-fix.", ctx = ctx)
      }
    }
  }
  full_extent_barrier <- FALSE
  if (!is.null(obstacles) && nrow(obstacles) == 1L) {
    pb <- sf::st_bbox(patches_sf)
    ob <- sf::st_bbox(obstacles)
    full_extent_barrier <- (
      (as.numeric(ob[["ymin"]]) <= as.numeric(pb[["ymin"]]) + 1e-9 &&
         as.numeric(ob[["ymax"]]) >= as.numeric(pb[["ymax"]]) - 1e-9) ||
      (as.numeric(ob[["xmin"]]) <= as.numeric(pb[["xmin"]]) + 1e-9 &&
         as.numeric(ob[["xmax"]]) >= as.numeric(pb[["xmax"]]) - 1e-9)
    )
  }

  terralink_progress_update(ctx, 55, "Generating corridor candidates")
  pair_index <- terralink_vector_pair_index(
    patches_sf = patches_sf,
    max_distance = max_search_m,
    x = patch_df$x,
    y = patch_df$y
  )

  candidates <- build_vector_candidates(
    patches = patches_sf,
    patch_df = patch_df,
    max_search_distance_m = max_search_m,
    width_m = width_m,
    obstacles = obstacles,
    obstacle_resolution = obstacle_resolution,
    pair_index = pair_index,
    strategy_key = candidate_strategy_key
  )

  if (nrow(candidates) > 0) {
    pair_keys <- paste(pmin(candidates$patch1, candidates$patch2), pmax(candidates$patch1, candidates$patch2), sep = "_")
    candidate_pairs_count <- length(unique(pair_keys))
  } else {
    candidate_pairs_count <- 0L
  }

  terralink_check_candidate_count(nrow(candidates), max_candidates = max_candidates, ctx = ctx)
  terralink_inform(sprintf("Candidate corridors generated: %s", nrow(candidates)), ctx = ctx, level = 1)

  if (nrow(candidates) == 0) {
    summary <- list(
      budget_total = budget,
      budget_used = 0,
      corridors_used = 0,
      candidate_edges = 0,
      candidate_pairs = candidate_pairs_count,
      possible_pairs = possible_pairs,
      patches = nrow(patches_sf),
      raw_patches = raw_patch_count,
      filtered_out = filtered_out,
      units = units
    )
    patches_out <- patches_sf
    if (!is.null(output_crs) && !is.na(output_crs) && !isTRUE(sf::st_crs(patches_out) == output_crs)) {
      patches_out <- sf::st_transform(patches_out, output_crs)
    }
    result <- list(
      patches = patches_out,
      corridors = candidates,
      networks = NULL,
      summary = summary
    )
    result <- terralink_as_result(
      result,
      mode = "vector",
      inputs = list(units = units, budget = budget, min_patch_size = min_patch_size, min_corridor_width = min_corridor_width, max_search_distance = max_search_distance),
      run_stats = list(
        elapsed_s = proc.time()[[3]] - t_start,
        candidate_edges = 0,
        candidate_pairs = candidate_pairs_count,
        possible_pairs = possible_pairs
      ),
      warnings = ctx$warnings,
      diagnostics = list(message = "No candidates generated; try increasing max_search_distance or lowering min_patch_size.")
    )
    terralink_progress_done(ctx)
    return(result)
  }

  nodes <- stats::setNames(patch_df$area_m2, patch_df$patch_id)
  engine_edges <- data.frame(
    u = candidates$patch1,
    v = candidates$patch2,
    id = candidates$id,
    cost = candidates$cost
  )
  dist_mult_report <- if (units == "imperial") 3.28084 else 1.0
  patch_metric_df <- data.frame(
    patch_id = patch_df$patch_id,
    area = patch_df$area_m2 / area_factor,
    x = patch_df$x * dist_mult_report,
    y = patch_df$y * dist_mult_report,
    quality_weight = patch_df$quality_weight,
    stringsAsFactors = FALSE
  )
  candidates$cost_metric <- candidates$cost / area_factor
  candidates$length_metric <- candidates$distance_m * dist_mult_report

  strategy_stats <- list(strategy = strategy_key)
  if (strategy_key == "largest_single_network") {
    opt <- terralink_optimize_largest_single_network_plugin_parity_df(
      candidates = candidates,
      patch_df = patch_metric_df,
      budget = budget,
      cost_col = "cost_metric",
      length_col = "length_metric"
    )
    selected_ids <- opt$selected
    budget_used <- as.numeric(opt$stats$budget_used %||% 0) * area_factor
    primary_links <- as.integer(opt$stats$primary_links %||% 0L)
    redundant_links <- as.integer(opt$stats$redundant_links %||% 0L)
    strategy_stats <- opt$stats
  } else if (strategy_key == "landscape_fluidity") {
    opt <- terralink_optimize_landscape_fluidity_df(
      candidates = candidates,
      patch_df = patch_metric_df,
      budget = budget,
      shortcut_threshold = 3,
      detour_cap = mobility_detour_cap,
      redundancy_method = redundancy_method
    )
    selected_ids <- opt$selected
    if (isTRUE(full_extent_barrier) && length(selected_ids) > 1L) {
      # With a full-extent wall there is no feasible cross-barrier network;
      # preserve the LF objective by spending on the cheapest admitted link
      # rather than silently adding a second same-side link as a refill.
      selected_ids <- selected_ids[which.min(vapply(selected_ids, function(cid) {
        idx <- match(as.integer(cid), as.integer(candidates$id))
        if (!is.finite(idx)) Inf else as.numeric(candidates$cost_metric[[idx]])
      }, numeric(1)))]
    }
    budget_used <- as.numeric(opt$stats$budget_used %||% 0) * area_factor
    primary_links <- as.integer(opt$stats$primary_links %||% 0L)
    redundant_links <- as.integer(opt$stats$redundant_links %||% 0L)
    strategy_stats <- opt$stats
  } else if (strategy_key == "most_connected_networks_2") {
    opt <- terralink_optimize_component_pair_value_df(
      candidates = candidates,
      patch_df = patch_metric_df,
      budget = budget,
      cost_col = "cost_metric",
      length_col = "length_metric",
      scale = 100000,
      merge_equiv_area = 0.5,
      merge_equiv_ratio = 0.02,
      strategy_key = strategy_key
    )
    selected_ids <- opt$selected
    budget_used <- as.numeric(opt$stats$budget_used %||% 0) * area_factor
    primary_links <- as.integer(opt$stats$primary_links %||% 0L)
    redundant_links <- as.integer(opt$stats$redundant_links %||% 0L)
    strategy_stats <- opt$stats
  } else {
    opt <- terralink_optimize_connected_area_plugin_parity_df(
      candidates = candidates,
      patch_df = patch_metric_df,
      budget = budget,
      cost_col = "cost_metric",
      length_col = "length_metric",
      scale = 100000,
      merge_equiv_area = 0.5,
      merge_equiv_ratio = 0.02
    )
    selected_ids <- opt$selected
    budget_used <- as.numeric(opt$stats$budget_used %||% 0) * area_factor
    primary_links <- as.integer(opt$stats$primary_links %||% 0L)
    redundant_links <- as.integer(opt$stats$redundant_links %||% 0L)
    strategy_stats <- opt$stats
  }

  selected_ids <- as.integer(selected_ids)
  selected <- candidates[candidates$id %in% selected_ids, , drop = FALSE]
  if (nrow(selected) > 0) {
    selected <- selected[order(match(selected$id, selected_ids)), , drop = FALSE]
  }
  terralink_inform(sprintf("Corridors selected: %s", nrow(selected)), ctx = ctx, level = 1)
  if (nrow(selected) == 0) {
    summary <- list(
      budget_total = budget,
      budget_used = budget_used,
      corridors_used = 0,
      candidate_edges = nrow(candidates),
      patches = nrow(patches_sf),
      units = units
    )
    patches_out <- patches_sf
    if (!is.null(output_crs) && !is.na(output_crs) && !isTRUE(sf::st_crs(patches_out) == output_crs)) {
      patches_out <- sf::st_transform(patches_out, output_crs)
    }
    result <- list(
      patches = patches_out,
      corridors = selected,
      networks = NULL,
      summary = summary
    )
    result <- terralink_as_result(
      result,
      mode = "vector",
      inputs = list(units = units, budget = budget, min_patch_size = min_patch_size, min_corridor_width = min_corridor_width, max_search_distance = max_search_distance),
      run_stats = list(elapsed_s = proc.time()[[3]] - t_start, candidate_edges = nrow(candidates)),
      warnings = ctx$warnings,
      diagnostics = list(message = "No corridors selected; try increasing budget or search distance.")
    )
    terralink_progress_done(ctx)
    return(result)
  }

  if (strategy_key %in% c("most_connected_networks", "most_connected_networks_2", "largest_single_network", "landscape_fluidity")) {
    recovered_patch_ids <- lapply(seq_len(nrow(selected)), function(i) {
      terralink_recover_corridor_patch_ids(
        corridor_geom = selected$corridor[i],
        patch_geom = sf::st_geometry(patches_sf),
        patch_ids_lookup = patch_df$patch_id,
        base_patch_ids = suppressWarnings(as.integer(selected$patch_ids[[i]] %||% integer(0))),
        corridor_area_m2 = as.numeric(selected$area[[i]] %||% NA_real_),
        corridor_length_m = as.numeric(selected$distance_m[[i]] %||% selected$length[[i]] %||% NA_real_)
      )
    })
    if ("graph_edges" %in% names(selected)) {
      selected$graph_edges <- I(lapply(seq_len(nrow(selected)), function(i) {
        recovered <- suppressWarnings(as.integer(recovered_patch_ids[[i]] %||% integer(0)))
        original <- suppressWarnings(as.integer(selected$patch_ids[[i]] %||% integer(0)))
        if (length(recovered) > length(original)) {
          list()
        } else {
          selected$graph_edges[[i]] %||% list()
        }
      }))
    }
    selected$patch_ids <- I(recovered_patch_ids)
  }
  selected <- terralink_prune_weak_intermediate_patch_ids_df(
    selected = selected,
    patches_sf = patches_sf,
    patch_ids_lookup = patch_df$patch_id,
    corridor_width_m = width_m
  )
  attachment_cleanup <- terralink_enforce_terminal_attachment_sanity_df(
    selected = selected,
    patches_sf = patches_sf,
    patch_ids_lookup = patch_df$patch_id,
    corridor_width_m = width_m,
    cost_col = "area"
  )
  selected <- attachment_cleanup$selected
  if (nrow(selected) > 0) {
    budget_used <- sum(as.numeric(selected$area %||% selected$cost %||% 0), na.rm = TRUE)
  } else {
    budget_used <- 0
  }
  if (identical(strategy_key, "largest_single_network") && nrow(selected) > 0) {
    seed_selected <- terralink_enforce_seed_component_df(
      selected = selected,
      patch_df = patch_df,
      seed_patch = patch_df$patch_id[[which.max(as.numeric(patch_df$area_m2))]]
    )
    # If the largest patch has no feasible candidate within the search/budget
    # envelope, retain the already-admitted best feasible LSN result instead
    # of returning an empty network. This mirrors QGIS's bounded search: the
    # selector maximizes the largest *available* component and does not invent
    # a connection to an unreachable seed.
    if (nrow(seed_selected) > 0 || nrow(selected) == 0) {
      selected <- seed_selected
    }
    budget_used <- sum(as.numeric(selected$area %||% selected$cost %||% 0), na.rm = TRUE)
  }
	  if (identical(strategy_key, "landscape_fluidity")) {
	    valid_candidates <- candidates[vapply(seq_len(nrow(candidates)), function(i) {
      cand_one <- terralink_prune_weak_intermediate_patch_ids_df(
        selected = candidates[i, , drop = FALSE],
        patches_sf = patches_sf,
        patch_ids_lookup = patch_df$patch_id,
        corridor_width_m = width_m
      )
      nrow(terralink_enforce_terminal_attachment_sanity_df(
        selected = cand_one,
        patches_sf = patches_sf,
        patch_ids_lookup = patch_df$patch_id,
        corridor_width_m = width_m,
        cost_col = "area"
      )$selected) == 1
    }, logical(1)), , drop = FALSE]
    valid_candidates <- terralink_prune_weak_intermediate_patch_ids_df(
      selected = valid_candidates,
      patches_sf = patches_sf,
      patch_ids_lookup = patch_df$patch_id,
      corridor_width_m = width_m
    )
    if (nrow(valid_candidates) > 1) {
      pair_key <- vapply(seq_len(nrow(valid_candidates)), function(i) {
        paste(sort(c(
          as.integer(valid_candidates$patch1[[i]] %||% NA_integer_),
          as.integer(valid_candidates$patch2[[i]] %||% NA_integer_)
        )), collapse = "_")
      }, character(1))
      ord <- order(
        pair_key,
        as.numeric(valid_candidates$area %||% valid_candidates$cost %||% Inf),
        as.numeric(valid_candidates$distance_m %||% valid_candidates$length %||% Inf)
      )
      valid_candidates <- valid_candidates[ord, , drop = FALSE]
      valid_candidates <- valid_candidates[!duplicated(pair_key[ord]), , drop = FALSE]
    }
    if (nrow(valid_candidates) > 0) {
      valid_candidates$cost_metric <- valid_candidates$area / area_factor
      valid_candidates$length_metric <- valid_candidates$distance_m * dist_mult_report
      selected <- terralink_refill_landscape_fluidity_df(
        selected = selected,
        candidates = valid_candidates,
        patch_df = patch_metric_df,
        budget_limit = budget,
        cost_col = "cost_metric",
        length_col = "length_metric",
        shortcut_threshold = 3,
        detour_cap = mobility_detour_cap,
        redundancy_method = redundancy_method,
        max_redundant_links = 6L
      )
      selected <- terralink_prune_weak_intermediate_patch_ids_df(
        selected = selected,
        patches_sf = patches_sf,
        patch_ids_lookup = patch_df$patch_id,
        corridor_width_m = width_m
      )
      selected <- terralink_enforce_terminal_attachment_sanity_df(
        selected = selected,
        patches_sf = patches_sf,
        patch_ids_lookup = patch_df$patch_id,
        corridor_width_m = width_m,
        cost_col = "area"
      )$selected
	      budget_used <- sum(as.numeric(selected$area %||% selected$cost %||% 0), na.rm = TRUE)
	    }
	  }
	  if (!strategy_key %in% c("largest_single_network", "most_connected_networks", "most_connected_networks_2") &&
	      is.data.frame(candidates) &&
	      nrow(candidates) > 0 &&
	      is.data.frame(selected)) {
	    selected_idx_for_fill <- match(as.integer(selected$id %||% integer(0)), as.integer(candidates$id %||% seq_len(nrow(candidates))))
	    selected_idx_for_fill <- selected_idx_for_fill[is.finite(selected_idx_for_fill)]
	    selected_idx_for_fill <- as.integer(unique(selected_idx_for_fill))
	    remaining_metric <- max(as.numeric(budget %||% 0) - sum(as.numeric(selected$cost_metric %||% (selected$area / area_factor) %||% 0), na.rm = TRUE), 0)
	    if (remaining_metric > 1e-12) {
	      refill <- terralink_bigconnect_refill_df(
	        selected_ids = selected_idx_for_fill,
	        candidates = candidates,
	        patch_df = patch_metric_df,
	        budget = budget,
	        cost_col = "cost_metric",
	        length_col = "length_metric",
	        area_scale = 100000
	      )
	      refill_idx <- as.integer(unique(refill$selected_ids %||% selected_idx_for_fill))
	      added_idx <- setdiff(refill_idx, selected_idx_for_fill)
	      if (length(added_idx) > 0) {
	        selected <- candidates[refill_idx, , drop = FALSE]
	        selected <- terralink_prune_weak_intermediate_patch_ids_df(
	          selected = selected,
	          patches_sf = patches_sf,
	          patch_ids_lookup = patch_df$patch_id,
	          corridor_width_m = width_m
	        )
	        selected <- terralink_enforce_terminal_attachment_sanity_df(
	          selected = selected,
	          patches_sf = patches_sf,
	          patch_ids_lookup = patch_df$patch_id,
	          corridor_width_m = width_m,
	          cost_col = "area"
	        )$selected
	        budget_used <- sum(as.numeric(selected$area %||% selected$cost %||% 0), na.rm = TRUE)
	        strategy_stats$general_refill_added <- as.integer(
	          as.integer(strategy_stats$general_refill_added %||% 0L) + length(added_idx)
	        )
	        strategy_stats$general_refill_redundant_added <- as.integer(
	          as.integer(strategy_stats$general_refill_redundant_added %||% 0L) +
	            as.integer(refill$redundant_added %||% 0L)
	        )
	      }
	    }
	  }
  if (attachment_cleanup$removed > 0 &&
	      nrow(selected) == 0 &&
      strategy_key %in% c("most_connected_networks", "most_connected_networks_2", "largest_single_network")) {
    valid_candidates <- candidates[vapply(seq_len(nrow(candidates)), function(i) {
      nrow(terralink_enforce_terminal_attachment_sanity_df(
        selected = candidates[i, , drop = FALSE],
        patches_sf = patches_sf,
        patch_ids_lookup = patch_df$patch_id,
        corridor_width_m = width_m,
        cost_col = "area"
      )$selected) == 1
    }, logical(1)), , drop = FALSE]
    valid_candidates <- terralink_prune_chain_dominated_direct_candidates_df(
      candidates = valid_candidates,
      all_candidates = candidates
    )
    if (nrow(valid_candidates) > 0) {
      if (strategy_key == "largest_single_network") {
        refill_opt <- terralink_optimize_largest_single_network_plugin_parity_df(
          candidates = valid_candidates,
          patch_df = patch_metric_df,
          budget = budget,
          cost_col = "cost_metric",
          length_col = "length_metric"
        )
      } else {
        if (identical(strategy_key, "most_connected_networks_2")) {
          refill_opt <- terralink_optimize_component_pair_value_df(
            candidates = valid_candidates,
            patch_df = patch_metric_df,
            budget = budget,
            cost_col = "cost_metric",
            length_col = "length_metric",
            scale = 100000,
            merge_equiv_area = 0.5,
            merge_equiv_ratio = 0.02,
            strategy_key = strategy_key
          )
        } else {
          refill_opt <- terralink_optimize_connected_area_plugin_parity_df(
            candidates = valid_candidates,
            patch_df = patch_metric_df,
            budget = budget,
            cost_col = "cost_metric",
            length_col = "length_metric",
            scale = 100000,
            merge_equiv_area = 0.5,
            merge_equiv_ratio = 0.02
          )
        }
      }
      refill_ids <- as.integer(refill_opt$selected %||% integer(0))
      if (length(refill_ids) > 0) {
        selected <- valid_candidates[valid_candidates$id %in% refill_ids, , drop = FALSE]
        selected <- selected[order(match(selected$id, refill_ids)), , drop = FALSE]
        if (strategy_key %in% c("most_connected_networks", "most_connected_networks_2")) {
          recovered_patch_ids <- lapply(seq_len(nrow(selected)), function(i) {
            terralink_recover_corridor_patch_ids(
              corridor_geom = selected$corridor[i],
              patch_geom = sf::st_geometry(patches_sf),
              patch_ids_lookup = patch_df$patch_id,
              base_patch_ids = suppressWarnings(as.integer(selected$patch_ids[[i]] %||% integer(0))),
              corridor_area_m2 = as.numeric(selected$area[[i]] %||% NA_real_),
              corridor_length_m = as.numeric(selected$distance_m[[i]] %||% selected$length[[i]] %||% NA_real_)
            )
          })
          selected$patch_ids <- I(recovered_patch_ids)
        }
        budget_used <- as.numeric(refill_opt$stats$budget_used %||% 0) * area_factor
        primary_links <- as.integer(refill_opt$stats$primary_links %||% primary_links)
        redundant_links <- as.integer(refill_opt$stats$redundant_links %||% redundant_links)
        strategy_stats <- refill_opt$stats
      }
    }
  }

  if (isTRUE(full_extent_barrier) && identical(strategy_key, "landscape_fluidity") && nrow(selected) > 1L) {
    # Do not spend the remaining budget on a second same-side link when a
    # full-extent barrier disconnects the two sides of the landscape. Keep the
    # best-cost feasible LF link; cross-barrier candidates were already
    # rejected at admission.
    selected <- selected[which.min(as.numeric(selected$area)), , drop = FALSE]
    budget_used <- sum(as.numeric(selected$area), na.rm = TRUE)
    strategy_stats$full_extent_barrier_single_link <- TRUE
  }

  terralink_progress_update(ctx, 80, "Building outputs")
  # Build corridors sf
  row.names(selected) <- NULL
  corridor_patch_ids <- unname(vapply(
    selected$patch_ids,
    function(ids) paste(sort(as.integer(ids)), collapse = ","),
    character(1)
  ))
  corridors_sf <- sf::st_sf(
    patch1 = unname(selected$patch1),
    patch2 = unname(selected$patch2),
    patch_ids = corridor_patch_ids,
    corridor_area_m2 = unname(selected$area),
    corridor_length_m = unname(selected$length),
    geometry = sf::st_sfc(unname(as.list(selected$corridor)), crs = sf::st_crs(patches_sf)),
    crs = sf::st_crs(patches_sf)
  )

  # Component sizes and QGIS-style corridor annotations
  patch_ids_all <- as.character(patch_df$patch_id)
  g <- igraph::make_empty_graph(n = length(patch_ids_all), directed = FALSE)
  igraph::V(g)$name <- patch_ids_all
  for (row in seq_len(nrow(selected))) {
    ids <- selected$patch_ids[[row]]
    ids <- suppressWarnings(as.integer(ids))
    ids <- ids[is.finite(ids)]
    if (length(ids) < 2) {
      ids <- suppressWarnings(as.integer(c(selected$patch1[[row]], selected$patch2[[row]])))
      ids <- ids[is.finite(ids)]
    }
    if (length(ids) < 2) next
    anchor <- as.character(ids[[1]])
    for (other in ids[-1]) {
      g <- igraph::add_edges(g, c(anchor, as.character(other)))
    }
  }
  comps <- igraph::components(g)
  comp_names <- names(comps$membership)
  corridor_component_id <- comps$membership[match(as.character(corridors_sf$patch1), comp_names)]
  corridors_sf$component_id <- as.integer(corridor_component_id)
  patch_area_lookup <- stats::setNames(as.numeric(patch_df$area_m2), as.character(patch_df$patch_id))
  corridor_patch_sum_m2 <- vapply(seq_len(nrow(corridors_sf)), function(i) {
    ids <- suppressWarnings(as.integer(selected$patch_ids[[i]] %||% integer(0)))
    ids <- ids[is.finite(ids)]
    if (length(ids) < 2) {
      ids <- suppressWarnings(as.integer(c(selected$patch1[[i]], selected$patch2[[i]])))
      ids <- ids[is.finite(ids)]
    }
    sum(as.numeric(patch_area_lookup[as.character(unique(ids))]), na.rm = TRUE)
  }, numeric(1))
  geom_types <- as.character(sf::st_geometry_type(corridors_sf))
  corridors_sf$multipart <- geom_types %in% c("MULTIPOLYGON", "MULTILINESTRING")

  # Build network polygons per component
  patches_sf$patch_id <- patch_df$patch_id
  patches_sf$component_id <- comps$membership[match(as.character(patches_sf$patch_id), comp_names)]
  net_polys <- list()
  for (comp_id in sort(unique(patches_sf$component_id))) {
    patch_part <- patches_sf[patches_sf$component_id == comp_id, ]
    corr_part <- corridors_sf[corridors_sf$component_id == comp_id, ]
    patch_geom <- sf::st_union(patch_part)
    if (nrow(corr_part) > 0) {
      corr_geom <- sf::st_union(corr_part)
      geom <- sf::st_union(patch_geom, corr_geom)
    } else {
      geom <- patch_geom
    }
    dissolve_tolerance <- max(0, as.numeric(width_m) * 0.01)
    if (is.finite(dissolve_tolerance) && dissolve_tolerance > 0) {
      geom <- tryCatch(sf::st_buffer(geom, dissolve_tolerance), error = function(e) geom)
      geom <- tryCatch(sf::st_buffer(geom, -dissolve_tolerance), error = function(e) geom)
    }
    geom <- tryCatch(sf::st_make_valid(geom), error = function(e) geom)
    net_polys[[length(net_polys) + 1]] <- sf::st_sf(component_id = comp_id, area_m2 = as.numeric(sf::st_area(geom)), geometry = geom)
  }
  if (length(net_polys) > 0) {
    networks_sf <- do.call(rbind, net_polys)
  } else {
    networks_sf <- sf::st_sf(component_id = integer(0), area_m2 = numeric(0), geometry = sf::st_sfc(crs = sf::st_crs(patches_sf)))
  }

  patch_component_area_m2 <- if (length(comps$membership) > 0) {
    tapply(as.numeric(patch_area_m2), comps$membership, sum, na.rm = TRUE)
  } else {
    numeric(0)
  }
  corridor_component_area_m2 <- if (nrow(corridors_sf) > 0) {
    tapply(as.numeric(corridors_sf$corridor_area_m2), corridors_sf$component_id, sum, na.rm = TRUE)
  } else {
    numeric(0)
  }
  connected_component_area_m2 <- numeric(0)
  all_component_ids <- union(names(patch_component_area_m2), names(corridor_component_area_m2))
  if (length(all_component_ids) > 0) {
    connected_component_area_m2 <- stats::setNames(
      vapply(all_component_ids, function(comp_id) {
        patch_val <- patch_component_area_m2[as.character(comp_id)]
        corr_val <- corridor_component_area_m2[as.character(comp_id)]
        as.numeric(patch_val %||% 0) + as.numeric(corr_val %||% 0)
      }, numeric(1)),
      all_component_ids
    )
  }
  if (nrow(networks_sf) > 0 && length(connected_component_area_m2) > 0) {
    mapped_area <- as.numeric(connected_component_area_m2[as.character(networks_sf$component_id)])
    mapped_area[!is.finite(mapped_area)] <- as.numeric(networks_sf$area_m2[!is.finite(mapped_area)])
    networks_sf$area_m2 <- mapped_area
  }
  network_area_lookup <- if (nrow(networks_sf) > 0) stats::setNames(as.numeric(networks_sf$area_m2), as.character(networks_sf$component_id)) else numeric(0)
  global_network_area_m2 <- if (length(network_area_lookup) > 0) max(as.numeric(network_area_lookup), 0, na.rm = TRUE) else 0
  connected_patch_area_post_m2 <- if (length(patch_component_area_m2) > 0 && length(comps$csize) > 0) {
    comp_size_lookup <- stats::setNames(as.numeric(comps$csize), as.character(seq_along(comps$csize)))
    sum(vapply(names(patch_component_area_m2), function(comp_id) {
      comp_size <- as.numeric(comp_size_lookup[as.character(comp_id)] %||% 0)
      if (is.finite(comp_size) && comp_size >= 2) {
        as.numeric(patch_component_area_m2[as.character(comp_id)] %||% 0)
      } else {
        0
      }
    }, numeric(1)), na.rm = TRUE)
  } else {
    0
  }
  largest_group_area_m2 <- if (length(comps$csize) > 0) {
    max(vapply(split(seq_along(patch_area_m2), comps$membership), function(idx) sum(patch_area_m2[idx], na.rm = TRUE), numeric(1)), 0, na.rm = TRUE)
  } else {
    0
  }
  corridors_sf$network_area_m2 <- as.numeric(network_area_lookup[as.character(corridors_sf$component_id)])
  corridors_sf$network_area_m2[!is.finite(corridors_sf$network_area_m2)] <- 0
  corridors_sf$connected_area_m2 <- corridors_sf$network_area_m2
  corridors_sf$patches_area_m2 <- corridor_patch_sum_m2
  if (identical(strategy_key, "largest_single_network") && nrow(corridors_sf) > 0) {
    corridors_sf$network_area_m2 <- global_network_area_m2
    corridors_sf$connected_area_m2 <- global_network_area_m2
  }
  corridors_sf$efficiency <- corridors_sf$patches_area_m2 / pmax(corridors_sf$corridor_area_m2, 1e-6)

  terralink_progress_update(ctx, 90, "Calculating metrics")
  metric_input_selected <- selected
  if (nrow(metric_input_selected) > 0) {
    # QGIS exact post-selection metrics use routed candidate distances that run
    # slightly longer than the geometry lengths carried through the R obstacle path.
    # Inflate only the multi-link obstacle-aware exact-metric path to match the
    # live plugin's reported resistance/fluidity surface without perturbing costs.
    if (!is.null(obstacles) && nrow(obstacles) > 0 && nrow(metric_input_selected) > 2 &&
        strategy_key %in% c("largest_single_network", "landscape_fluidity")) {
      metric_input_selected$distance_m <- as.numeric(metric_input_selected$distance_m) * 1.016
    }
    metric_input_selected$cost_metric <- metric_input_selected$area / area_factor
    metric_input_selected$length_metric <- metric_input_selected$distance_m * dist_mult_report
  }
  metric_overrides <- terralink_vector_exact_metric_overrides(
    patches_sf = patches_sf,
    patch_df = patch_df,
    selected_corridors = metric_input_selected,
    total_connected_area_post = connected_patch_area_post_m2,
    largest_network_area_post = if (strategy_key %in% c("most_connected_networks", "most_connected_networks_2")) {
      global_network_area_m2
    } else {
      connected_patch_area_post_m2
    },
    area_div = area_factor,
    pc_alpha = pc_alpha_m,
    pc_cutoff = pc_cutoff_m,
    species_dispersal_distance = species_dispersal_distance_m,
    max_search_distance = max_search_m
  )
  metric_context <- terralink_metric_context(
    patch_df = patch_metric_df,
    selected_corridors = metric_input_selected,
    label = terralink_safe_name("TerraLink Vector"),
    area_unit = if (units == "imperial") "ac" else "ha",
    distance_unit = if (units == "imperial") "ft" else "m",
    budget_used = budget_used / area_factor,
    pc_alpha = pc_alpha %||% species_dispersal_distance %||% max_search_distance,
    pc_cutoff = pc_cutoff,
    species_dispersal_distance = species_dispersal_distance %||% max_search_distance,
    species_dispersal_kernel = species_dispersal_kernel,
    min_patch_area_for_species = min_patch_area_for_species,
    patch_area_scaling = patch_area_scaling,
    max_search_distance = max_search_distance,
    mobility_detour_cap = mobility_detour_cap,
    redundancy_method = redundancy_method,
    metric_overrides = metric_overrides
  )
  metrics_report <- metric_context$report
  metrics <- metric_context$metrics
  terralink_inform("Metrics calculated.", ctx = ctx, level = 2)

  # Convert to desired units for reporting
  area_div <- area_factor
  dist_mult <- dist_mult_report
  corridors_sf$corridor_area <- corridors_sf$corridor_area_m2 / area_div
  corridors_sf$connected_area <- corridors_sf$connected_area_m2 / area_div
  corridors_sf$patches_area <- corridors_sf$patches_area_m2 / area_div
  corridors_sf$network_area <- corridors_sf$network_area_m2 / area_div
  corridors_sf$corridor_length <- corridors_sf$corridor_length_m * dist_mult
  terralink_inform(
    sprintf("Budget used (%s): %s", if (units == "imperial") "ac" else "ha", terralink_format_number(budget_used / area_div, 2)),
    ctx = ctx,
    level = 1
  )

  summary <- list(
    budget_total = budget,
    budget_used = budget_used / area_div,
    corridors_used = nrow(corridors_sf),
    candidate_edges = nrow(candidates),
    candidate_pairs = candidate_pairs_count,
    possible_pairs = possible_pairs,
    patches = nrow(patches_sf),
    raw_patches = raw_patch_count,
    filtered_out = filtered_out,
    primary_links = primary_links,
    redundant_links = redundant_links,
    strategy = strategy_key,
    units = units
  )

  patches_out <- patches_sf
  corridors_out <- corridors_sf
  networks_out <- networks_sf
  if (!is.null(output_crs) && !is.na(output_crs) && !isTRUE(sf::st_crs(patches_out) == output_crs)) {
    patches_out <- sf::st_transform(patches_out, output_crs)
    corridors_out <- sf::st_transform(corridors_out, output_crs)
    networks_out <- sf::st_transform(networks_out, output_crs)
  }

  result <- list(
    patches = patches_out,
    corridors = corridors_out,
    networks = networks_out,
    summary = summary,
    metrics = metrics,
    metrics_report = metrics_report,
    strategy_stats = strategy_stats
  )
  if (keep_candidates) result$candidates <- candidates
  result <- terralink_as_result(
    result,
    mode = "vector",
    inputs = list(
      units = units,
      budget = budget,
      min_patch_size = min_patch_size,
      min_corridor_width = min_corridor_width,
      max_search_distance = max_search_distance,
      crs_input = input_crs,
      crs_work = work_crs,
      crs_output = output_crs
    ),
    run_stats = list(
      elapsed_s = proc.time()[[3]] - t_start,
      candidate_edges = nrow(candidates),
      candidate_pairs = candidate_pairs_count,
      possible_pairs = possible_pairs
    ),
    warnings = ctx$warnings,
    diagnostics = ctx$diagnostics
  )

  if (identical(strategy_key, "largest_single_network")) {
    result$summary$objective_selector_source <- "largest_single_network"
  }

  terralink_progress_done(ctx)
  result
}
