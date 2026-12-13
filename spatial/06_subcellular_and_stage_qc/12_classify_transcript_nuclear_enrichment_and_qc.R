# Purpose: Classify transcript nuclear enrichment and generate subcellular QC figures.

# .libPaths(c("/home/fengtang/R/x86_64-pc-linux-gnu-library/4.3", .libPaths()))
library(arrow)
library(tidyverse)
library(sf)
library(Seurat)
library(ggrepel)
library(ggsci)
library(patchwork)
library(ggrastr)
library(ggnewscale)

options(future.globals.maxSize = 5 * 1024^3)

aged_parquet_dir <- file.path("/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249", "transcripts.parquet")
young_parquet_dir <- file.path("/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249", "transcripts.parquet")


stopifnot(file.exists(young_parquet_dir))
stopifnot(file.exists(aged_parquet_dir))

all_dirs <- c("aged" = aged_parquet_dir, "young" = young_parquet_dir)

# check column information in transcripts.parquet file
column_info <- imap(
  all_dirs,
  \(dir, type) {
    ds <- open_dataset(dir)
    nms <- names(schema(ds))
    xc <- case_when(
      "x" %in% nms ~ "x",
      "x_location" %in% nms ~ "x_location",
      .default = NULL
    )
    yc <- case_when(
      "y" %in% nms ~ "y",
      "y_location" %in% nms ~ "y_location",
      .default = NULL
    )
    zc <- case_when(
      "z" %in% nms ~ "z",
      "z_location" %in% nms ~ "z_location",
      .default = NULL
    )
    overlap <- if_else("overlaps_nucleus" %in% nms, "yes", "no")
    cat(
      str_glue(
        "{type}-列名自适应:\n",
        "x = {xc}\n",
        "y = {yc}\n",
        "z = {zc}\n",
        "overlaps_nucleus = {overlap}\n",
        "\n\n"
      )
    )
    return(c(xc, yc, zc))
  }
)

# load data
parquet_dt <- imap(
  all_dirs,
  ~ open_dataset(.x)
)

# rename columns for parquet data
parquet_dt <- map2(
  parquet_dt,
  column_info,
  \(ds, ci) {
    print(ci[3])
    ds %>%
      dplyr::rename(
        x = all_of(ci[1]),
        y = all_of(ci[2]),
      )
    # zloc = all_of(ci[3]))
  }
)

assigned_f <- rlang::expr(!(cell_id %in% c("UNASSIGNED", "-1")) & !is.na(cell_id))

# get the feature names
feats <- map(
  parquet_dt,
  ~ .x %>%
    distinct(feature_name) %>%
    collect() %>%
    pull(feature_name)
)

ctrl_pat <- "^(NegControl|UnassignedCodeword|DeprecatedCodeword|BLANK)"

gene_feats <- map(
  feats,
  ~ dplyr::setdiff(.x, grep(ctrl_pat, .x, value = T))
)

negp_feats <- map(
  feats,
  ~ grep("^NegControlProbe", .x, value = T)
)

# flag category
samp <- map(
  parquet_dt,
  ~ .x %>%
    dplyr::filter(qv >= 20) %>%
    head(10000) %>%
    collect()
)

fv <- map(
  samp,
  ~ unique(.x$overlaps_nucleus)
)

flag_cast <- map(
  fv,
  \(x) {
    if (is.numeric(x) || is.logical(x)) {
      "as.integer(overlaps_nucleus)"
    } else {
      "as.integer(as.logical(overlaps_nucleus))"
    }
  }
)

flag_mut <- map(
  flag_cast,
  ~ rlang::parse_expr(.x)
)

walk(
  flag_cast,
  ~ cat(str_glue("flag 转换表达式: {.x}\n", "\n"))
)

cell_dirs <- c(
  "aged" = "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249/cells.parquet",
  "young" = "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249/cells.parquet"
)

cells_df <- map(
  cell_dirs,
  ~ read_parquet(.x)
)

stopifnot(
  all(
    map_lgl(
      cells_df,
      ~ all(c("nucleus_area", "cell_area") %in% names(.x))
    )
  )
)

cells_df <- map(
  cells_df,
  ~ .x %>%
    dplyr::select(cell_id, nucleus_area, cell_area) %>%
    mutate(exp_frac = nucleus_area / cell_area)
)

nb_dirs <- c(
  "aged" = "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249/nucleus_boundaries.parquet",
  "young" = "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249/nucleus_boundaries.parquet"
)

nb <- map(
  nb_dirs,
  ~ read_parquet(.x)
)


# step 1 - QC
cell_nc <- map(
  names(parquet_dt),
  ~ parquet_dt[[.x]] %>%
    dplyr::filter(qv >= 20, feature_name %in% gene_feats[[.x]], !!assigned_f) %>%
    mutate(nuc_i = !!flag_mut[[.x]]) %>%
    group_by(cell_id) %>%
    summarise(n_nuc = sum(nuc_i, na.rm = T), n_tot = n(), .groups = "drop") %>%
    collect()
)
names(cell_nc) <- names(parquet_dt)

negp_nc <- map(
  names(parquet_dt),
  ~ parquet_dt[[.x]] %>%
    filter(qv >= 20, feature_name %in% negp_feats[[.x]], !!assigned_f) |>
    mutate(nuc_i = !!flag_mut[[.x]]) |>
    group_by(cell_id) |>
    summarise(n_nuc = sum(nuc_i, na.rm = TRUE), n_tot = n(), .groups = "drop") |>
    collect()
)
names(negp_nc) <- names(parquet_dt)

# demo genes gene x cell
demo_genes <- list(
  granulosa_b = c("Inha"),
  granulosa_c = c("Wt1", "Col11a1"),
  granulosa_a = c("Cyp19a1", "Inhbb")

)

demo_all <- map(
  gene_feats,
  ~ dplyr::intersect(unlist(demo_genes), .x)
)

gene_cell <- map(
  names(parquet_dt),
  ~ parquet_dt[[.x]] %>%
    dplyr::filter(qv >= 20, feature_name %in% demo_all[[.x]], !!assigned_f) %>%
    mutate(nuc_i = !!flag_mut[[.x]]) %>%
    group_by(cell_id, feature_name) %>%
    summarise(n_nuc = sum(nuc_i, na.rm = T), n_tot = n(), .groups = "drop") %>%
    collect()
)
names(gene_cell) <- names(parquet_dt)

gene_cell_all_genes <- map(
  names(parquet_dt),
  ~ parquet_dt[[.x]] %>%
    dplyr::filter(qv >= 20, !!assigned_f) %>%
    mutate(nuc_i = !!flag_mut[[.x]]) %>%
    group_by(cell_id, feature_name) %>%
    summarise(n_nuc = sum(nuc_i, na.rm = T), n_tot = n(), .groups = "drop") %>%
    collect()
)
names(gene_cell_all_genes) <- names(parquet_dt)

gene_glob <- map(
  names(parquet_dt),
  ~ parquet_dt[[.x]] %>%
    dplyr::filter(qv >= 20, feature_name %in% gene_feats[[.x]], !!assigned_f) %>%
    mutate(nuc_i = !!flag_mut[[.x]]) %>%
    group_by(feature_name) %>%
    summarise(n_nuc = sum(nuc_i, na.rm = T), n_tot = n(), .groups = "drop") %>%
    collect()
)

# step - 2
min_mol_cell <- 10
min_mol_gene_ct <- 50 
z_band <- 3 

cell_tab <- map(
  names(cell_nc),
  \(type) {
    cell_nc[[type]] %>%
      left_join(
        cells_df[[type]],
        by = "cell_id"
      ) %>%
      mutate(
        obs_frac = if_else(n_tot >= min_mol_cell, n_nuc / n_tot, NA_real_),
        enrich = obs_frac / exp_frac,
        p_enrich = pbinom(n_nuc - 1, n_tot, exp_frac, lower.tail = F)
      )
  }
)
names(cell_tab) <- names(cell_nc)

walk(
  cell_tab,
  ~ cat(
    sprintf(
      "细胞级：n=%d，中位观察核占比=%.3f，中位面积期望=%.3f，中位富集指数=%.3f\n",
      nrow(.x),
      median(.x$obs_frac, na.rm = TRUE),
      median(.x$exp_frac, na.rm = TRUE),
      median(.x$enrich, na.rm = TRUE)
    )
  )
)

neg_tab <- map(
  names(negp_nc),
  \(type) {
    negp_nc[[type]] %>%
      left_join(
        cells_df[[type]],
        by = "cell_id"
      ) %>%
      dplyr::filter(n_tot >= 5) %>%
      mutate(
        obs_frac = n_nuc / n_tot,
        enrich = obs_frac / exp_frac,
      )
  }
)
names(neg_tab) <- names(negp_nc)

iwalk(
  neg_tab,
  ~ cat(sprintf(
    "【验收%s】NegControlProbe 富集指数中位=%.2f（应≈1；偏离>1.2 提示分割/归属系统偏差）\n",
    .y, median(.x$enrich, na.rm = TRUE)
  ))
)

# step 3
mk_sf <- function(bnd) {
  bnd <- bnd[order(bnd$cell_id, method = "radix"), ]
  ids <- unique(bnd$cell_id)
  polys <- map(
    ids,
    \(i) {
      xy <- as.matrix(bnd[bnd$cell_id == i, c("vertex_x", "vertex_y")])
      if (!identical(xy[1, ], xy[nrow(xy), ])) {
        xy <- rbind(xy, xy[1, ])
      }
      sf::st_polygon(list(xy))
    }
  )
  sf::st_sf(cell_id = ids, geometry = sf::st_sfc(polys))
}

set.seed(1)

aud_cells <- map(
  names(cell_tab),
  \(type) {
    sample(dplyr::intersect(cell_tab[[type]]$cell_id, cells_df[[type]]$cell_id), 20)
  }
)

names(aud_cells) <- names(cell_tab)


nuc_poly <- map(
  names(aud_cells),
  \(type) {
    mk_sf(nb[[type]][nb[[type]]$cell_id %in% aud_cells[[type]], ])
  }
)
names(nuc_poly) <- names(aud_cells)

iwalk(
  nuc_poly,
  \(x, y) {
    if (any(!sf::st_is_valid(x))) {
      cat(y)
      cat("警告：存在自相交多边形——若一致率骤降，先怀疑顶点顺序而非分割本身\n")
    }
  }
)

sub <- map(
  names(parquet_dt),
  \(type) {
    parquet_dt[[type]] %>%
      dplyr::filter(qv >= 20, cell_id %in% aud_cells[[type]]) %>%
      dplyr::select(cell_id, feature_name, x, y, overlaps_nucleus) %>%
      collect()
  }
)

names(sub) <- names(parquet_dt)

pts <- imap(
  sub,
  \(x, y) {
    sf::st_as_sf(x, coords = c("x", "y"), crs = NA)
  }
)

hit <- imap(
  pts,
  \(x, y) {
    sf::st_join(x, nuc_poly[[y]], join = sf::st_covered_by)
  }
)

pin_own <- imap(
  hit,
  \(x, y) {
    !is.na(x$cell_id.y) & (x$cell_id.y == x$cell_id.x)
  }
)

agree <- imap(
  pin_own,
  \(x, y) {
    mean(x == (as.integer(sub[[y]]$overlaps_nucleus) > 0))
  }
)

iwalk(
  agree,
  \(x, y) {
    cat(sprintf(
      "【验收%s】路由2 点在多边形 vs 原生 flag 一致率=%.1f%%（<99%% 查分割版本差异）\n",
      y, 100 * x
    ))
  }
)

nms <- map(parquet_dt, ~ names(schema(.x)))

subd <- imap(
  parquet_dt,
  \(x, y) {
    x %>%
      dplyr::filter(qv >= 20, !!assigned_f) %>%
      dplyr::select(overlaps_nucleus, nucleus_distance) %>%
      head(10000) %>%
      collect()
  }
)

iwalk(
  subd,
  \(x, y) {
    print(
      table(
        flag = as.integer(x$overlaps_nucleus) > 0,
        dist_pos = x$nucleus_distance > 0
      )
    )
    cat("解读：flag=TRUE 行若集中在 dist_pos=FALSE → 约定为负值=核内；反之相反。\n")
  }
)


# step 4
seu <- qs::qread("/mnt/disk2/feng/data/source_data/xenium_ya_with_30000_cells_per_cell_type_all_sample_without_NA_label_2026-10-23.qs", nthreads = 30)
meta_df <- map(
  seu,
  ~ data.frame(
    cell_id = colnames(.x),
    celltype = .x@meta.data$final_cell_label,
    sample = .x@meta.data$sample
  )
)

aged_meta_df <- purrr::reduce(meta_df[1:3], rbind)
young_meta_df <- purrr::reduce(meta_df[4:6], rbind)

exp_global <- map(cells_df, ~ median(.x$exp_frac, na.rm = T))

gene_tab <- imap(
  gene_glob,
  \(x, y) {
    x %>%
      mutate(
        obs_frac = n_nuc / n_tot,
        enrich = obs_frac / exp_global[[y]],
        p = pbinom(n_nuc - 1, n_tot, exp_global[[y]], lower.tail = F),
        padj = p.adjust(p, "BH"),
        expected_basis = "global_median_area"
      ) %>%
      arrange(desc(enrich))
  }
)


cls <- map(names(demo_genes), ~ rep(.x, length(demo_genes[[.x]]))) %>% unlist()
names(cls) <- unlist(demo_genes)

demo_tab <- imap(
  gene_cell,
  \(x, y) {
    if (str_detect(y, "young")) {
      x <- x %>% left_join(young_meta_df, by = "cell_id")
    } else {
      x <- x %>% left_join(aged_meta_df, by = "cell_id")
    }
    x <- x %>%
      left_join(cells_df[[y]], by = "cell_id") %>%
      mutate(
        cls = cls[feature_name]
      ) %>%
      group_by(feature_name, celltype, cls) %>%
      summarise(
        n_nuc = sum(n_nuc), n_tot = sum(n_tot),
        exp_frac = sum(nucleus_area, na.rm = T) / sum(cell_area, na.rm = T),
        .groups = "drop"
      ) %>%
      filter(n_tot >= min_mol_gene_ct) %>%
      mutate(
        obs_frac = n_nuc / n_tot, enrich = obs_frac / exp_frac,
        p = pbinom(n_nuc - 1, n_tot, exp_frac, lower.tail = FALSE)
      )
  }
)

all_genes_tab <- imap(
  gene_cell_all_genes,
  \(x, y) {
    if (str_detect(y, "young")) {
      x <- x %>% left_join(young_meta_df, by = "cell_id")
    } else {
      x <- x %>% left_join(aged_meta_df, by = "cell_id")
    }
    print(head(cls[x$feature_name], 5))
    x <- x %>%
      left_join(cells_df[[y]], by = "cell_id") %>%
      mutate(
        cls = cls[feature_name]
      ) %>%
      group_by(feature_name, celltype, cls) %>%
      summarise(
        n_nuc = sum(n_nuc), n_tot = sum(n_tot),
        exp_frac = sum(nucleus_area, na.rm = T) / sum(cell_area, na.rm = T),
        .groups = "drop"
      ) %>%
      filter(n_tot >= min_mol_gene_ct) %>%
      mutate(
        obs_frac = n_nuc / n_tot, enrich = obs_frac / exp_frac,
        p = pbinom(n_nuc - 1, n_tot, exp_frac, lower.tail = FALSE)
      )
  }
)
names(all_genes_tab) <- names(parquet_dt)

cb_dirs <- c(
  "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249/cell_boundaries.parquet",
  "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249/cell_boundaries.parquet"
)

cb <- map(cb_dirs, ~ read_parquet(.x))
names(cb) <- c("aged", "young")

pick <- imap(
  list(
    aged = aged_meta_df,
    young = young_meta_df
  ),
  \(x, y) {
    if (y == "aged") {
      c("ibcegdhb-1")
    } else {
      c("bolbghlm-1")
    }
  }
)

mol <- imap(
  parquet_dt,
  ~ .x %>%
    dplyr::filter(
      qv >= 20,
      cell_id %in% pick[[.y]],
      feature_name %in% c("Neat1", "Ywhaz", "Zp3")
    ) %>%
    dplyr::select(cell_id, feature_name, x, y) %>%
    collect()
)

my_theme <- theme_bw() +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linetype = "dashed"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.title.x = element_blank(), # 如果上下拼合，去掉X轴标题
    legend.position = "bottom", # 图例放底部
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 12)
  )

my_colors <- c("TRUE" = "#2c7bb6", "FALSE" = "#cccccc")


pa <- map(
  names(mol),
  \(type) {
    ggplot() +
      geom_polygon(
        data = cb[[type]][cb[[type]]$cell_id %in% pick[[type]], ],
        aes(vertex_x, vertex_y, group = cell_id),
        fill = "grey90", colour = "#DC0000FF", linewidth = 1.2
      ) +
      geom_polygon(
        data = nb[[type]][nb[[type]]$cell_id %in% pick[[type]], ],
        aes(vertex_x, vertex_y, group = cell_id),
        fill = NA, colour = "#4DBBD5FF", linewidth = 0.8
      ) +
      geom_point(data = mol[[type]], aes(x, y, colour = feature_name), size = 2) +
      facet_wrap(~cell_id, scales = "free") +
      labs(colour = NULL) +
      # coord_equal() +
      theme_void() +
      theme(legend.position = "bottom", panel.background = element_rect(fill = "black"))
  }
)

names(pa) <- names(mol)

pa_1_meta <- seu[[1]]@meta.data %>%
  mutate(selector = rownames(.) == "ibcegdhb-1")

pa_2_meta <- seu[[4]]@meta.data %>%
  mutate(selector = rownames(.) == "bolbghlm-1")

pa_all_meta <- list(aged = pa_1_meta, young = pa_2_meta)


pa_final <- imap(
  pa_all_meta,
  \(x, type) {
    if (type == "aged") {
      pa_data <- seu[[1]]
    } else {
      pa_data <- seu[[4]]
    }

    pa_data@meta.data <- x

    pa_fig0 <- pa[[type]] + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0), panel.grid = element_blank())

    pa_fig1 <- ImageDimPlot(pa_data, group.by = "selector", size = 0.5) +
      scale_fill_manual(values = c("FALSE" = "lightgrey", "TRUE" = "green")) +
      theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0), panel.grid = element_blank())

    pa_fig1 <- rasterize(pa_fig1, "point", dpi = 600)

    if (type == "aged") {
      pa_fig1 <- pa_fig1 + geom_rect(aes(xmin = 850, xmax = 910, ymin = 2180, ymax = 2220), color = "red", fill = NA)
    } else {
      pa_fig1 <- pa_fig1 + geom_rect(aes(xmin = 1160, xmax = 1220, ymin = 1170, ymax = 1210), color = "red", fill = NA)
    }

    pa_fig1 <- rasterize(pa_fig1, layers = "point", dpi = 600)

    if (type == "aged") {
      pa_cropped <- Crop(pa_data[["fov"]], x = c(850, 910), y = c(2180, 2220), coords = "plot")
    } else {
      pa_cropped <- Crop(pa_data[["fov"]], x = c(1160, 1220), y = c(1170, 1210), coords = "plot")
    }

    pa_data[["zoom"]] <- pa_cropped

    DefaultBoundary(pa_data[["zoom"]]) <- "segmentation"
    pa_fig2 <- ImageDimPlot(pa_data,
      fov = "zoom",
      group.by = "selector",
      axes = F,
      border.color = "white",
      border.size = 0.1,
      cols = "polychrome",
      coord.fixed = FALSE,
      alpha = 0.5,
      dark.background = T
    ) +
      theme(
        # legend.position = "none",
        plot.margin = margin(0, 0, 0, 0),
        panel.grid = element_blank()
      ) +
      scale_fill_manual(values = c("TRUE" = "lightgrey", "FALSE" = "grey20"))

    pa_final_fig <- pa_fig1 + pa_fig2 + pa_fig0 + plot_layout(ncol = 3, widths = c(1, 1, 1))

    ggsave(filename = paste0("/mnt/disk2/feng/data/second_submission/", type,".pdf"), pa_final_fig, width = 20, height = 5, units = "in")
  }
)


pB <- map(
  names(all_genes_tab),
  \(type) {
    df <- bind_rows(
      all_genes_tab[[type]] |> select(feature_name, celltype, cls, obs_frac, exp_frac),
    ) |>
      filter(is.finite(exp_frac), is.finite(obs_frac)) |>
      mutate(cls = ifelse(is.na(cls), "Background", as.character(cls)))

    df2 <- df %>%
      filter(cls != "Background") %>%
      mutate(
        label = paste0(feature_name, " · ", celltype)
      ) %>%
      filter(
        label %in% c("Cyp19a1 · Granulosa A", "Inhbb · Granulosa A", "Wt1 · Granulosa C", "Inha · Granulosa B")
      )

    p <- ggplot(df, aes(exp_frac, obs_frac)) +
      geom_density_2d_filled(aes(fill = after_stat(level)),
        alpha = 1,
        bins = 6,
        show.legend = FALSE
      ) +
      geom_density_2d(colour = "black", linewidth = 0.8, bins = 6, alpha = 0.8) +
      scale_fill_manual(values = c(c("transparent", "#F5F3F4", "#D3D3D3", "#B1A7A6", "#E5383B", "#BA181B"))) +
      new_scale_fill() +
      geom_point(
        data = filter(df, cls == "Background"),
        colour = "grey75", size = 1, alpha = 0.08, stroke = 0
      ) +
      geom_point(aes(fill = celltype),
        shape = 21, color = "white", size = 2.5, stroke = 0.5, alpha = 0.9,
        data = df2
      ) +
      scale_fill_manual(
        values = c(
          "Granulosa A" = "#F39B7F99",
          "Granulosa B" = "#4DBBD599",
          "Granulosa C" = "#DC000099"
        ),
        na.translate = FALSE
      ) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
      labs(
        x = "Expected nuclear proportion (nuclear area/cell area)", y = "Observed nuclear proportion (molecule count)",
        colour = "Cell type"
      ) +
      theme_classic(base_size = 11) +
      theme(
        legend.position = "right",
        legend.key = element_blank(),
        axis.text = element_text(colour = "black")
      )

    if (type == "aged") {
      p <- p + coord_equal(xlim = c(0.3, 0.9), ylim = c(0.3, 0.9), expand = TRUE)
    } else {
      p <- p + coord_equal(xlim = c(0.3, 0.9), ylim = c(0.3, 0.9), expand = TRUE)
    }

    p <- p + ggrepel::geom_label_repel(
      aes(label = label),
      size = 2.1, max.overlaps = 30, show.legend = FALSE, data = df2, min.segment.length = 0
    ) +
      ggtitle(label = type)

    p <- rasterize(p, "point", dpi = 600)
  }
)
pB[[1]] <- pB[[1]] + theme(legend.position = "none")
pB_all <- wrap_plots(pB)

ggsave("/mnt/disk2/feng/data/second_submission/gene_level_classification_across_samples.pdf", pB_all, width = 20, height = 10, units = "in")

all_genes_tab_per_sample <- imap_dfr(
  gene_cell_all_genes,
  \(x, y) {
    if (str_detect(y, "young")) {
      x <- x %>% left_join(young_meta_df, by = "cell_id")
    } else {
      x <- x %>% left_join(aged_meta_df, by = "cell_id")
    }
    x <- x %>%
      left_join(cells_df[[y]], by = "cell_id") %>%
      mutate(
        cls = cls[feature_name]
      ) %>%
      group_by(feature_name, celltype, cls, sample) %>%
      summarise(
        n_nuc = sum(n_nuc), n_tot = sum(n_tot),
        exp_frac = sum(nucleus_area, na.rm = T) / sum(cell_area, na.rm = T),
        .groups = "drop"
      ) %>%
      filter(n_tot >= min_mol_gene_ct) %>%
      mutate(
        obs_frac = n_nuc / n_tot,
        enrich = obs_frac / exp_frac,
        p = pbinom(n_nuc - 1, n_tot, exp_frac, lower.tail = FALSE),
        condition = y
      )
  }
)

all_genes_tab_per_sample <- all_genes_tab_per_sample %>%
  subset(!is.na(sample)) %>%
  mutate(nucleus_enrich = enrich > 1 & p < 0.05) %>%
  group_by(nucleus_enrich, sample, condition) %>%
  tally()

all_genes_tab_per_sample <- all_genes_tab_per_sample %>%
  group_by(sample, condition) %>%
  mutate(ratio = n / sum(n))

pB_per_sample <- all_genes_tab_per_sample %>%
  ggplot(aes(sample, ratio, fill = nucleus_enrich)) +
  geom_bar(position = "fill", stat = "identity", width = 0.5) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = my_colors, labels = c("No", "Yes")) +
  labs(y = "Ratio\n(gene-level classification)") +
  my_theme


# compare nucleus/cyto-enrich transcripts between
# young and aged sample per cell type
pC_data_per_sample <- map_dfr(
  names(cell_tab),
  \(type) {
    if (type == "aged") {
      data <- cell_tab[[type]] %>% left_join(aged_meta_df, by = "cell_id")
    } else {
      data <- cell_tab[[type]] %>% left_join(young_meta_df, by = "cell_id")
    }

    data %>%
      drop_na() %>%
      mutate(nucleus_enrich = enrich > 1 & p_enrich < 0.05) %>%
      # group_by(celltype, nucleus_enrich, sample) %>%
      group_by(nucleus_enrich, sample) %>%
      tally() %>%
      mutate(condition = type) %>%
      # # group_by(celltype, sample) %>% \
      group_by(condition, sample) %>%
      mutate(ratio = n / sum(n))
  }
)

pC_data_combined <- map_dfr(
  names(cell_tab),
  \(type) {
    if (type == "aged") {
      data <- cell_tab[[type]] %>% left_join(aged_meta_df, by = "cell_id")
    } else {
      data <- cell_tab[[type]] %>% left_join(young_meta_df, by = "cell_id")
    }

    data %>%
      drop_na() %>%
      mutate(nucleus_enrich = enrich > 1 & p_enrich < 0.05) %>%
      group_by(nucleus_enrich) %>%
      tally() %>%
      mutate(condition = type) %>%
      group_by(condition) %>%
      mutate(ratio = n / sum(n))
  }
)

pC_fig1 <- pC_data_per_sample %>%
  ggplot(aes(sample, ratio, fill = nucleus_enrich)) +
  geom_bar(position = "fill", stat = "identity", width = 0.5) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = my_colors, labels = c("No", "Yes")) +
  labs(y = "Ratio\n(cell-level classification)") +
  my_theme

pC_fig2 <- pC_data_combined %>%
  ggplot(aes(x = factor(1), ratio, fill = nucleus_enrich)) +
  geom_bar(position = "fill", stat = "identity", width = 1) +
  coord_radial(theta = "y", expand = F) +
  facet_wrap(~condition)

level <- young_meta_df$celltype %>% unique()
colors <- ggsci::pal_npg()(9)

combined_bar <- (pB_per_sample + theme(legend.position = "none")) / pC_fig1

ggsave("/mnt/disk2/feng/data/second_submission/nucleus_enrichment_based_on_gene_or_cell_level_classification.pdf", combined_bar, width = 10, height = 5, units = "in")
