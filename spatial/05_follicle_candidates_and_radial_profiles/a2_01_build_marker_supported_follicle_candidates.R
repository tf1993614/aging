# Purpose: Build marker-supported follicle candidates and spatial clusters from project-relative inputs.

library(arrow)
library(dplyr)

## ------------------------------ CONFIG ------------------------------
xenium_root <- "01_data/xenium" # [TODO] 实际路径
master_csv <- "00_admin/animal_master.csv" # [TODO] A0a 产出，必含 sample,animal_id,age
outdir <- "02_analysis/A2_oocyte_audit"
MARKERS <- c("Zp3", "Gdf9", "Bmp15") # 大小写以 panel 实际为准
qv_min <- 20 # 对齐 h5 矩阵口径（与 A3 相同）
ADJ_RADII <- c(n_adj15 = 15, n_adj30 = 30) # µm；与 A5 预注册半径保持一致
CL_MIN_MK <- 3 # 预注册：进入聚类的最低 marker 分子总数（D2 校准后冻结）
CL_RADIUS <- 50 # 预注册：并入簇的运行质心半径 µm（卵母细胞+GC 层尺度）

stopifnot(dir.exists(xenium_root))
dir_vec <- list.dirs(xenium_root, recursive = FALSE)
xdir <- setNames(dir_vec, basename(dir_vec)) # named vector，A2 Step3 直接复用
master <- read.csv(master_csv)
stopifnot(all(c("sample", "animal_id", "age") %in% names(master)))
stopifnot(!anyDuplicated(master$sample)) # 重复 sample 行会令 left_join 膨胀候选表
stopifnot(all(basename(dir_vec) %in% master$sample)) # 缺样本 → 先补 A0a manifest
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## ------------------------- 单样本提取函数 -------------------------
one_sample <- function(d) {
  smp <- basename(d)

  ## 1) 三 marker 每细胞分子数（惰性过滤后只收小表）
  ds <- open_dataset(file.path(d, "transcripts.parquet"))
  nms <- names(schema(ds))
  feats <- ds |>
    distinct(feature_name) |>
    collect() |>
    pull(feature_name)
  mk <- intersect(MARKERS, feats)
  if (length(mk) < length(MARKERS)) {
    stop(sprintf(
      "[%s] panel 缺 %s —— 原稿规则无法复现，记入 D2 会",
      smp, paste(setdiff(MARKERS, mk), collapse = ",")
    ))
  }

  # 先在 Arrow 里下推 qv 与 feature_name 过滤（大表变小的关键一步）；
  # cell_id 的 UNASSIGNED/-1 剔除放到 collect 之后做——Arrow 的 %in%
  # 类型严格（字符串向量 vs int32 列会报错），且不同版本 bundle 的
  # cell_id 有字符/整数两种，R 侧过滤类型宽松且表已很小。
  cnt <- ds |>
    filter(qv >= qv_min, feature_name %in% mk) |>
    group_by(cell_id, feature_name) |>
    summarise(n = n(), .groups = "drop") |>
    collect() |>
    filter(!cell_id %in% c("UNASSIGNED", "-1"), !is.na(cell_id))
  # 出现在 cnt 里的细胞 = 至少 1 条 marker 分子 → 恰是"任一 > 0"候选集
  # cell_id 统一转 character：transcripts(含"UNASSIGNED"常为字符) 与
  # cells(常为整数) 两文件类型可能不一致，join 前必须归一
  cnt$cell_id <- as.character(cnt$cell_id)
  ids <- unique(cnt$cell_id)
  wide <- data.frame(cell_id = ids)
  for (g in mk) { # 手工宽表（reshape 对字符 timevar 不可靠）
    sub <- cnt[cnt$feature_name == g, ]
    m <- match(ids, sub$cell_id)
    wide[[paste0("n_", g)]] <- ifelse(is.na(m), 0L, sub$n[m])
  }

  ## 2) 几何：面积 + 质心。新版 cells.parquet 自带 x/y_centroid（µm）；
  ##    旧版无质心列 → 从边界顶点均值补（±45 µm 裁窗与邻近计数足够精确）
  cells <- read_parquet(file.path(d, "cells.parquet"))
  cells$cell_id <- as.character(cells$cell_id)
  nmc <- names(cells)
  area_col <- if ("cell_area_sq_um" %in% nmc) "cell_area_sq_um" else "cell_area"
  if ("x_centroid" %in% nmc) {
    ctr <- cells |> select(cell_id, x_centroid, y_centroid)
  } else {
    message(sprintf("[%s] cells 无质心列 → cell_boundaries 顶点均值代替", smp))
    ctr <- open_dataset(file.path(d, "cell_boundaries.parquet")) |>
      group_by(cell_id) |>
      summarise(
        x_centroid = mean(vertex_x), y_centroid = mean(vertex_y),
        .groups = "drop"
      ) |>
      collect()
    ctr$cell_id <- as.character(ctr$cell_id)
  }

  ## 3) n_adj15 / n_adj30：质心 15/30 µm 内的分割细胞数（分期猜测 + A5 可行性初判）
  ##    不剔除其他候选/碎片——碎片化本身就是盲核打分项。
  ##    逐候选向量化距离，避免 n_cand×n_cells 大矩阵；
  ##    候选极多时（>数千）可改 FNN::get.knnx 半径搜索。
  cand_ids <- wide$cell_id
  cc <- ctr[match(cand_ids, ctr$cell_id), ] # 对齐行序：adj 按位置 bind_cols
  adj <- matrix(0L,
    nrow = length(cand_ids), ncol = length(ADJ_RADII),
    dimnames = list(NULL, names(ADJ_RADII))
  )
  for (i in seq_along(cand_ids)) {
    dd <- sqrt((ctr$x_centroid - cc$x_centroid[i])^2 +
      (ctr$y_centroid - cc$y_centroid[i])^2)
    dd <- dd[dd > 0] # d = 0 即自身
    for (j in seq_along(ADJ_RADII)) adj[i, j] <- sum(dd <= ADJ_RADII[j])
  }

  ## 4) 拼装：一个样本一行不落的全量候选
  wide |>
    left_join(
      cells |> select(cell_id,
        polygon_area  = all_of(area_col),
        nucleus_area  = any_of("nucleus_area"),
        nucleus_count = any_of("nucleus_count")
      ),
      by = "cell_id"
    ) |>
    left_join(cc, by = "cell_id") |>
    bind_cols(as.data.frame(adj)) |>
    mutate(sample = smp, .before = 1)
}

cand <- bind_rows(lapply(dir_vec, one_sample)) |>
  left_join(master, by = "sample") |>
  mutate(n_pos_markers = (n_Zp3 > 0) + (n_Gdf9 > 0) + (n_Bmp15 > 0))

## ------------- 簇识别（疑似卵母细胞/卵泡单元，A2 ROI 与 A5 的抽样单元）-------------
# 实测（2026-11-17, second_submission aged/young 两片）：真卵母细胞信号被
# 分割打散——81% 候选为单分子假阳性（中位 9.2 µm 体细胞大小），无一细胞段
# 达卵母细胞尺寸（最大 25.3 µm），而高 marker 细胞在 ~50 µm 内聚簇、单簇
# 可达数百个 marker 分子（Zp3 最高 411 vs Gdf9 最高 3 的不对称与"分子被拆分
# 到多个 segment"一致）。故簇（而非 cell_id）才是盲核 ROI 的合理单元；
# 旧直径切点 (0,25,40) 实测 100% 落 small 层，无区分度，被本块取代（留档）。
cand$total_mk <- cand$n_Zp3 + cand$n_Gdf9 + cand$n_Bmp15

# 贪心聚类：marker 总数降序取种子；未归类细胞距簇运行质心 ≤CL_RADIUS 并入，
# 质心随成员更新至稳定。样本内独立进行；排序键固定 → 结果可复现。
greedy_cluster <- function(df) {
  df <- df[order(-df$total_mk, df$x_centroid, df$y_centroid), ]
  cl <- integer(nrow(df))
  for (i in seq_len(nrow(df))) {
    if (cl[i] != 0) next
    cl[i] <- i
    repeat {
      idx <- which(cl == i)
      d <- sqrt((df$x_centroid - mean(df$x_centroid[idx]))^2 +
        (df$y_centroid - mean(df$y_centroid[idx]))^2)
      new <- which(cl == 0 & d <= CL_RADIUS)
      if (length(new) == 0) break
      cl[new] <- i
    }
  }
  df$seed <- cl
  df
}

hi <- cand |>
  filter(total_mk >= CL_MIN_MK) |>
  select(sample, cell_id, total_mk, x_centroid, y_centroid) |>
  group_by(sample) |>
  group_modify(~ greedy_cluster(.x)) |>
  ungroup()

# 簇级汇总（一行一簇，即 per-follicle 交换格式雏形，按流水线约定含
# animal_id/sample/age；质心按 marker 数加权——裁 ROI 以信号中心为准）
clu <- hi |>
  group_by(sample, seed) |>
  summarise(
    n_cells = n(),
    cluster_total_mk = sum(total_mk),
    cluster_max_single = max(total_mk),
    x_cluster = weighted.mean(x_centroid, total_mk),
    y_cluster = weighted.mean(y_centroid, total_mk),
    .groups = "drop"
  ) |>
  arrange(sample, desc(cluster_total_mk)) |>
  group_by(sample) |>
  mutate(cluster_id = paste0(sample, "_C", sprintf("%03d", row_number()))) |>
  ungroup() |>
  left_join(master, by = "sample") |>
  select(cluster_id, sample, animal_id, age, everything())

# 簇标注挂回候选表（sample+cell_id 双键：cell_id 理论上可跨样本撞名）
cand <- cand |>
  left_join(hi |> select(sample, cell_id, seed),
    by = c("sample", "cell_id")
  ) |>
  left_join(
    clu |> select(
      sample, seed, cluster_id, n_cells,
      cluster_total_mk, cluster_max_single,
      x_cluster, y_cluster
    ),
    by = c("sample", "seed")
  ) |>
  select(-seed) |>
  rename(cluster_n_cells = n_cells)

## ---------------- stage_guess（分层轴：簇 × marker 数，仅供 Step 2 抽样）----------------
#   singlet     = 未入簇（多为单分子假阳性——原稿规则的"卵母细胞"主体，
#                 盲核必须覆盖，错误率主要来自这里）
#   cluster_lo/hi = 入簇细胞按簇 marker 总量中位数二分（分层用，非推断参数；
#                 D2 冻结）。diam_um 保留为协变量，单位核对见验收 2。
cand$diam_um <- 2 * sqrt(cand$polygon_area / pi)
if (nrow(clu) > 0) {
  med_ct <- median(clu$cluster_total_mk)
  cand$stage_guess <- with(cand, ifelse(
    is.na(cluster_id), "singlet",
    ifelse(cluster_total_mk >= med_ct, "cluster_hi", "cluster_lo")
  ))
} else {
  cand$stage_guess <- "singlet"
}

## ------------------------------ 验收 ------------------------------
cat("—— 验收 1：每样本候选数与多 marker 占比 ——\n")
print(cand |> group_by(sample, age) |>
  summarise(
    n_cand = n(), n_multi_marker = sum(n_pos_markers >= 2),
    .groups = "drop"
  ) |> as.data.frame())
cat(sprintf(
  "\n—— 验收 2：等效直径分位数（应落 ~10–100 µm；若差数量级 → 面积是 px²，×%.4f 换算）——\n",
  0.2125^2
))
print(round(quantile(cand$diam_um, c(0, .05, .5, .95, 1), na.rm = TRUE), 1))

cat("\n—— 验收 3：簇（疑似卵母细胞/卵泡单元）——\n")
print(clu |> group_by(sample, age) |>
  summarise(
    n_clusters = n(), n_cells_in_clusters = sum(n_cells),
    mk_in_clusters = sum(cluster_total_mk), .groups = "drop"
  ) |>
  as.data.frame())
if (nrow(clu) > 0) {
  cat(sprintf(
    "单分子候选：%.0f%%；入簇细胞承载全片 marker 分子：%.0f%%\n",
    100 * mean(cand$total_mk <= 1),
    100 * sum(cand$total_mk[!is.na(cand$cluster_id)]) / sum(cand$total_mk)
  ))
  cat("\n每样本 marker 总量前 5 簇（Explorer 抽查清单：确认是否卵泡）：\n")
  print(as.data.frame(clu |> group_by(sample) |> slice_max(cluster_total_mk, n = 5) |>
    select(any_of(c(
      "sample", "cluster_id", "age", "n_cells",
      "cluster_total_mk", "cluster_max_single"
    )))))
}
cat("\nstage_guess × 年龄（Step 2 分层格）——任一格为 0 提示分层参数需调：\n")
print(table(age = cand$age, stage_guess = cand$stage_guess))

# [TODO] 验收 4（强烈建议）：若保留有原稿 Seurat 对象，核对候选集一致——
#   审计的就是原规则，两套口径的集合必须对上，差异细胞逐个记录：
#   seu  <- readRDS("<原稿Xenium对象.rds>")
#   orig <- colnames(seu)[colSums(GetAssayData(seu, slot = "counts")[MARKERS, ] > 0) > 0]
#   cat("仅parquet:", length(setdiff(cand$cell_id, orig)),
#       " 仅seurat:", length(setdiff(orig, cand$cell_id)), "\n")

saveRDS(cand, file.path(outdir, "candidates.rds"))
write.csv(cand, file.path(outdir, "candidates.csv"), row.names = FALSE)
saveRDS(clu, file.path(outdir, "clusters.rds"))
write.csv(clu, file.path(outdir, "clusters.csv"), row.names = FALSE)
cat(sprintf(
  "\n候选清单：%d 行 × %d 列；簇表：%d 簇 → %s\n",
  nrow(cand), ncol(cand), nrow(clu), file.path(outdir, "clusters.csv")
))
