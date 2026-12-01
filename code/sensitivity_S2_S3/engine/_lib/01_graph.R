# =============================================================================
# 01_graph.R : 空間隣接グラフの構築（GeoJSON → nb → 連結修復 → INLA graph）
# =============================================================================
# 【重要】
#   本ファイルの中身は Step8b / Step8c / Step9b / 病床機能スクリプトに
#   コピーされていた空間グラフ構築ブロックを **一字一句そのまま** 関数化した
#   ものである。連結成分の修復手順（最近傍セントロイド同士を1本ずつ結ぶ）は
#   隣接構造＝BYM2の推定結果そのものに効くため、ロジックを変更してはならない。
#
#   変更したのは「関数で包んで gdf / N / g を返すようにした」点のみ。
# =============================================================================

# 孤立ポリゴン（nb が 0 のみ）を考慮しつつ i-j 間に無向エッジを追加する
add_edge <- function(nb, i, j) {
  if (length(nb[[i]]) == 1 && nb[[i]][1] == 0L) nb[[i]] <- integer(0)
  if (length(nb[[j]]) == 1 && nb[[j]][1] == 0L) nb[[j]] <- integer(0)
  nb[[i]] <- sort(unique(c(nb[[i]], as.integer(j))))
  nb[[j]] <- sort(unique(c(nb[[j]], as.integer(i)))); nb
}

# -----------------------------------------------------------------------------
# build_graph(geojson_path)
#   戻り値: list(gdf = 二次医療圏ポリゴン(sma_code昇順), N = 地域数,
#                g = INLA graph オブジェクト, nb = 隣接リスト, coords = セントロイド)
# -----------------------------------------------------------------------------
build_graph <- function(geojson_path = GEOJSON_PATH) {
  require_file(geojson_path,
               "二次医療圏の境界データ sma_boundaries.geojson をプロジェクトルートに配置してください。")
  cat("空間グラフ構築中…\n")
  gdf <- st_read(geojson_path, quiet = TRUE)
  gdf$sma_code <- sprintf("%04d", as.integer(gdf$sma_code))
  gdf <- gdf[order(gdf$sma_code), ]; N <- nrow(gdf)
  nb <- poly2nb(gdf, queen = TRUE)
  coords <- suppressWarnings(st_coordinates(st_centroid(st_geometry(gdf))))
  repeat {
    comp <- n.comp.nb(nb); if (comp$nc <= 1) break
    cid <- comp$comp.id; main <- which(cid == 1L); other <- which(cid != 1L)
    best <- list(d = Inf, i = NA_integer_, j = NA_integer_)
    for (a in main) {
      d2 <- (coords[other, 1] - coords[a, 1])^2 + (coords[other, 2] - coords[a, 2])^2
      k <- which.min(d2); if (d2[k] < best$d) best <- list(d = d2[k], i = a, j = other[k])
    }
    nb <- add_edge(nb, best$i, best$j)
  }
  graph_file <- tempfile(fileext = ".adj"); nb2INLA(graph_file, nb)
  g <- inla.read.graph(graph_file)
  cat(sprintf("N=%d, 連結成分=%d\n", N, g$cc$n))
  list(gdf = gdf, N = N, g = g, nb = nb, coords = coords)
}
