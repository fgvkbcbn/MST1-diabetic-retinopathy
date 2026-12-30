suppressMessages(library(CellChat))

BASE <- Sys.getenv("CELLCHAT_DIR",
  file.path(Sys.getenv("PROJECT_ROOT", "."), "3_Results/2_Transcriptome_Analysis/07_cellchat"))
OUT  <- Sys.getenv("CELLCHAT_PLOT_DIR",
  file.path(Sys.getenv("PROJECT_ROOT", "."), "4_Figures/2_Transcriptome_Analysis/07_cellchat"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cc_c <- readRDS(file.path(BASE, "07_cellchat_control.rds"))
cc_d <- readRDS(file.path(BASE, "07_cellchat_diabetic.rds"))

mc <- cc_c@net$count
md <- cc_d@net$count

allct <- sort(setdiff(union(rownames(mc), rownames(md)), "RGC"))
mc <- mc[allct, allct, drop = FALSE]
md <- md[allct, allct, drop = FALSE]
n_c <- as.numeric(table(factor(cc_c@meta$cell_type, levels = allct)))
n_d <- as.numeric(table(factor(cc_d@meta$cell_type, levels = allct)))

gmax <- max(c(mc, md))
vmax <- max(c(sqrt(n_c), sqrt(n_d)))
cols <- scPalette(length(allct))
names(cols) <- allct

circle_panel <- function(mat, ncell, ct, title, file, w = 5.2, h = 5.2, dpi = 600) {
  k <- length(ct)
  anchor <- match("Muller", ct)
  theta <- (seq_len(k) - anchor) * 2 * pi / k - pi / 2
  R <- 0.80
  P <- cbind(cos(theta), sin(theta)) * R

  vr <- 0.022 + 0.070 * sqrt(ncell) / vmax
  lwd_of <- function(v) 0.45 + as.numeric(v) / gmax * 9

  png(file, width = w * dpi, height = h * dpi, res = dpi, bg = "white")
  on.exit(dev.off(), add = TRUE)
  par(mar = c(0, 0, 0, 0), xpd = NA)
  plot(NA,
    xlim = c(-1.92, 1.92), ylim = c(-1.30, 1.30), asp = 1,
    axes = FALSE, xlab = "", ylab = ""
  )

  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      v <- mat[i, j]
      if (is.na(v) || v <= 0) next
      col <- adjustcolor(cols[i], 0.55)
      lw <- lwd_of(v)
      if (i == j) {

        dir <- c(cos(theta[i]), sin(theta[i]))
        cc0 <- P[i, ] + dir * (vr[i] + 0.045)
        rr <- 0.032 + 0.26 * vr[i]
        a <- seq(-pi * 0.65, pi * 1.15, length.out = 70)
        lines(cc0[1] + rr * cos(a), cc0[2] + rr * sin(a), col = col, lwd = lw)
        arrows(
          x0 = cc0[1] + rr * cos(a[69]), y0 = cc0[2] + rr * sin(a[69]),
          x1 = cc0[1] + rr * cos(a[70]), y1 = cc0[2] + rr * sin(a[70]),
          length = 0.045, angle = 24, col = col, lwd = lw
        )
      } else {
        d <- P[j, ] - P[i, ]
        L <- sqrt(sum(d^2))
        u <- d / L
        p0 <- P[i, ] + u * vr[i]
        p1 <- P[j, ] - u * vr[j]
        nrm <- c(-u[2], u[1]) * ifelse(i < j, 1, -1)
        ctrl <- (p0 + p1) / 2 + nrm * 0.20 * L
        tt <- seq(0, 1, length.out = 45)
        cx <- (1 - tt)^2 * p0[1] + 2 * (1 - tt) * tt * ctrl[1] + tt^2 * p1[1]
        cy <- (1 - tt)^2 * p0[2] + 2 * (1 - tt) * tt * ctrl[2] + tt^2 * p1[2]
        lines(cx, cy, col = col, lwd = lw)
        arrows(
          x0 = cx[43], y0 = cy[43], x1 = cx[45], y1 = cy[45],
          length = 0.05, angle = 24, col = col, lwd = lw
        )
      }
    }
  }

  symbols(P[, 1], P[, 2],
    circles = vr, inches = FALSE, add = TRUE,
    bg = cols, fg = cols, lwd = 1.2
  )

  lab <- cbind(cos(theta), sin(theta)) * 1.22
  adj <- ifelse(cos(theta) > 0.22, 0, ifelse(cos(theta) < -0.22, 1, 0.5))
  lab_txt <- ifelse(ct == "Muller", "M\u00fcller", ct)

  for (i in seq_len(k)) {
    text(lab[i, 1], lab[i, 2], lab_txt[i], cex = 1.3, adj = c(adj[i], 0.5))
  }
  invisible(NULL)
}

titles <- c(
  sprintf("Control (%s interactions)", format(sum(mc), big.mark = ",")),
  sprintf("Diabetic (%s interactions)", format(sum(md), big.mark = ","))
)
circle_panel(mc, n_c, allct, titles[1], file.path(OUT, "cellchat_circle_control.png"), dpi = 300)
circle_panel(md, n_d, allct, titles[2], file.path(OUT, "cellchat_circle_diabetic.png"), dpi = 300)

cat("edge max:", gmax, " node max:", round(vmax, 1), "\n")
cat("done\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
