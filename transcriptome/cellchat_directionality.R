suppressMessages(library(CellChat))

BASE <- Sys.getenv("CELLCHAT_DIR",
  file.path(Sys.getenv("PROJECT_ROOT", "."), "3_Results/2_Transcriptome_Analysis/07_cellchat"))

cc_c <- readRDS(file.path(BASE, "07_cellchat_control.rds"))
cc_d <- readRDS(file.path(BASE, "07_cellchat_diabetic.rds"))

GLIA <- "Muller"

in_c  <- subsetCommunication(cc_c, targets.use = GLIA)
in_d  <- subsetCommunication(cc_d, targets.use = GLIA)
out_c <- subsetCommunication(cc_c, sources.use = GLIA)
out_d <- subsetCommunication(cc_d, sources.use = GLIA)

in_c$key  <- paste(in_c$source,  in_c$interaction_name, sep = "|")
in_d$key  <- paste(in_d$source,  in_d$interaction_name, sep = "|")
out_c$key <- paste(out_c$interaction_name, out_c$target, sep = "|")
out_d$key <- paste(out_d$interaction_name, out_d$target, sep = "|")

mc <- cc_c@net$count; md <- cc_d@net$count
allct <- sort(union(rownames(mc), rownames(md)))
pad <- function(m, ct) {
  out <- matrix(0, length(ct), length(ct), dimnames = list(ct, ct))
  out[rownames(m), colnames(m)] <- m
  out
}
mc <- pad(mc, allct); md <- pad(md, allct)

incoming <- data.frame(
  sender      = allct,
  control_in  = as.numeric(mc[, GLIA]),
  diabetic_in = as.numeric(md[, GLIA]),
  stringsAsFactors = FALSE
)
incoming <- incoming[incoming$control_in + incoming$diabetic_in > 0, ]
incoming <- incoming[order(-incoming$control_in), ]
incoming$retained <- incoming$sender %in% in_c$source[in_c$key %in% in_d$key]

outgoing <- data.frame(
  target       = allct,
  control_out  = as.numeric(mc[GLIA, ]),
  diabetic_out = as.numeric(md[GLIA, ]),
  stringsAsFactors = FALSE
)
outgoing <- outgoing[outgoing$control_out + outgoing$diabetic_out > 0, ]
outgoing <- outgoing[order(-outgoing$control_out), ]
outgoing$retained <- outgoing$target %in% out_c$target[out_c$key %in% out_d$key]

num <- function(x) length(x)
summ <- data.frame(
  quantity = c(
    "total_pairs_network",
    "pairs_incoming_to_Muller",
    "pairs_outgoing_from_Muller",
    "incoming_retained_in_diabetic",
    "incoming_lost_in_diabetic",
    "incoming_diabetic_only",
    "outgoing_retained_in_diabetic",
    "outgoing_lost_in_diabetic",
    "outgoing_diabetic_only",
    "pathways_incoming_to_Muller",
    "pathways_outgoing_from_Muller"
  ),
  control  = c(
    sum(mc), num(in_c$key), num(out_c$key),
    num(intersect(in_c$key, in_d$key)), num(setdiff(in_c$key, in_d$key)), NA,
    num(intersect(out_c$key, out_d$key)), num(setdiff(out_c$key, out_d$key)), NA,
    num(unique(in_c$pathway_name)), num(unique(out_c$pathway_name))
  ),
  diabetic = c(
    sum(md), num(in_d$key), num(out_d$key),
    NA, NA, num(setdiff(in_d$key, in_c$key)),
    NA, NA, num(setdiff(out_d$key, out_c$key)),
    num(unique(in_d$pathway_name)), num(unique(out_d$pathway_name))
  )
)
summ$pct_change <- ifelse(is.na(summ$control) | is.na(summ$diabetic), NA,
                          round(100 * (summ$diabetic - summ$control) / summ$control, 1))

write.csv(incoming, file.path(BASE, "07b_muller_incoming_by_source.csv"), row.names = FALSE)
write.csv(outgoing, file.path(BASE, "07b_muller_outgoing_by_target.csv"), row.names = FALSE)
write.csv(summ, file.path(BASE, "07b_cellchat_directionality_summary.csv"), row.names = FALSE)

cat("=== summary ===\n"); print(summ, row.names = FALSE)
cat("\n=== incoming to Muller, by sender ===\n"); print(incoming, row.names = FALSE)
cat("\n=== outgoing from Muller, by target ===\n"); print(outgoing, row.names = FALSE)
cat("\ndone\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
