# ============================================================
#  Survival Analysis – PAAD cohort | Gene: PRKCI
#  Data: TCGA PAAD RNA-seq + Clinical (Xena/TCGA Pan-Cancer)
#  Output: KM plot with log-rank p-value and HR (95% CI)
# ============================================================

# ── 0. Libraries ─────────────────────────────────────────────
library(survival)
library(survminer)   # for ggsurvplot (install if needed)

# If survminer is not installed, uncomment:
# install.packages("survminer")

# ── 1. Load data ─────────────────────────────────────────────

# RNA-seq + embedded survival columns (PAAD-specific)
rna <- read.csv("PAAD.csv", header = TRUE, stringsAsFactors = FALSE)

# Full pan-cancer clinical table – filter to PAAD
clin_all <- read.delim(
  "Survival_SupplementalTable_S1_20171025_xena_sp.txt",
  header = TRUE, sep = "\t", stringsAsFactors = FALSE
)
clin <- clin_all[clin_all[["cancer.type.abbreviation"]] == "PAAD", ]

# ── 2. Select gene & compute median-based expression group ───

GENE <- "PRKCI"          # gene of interest

# Subset RNA to sample ID + selected gene only
rna_sub <- rna[, c("sample", GENE)]

# Merge: clinical is the primary table; keep only matched patients
merged <- merge(clin, rna_sub, by = "sample", all = FALSE)

cat(sprintf(
  "Patients in clinical: %d | RNA-seq: %d | Matched: %d\n",
  nrow(clin), nrow(rna), nrow(merged)
))

# Median split → high = 1, low = 0
median_expr          <- median(merged[[GENE]], na.rm = TRUE)
merged$expr_group    <- ifelse(merged[[GENE]] >= median_expr, 1L, 0L)
merged$expr_group_lbl <- factor(
  merged$expr_group,
  levels = c(0, 1),
  labels = c(paste0(GENE, "_Low"), paste0(GENE, "_High"))
)

cat(sprintf(
  "Median %s expression: %.4f | High (1): %d | Low (0): %d\n",
  GENE, median_expr,
  sum(merged$expr_group == 1, na.rm = TRUE),
  sum(merged$expr_group == 0, na.rm = TRUE)
))

# ── 3. Drop rows with missing OS data ────────────────────────
merged <- merged[!is.na(merged$OS) & !is.na(merged$OS.time), ]
cat(sprintf("Patients with complete OS data: %d\n", nrow(merged)))

# ── 4. Survival object ───────────────────────────────────────
surv_obj <- Surv(time = merged$OS.time, event = merged$OS)

# ── 5. Kaplan–Meier fit ──────────────────────────────────────
km_fit <- survfit(surv_obj ~ expr_group_lbl, data = merged)

# ── 6. Log-rank test ─────────────────────────────────────────
lr_test <- survdiff(surv_obj ~ expr_group_lbl, data = merged)
p_val   <- 1 - pchisq(lr_test$chisq, df = length(lr_test$n) - 1)

# ── 7. Hazard ratio (High vs Low) with 95% CI ───────────────
cox_fit <- coxph(surv_obj ~ expr_group, data = merged)
cox_sum <- summary(cox_fit)
HR      <- cox_sum$conf.int[1, "exp(coef)"]
HR_lo   <- cox_sum$conf.int[1, "lower .95"]
HR_hi   <- cox_sum$conf.int[1, "upper .95"]

cat(sprintf(
  "\nLog-rank p-value : %.4f\nHazard Ratio     : %.3f (95%% CI: %.3f – %.3f)\n",
  p_val, HR, HR_lo, HR_hi
))

# ── 8. KM plot (survminer / ggplot2) ─────────────────────────
p_label  <- ifelse(p_val < 0.001, "p < 0.001",
              sprintf("p = %.3f", p_val))
hr_label <- sprintf("HR = %.2f (%.2f–%.2f)", HR, HR_lo, HR_hi)

km_plot <- ggsurvplot(
  km_fit,
  data          = merged,
  pval          = FALSE,           # we add custom annotation below
  conf.int      = TRUE,
  conf.int.alpha= 0.12,
  risk.table    = TRUE,
  risk.table.height = 0.28,
  xlab          = "Time (Days)",
  ylab          = "Overall Survival Probability",
  title         = paste0("Kaplan–Meier: ", GENE, " Expression in PAAD (n = ", nrow(merged), ")"),
  legend.title  = paste0(GENE, " group"),
  legend.labs   = c("Low", "High"),
  palette       = c("#2166AC", "#D6604D"),   # blue = Low, red = High
  ggtheme       = theme_classic(base_size = 13),
  fontsize      = 4.5,
  tables.theme  = theme_cleantable()
)

# Add HR + p-value annotation
km_plot$plot <- km_plot$plot +
  annotate(
    "text",
    x     = max(merged$OS.time) * 0.55,
    y     = 0.18,
    label = paste0(hr_label, "\n", p_label),
    hjust = 0, size = 4.2,
    colour = "black",
    fontface = "bold"
  )

# ── 9. Save plot ─────────────────────────────────────────────
out_file <- paste0("KM_", GENE, "_PAAD.pdf")
pdf(out_file, width = 8, height = 7)
print(km_plot)
dev.off()
cat(sprintf("\nPlot saved → %s\n", out_file))

# ── 10. Median survival table ────────────────────────────────
cat("\n── Median Survival (days) ──\n")
print(km_fit, print.rmean = TRUE)
