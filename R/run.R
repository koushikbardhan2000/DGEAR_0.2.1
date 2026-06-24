# =============================================================================
#  DGEAR 0.2.1 — Function Test Script
#  Runs and displays results for every exported function in the package.
#
#  Usage:
#    source("DGEAR_test.R")          # from RStudio / R console
#    Rscript DGEAR_test.R            # from terminal
#
#  Requirements:  DGEAR 0.2.1 installed from source, plus its dependencies
#                 (DescTools, metapod).  Install once with:
#
#    install.packages("path/to/DGEAR_0.2.1", repos = NULL, type = "source")
#
#    # metapod (Bioconductor):
#    if (!requireNamespace("BiocManager", quietly = TRUE))
#      install.packages("BiocManager")
#    BiocManager::install("metapod")
# =============================================================================


# ── 0. Helpers ─────────────────────────────────────────────────────────────────

section <- function(title) {
  cat("\n")
  cat(strrep("=", 70), "\n")
  cat(" ", title, "\n")
  cat(strrep("=", 70), "\n")
}

subsection <- function(title) {
  cat("\n──", title, strrep("─", max(0, 65 - nchar(title))), "\n")
}

print_degs <- function(degs, label = "DEGs") {
  if (nrow(degs) == 0) {
    cat(label, ": (none at this threshold)\n")
  } else {
    cat(label, "(", nrow(degs), "found ):\n")
    print(degs)
  }
}


# ── 1. Load package & data ─────────────────────────────────────────────────────

section("1. Loading DGEAR and gene_exp_data")

library(DGEAR)
data("gene_exp_data")

cat("\nDataset dimensions:", nrow(gene_exp_data), "genes x",
    ncol(gene_exp_data), "samples\n")
cat("Control  columns : 1 – 10\n")
cat("Experiment columns: 11 – 20\n")
cat("Known true DEGs  : gene1 … gene5 (first 5 rows)\n\n")
cat("First 6 rows of gene_exp_data:\n")
print(head(gene_exp_data))

# Shared test parameters
CON1  <- 1
CON2  <- 10
EXP1  <- 11
EXP2  <- 20
ALPHA <- 0.05


# ── 2. perform_t_test() ───────────────────────────────────────────────────────

section("2. perform_t_test()  —  Welch Two-Sample t-Test")

t_result <- perform_t_test(
  dataframe = gene_exp_data,
  con1      = CON1,
  con2      = CON2,
  exp1      = EXP1,
  exp2      = EXP2,
  alpha     = ALPHA
)

subsection("Full results table")
print(t_result$Table)

subsection("Significant DEGs")
print_degs(t_result$DEGs)


# ── 3. perform_anova() ────────────────────────────────────────────────────────

section("3. perform_anova()  —  One-Way ANOVA")

anova_result <- perform_anova(
  dataframe = gene_exp_data,
  con1      = CON1,
  con2      = CON2,
  exp1      = EXP1,
  exp2      = EXP2,
  alpha     = ALPHA
)

subsection("Full results table")
print(anova_result$Table)

subsection("Significant DEGs")
print_degs(anova_result$DEGs)


# ── 4. perform_dunnett_test() ─────────────────────────────────────────────────

section("4. perform_dunnett_test()  —  Dunnett's Test")
cat("Note: genes with zero variance or NA values receive NA p-values\n",
    "      and are excluded from DEGs (defensive handling).\n")

dunnett_result <- perform_dunnett_test(
  dataframe = gene_exp_data,
  con1      = CON1,
  con2      = CON2,
  exp1      = EXP1,
  exp2      = EXP2,
  alpha     = ALPHA
)

subsection("Full results table")
print(dunnett_result$Table)

subsection("Significant DEGs")
print_degs(dunnett_result$DEGs)


# ── 5. perform_h_test() ───────────────────────────────────────────────────────

section("5. perform_h_test()  —  Half's Modified t-Test")

h_result <- perform_h_test(
  dataframe = gene_exp_data,
  con1      = CON1,
  con2      = CON2,
  exp1      = EXP1,
  exp2      = EXP2,
  alpha     = ALPHA
)

subsection("Full results table")
print(h_result$Table)

subsection("Significant DEGs")
print_degs(h_result$DEGs)


# ── 6. perform_wilcox_test() ──────────────────────────────────────────────────

section("6. perform_wilcox_test()  —  Wilcoxon-Mann-Whitney U-Test")

wilcox_result <- perform_wilcox_test(
  dataframe = gene_exp_data,
  con1      = CON1,
  con2      = CON2,
  exp1      = EXP1,
  exp2      = EXP2,
  alpha     = ALPHA
)

subsection("Full results table")
print(wilcox_result$Table)

subsection("Significant DEGs")
print_degs(wilcox_result$DEGs)


# ── 7. DGEAR()  —  main ensemble function ─────────────────────────────────────

section("7. DGEAR()  —  Majority Voting Ensemble (votting_cutoff = 2)")

dgear_result <- DGEAR(
  dataframe      = gene_exp_data,
  con1           = CON1,
  con2           = CON2,
  exp1           = EXP1,
  exp2           = EXP2,
  alpha          = ALPHA,
  votting_cutoff = 2          # gene must be flagged by at least 2/5 tests
)

subsection("DEGs (majority vote)")
print_degs(dgear_result$DEGs)

subsection("FDR Table  (all per-test BH FDRs + Fisher combined + ensemble score)")
print(dgear_result$FDR_Table)

subsection("Results Table  (concise summary)")
print(dgear_result$Results_Table)

subsection("Individual test DEG counts")
for (nm in names(dgear_result$IndividualTests)) {
  n <- nrow(dgear_result$IndividualTests[[nm]]$DEGs)
  cat(sprintf("  %-10s : %d DEG(s)\n", nm, n))
}


# ── 8. DGEAR() with stricter votting_cutoff ────────────────────────────────────

section("8. DGEAR()  —  Stricter threshold (votting_cutoff = 4)")

dgear_strict <- DGEAR(
  dataframe      = gene_exp_data,
  con1           = CON1,
  con2           = CON2,
  exp1           = EXP1,
  exp2           = EXP2,
  alpha          = ALPHA,
  votting_cutoff = 4
)

subsection("DEGs at votting_cutoff = 4")
print_degs(dgear_strict$DEGs)


# ── 9. Optional annotation (annot_df) demo ────────────────────────────────────

section("9. Optional annot_df demo  —  custom gene symbol mapping")

cat("Simulating a GEO SOFT-style annotation table for gene_exp_data rows.\n\n")

# Build a mock annotation matching the row names of gene_exp_data
mock_annot <- data.frame(
  ID          = rownames(gene_exp_data),
  Gene.Symbol = paste0("SYM_", rownames(gene_exp_data)),  # fake symbols
  stringsAsFactors = FALSE
)
cat("Mock annotation table:\n")
print(mock_annot)

subsection("perform_t_test() with annot_df")
t_annot <- perform_t_test(
  dataframe = gene_exp_data,
  con1      = CON1,
  con2      = CON2,
  exp1      = EXP1,
  exp2      = EXP2,
  alpha     = ALPHA,
  annot_df  = mock_annot
)
cat("\nG_Symbol column now shows annotation-derived names:\n")
print(t_annot$Table[, c("G_Symbol", "log2FC", "BH", "fdr")])

subsection("DGEAR() with annot_df")
dgear_annot <- DGEAR(
  dataframe      = gene_exp_data,
  con1           = CON1,
  con2           = CON2,
  exp1           = EXP1,
  exp2           = EXP2,
  alpha          = ALPHA,
  votting_cutoff = 2,
  annot_df       = mock_annot
)
cat("\nDEGs using annotation-derived symbols:\n")
print_degs(dgear_annot$DEGs)


# ── 10. Cross-test agreement summary ─────────────────────────────────────────

section("10. Cross-test agreement summary")

fdr_tbl <- dgear_result$FDR_Table
cat("\nEnsemble score per gene (max = 5 tests):\n\n")

score_summary <- data.frame(
  Gene      = fdr_tbl$G_Symbol,
  log2FC    = round(fdr_tbl$log2FC, 3),
  T         = dgear_result$IndividualTests$t_test$Table$fdr,
  ANOVA     = dgear_result$IndividualTests$anova$Table$fdr,
  Dunnett   = dgear_result$IndividualTests$dunnett$Table$fdr,
  Half_T    = dgear_result$IndividualTests$half_t$Table$fdr,
  Wilcoxon  = dgear_result$IndividualTests$wilcoxon$Table$fdr,
  Ensemble  = fdr_tbl$Ensemble,
  CombineFDR = round(fdr_tbl$CombineFDR, 5)
)
print(score_summary)

cat("\n")
cat(strrep("=", 70), "\n")
cat("  Test complete. True DEGs (gene1–gene5) should appear in all results.\n")
cat(strrep("=", 70), "\n\n")

