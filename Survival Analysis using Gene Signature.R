# ================================
# Survival Analysis using Gene Signature (with z-score normalization)
# ================================

library(survival)
library(survminer)
library(ggplot2)
library(ggpubr)
library(biomaRt)
library(dplyr)

# ---- 1. Load the data ----
clinical_data <- read.table("clinical_data.txt", header = TRUE, sep = "\t")
expression_matrix <- read.table("expression_matrix.txt", header = TRUE, sep = "\t", row.names = 1)

# ---- 2. Subset clinical data (tumour type M only) ----
clinical_data_subset <- clinical_data[, c("sampleID", "tumourID", "Vital.Status", "OS")]
clinical_data_subset <- clinical_data_subset[clinical_data_subset$tumourID == "M", ]

# Format survival variables
clinical_data_subset$OS <- as.numeric(clinical_data_subset$OS)
clinical_data_subset$Vital.Status <- ifelse(clinical_data_subset$Vital.Status == "Dead", 1, 0)

# ---- 3. Map Ensembl IDs → gene symbols ----
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
ensembl_ids <- rownames(expression_matrix)
gene_annotations <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = ensembl_ids,
  mart = mart
)

# Remove blanks and duplicates
gene_annotations <- gene_annotations[gene_annotations$hgnc_symbol != "", ]
gene_annotations <- gene_annotations[!duplicated(gene_annotations$ensembl_gene_id), ]

# ---- 4. Collapse duplicates (mean expression per symbol) ----
expr_df <- cbind(ensembl_id = rownames(expression_matrix), expression_matrix)
expr_annotated <- merge(expr_df, gene_annotations, by.x = "ensembl_id", by.y = "ensembl_gene_id")

expr_collapsed <- expr_annotated %>%
  dplyr::select(-ensembl_id) %>%
  group_by(hgnc_symbol) %>%
  summarise(across(everything(), mean, na.rm = TRUE))

# Convert back to matrix
expression_matrix <- as.data.frame(expr_collapsed)
rownames(expression_matrix) <- expression_matrix$hgnc_symbol
expression_matrix$hgnc_symbol <- NULL
expression_matrix <- as.matrix(expression_matrix)

# ---- 5. Match samples between expression and clinical data ----
# Fix sample IDs if needed (example: replace '.' with '-')
colnames(expression_matrix) <- gsub("\\.", "-", colnames(expression_matrix))

common_samples <- intersect(clinical_data_subset$sampleID, colnames(expression_matrix))

clinical_data_subset <- clinical_data_subset[clinical_data_subset$sampleID %in% common_samples, ]
expression_matrix <- expression_matrix[, common_samples]

# ---- 6. Define gene signature ----
signature_genes <- c("OLIG1", "OLIG2", "SOX10", "PDGFRA", "CSPG4", "PTPRZ1", "GPR17")   
# Or: c("OLIG1", "OLIG2", "SOX10", "PDGFRA", "CSPG4", "PTPRZ1", "GPR17")

# Keep only genes in the signature that exist in the expression matrix
signature_genes <- signature_genes[signature_genes %in% rownames(expression_matrix)]

if(length(signature_genes) == 0){
  stop("None of the signature genes were found in expression matrix!")
}

# ---- 7. Compute signature score (z-score approach) ----
signature_matrix <- expression_matrix[signature_genes, , drop = FALSE]

# z-score per gene across samples
signature_matrix_z <- t(scale(t(signature_matrix)))

# signature score per sample = sum of z-scored values across genes
signature_scores <- colSums(signature_matrix_z, na.rm = TRUE)

# Add to clinical data
clinical_data_subset$signature_score <- signature_scores[clinical_data_subset$sampleID]

# ---- 8. Split into high vs low (median cutoff) ----
clinical_data_subset$group <- ifelse(
  clinical_data_subset$signature_score >= median(clinical_data_subset$signature_score, na.rm = TRUE),
  "High", "Low"
)

# ---- 9. Kaplan–Meier survival analysis ----
surv_obj <- Surv(time = clinical_data_subset$OS, event = clinical_data_subset$Vital.Status)
fit <- survfit(surv_obj ~ group, data = clinical_data_subset)

# ---- 10. Plot ----
ggsurvplot(
  fit,
  data = clinical_data_subset,
  risk.table = TRUE,
  pval = TRUE,                # log-rank p-value
  conf.int = FALSE,            # CI
  xlab = "Time (days)",
  ylab = "Survival Probability",
  ggtheme = theme_minimal(),
  palette = c("#E41A1C", "#377EB8")
)
