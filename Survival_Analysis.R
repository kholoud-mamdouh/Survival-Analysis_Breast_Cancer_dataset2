library(survival)
library(survminer)
library(ggplot2) 
library(ggpubr)
library(biomaRt)

# Read the data
clinical_data <- read.table("clinical_data.txt", header = TRUE, sep = "\t")
expression_matrix <- read.table("expression_matrix.txt", header = TRUE, sep = "\t")

# clean the data


clincical_data_subset = clinical_data[,c("sampleID","tumourID","Vital.Status","OS")]
clincical_data_subset = clincical_data_subset[clincical_data_subset$tumourID == "M",]


# Format survival variables
clincical_data_subset$OS <- as.numeric(clincical_data_subset$OS)
clincical_data_subset$Vital.Status <- ifelse(clincical_data_subset$Vital.Status == "Dead", 1, 0)

# Create survival object
surv_obj <- Surv(time = clincical_data_subset$OS, event = clincical_data_subset$Vital.Status)

# Kaplan-Meier survival curve (for tumour type M as one group)
fit <- survfit(surv_obj ~ 1, data = clincical_data_subset)

# Plot
ggsurvplot(
  fit,
  data = clincical_data_subset,
  risk.table = TRUE,
  pval = FALSE,
  conf.int = TRUE,
  xlab = "Time (days)",
  ylab = "Overall Survival Probability",
  ggtheme = theme_minimal()
)
