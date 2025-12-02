# Crear DF con presencia/ausencia de secuencias en matrices Sanger ----

library(ape)
library(dplyr)
setwd("~/OneDrive/ongoing/Homonotas_sp/underwoodi/data_proc/conOG_todos/")

labels <- read.table("~/Downloads/labels.csv", header = TRUE)
mt12S <- read.dna("12S_OG_al.fa", format = "fasta")
ACA4 <- read.dna("ACA4_OG_al.fa", format = "fasta")
A19B <- read.dna("ANL19b_OG_al.fa", format = "fasta")
A30B <- read.dna("ANL30b_OG_al.fa", format = "fasta")
A32B <- read.dna("ANL32b_OG_al.fa", format = "fasta")
cytb <- read.dna("cytb_OG_al.fa", format = "fasta")
DMXL1 <- read.dna("DMXL1_OG_al.fa", format = "fasta")
MFSD4 <- read.dna("MFSD4_OG_al.fa", format = "fasta")
MXRA5 <- read.dna("MXRA5_OG_al.fa", format = "fasta")
NKTR <- read.dna("NKTR_OG_al.fa", format = "fasta")
PRLR <- read.dna("PRLR_OG_al.fa", format = "fasta")
RAG1 <- read.dna("RAG1_OG_al.fa", format = "fasta")
RBMX <- read.dna("RBMX_OG_al.fa", format = "fasta")
SNCAIP <- read.dna("SNCAIP_OG_al.fa", format = "fasta")
sum(labels(RAG1) %in% labels$labels) == nrow(RAG1)

# add a new column to "labels" that indicates if the name is in "seq_names"
names_12S <- labels(mt12S)
names_ACA4 <- labels(ACA4)
names_A19B <- labels(A19B)
names_A30B <- labels(A30B)
names_A32B <- labels(A32B)
names_cytb <- labels(cytb)
names_DMXL1 <- labels(DMXL1)
names_MFSD4 <- labels(MFSD4)
names_MXRA5 <- labels(MXRA5)
names_NKTR <- labels(NKTR)
names_PRLR <- labels(PRLR)
names_RAG1 <- labels(RAG1)
names_RBMX <- labels(RBMX)
names_SNCAIP <- labels(SNCAIP)

labels <- labels %>%
  mutate(mt12S = ifelse(labels %in% names_12S, "si", "NA"),
         ACA4 = ifelse(labels %in% names_ACA4, "si", "NA"),
         A19B = ifelse(labels %in% names_A19B, "si", "NA"),
         A30B = ifelse(labels %in% names_A30B, "si", "NA"),
         A32B = ifelse(labels %in% names_A32B, "si", "NA"),
         cytb = ifelse(labels %in% names_cytb, "si", "NA"),
         DMXL1 = ifelse(labels %in% names_DMXL1, "si", "NA"),
         MFSD4 = ifelse(labels %in% names_MFSD4, "si", "NA"),
         MXRA5 = ifelse(labels %in% names_MXRA5, "si", "NA"),
         NKTR = ifelse(labels %in% names_NKTR, "si", "NA"),
         PRLR = ifelse(labels %in% names_PRLR, "si", "NA"),
         RAG1 = ifelse(labels %in% names_RAG1, "si", "NA"),
         RBMX = ifelse(labels %in% names_RBMX, "si", "NA"),
         SNCAIP = ifelse(labels %in% names_SNCAIP, "si", "NA")
  )
labels
write.csv(labels, "~/Downloads/labels.csv", row.names = FALSE)



# Put the genbank numbers of the andicola df in the underwoodi df

under <- read.table("~/Downloads/under.tsv", header = TRUE, row.names = 1)
andic <- read.table("~/Downloads/andic.tsv", header = TRUE, row.names = 1)

replace_values_based_on_conditions <- function(under, andic) {
  # Get the common row names between under and andic
  common_row_names <- intersect(rownames(under), rownames(andic))
  
  # Loop through each column in under
  for (col in colnames(under)) {
    # Check if the column also exists in andic
    if (col %in% colnames(andic)) {
      # Loop through the common row names
      for (row in common_row_names) {
        # Check if the value in andic starts with "F", "J", "K", "M", or "O"
        if (grepl("^[FJKMO]", andic[row, col])) {
          # Replace the value in under with the value from andic
          under[row, col] <- andic[row, col]
        }
      }
    }
  }
  
  return(under)
}

under <- replace_values_based_on_conditions(under, andic)
write.csv(under, "~/Downloads/under_modif.csv", row.names = TRUE, quote = FALSE)

