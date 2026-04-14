
# =================================================================================================================
# 1) Reading of the CSV files regarding the gene expression and the cell metadata (organised per region and layer).
# =================================================================================================================


# 1.1)

# readr allows importing data stored in CSV and TSV files.
# dplyr and tidyr allow managing the data frames.
library(readr)
library(dplyr)
library(tidyr)

# Path argument definition.
args <- commandArgs(trailingOnly = TRUE)
path <- args[1]

# 1.2)

# Import of the gene expression (genexpr_cont) and cell metadata (cellmet_cont) data frames.
genexpr_file <- paste0(path, "matrix.csv")
cellmet_file <- paste0(path, "metadata.csv")
genexpr_df_pre <- read.csv(genexpr_file, check.names = FALSE)
cellmet_df <- read.csv(cellmet_file, check.names = FALSE)

# Rearrangement of the columns of "genexpr_df_pre" to obtain the correct data frame format.
prev_cols_g <- colnames(genexpr_df_pre)
new_cols_g <- unlist(strsplit(prev_cols_g, ";"))
genexpr_df <- genexpr_df_pre %>%
  separate(prev_cols_g, new_cols_g, ";")


# 1.3)

# Storage of the columns names of the cell metadata data frame (cellmet_df).
t <- colnames(cellmet_df)

# Selection of the desired columns to obtained a more reduced data frame (cellmet_red_df).
cellmet_red_df <- cellmet_df %>%
  select(-t[2:5], -t[7:8], -t[10:11], -t[13:20], -t[22:23], -t[25:28], -t[31:39], -t[41])

# Storage of the complete normalized data frame.
write.csv(cellmet_red_df, paste0(path, "red_metadata.csv"))



# ======================================================================================
# 2) Normalization of the data through the calculation of log2(1 + CPM) for each value.
# ======================================================================================


# 2.1)

# Exclusion of the cell names (sample_name) of the gene expression data frame.
genexpr_df_values <- genexpr_df %>%
  select(-sample_name)

# Conversion of the values data frame into a matrix to obtain numeric values (num) and not characters (chr).
genexpr_df_values_mat_pre <- as.matrix(genexpr_df_values)
genexpr_df_values_mat <- matrix(as.numeric(genexpr_df_values_mat_pre), 
                     nrow = nrow(genexpr_df_values_mat_pre), 
                     ncol = ncol(genexpr_df_values_mat_pre))

rownames(genexpr_df_values_mat) <- rownames(genexpr_df_values)
colnames(genexpr_df_values_mat) <- colnames(genexpr_df_values)

# Conversion of the matrix to a data frame with its first column with the names (in this case with numeric values).
genexpr_df_values_mat_df <- cbind(sample_name = genexpr_df[,1], as.data.frame(genexpr_df_values_mat))


# 2.2)

# Filtering of the rows according to the total sum of the expression of the genes (calculated with rowSums()).
genexpr_df_values_mat_inf <- rowSums(genexpr_df_values_mat_df[,-1]) > 0
genexpr_df_values_mat_filt_df <- genexpr_df_values_mat_df[genexpr_df_values_mat_inf,]

# Calculation of the total sum per row: all these values are stored in a vector.
total_expression_per_cell <- rowSums(genexpr_df_values_mat_filt_df[,-1])

# Normalization of the data (I): division of each value through sweep() by the total amount of expression of the row.
  # A scaling factor in this case is applied (* 10^6) to obtain the CPM.
seminorm_genexpr_values_df <- sweep(genexpr_df_values_mat_filt_df[,-1], 1, total_expression_per_cell, FUN = "/") * 10^6

# Normalization of the data (II): calculation of the log2(1 + CPM) value, which is the finally normalized one.
norm_genexpr_values_df <- log2(1 + seminorm_genexpr_values_df)

# Reincorporation of the cell names column (which comes from the filtered data frame).
norm_genexpr_values_df <- cbind(sample_name = genexpr_df_values_mat_filt_df[,1], as.data.frame(norm_genexpr_values_df))
  


# ============================================================================
# 3) Joining of the modified data frames for a further storage as a CSV file.
# ============================================================================


# Filtering of the rows of "cellmet_red_df" that also appear in "norm_genexpr_values_df" through semi_join().
cellmet_semijoin_df <- cellmet_red_df %>%
  semi_join(norm_genexpr_values_df, by = c("sample_name" = "sample_name"))

# Joining of the normalized gene expression data frame and cell metadata filtered data frame.
genexpr_comp_df <- norm_genexpr_values_df %>%
  full_join(cellmet_semijoin_df, by = "sample_name")

# Storage of the complete normalized data frame.
write.csv(genexpr_comp_df, paste0(path, "norm_complete_matrix.csv"))




