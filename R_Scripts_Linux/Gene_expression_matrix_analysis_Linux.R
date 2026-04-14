

# ==================================================================
# 1) Arguments definition to establish the desired analysis options.
# ==================================================================


# 1.1)

# readr package (optional loading) will read the corresponding CSV files.
# dplyr and tidyr will manage the corresponding data frames.
# ggplot2 performs the graphical analysis for further storage.
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)


# 1.2)

# Import of the arguments provided in the Linux terminal.
args <- commandArgs(trailingOnly = TRUE)

# path: referring to the directory of the input and output files.
path = args[1]

# mode: description (descr) or expression (expr).
mode = args[2]

# info: descr --> region, class or subclass; expr --> layer_linr or summ_exp.
info = args[3]

# outliers (only in expr): yes or no.
outliers = args[4]

# gene1 name (only in expr).
gene1 = args[5]

# gene2 name (only in expr and layer_linr).
gene2 = args[6]


# 1.3)

# Help instructions displayed when the "mode" argument is indicated as "help".
if(mode == "help"){
  print("a) path / 1st_arg: indicate the corresponding path for the input and output files")
  print("a) mode / 2nd_arg: choose as argument between: 'descr' (description) or 'expr' (expression)")
  print("b) info / 3rd_arg: choose as argument between: 'region', 'class' or 'subclass' (description)")
  print("                                               'layer_linr' or 'summ_exp' (expression)")
  print("c) outliers / 4th_arg: choose as argument between 'yes' or 'no'")
  print("d) geneX (expression): include the names of the genes of interest:")
  print("         (layer_linr): '<gene1 name>' (5th) and '<gene2 name>' (6th)")
  print("         (summ_exp): '<gene1 name>' (5th)")
}



# ================================================================================
# 2) Storage of the results according to the chosen mode and desired information.
# ================================================================================


# 2.1) DESCRIPTION MODE (descr)

if(mode == "descr"){
  
  # 2.1.1)
  
  # Import of the reduced cell metadata file obtained in the normalization script.
  cellmet_df_file <- paste0(path, "red_metadata.csv")
  cellmet_df_pre <- read.csv(cellmet_df_file, check.names = FALSE)
  cellmet_df <- cellmet_df_pre %>%
    select(-1)
  
  # 2.1.2)
  
  # Storage of the number of cells that appear in the different layers when grouped according to the region.
  if(info == "region") {
      expression_region_vs_layer <- cellmet_df %>%
        group_by(region_label) %>%
        summarise(L1_entr = sum(cortical_layer_label == "L1", na.rm = TRUE), 
                  L2_entr = sum(cortical_layer_label == "L2", na.rm = TRUE),
                  L3_entr = sum(cortical_layer_label == "L3", na.rm = TRUE),
                  L4_entr = sum(cortical_layer_label == "L4", na.rm = TRUE),
                  L5_entr = sum(cortical_layer_label == "L5", na.rm = TRUE),
                  L6_entr = sum(cortical_layer_label == "L6", na.rm = TRUE))
      
      write.csv(expression_region_vs_layer, paste0(path, "region_vs_layer.csv"))
      
  }
  
  # Storage of the number of cells that appear in the different layers when grouped according to the class.
  if(info == "class") {
      expression_class_vs_layer <- cellmet_df %>%
        group_by(class_label) %>%
        summarise(L1_entr = sum(cortical_layer_label == "L1", na.rm = TRUE), 
                  L2_entr = sum(cortical_layer_label == "L2", na.rm = TRUE),
                  L3_entr = sum(cortical_layer_label == "L3", na.rm = TRUE),
                  L4_entr = sum(cortical_layer_label == "L4", na.rm = TRUE),
                  L5_entr = sum(cortical_layer_label == "L5", na.rm = TRUE),
                  L6_entr = sum(cortical_layer_label == "L6", na.rm = TRUE))
      
      write.csv(expression_class_vs_layer, paste0(path, "class_vs_layer.csv"))
  }
  
  # Storage of the number of cells that appear in the different layers when grouped according to the subclass.
  if(info == "subclass") {
      expression_subclass_vs_layer <- cellmet_df %>%
        group_by(subclass_label) %>%
        summarise(L1_entr = sum(cortical_layer_label == "L1", na.rm = TRUE), 
                  L2_entr = sum(cortical_layer_label == "L2", na.rm = TRUE),
                  L3_entr = sum(cortical_layer_label == "L3", na.rm = TRUE),
                  L4_entr = sum(cortical_layer_label == "L4", na.rm = TRUE),
                  L5_entr = sum(cortical_layer_label == "L5", na.rm = TRUE),
                  L6_entr = sum(cortical_layer_label == "L6", na.rm = TRUE))
      
      write.csv(expression_subclass_vs_layer, paste0(path, "subclass_vs_layer.csv"))
  }
  
}


# 2.2) EXPRESSION MODE (expr)

if(mode == "expr"){
  
  # 2.2.1)
  
  # Import of the normalized data frame obtained in the normalization script.
  genexpr_df_file <- paste0(path, "norm_complete_matrix.csv")
  genexpr_df_pre <- read.csv(genexpr_df_file, check.names = FALSE)
  genexpr_df <- genexpr_df_pre %>%
    select(-1)
  
  # Inclusion of the outliers for the analysis.
  if(outliers == "yes") {
    
    # Linear regression option (involving 2 genes).
    if(info == "layer_linr") {
      
      # 2.2.2 - A)
      
      # Storage of the average expression grouped by the cortical layer of the corresponding genes (gene1 and gene2).
      gene1_expression <- genexpr_df %>%
        group_by(cortical_layer_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      # Calculation of the mean of expression means of the different layers.
      gene1_exp_mean <- mean(gene1_expression$mean_exp)
      
      # Bar plot representation and storage that includes the expression of the gene in each layer and the overall mean.
      g1_plot <- ggplot(gene1_expression, aes(x = cortical_layer_label, y = mean_exp)) +
               geom_col(fill = "lightblue") +
               geom_hline(yintercept = gene1_exp_mean, color = "red", linetype = "dashed") +
               labs(title = paste0(gene1, " -- mean = ", gene1_exp_mean),
                    x = "cortical_layer",
                    y = "mean_exp")
      
      ggsave(paste0(path, "barplot_vs_layer_1.png"), 
             plot = g1_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.2 - B) (Same procedure)
      
      gene2_expression <- genexpr_df %>%
        group_by(cortical_layer_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene2]]), na.rm = TRUE))
      
      gene2_exp_mean <- mean(gene2_expression$mean_exp)
      
      g2_plot <- ggplot(gene2_expression, aes(x = cortical_layer_label, y = mean_exp)) +
               geom_col(fill = "orange") +
               geom_hline(yintercept = gene2_exp_mean, color = "red", linetype = "dashed") +
               labs(title = paste0(gene2, " -- mean = ", gene2_exp_mean),
                    x = "cortical_layer",
                    y = "mean_exp")
      
      ggsave(paste0(path, "barplot_vs_layer_2.png"), 
             plot = g2_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      
      # 2.2.3)
      
      # Storage of the mean expression per layer of both genes.
      mean_exp_1 <- gene1_expression[[2]]
      mean_exp_2 <- gene2_expression[[2]]
      
      gene_comp <- data.frame(mean_exp_1, mean_exp_2)
      
      # Application of the linear regression model for both variables.
      reg_model_II <- lm(mean_exp_2 ~ mean_exp_1, data = gene_comp)
      summary(reg_model_II)
      summary(reg_model_II)$r.squared
      summary(reg_model_II)$adj.r.squared
      
      # Display and storage of the graphical representation of the model (including the corresponding adjusted R-square).
      lr_plot <- ggplot(gene_comp, aes(x = mean_exp_1, y = mean_exp_2)) +
        geom_point(color = "blue", size = 3) +
        geom_smooth(method = "lm", se = TRUE, color = "red") +
        labs(title = paste0(gene2, " vs ", gene1, " --- Radj =  ", summary(reg_model_II)$adj.r.squared),
             x = gene1,
             y = gene2) +
        theme_minimal()
      
      ggsave(paste0(path, "gene2_gene1_layer_lr.png"), 
             plot = lr_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
    }
    
    
    # Summary expression option (involving 1 gene).
    if(info == "summ_exp") {
      
      # 2.2.2)
      
      # Storage of the average expression grouped by the region or area of the gene (gene1).
      expression_region <- genexpr_df %>%
        group_by(region_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      write.csv(expression_region, paste(path, "region_exp.csv"))
      
      # Calculation of the mean of expression means by region.
      expression_region_mean <- mean(expression_region$mean_exp)
      
      # Bar plot representation and storage that includes the expression of the gene in each region and the overall mean.
      expr_reg_plot <- ggplot(expression_region, aes(x = region_label, y = mean_exp)) +
        geom_col(fill = "darkgreen") +
        geom_hline(yintercept = expression_region_mean, color = "red", linetype = "dashed") +
        labs(title = paste0(gene1, "_expr_per_region -- mean = ", expression_region_mean),
             x = "region_label",
             y = "mean_exp")
      
      ggsave(paste0(path, "genexp_per_region.png"), 
             plot = expr_reg_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.3)
      
      # Storage of the average expression grouped by the class of the gene (gene1).
      expression_class <- genexpr_df %>%
        group_by(class_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      write.csv(expression_class, paste(path, "class_exp.csv"))
      
      # Calculation of the mean of expression means by class (dashed red line in the plot).
      expression_class_mean <- mean(expression_class$mean_exp)
      
      # Filtering of the data frame and calculation of the mean without outgroup (continuous green line in the plot).
      expression_class_w_out_outgroup <- expression_class %>%
        filter(class_label != "" & class_label != "NA")
      
      expression_class_mean_w_out_outgroup <- mean(expression_class_w_out_outgroup$mean_exp)
      
      # Bar plot representation and storage that includes the expression of the gene in each class and the overall mean (s).
      expr_class_plot <- ggplot(expression_class, aes(x = class_label, y = mean_exp)) +
        geom_col(fill = "darkblue") +
        geom_hline(yintercept = expression_class_mean, color = "red", linetype = "dashed") +
        geom_hline(yintercept = expression_class_mean_w_out_outgroup, color = "green") +
        labs(title = paste0(gene1, "_expr_per_class -- mean (without outgroup) = ", expression_class_mean_w_out_outgroup),
             x = "class_label",
             y = "mean_exp")
      
      ggsave(paste0(path, "genexp_per_class.png"), 
             plot = expr_class_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.4)
      
      # Storage of the average expression grouped by the subclass of the gene (gene1).
      expression_subclass <- genexpr_df %>%
        group_by(subclass_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      write.csv(expression_subclass, paste(path, "subclass_exp.csv"))
      
      # Calculation of the mean of expression means by subclass (dashed red line in the plot).
      expression_subclass_mean <- mean(expression_subclass$mean_exp)
      
      # Filtering of the data frame and calculation of the mean without outgroup (continuous green line in the plot).
      expression_subclass_w_out_outgroup <- expression_subclass %>%
        filter(subclass_label != "" & subclass_label != "NA")
      
      expression_subclass_mean_w_out_outgroup <- mean(expression_subclass_w_out_outgroup$mean_exp)
      
      # Bar plot representation and storage that includes the expression of the gene in each subclass and the overall mean(s).
      expr_subclass_plot <- ggplot(expression_subclass, aes(x = subclass_label, y = mean_exp)) +
        geom_col(fill = "purple") +
        geom_hline(yintercept = expression_subclass_mean, color = "red", linetype = "dashed") +
        geom_hline(yintercept = expression_subclass_mean_w_out_outgroup, color = "green") +
        labs(title = paste0(gene1, "_expr_per_subclass -- mean (without outgroup) = ", expression_subclass_mean_w_out_outgroup),
             x = "subclass_label",
             y = "mean_exp")
      
      ggsave(paste0(path, "genexp_per_subclass.png"), 
             plot = expr_subclass_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
    }
  }
  
  # Exclusion of the outliers for the analysis (same procedure as in the outliers inclusion).
  if(outliers == "no") {
    genexpr_df <- genexpr_df %>%
      filter(outlier_call == "False")
    
    if(info == "layer_linr") {
      
      # 2.2.2 - A)
      
      gene1_expression <- genexpr_df %>%
        group_by(cortical_layer_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      gene1_exp_mean <- mean(gene1_expression$mean_exp)
      
      g1_plot <- ggplot(gene1_expression, aes(x = cortical_layer_label, y = mean_exp)) +
        geom_col(fill = "lightblue") +
        geom_hline(yintercept = gene1_exp_mean, color = "red", linetype = "dashed") +
        labs(title = paste0(gene1, " -- mean = ", gene1_exp_mean),
             x = "cortical_layer",
             y = "mean_exp")
      
      ggsave(paste0(path, "barplot_vs_layer_1_nout.png"), 
             plot = g1_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.2 - B)
      
      gene2_expression <- genexpr_df %>%
        group_by(cortical_layer_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene2]]), na.rm = TRUE))
      
      gene2_exp_mean <- mean(gene2_expression$mean_exp)
      
      g2_plot <- ggplot(gene2_expression, aes(x = cortical_layer_label, y = mean_exp)) +
        geom_col(fill = "orange") +
        geom_hline(yintercept = gene2_exp_mean, color = "red", linetype = "dashed") +
        labs(title = paste0(gene2, " -- mean = ", gene2_exp_mean),
             x = "cortical_layer",
             y = "mean_exp")
      
      ggsave(paste0(path, "barplot_vs_layer_2_nout.png"), 
             plot = g2_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.3)
      
      mean_exp_1 <- gene1_expression[[2]]
      mean_exp_2 <- gene2_expression[[2]]
      
      gene_comp <- data.frame(mean_exp_1, mean_exp_2)
      
      reg_model_II <- lm(mean_exp_2 ~ mean_exp_1, data = gene_comp)
      summary(reg_model_II)
      summary(reg_model_II)$r.squared
      summary(reg_model_II)$adj.r.squared
      
      lr_plot <- ggplot(gene_comp, aes(x = mean_exp_1, y = mean_exp_2)) +
        geom_point(color = "blue", size = 3) +
        geom_smooth(method = "lm", se = TRUE, color = "red") +
        labs(title = paste0(gene2, " vs ", gene1, " --- Radj = ", summary(reg_model_II)$adj.r.squared),
             x = gene1,
             y = gene2) +
        theme_minimal()
      
      ggsave(paste0(path, "gene2_gene1_layer_lr_nout.png"), 
             plot = lr_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
    }
    
    if(info == "summ_exp") {
      
      # 2.2.2)
      
      expression_region <- genexpr_df %>%
        group_by(region_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      write.csv(expression_region, paste(path, "region_exp_nout.csv"))
      
      expression_region_mean <- mean(expression_region$mean_exp)
      
      expr_reg_plot <- ggplot(expression_region, aes(x = region_label, y = mean_exp)) +
        geom_col(fill = "darkgreen") +
        geom_hline(yintercept = expression_region_mean, color = "red", linetype = "dashed") +
        labs(title = paste0(gene1, "_expr_per_region -- mean = ", expression_region_mean),
             x = "region_label",
             y = "mean_exp")
      
      ggsave(paste0(path, "genexp_per_region_nout.png"), 
             plot = expr_reg_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.3)
      
      expression_class <- genexpr_df %>%
        group_by(class_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      write.csv(expression_class, paste(path, "class_exp_nout.csv"))
      
      expression_class_mean <- mean(expression_class$mean_exp)
      
      expression_class_w_out_outgroup <- expression_class %>%
        filter(class_label != "" & class_label != "NA")
      
      expression_class_mean_w_out_outgroup <- mean(expression_class_w_out_outgroup$mean_exp)
      
      expr_class_plot <- ggplot(expression_class, aes(x = class_label, y = mean_exp)) +
        geom_col(fill = "darkblue") +
        geom_hline(yintercept = expression_class_mean, color = "red", linetype = "dashed") +
        geom_hline(yintercept = expression_class_mean_w_out_outgroup, color = "green") +
        labs(title = paste0(gene1, "_expr_per_class -- mean (without outgroup) = ", expression_class_mean_w_out_outgroup),
             x = "class_label",
             y = "mean_exp")
      
      ggsave(paste0(path, "genexp_per_class_nout.png"), 
             plot = expr_class_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
      # 2.2.4)
      
      expression_subclass <- genexpr_df %>%
        group_by(subclass_label) %>%
        summarise(mean_exp = mean(as.numeric(.data[[gene1]]), na.rm = TRUE))
      
      write.csv(expression_subclass, paste(path, "subclass_exp_nout.csv"))
      
      expression_subclass_mean <- mean(expression_subclass$mean_exp)
      
      expression_subclass_w_out_outgroup <- expression_subclass %>%
        filter(subclass_label != "" & subclass_label != "NA")
      
      expression_subclass_mean_w_out_outgroup <- mean(expression_subclass_w_out_outgroup$mean_exp)
      
      expr_subclass_plot <- ggplot(expression_subclass, aes(x = subclass_label, y = mean_exp)) +
        geom_col(fill = "purple") +
        geom_hline(yintercept = expression_subclass_mean, color = "red", linetype = "dashed") +
        geom_hline(yintercept = expression_subclass_mean_w_out_outgroup, color = "green") +
        labs(title = paste0(gene1, "_expr_per_subclass -- mean (without outgroup) = ", expression_subclass_mean_w_out_outgroup),
             x = "subclass_label",
             y = "mean_exp")
      
      ggsave(paste0(path, "genexp_per_subclass_nout.png"), 
             plot = expr_subclass_plot, 
             width = 10,  
             height = 10,  
             units = "in", 
             dpi = 300)
      
    }
    
  }
}






