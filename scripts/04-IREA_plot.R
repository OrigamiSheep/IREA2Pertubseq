setwd("Pertubseq")
source("utils/02-IREA_function.R")

ex_mat <- read.table("../scMST_ImmuneDictionary/examples/ex_gene.txt", header = T, row.names = 1, sep = "\t")
rownames(ex_mat) <- toupper(rownames(ex_mat))

irea.res <- IREA(input.mat = ex_mat, ref.db = "ref/293T/Gene_A.rds")

IREA.plot(irea.res$aCTLA4_to_Ctrl, n_top = 20)

batch_results <- IREA_batch(input.mat = ex_mat)

batch_results$aPD1_to_Ctrl

irea.res$aPD1_to_Ctrl

saveRDS(batch_results, file = "IREA_test.RDS")





