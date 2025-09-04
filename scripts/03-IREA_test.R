setwd("Pertubseq")
source("utils/02-IREA_function.R")

ex_mat <- read.table("../scMST_ImmuneDictionary/examples/ex_gene.txt", header = T, row.names = 1, sep = "\t")
rownames(ex_mat) <- toupper(rownames(ex_mat))

irea.res <- IREA(input.mat = ex_mat, ref.db = "ref/293T/Gene_A.qs")

pathway_df <- SCPA_list_to_df(result)

SCPA_plot(pathway_df) 

result <- SCPA_analysis(
  ref_dir = "ref/293T/",
  gene = c("ADCY2", "ADCY3"),
   hallmark_path = "resource/h.all.v2023.1.Hs.symbols.gmt.txt"
)
