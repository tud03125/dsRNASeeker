# Plotting block from applications/GSE162876_FPC/scripts/run_gene_gsea_candidate_link.R
library(dplyr)
library(ggplot2)
library(stringr)
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
data <- read.delim(args[1],check.names=FALSE)
stopifnot(nrow(data)==60)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
for (k in LETTERS[1:4]) {
  fg_export <- data[data$panel==k, ]
  fg_export$padj <- fg_export$FDR
  top_n <- 15
  dataset_label <- unique(fg_export$dataset)
  case_label <- c("FPC_Mild","FPC_Advanced","NASH","HSV1")[match(k,LETTERS)]
  control_label <- c("FPC_Control","FPC_Control","Normal_weight","MOCK")[match(k,LETTERS)]
plot_df <- fg_export %>%
  filter(!is.na(padj), is.finite(padj)) %>%
  arrange(padj, desc(abs(NES))) %>%
  slice_head(n = top_n) %>%
  mutate(pathway_label = str_replace_all(pathway, "^HALLMARK_", ""),
         pathway_label = str_replace_all(pathway_label, "_", " "),
         pathway_label = factor(pathway_label, levels = rev(pathway_label)),
         sig = -log10(pmax(padj, 1e-300)))

p <- ggplot(plot_df, aes(x = NES, y = pathway_label)) +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = 2) +
  geom_point(aes(size = sig, fill = NES), shape = 21, color = "black", stroke = 0.35) +
  geom_text(aes(label = ifelse(candidate_leading_edge_n > 0, candidate_leading_edge_n, "")),
            size = 3, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "NES") +
  scale_size_continuous(name = expression(-log[10](FDR)), range = c(3, 10)) +
  labs(
    title = paste0(dataset_label, ": Hallmark GSEA"),
    subtitle = "Numbers inside bubbles = dsRNASeeker candidate-associated leading-edge genes",
    x = paste0("Normalized enrichment score (", case_label, " vs ", control_label, ")"),
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5),
        axis.text.y = element_text(size = 10))

ggsave(file.path(args[2],paste0("FigureS6",k,".png")),p,width=12,height=8,dpi=300)
}
