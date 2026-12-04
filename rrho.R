install.packages("devtools")
devtools::install_github("RRHO2/RRHO2", build_opts = c("--no-resave-data", "--no-manual"))
library(RRHO2)

#Import files
proteomics <- read.delim("~/galaxy_imports/102", header = FALSE)
transcriptomics <- read.delim("~/galaxy_imports/112", header = FALSE)

# Deduplicate the files
proteomics     <- proteomics[!duplicated(proteomics[[1]]), ]
transcriptomics <- transcriptomics[!duplicated(transcriptomics[[1]]), ]

# Keep only common genes between the two analyses
common <- intersect(proteomics[[1]], transcriptomics[[1]])
proteomics_match      <- proteomics[match(common, proteomics[[1]]), ]
transcriptomics_match <- transcriptomics[match(common, transcriptomics[[1]]), ]

# Run the RRHO2 comparison (https://github.com/RRHO2/RRHO2/blob/master/README.md)
rrho <- RRHO2_initialize(proteomics_match, transcriptomics_match, labels = c("Proteomics", "Transcriptomics"), log10.ind = TRUE)
RRHO2_heatmap(rrho)
RRHO2_vennDiagram(rrho, type="dd")
RRHO2_vennDiagram(rrho, type="uu")
RRHO2_vennDiagram(rrho, type="ud")
RRHO2_vennDiagram(rrho, type="du")

# Make lists of the overlapping genes
types <- c("uu", "dd", "ud", "du")
overlap_table <- do.call(rbind, lapply(types, function(t) {
  genes <- rrho[[paste0("genelist_", t)]][[paste0("gene_list_overlap_", t)]]
  if (length(genes) == 0) return(NULL)
  data.frame(category = t, gene = as.character(genes), stringsAsFactors = FALSE)
}))
table(overlap_table$category)  # counts per category

write.csv(overlap_table, "~/galaxy_outputs/rrho_overlap_genes.csv", row.names = FALSE)
gx_put('~/galaxy_outputs/rrho_overlap_genes.csv')
