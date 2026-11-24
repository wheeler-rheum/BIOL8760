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
overlap <- function(proteomics_match, transcriptomics_match, k) {
  proteomics_match <- proteomics_match[order(proteomics_match[[2]]), ]
  transcriptomics_match <- transcriptomics_match[order(transcriptomics_match[[2]]), ]
  downp <- proteomics_match[[1]][1:k]        # most negative in list 1
  downt <- transcriptomics_match[[1]][1:k]
  uppr   <- rev(proteomics_match[[1]])[1:k]   # most positive in list 1
  upt   <- rev(transcriptomics_match[[1]])[1:k]
  list(
    concordant_up   = intersect(uppr, upt),
    concordant_down = intersect(downp, downt),
    discordant_pup_tdown = intersect(uppr, downt),
    discordant_pdown_tup = intersect(downp, upt)
  )
}

res <- overlap(proteomics_match, transcriptomics_match, k = 50)
res$concordant_up
res$concordant_down
res$discordant_pup_tdown
res$discordant_pdown_tup

# Create a table of the overlap results
overlap_table <- data.frame(
  category = rep(names(res), lengths(res)),
  gene     = unlist(res, use.names = FALSE),
  stringsAsFactors = FALSE
)

write.csv(overlap_table, "~/galaxy_outputs/rrho_overlap_genes.csv", row.names = FALSE)
gx_put('~/galaxy_outputs/rrho_overlap_genes.csv')
