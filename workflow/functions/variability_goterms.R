#### Notes ####

#### Libraries ####
library(dplyr)

#### Sourced functions ####

#### Functions ####

# Step 1:
# For each GO Slim term, randomly select a subset of orthologs of singletons (ortho-singletons)
# to match the size of orthologs of ohnologs (ortho-ohnologs)
equilibrate_gene_lists_per_go_term <- function(uniq.ortho.var, min.size=5, seed=12345) {
  set.seed(seed)
  
  ## Number of ortho-ohnologs and ortho-singletons per GO Slim term
  size.per.term.and.wgd.status <- uniq.ortho.var %>%
    dplyr::group_by(GOSlim.Accession, GOSlim.Description, Teleost.Status) %>%
    dplyr::summarise(
      n = n()
    ) %>%
    dplyr::ungroup()
  
  ## Remove GO Slim terms with fewer than min.size ortho-ohnologs or ortho-singletons
  size.per.term.and.wgd.status.cutoff <- size.per.term.and.wgd.status %>%
    dplyr::filter(n>min.size) %>%
    dplyr::group_by(GOSlim.Accession, GOSlim.Description) %>%
    dplyr::filter(n()>1) %>%
    dplyr::ungroup()
  
  ## Remaining GO Slim terms
  go.terms <- unique(size.per.term.and.wgd.status.cutoff$GOSlim.Description)
  
  ## Initialize empty data frame
  sample.ortho.single.ohno.all.terms <-
    data.frame("Gene.stable.ID"=character(), "GOSlim.Accession"=character(),
               "GOSlim.Description"=character(), "Teleost.Status"=character(),
               "LOC"=character(), "Mean_Local_Rank_Log2CV"=numeric())
  
  for (go in go.terms) {
    ## Retrieve random sample of ortho-singletons to match size of ortho-ohnologs
    sample.ortho.single <-
      sample(uniq.ortho.var$LOC[
        uniq.ortho.var$GOSlim.Description==go &
          uniq.ortho.var$Teleost.Status=="singleton"],
        size.per.term.and.wgd.status.cutoff$n[
          size.per.term.and.wgd.status.cutoff$GOSlim.Description==go &
            size.per.term.and.wgd.status.cutoff$Teleost.Status=="ohnologs"
        ]
      )
    
    ## Bind full set of ortho-ohnologs and random subset of ortho-singletons
    sample.ortho.single.ohno <- uniq.ortho.var %>%
      dplyr::filter(GOSlim.Description==go) %>%
      dplyr::filter(LOC %in% sample.ortho.single | Teleost.Status=="ohnologs")
    
    sample.ortho.single.ohno.all.terms <-
      rbind(sample.ortho.single.ohno.all.terms, sample.ortho.single.ohno)
  }
  
  return(sample.ortho.single.ohno.all.terms)
}

# Step 2:
# Per GO Slim term and teleost duplication status, compute mean expression variability rank
# Also compute variability fold-change,
# defined as the log2 ratio of variability of ortho-ohnologs to ortho-singletons
compute_mean_var_per_go_term_wgd_status <- function(uniq.ortho.var, min.size=5, log2FC=TRUE, term.size=TRUE, prop.ohnologs=FALSE) {
  mean.var.rank <- uniq.ortho.var %>%
    dplyr::group_by(GOSlim.Accession, GOSlim.Description, Teleost.Status) %>%
    dplyr::summarise(
      Mean.Var.Rank = mean(Mean_Local_Rank_Log2CV),
      Status.Size = n() ## Number of gar orthologs per GO Slim - Teleost.Status
    ) %>%
    dplyr::ungroup() %>%
    tidyr::pivot_wider(names_from=Teleost.Status,
                       values_from=c(Mean.Var.Rank, Status.Size),
                       names_sep=".") %>%
    ## Remove GO Slim terms with ortho-ohnologs or ortho-singletons fewer than min.size
    dplyr::filter(Status.Size.singleton>min.size & Status.Size.ohnologs>min.size)
  
  # Log2 fold change
  if (log2FC==TRUE) {
    mean.var.rank$log2FC <-
      log2(mean.var.rank$Mean.Var.Rank.ohnologs / mean.var.rank$Mean.Var.Rank.singleton)
    
    mean.var.rank <-
      mean.var.rank[,c("GOSlim.Accession","GOSlim.Description",
                       "Mean.Var.Rank.ohnologs","Mean.Var.Rank.singleton",
                       "log2FC","Status.Size.ohnologs","Status.Size.singleton")]
  }
  
  # Total number of orthologs per GO Slim term
  if (term.size==TRUE) {
    mean.var.rank$Size <-
      mean.var.rank$Status.Size.ohnologs + mean.var.rank$Status.Size.singleton
  }
  
  # Proportion of ortho-ohnologs per GO Slim term
  if (prop.ohnologs==TRUE) {
    mean.var.rank$Prop.ohnologs <-
      mean.var.rank$Status.Size.ohnologs / mean.var.rank$Size
  }
  
  return(mean.var.rank)
}