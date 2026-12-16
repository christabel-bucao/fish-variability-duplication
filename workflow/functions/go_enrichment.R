#### Notes ####

#### Libraries ####
library(GOstats)

#### Sourced functions ####

#### Functions ####

run_gostats_pipeline <- function(foreground, background, annotation.db, pvalue.cutoff, go.ontology="BP") {
  # Initialize
  gostats.analysis <- list()
  
  gostats.analysis$genes <- list()
  gostats.analysis$genes$foreground <- foreground
  gostats.analysis$genes$background <- background
  
  gostats.analysis$over <- list()
  gostats.analysis$under <- list()
  
  # Set parameters
  # Enrichment
  print("Setting parameters")
  gostats.analysis$over$params <-
    new("GOHyperGParams",
        geneIds=foreground,
        universeGeneIds=background,
        annotation=annotation.db,
        ontology=go.ontology,
        pvalueCutoff=pvalue.cutoff,
        conditional=TRUE,
        testDirection="over")
  
  # Depletion
  gostats.analysis$under$params <-
    new("GOHyperGParams",
        geneIds=foreground,
        universeGeneIds=background,
        annotation=annotation.db,
        ontology=go.ontology,
        pvalueCutoff=pvalue.cutoff,
        conditional=TRUE,
        testDirection="under")
  
  # Run conditional hypergeometric test
  print("Running conditional hypergeometric test")
  gostats.analysis$over$results <- hyperGTest(gostats.analysis$over$params)
  gostats.analysis$under$results <- hyperGTest(gostats.analysis$under$params)
  
  # Summarize results
  print("Summarizing results")
  gostats.analysis$over$summary <- summary(gostats.analysis$over$results)
  gostats.analysis$under$summary <- summary(gostats.analysis$under$results)
  
  gostats.analysis$over$summary$LogEnrichment <-
    log2(gostats.analysis$over$summary$Count / gostats.analysis$over$summary$ExpCount)
  
  gostats.analysis$under$summary$LogEnrichment <-
    log2(gostats.analysis$under$summary$Count / gostats.analysis$under$summary$ExpCount)
  
  return(gostats.analysis)
}