#### Control package versions ####
#renv::restore() # Restore CRAN package versions specified in lockfile
# For any discrepancies, please refer to session info included in all HTML output files

#### Set species ####
species.name <- c("Lepisosteus oculatus","Esox lucius","Danio rerio")
names(species.name) <- c("LOC","ELU","DRE")


#### Step 1: Filter samples ####

##### Set input and parameters #####
step01.filter.samples <- list()
step01.filter.samples$input <- "analysis/01_Filter_Samples.Rmd"
step01.filter.samples$output.dir <- "../results/01_Filter_Samples"

# Create results directory
if (!dir.exists(step01.filter.samples$output.dir)) {
  dir.create(step01.filter.samples$output.dir, recursive=TRUE)
}

# List parameters
## For expression variability analysis, we require a minimum of 4 replicates per condition
## For organ expression specificity analysis, we require 2 replicates for spotted gar and 1 replicate for zebrafish and northern pike
step01.filter.samples$params <- list(
  list(species="LOC", species.name=species.name[["LOC"]], min.genes=6000, min.reads=0.2e6, min.replicates=4, min.cpm=1.0, normalize.by.condition=TRUE, set.scale=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.genes=10000, min.reads=0.3e6, min.replicates=4, min.cpm=1.0, normalize.by.condition=TRUE, set.scale=TRUE),
  list(species="DRE", species.name=species.name[["DRE"]], min.genes=10000, min.reads=0.5e6, min.replicates=4, min.cpm=1.0, normalize.by.condition=TRUE, set.scale=TRUE),
  list(species="LOC", species.name=species.name[["LOC"]], min.genes=6000, min.reads=0.2e6, min.replicates=2, min.cpm=1.0, normalize.by.condition=FALSE, set.scale=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.genes=10000, min.reads=0.3e6, min.replicates=1, min.cpm=1.0, normalize.by.condition=FALSE, set.scale=TRUE),
  list(species="DRE", species.name=species.name[["DRE"]], min.genes=10000, min.reads=0.5e6, min.replicates=1, min.cpm=1.0, normalize.by.condition=FALSE, set.scale=TRUE)
)

##### Run analysis script #####
for (p in (1:length(step01.filter.samples$params))) {
  print(paste("Species:", step01.filter.samples$params[[p]]$species))
  print(paste("Minimum replicates:", step01.filter.samples$params[[p]]$min.replicates))
  
  rmarkdown::render(
    input=step01.filter.samples$input,
    params=step01.filter.samples$params[[p]],
    output_file=file.path(
      "..", step01.filter.samples$output.dir,
      paste(step01.filter.samples$params[[p]]$species, step01.filter.samples$params[[p]]$min.replicates, sep="_", "reps.html")))
}

# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


#### Step 2: Estimate gene expression variability - with jackknife ####

##### Set input and parameters #####
step02.variability.jackknife <- list()
step02.variability.jackknife$input <- "analysis/02_Variability_Jackknife.Rmd"
step02.variability.jackknife$output.dir <- "../results/02_Variability_Jackknife"

# Create results directory
if (!dir.exists(step02.variability.jackknife$output.dir)) {
  dir.create(step02.variability.jackknife$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step02.variability.jackknife$params <- list(
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE, run.example=TRUE, ex.tissue="brain", ex.sex="F"),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE, run.example=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE, run.example=TRUE, ex.tissue="brain", ex.sex="F"),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE, run.example=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE, run.example=TRUE, ex.tissue="brain", ex.sex="F"),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE, run.example=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE, run.example=TRUE, ex.tissue="brain", ex.sex="F"),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE, run.example=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE, run.example=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, win.size=100, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE, run.example=FALSE)
)
# If qc1.only=FALSE, we use samples that have been filtered by both (1) sequencing quality and  (2) within-sample correlation
# If all.nonzero.matrix=TRUE, we consider only the set of genes with nonzero counts across all samples
# The last one is for an example computation without jackknife resampling

##### Run analysis script #####
for (p in (1:length(step02.variability.jackknife$params))) {
  print(paste("Species:", step02.variability.jackknife$params[[p]]$species))
  print(paste("Run jackknife?:", !step02.variability.jackknife$params[[p]]$run.example))
  
  if (step02.variability.jackknife$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step02.variability.jackknife$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step02.variability.jackknife$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  if (step02.variability.jackknife$params[[p]]$all.nonzero.matrix==FALSE) {
    if (step02.variability.jackknife$params[[p]]$run.example==TRUE) {
      rmarkdown::render(
        input=step02.variability.jackknife$input,
        params=step02.variability.jackknife$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste(step02.variability.jackknife$params[[p]]$species, "example.html", sep="_")))
    } else {
      rmarkdown::render(
        input=step02.variability.jackknife$input,
        params=step02.variability.jackknife$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste(step02.variability.jackknife$params[[p]]$species, ".html", sep="")))
    }       
    
  } else {
    if (step02.variability.jackknife$params[[p]]$run.example==TRUE) {
      rmarkdown::render(
        input=step02.variability.jackknife$input,
        params=step02.variability.jackknife$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste(step02.variability.jackknife$params[[p]]$species, "nonzero", "example.html", sep="_")))
    } else {
      rmarkdown::render(
        input=step02.variability.jackknife$input,
        params=step02.variability.jackknife$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste(step02.variability.jackknife$params[[p]]$species, "nonzero.html", sep="_")))
    }       
  }
}

# Clear workspace
keep <- ls()[grepl("step[0-9]*|species.name",ls())]
rm(list=setdiff(ls(), keep))
gc()


#### Step 3: Plot expression variability metrics ####

##### Set input and parameters #####
step03.variability.plots <- list()
step03.variability.plots$input <- "analysis/03_Variability_Plots.Rmd"
step03.variability.plots$output.dir <- "../results/03_Variability_Plots"

# Create results directory
if (!dir.exists(step03.variability.plots$output.dir)) {
  dir.create(step03.variability.plots$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step03.variability.plots$params <- list(
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=FALSE),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=FALSE),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=FALSE, combat=TRUE),
  list(species="LOC", species.name=species.name[["LOC"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE),
  list(species="ELU", species.name=species.name[["ELU"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE),
  list(species="DRE", species.name=species.name[["DRE"]], min.percentile=0.00, max.percentile=0.95, qc1.only=FALSE, all.nonzero.matrix=TRUE, combat=TRUE)
)

##### Run analysis script #####
for (p in (1:length(step03.variability.plots$params))) {
  print(paste("Species:", step03.variability.plots$params[[p]]$species))
  
  if (step03.variability.plots$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step03.variability.plots$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step03.variability.plots$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  if (step03.variability.plots$params[[p]]$all.nonzero.matrix==FALSE) {
    rmarkdown::render(
      input=step03.variability.plots$input,
      params=step03.variability.plots$params[[p]],
      output_file=file.path(
        "..", output.dir,
        paste(step03.variability.plots$params[[p]]$species, ".html", sep="")))      
    
    
  } else {
    rmarkdown::render(
      input=step03.variability.plots$input,
      params=step03.variability.plots$params[[p]],
      output_file=file.path(
        "..", output.dir,
        paste(step03.variability.plots$params[[p]]$species, "nonzero.html", sep="_")))
    
  }
}

# Clear workspace
keep <- ls()[grepl("step[0-9]*|species.name",ls())]
rm(list=setdiff(ls(), keep))
gc()


#### Step 4: Compute organ expression specificity ####

##### Set input and parameters #####
step04.expression.specificity <- list()
step04.expression.specificity$input <- "analysis/04_Expression_Specificity.Rmd"
step04.expression.specificity$output.dir <- "../results/04_Expression_Specificity"

# Create results directory
if (!dir.exists(step04.expression.specificity$output.dir)) {
  dir.create(step04.expression.specificity$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step04.expression.specificity$params <- list(
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=FALSE, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=TRUE, randomize.mean.expr=FALSE, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=12345, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=67890, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=FALSE, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=TRUE, randomize.mean.expr=FALSE, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=12345, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=67890, combat=FALSE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=FALSE, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=TRUE, randomize.mean.expr=FALSE, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=12345, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.30, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=67890, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=FALSE, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=TRUE, randomize.mean.expr=FALSE, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=12345, combat=TRUE),
  list(min.cpm=1.0, tau.cutoff=0.50, qc1.only=FALSE, all.nonzero.matrix=FALSE, randomize.mean.expr=TRUE, set.seed=67890, combat=TRUE)
)

##### Run analysis script #####
for (p in (1:length(step04.expression.specificity$params))) {
  
  if (step04.expression.specificity$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step04.expression.specificity$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step04.expression.specificity$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  if (step04.expression.specificity$params[[p]]$all.nonzero.matrix==FALSE) {
    if (step04.expression.specificity$params[[p]]$randomize.mean.expr==FALSE) {
      rmarkdown::render(
        input=step04.expression.specificity$input,
        params=step04.expression.specificity$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste("LOC_ELU_DRE",
                paste0("tau", step04.expression.specificity$params[[p]]$tau.cutoff, ".html"), sep="_")))
      
    } else {
      rmarkdown::render(
        input=step04.expression.specificity$input,
        params=step04.expression.specificity$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste("LOC_ELU_DRE",
                paste0("tau", step04.expression.specificity$params[[p]]$tau.cutoff),
                paste0("rnd", step04.expression.specificity$params[[p]]$set.seed, ".html"), sep="_")))
    }
    
  } else {
    if (step04.expression.specificity$params[[p]]$randomize.mean.expr==FALSE) {
      rmarkdown::render(
        input=step04.expression.specificity$input,
        params=step04.expression.specificity$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste("LOC_ELU_DRE", "nonzero",
                paste0("tau", step04.expression.specificity$params[[p]]$tau.cutoff, ".html"), sep="_")))
      
    } else {
      rmarkdown::render(
        input=step04.expression.specificity$input,
        params=step04.expression.specificity$params[[p]],
        output_file=file.path(
          "..", output.dir,
          paste("LOC_ELU_DRE", "nonzero",
                paste0("tau", step04.expression.specificity$params[[p]]$tau.cutoff),
                paste0("rnd", step04.expression.specificity$params[[p]]$set.seed, ".html"), sep="_")))
      
    }
  }
}

# Clear workspace
keep <- ls()[grepl("step[0-9]*|species.name",ls())]
rm(list=setdiff(ls(), keep))
gc()


#### Step 5: Generate orthology relationships ####

##### Set input and parameters #####
step05.teleost.ohnologs <- list()
step05.teleost.ohnologs$input <- "analysis/05_Infer_Teleost_Ohnologs.Rmd"
step05.teleost.ohnologs$output.dir <- "../results/05_Infer_Teleost_Ohnologs"

# Create results directory
if (!dir.exists(step05.teleost.ohnologs$output.dir)) {
  dir.create(step05.teleost.ohnologs$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
#step05.teleost.ohnologs$params <- list()


##### Run analysis script #####
rmarkdown::render(
  input=step05.teleost.ohnologs$input,
  output_file=file.path("..", step05.teleost.ohnologs$output.dir, "05_Infer_Teleost_Ohnologs.html"))


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


#### Step 6: Test for association with teleost ohnolog retention ####

##### Set input and parameters #####
step06.teleost.ohno.retention <- list()
step06.teleost.ohno.retention$input <- "analysis/06_Teleost_Ohnolog_Retention.Rmd"
step06.teleost.ohno.retention$output.dir <- "../results/06_Teleost_Ohnolog_Retention"

# Create results directory
if (!dir.exists(step06.teleost.ohno.retention$output.dir)) {
  dir.create(step06.teleost.ohno.retention$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step06.teleost.ohno.retention$params <- list(
  list(species="LOC", tau.cutoff=0.30, qc1.only=FALSE, combat=FALSE),
  list(species="LOC", tau.cutoff=0.50, qc1.only=FALSE, combat=FALSE),
  list(species="LOC", tau.cutoff=0.30, qc1.only=FALSE, combat=TRUE),
  list(species="LOC", tau.cutoff=0.50, qc1.only=FALSE, combat=TRUE)
)


##### Run analysis script #####
for (p in (1:length(step06.teleost.ohno.retention$params))) {
  
  if (step06.teleost.ohno.retention$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step06.teleost.ohno.retention$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step06.teleost.ohno.retention$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step06.teleost.ohno.retention$input,
    params=step06.teleost.ohno.retention$params[[p]],
    output_file=file.path(
      "..", output.dir,
      paste0("tau", step06.teleost.ohno.retention$params[[p]]$tau.cutoff, ".html"))
    )

}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


#### Step 6b: Disentangle effects of coding sequence selection and expression variability ####

##### Set input and parameters #####
step06b.teleost.retention.selection <- list()
step06b.teleost.retention.selection$input <- "analysis/06b_Teleost_Ohnolog_Retention_Selection.Rmd"
step06b.teleost.retention.selection$output.dir <- "../results/06b_Teleost_Ohnolog_Retention_Selection"

# Create results directory
if (!dir.exists(step06b.teleost.retention.selection$output.dir)) {
  dir.create(step06b.teleost.retention.selection$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step06b.teleost.retention.selection$params <- list(
  list(species="LOC", tau.cutoff=0.30, qc1.only=FALSE, combat=FALSE),
  list(species="LOC", tau.cutoff=0.50, qc1.only=FALSE, combat=FALSE),
  list(species="LOC", tau.cutoff=0.30, qc1.only=FALSE, combat=TRUE),
  list(species="LOC", tau.cutoff=0.50, qc1.only=FALSE, combat=TRUE)
)


##### Run analysis script #####
for (p in (1:length(step06b.teleost.retention.selection$params))) {
  
  if (step06b.teleost.retention.selection$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step06b.teleost.retention.selection$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step06b.teleost.retention.selection$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step06b.teleost.retention.selection$input,
    params=step06b.teleost.retention.selection$params[[p]],
    output_file=file.path("..", output.dir,
                          paste0("tau", step06b.teleost.retention.selection$params[[p]]$tau.cutoff, ".html"))
  )
  
}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


#### Step 7: Test for association with salmonid ohnolog retention ####

##### Set input and parameters #####
step07.salmonid.ohno.retention <- list()
step07.salmonid.ohno.retention$input <- "analysis/07_Salmonid_Ohnolog_Retention.Rmd"
step07.salmonid.ohno.retention$output.dir <- "../results/07_Salmonid_Ohnolog_Retention"

# Create results directory
if (!dir.exists(step07.salmonid.ohno.retention$output.dir)) {
  dir.create(step07.salmonid.ohno.retention$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step07.salmonid.ohno.retention$params <- list(
  list(species="ELU", tau.cutoff=0.30, qc1.only=FALSE, combat=FALSE),
  list(species="ELU", tau.cutoff=0.50, qc1.only=FALSE, combat=FALSE),
  list(species="ELU", tau.cutoff=0.30, qc1.only=FALSE, combat=TRUE),
  list(species="ELU", tau.cutoff=0.50, qc1.only=FALSE, combat=TRUE)
)


##### Run analysis script #####
for (p in (1:length(step07.salmonid.ohno.retention$params))) {
  
  if (step07.salmonid.ohno.retention$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step07.salmonid.ohno.retention$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step07.salmonid.ohno.retention$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step07.salmonid.ohno.retention$input,
    params=step07.salmonid.ohno.retention$params[[p]],
    output_file=file.path("..", output.dir,
                          paste0("tau", step07.salmonid.ohno.retention$params[[p]]$tau.cutoff, ".html"))
  )
  
}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


#### Step 7b: Disentangle effects of coding sequence selection and expression variability ####

##### Set input and parameters #####
step07b.salmonid.retention.selection <- list()
step07b.salmonid.retention.selection$input <- "analysis/07b_Salmonid_Ohnolog_Retention_Selection.Rmd"
step07b.salmonid.retention.selection$output.dir <- "../results/07b_Salmonid_Ohnolog_Retention_Selection"

# Create results directory
if (!dir.exists(step07b.salmonid.retention.selection$output.dir)) {
  dir.create(step07b.salmonid.retention.selection$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step07b.salmonid.retention.selection$params <- list(
  list(species="ELU", tau.cutoff=0.30, qc1.only=FALSE, combat=FALSE),
  list(species="ELU", tau.cutoff=0.50, qc1.only=FALSE, combat=FALSE),
  list(species="ELU", tau.cutoff=0.30, qc1.only=FALSE, combat=TRUE),
  list(species="ELU", tau.cutoff=0.50, qc1.only=FALSE, combat=TRUE)
)


##### Run analysis script #####
for (p in (1:length(step07b.salmonid.retention.selection$params))) {
  
  if (step07b.salmonid.retention.selection$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step07b.salmonid.retention.selection$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step07b.salmonid.retention.selection$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step07b.salmonid.retention.selection$input,
    params=step07b.salmonid.retention.selection$params[[p]],
    output_file=file.path("..", output.dir,
                          paste0("tau", step07b.salmonid.retention.selection$params[[p]]$tau.cutoff, ".html"))
  )
  
}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


#### Step 8: Test for variability-associated retention bias after controlling for gene function ####

##### Set input and parameters #####
step08.variability.go <- list()
step08.variability.go$input <- "analysis/08_Variability_GOTerms.Rmd"
step08.variability.go$output.dir <- "../results/08_Variability_GOTerms"

# Create results directory
if (!dir.exists(step08.variability.go$output.dir)) {
  dir.create(step08.variability.go$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step08.variability.go$params <- list(
  list(out.species="LOC", size.cutoff=5, n.tissues=3, qc1.only=FALSE, combat=FALSE),
  list(out.species="LOC", size.cutoff=5, n.tissues=3, qc1.only=FALSE, combat=TRUE)
)


##### Run analysis script #####
for (p in (1:length(step08.variability.go$params))) {
  
  if (step08.variability.go$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step08.variability.go$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step08.variability.go$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step08.variability.go$input,
    params=step08.variability.go$params[[p]],
    output_file=file.path("..", output.dir,
                          paste0(step08.variability.go$params[[p]]$out.species, ".html"))
  )
  
}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()



#### Step 9: Characterize expression divergence of teleost ohnolog pairs ####

##### Set input and parameters #####
step09.ohno.clusters <- list()
step09.ohno.clusters$input <- "analysis/09_Ohnolog_Divergence_Clustering.Rmd"
step09.ohno.clusters$output.dir <- "../results/09_Ohnolog_Divergence_Clustering"

# Create results directory
if (!dir.exists(step09.ohno.clusters$output.dir)) {
  dir.create(step09.ohno.clusters$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step09.ohno.clusters$params <- list(
  list(in.species="DRE", out.species="LOC", set.seed=12345, tau.cutoff=0.30, qc1.only=FALSE, combat=FALSE)
)


##### Run analysis script #####
for (p in (1:length(step09.ohno.clusters$params))) {
  
  if (step09.ohno.clusters$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step09.ohno.clusters$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step09.ohno.clusters$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step09.ohno.clusters$input,
    params=step09.ohno.clusters$params[[p]],
    output_file=file.path("..", output.dir,
                          paste(step09.ohno.clusters$params[[p]]$in.species, 
                                step09.ohno.clusters$params[[p]]$out.species, 
                                paste0("tau", step09.ohno.clusters$params[[p]]$tau.cutoff, ".html"),
                                sep="_"))
                          
  )
  
}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()



#### Step 10: Characterize groups of ohnolog pairs ####

##### Set input and parameters #####
step10.feat.ohno.clusters <- list()
step10.feat.ohno.clusters$input <- "analysis/10_Features_OhnoPairs.Rmd"
step10.feat.ohno.clusters$output.dir <- "../results/10_Features_OhnoPairs"

# Create results directory
if (!dir.exists(step10.feat.ohno.clusters$output.dir)) {
  dir.create(step10.feat.ohno.clusters$output.dir, recursive=TRUE, showWarnings=FALSE)
}

# List parameters
step10.feat.ohno.clusters$params <- list(
  list(in.species="DRE", in.species.name="Danio rerio", out.species="LOC", pvalue.cutoff=0.05, tau.cutoff=0.30, qc1.only=FALSE, combat=FALSE)
)


##### Run analysis script #####
for (p in (1:length(step10.feat.ohno.clusters$params))) {
  
  if (step10.feat.ohno.clusters$params[[p]]$combat==FALSE) {
    output.dir <- file.path(step10.feat.ohno.clusters$output.dir, "no_combat", "full_qc")
  } else {
    output.dir <- file.path(step10.feat.ohno.clusters$output.dir, "combat", "full_qc")
  }
  
  if (!dir.exists(output.dir)) { dir.create(output.dir, recursive=TRUE, showWarnings=FALSE) }
  
  rmarkdown::render(
    input=step10.feat.ohno.clusters$input,
    params=step10.feat.ohno.clusters$params[[p]],
    output_file=file.path("..", output.dir,
                          paste(step10.feat.ohno.clusters$params[[p]]$in.species, 
                                step10.feat.ohno.clusters$params[[p]]$out.species, 
                                paste0("tau", step10.feat.ohno.clusters$params[[p]]$tau.cutoff, ".html"),
                                sep="_"))
    
  )
  
}


# Clear workspace
rm(list=setdiff(ls(), ls()[grepl("step[0-9]*|species.name",ls())]))
gc()


# Save parameters
#### Notes ####

