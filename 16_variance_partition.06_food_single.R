#!/usr/bin/env Rscript

# Fit the archived species-level single-food models and generate the Figure 6D panels.
# Rscript 16_variance_partition.06_food_single.R
# Rscript 16_variance_partition.06_food_single.R plot [lm_assoc_food_EUadmix.krak.rds]
#
# Model inputs:
# - single_food_metadata.rds is the original no-SI GR metadata_GR object,
#   with fastqID, LCT, age, bmi, sex, EUadmix and the untransformed food columns.
# - single_food_species_profiles.rds is a list with krak, meph and phylo entries
#   corresponding to the archived GR selected species panels (S, S and S1).
#   Each entry has abundance (raw taxa x fastqID fractions) and taxonomy
#   (a named vector of TAXNAME values keyed by row name of abundance).
#   Taxon row names use the original cross-tool IDs, with optional taxid_ prefixes.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(!length(args) || (length(args) <= 2L && args[1] == "plot"))
out <- "single_food_results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Explicit translations, categories and ordering reproduce the supplied reference.
keys <- list(
  "Fish & Meat" = c("hval", "ammassat", "rensdyr_moskus", "mattak", "torsk", "oksekød", "sæl", "spæk", "hellefisk", "andenfisk", "tørret_fisk_og_kød", "lam", "ørred", "fiskepålæg", "svinekød", "kødpålæg", "fuglevildt", "fjerkræ"),
  "Dairy" = c("Dairy_products", "ost"),
  "Fast food" = c("chips", "færdigretter", "pommesfrites"),
  "Grains" = c("rugbrød", "morgenmadsprodukter", "franskbrød", "ris", "havregrød", "pasta"),
  "Vegetables" = c("kartofler", "gulerødder", "kål", "blandedegrøntsager", "tomat"),
  "Fruits" = c("andenfriskfrugt", "æbler_pærer_bananer", "bær", "appelsiner_grapefrugt", "frugtjuice"),
  "Sweets" = c("slik", "saftevand", "sodavand", "sukkerikaffeogte", "kage"),
  "Coffee" = "Coffee_cups_daily")
labels <- list(
  c("Whale", "Capelin", "Reindeer / muskox", "Mattak", "Cod", "Beef", "Seal", "Blubber", "Halibut", "Other fish", "Dried fish / meat", "Lamb", "Trout / salmon", "Fish spreads", "Pork", "Cold cuts", "Game birds", "Poultry"),
  c("Milk products", "Cheese"), c("Chips", "Ready-to-eat dishes", "French fries"),
  c("Rye bread", "Breakfast cereal", "Wheat bread", "Rice", "Oats / oatmeal", "Pasta"),
  c("Potatoes", "Carrots", "Cruciferous vegetables", "Mixed vegetables", "Tomatoes"),
  c("Other fruit", "Apple / pear / banana", "Berries", "Orange / grapefruit", "Fruit juice"),
  c("Candy / chocolate", "Cordial", "Soft drinks", "Sugar in coffee / tea", "Cakes / pastries"), "Cups daily")
meta <- data.frame(covariate = unlist(keys, use.names=FALSE),
                   label = unlist(labels), group = rep(names(keys), lengths(keys)),
                   stringsAsFactors=FALSE)
traditional <- c("hval", "ammassat", "rensdyr_moskus", "mattak", "torsk", "sæl", "spæk", "hellefisk", "andenfisk", "tørret_fisk_og_kød", "ørred", "fuglevildt", "bær")
extra <- data.frame(covariate=c("mælkeprodukter", "pizza_burger", "sukkerikaffe", "sukkerite", "B2018_alcohol_g1000kcal"),
                    label=c("Milk products (original)", "Pizza / burger", "Sugar in coffee", "Sugar in tea", "Alcohol"),
                    group=c("Dairy", "Fast food", "Sweets", "Sweets", "Alcohol"))
allmeta <- rbind(meta, extra)

if (!length(args)) {
  # Models and transformations from population_analysis.20251007.R
  # and population_species_data_preparation.20251007.R.
  source("utils/abundance_transforms.R")
  source("utils/fit_variance_partition.R")
  metadata <- as.data.frame(readRDS("single_food_metadata.rds"))
  profiles <- readRDS("single_food_species_profiles.rds")
  tools <- c("krak", "meph", "phylo")
  foods <- allmeta$covariate
  base_covariates <- c("LCT", "age", "bmi", "sex")
  stopifnot(all(tools %in% names(profiles)),
            all(c("fastqID", base_covariates, "EUadmix", foods) %in% names(metadata)),
            !anyNA(metadata$fastqID), !anyDuplicated(metadata$fastqID),
            !anyNA(metadata$sex))
  rownames(metadata) <- metadata$fastqID

  transformed <- setNames(lapply(tools, function(tool) {
    x <- as.matrix(profiles[[tool]]$abundance)
    species_names <- profiles[[tool]]$taxonomy
    ids <- sub("^taxid_", "", rownames(x))
    stopifnot(nrow(x) > 1L, !anyDuplicated(ids), !is.null(rownames(x)),
              !anyDuplicated(colnames(x)), all(metadata$fastqID %in% colnames(x)),
              all(rownames(x) %in% names(species_names)), !anyDuplicated(names(species_names)),
              !anyNA(species_names[rownames(x)]))
    x <- x[, metadata$fastqID, drop = FALSE]
    stopifnot(all(is.finite(x)), all(x >= 0), any(x > 0))
    clr <- CLRnorm(x, adds = if (any(x == 0)) min(x[x > 0]) / 10 else 0)
    t(apply(clr, 1, qtrans_grp, grp = metadata$sex))
  }), tools)

  fit_food <- function(food, ancestry_adjusted, lactase_persistent = FALSE) {
    covariates <- c(if (!lactase_persistent) "LCT", base_covariates[-1], food,
                    if (ancestry_adjusted) "EUadmix")
    samples <- if (lactase_persistent) which(metadata$LCT == 2) else seq_len(nrow(metadata))
    model_data <- metadata[samples, covariates, drop = FALSE]
    stopifnot(is.numeric(model_data[[food]]), all(model_data[[food]] >= 0, na.rm = TRUE))
    model_data[[food]] <- sqrt(model_data[[food]])
    model_data <- droplevels(model_data[complete.cases(model_data), , drop = FALSE])
    formula_text <- paste("~", paste(covariates, collapse = " + "))
    if (nrow(model_data) <= ncol(model.matrix(as.formula(formula_text), model_data))) {
      stop("Insufficient complete samples for ", food, " (EUadmix adjusted: ", ancestry_adjusted, ")")
    }

    by_tool <- lapply(tools, function(tool) {
      # BH covers all coefficient tests over the species fitted by this tool,
      # before retaining the food coefficient for the figure.
      res <- lm_da_wrap_variance_partition(
        transformed[[tool]][, rownames(model_data), drop = FALSE],
        model_data, formula_text, abun_tool = tool, transform = "CLR_QT",
        padj.method = "BH", force_redo = TRUE, write.file = FALSE
      )
      res <- res[res$covariate == food,
                 c("TAXNAME", "taxon", "p.value", "fdr", "variance_partition", "effect", "se")]
      res$TAXNAME <- unname(profiles[[tool]]$taxonomy[res$taxon])
      res$taxon <- sub("^taxid_", "", res$taxon)
      names(res)[names(res) == "variance_partition"] <- "variancePartition"
      names(res)[names(res) != "taxon"] <- paste0(names(res)[names(res) != "taxon"], ".", tool)
      res
    })

    # Species-only equivalent of the archived three-tool merge for Fig. 6.
    merged <- Reduce(function(a, b) merge(a, b, by = "taxon", all = TRUE), by_tool)
    merged$TAXNAME <- with(merged, ifelse(!is.na(TAXNAME.krak), TAXNAME.krak,
                                         ifelse(!is.na(TAXNAME.meph), TAXNAME.meph, TAXNAME.phylo)))
    merged$fdr <- with(merged, ifelse(!is.na(fdr.krak), fdr.krak,
                                    ifelse(!is.na(fdr.meph), fdr.meph, fdr.phylo)))
    merged$rank <- "Species"
    merged$covariate <- food
    merged$subset <- if (lactase_persistent) "LCT_2" else "GR"
    merged$n_samples <- nrow(model_data)
    merged
  }

  all_results <- lapply(c(FALSE, TRUE), function(adjusted) {
    result <- do.call(rbind, lapply(foods, fit_food, ancestry_adjusted = adjusted))
    # The archived Fig. 6 export includes mælkeprodukter_LP alongside
    # mælkeprodukter from all GR samples. Its Dairy_products_LP rows were excluded.
    result <- rbind(result, fit_food("mælkeprodukter", adjusted, lactase_persistent = TRUE))
    suffix <- if (adjusted) "EUadmix" else "no_admix"
    saveRDS(result, file.path(out, paste0("single_food_species_", suffix, ".rds")))
    result
  })
  d <- subset(all_results[[2]], !is.na(TAXNAME.krak))
  saveRDS(d, file.path(out, "lm_assoc_food_EUadmix.krak.rds"))
} else {
  input <- if (length(args) == 2L) args[2] else "lm_assoc_food_EUadmix.krak.rds"
  d <- as.data.frame(readRDS(input))
}

stopifnot(all(c("TAXNAME", "covariate", "fdr", "variancePartition.krak") %in% names(d)))
stopifnot(setequal(allmeta$covariate, setdiff(unique(d$covariate), "sex")))

# Count unique TAXNAME within each food using the merged fdr < 0.05.
# For repeated significant pairs retain the smallest-fdr row, with input order
# breaking ties. This affects only mælkeprodukter in the supplied data.
s <- d[!is.na(d$fdr) & d$fdr < .05 & !is.na(d$TAXNAME), ]
s <- s[order(s$fdr), ]
s <- s[!duplicated(s[c("covariate", "TAXNAME")]), ]
values <- function(k) {
  v <- s$variancePartition.krak[s$covariate == k]
  v[is.finite(v)]
}
summary <- do.call(rbind, lapply(allmeta$covariate, function(k) {
  v <- values(k)
  q <- if(length(v)) quantile(v, c(0,.25,.5,.75,1), names=FALSE) else rep(NA_real_,5)
  data.frame(covariate=k, n_significant=sum(s$covariate==k), n_variance=length(v),
             minimum=q[1], q1=q[2], median=q[3], q3=q[4], maximum=q[5],
             mean=if(length(v)) mean(v) else NA_real_)
}))
write.table(merge(allmeta, summary, sort=FALSE), file.path(out,"food_association_summary.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
write.table(s[s$covariate %in% allmeta$covariate,c("TAXNAME","covariate","fdr","variancePartition.krak")], file.path(out,"significant_bacteria.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

draw <- function(m) {
  groups <- unique(m$group)
  sizes <- vapply(groups, function(g) sum(m$group==g), integer(1))
  # Physical panel width scales with food count, with extra space for Coffee's axis.
  gap <- .009
  left <- .060
  usable <- .983-left-gap*(length(groups)-1)-.026
  panel_sizes <- pmax(sizes, 2.4)
  unit <- usable/sum(panel_sizes)
  starts <- left + c(0,head(cumsum(panel_sizes*unit+gap),-1))
  starts[seq_along(groups) >= match("Coffee",groups)] <- starts[seq_along(groups) >= match("Coffee",groups)] + .026
  cols <- c("Fish & Meat"="#5986AC", Dairy="#909090", "Fast food"="#E9A000", Grains="#83CDB9", Vegetables="#54834E", Fruits="#FF858C", Sweets="#8F79D8", Coffee="#A15C2B", Alcohol="#827259")
  par(mar=rep(0,4), oma=rep(0,4), family="sans")
  plot.new(); plot.window(c(0,1),c(0,1))
  legend("top", inset=.002, legend=c("diet category", "traditional Greenlandic", "imported food"),
         fill=c(NA,"#355155","#83A98B"), border=NA, bty="n", horiz=TRUE, cex=1.0)
  for(i in seq_along(groups)) {
    g <- groups[i]; mm <- m[m$group==g,]; n <- nrow(mm)
    x0 <- starts[i]; x1 <- x0+panel_sizes[i]*unit
    par(fig=c(x0,x1,.735,.891),new=TRUE,mar=rep(0,4))
    plot.new(); plot.window(c(.5,n+.5),c(0,90),xaxs="i",yaxs="i")
    counts <- summary$n_significant[match(mm$covariate,summary$covariate)]
    rect(seq_len(n)-.44,0,seq_len(n)+.44,counts,
         col=ifelse(mm$covariate %in% traditional,"#355155","#83A98B"),border=NA)
    axis(1,at=seq_len(n),labels=FALSE,tck=-.025,col="#777777")
    if(i==1 || g=="Coffee") axis(2,at=seq(0,80,20),las=1,tck=-.025,col="#777777",cex.axis=.9)
    box(col="#888888")
    if(i==1) mtext("Number of bacteria",2,line=2.7,cex=.95)
    par(fig=c(x0,x1,.891,.930),new=TRUE,mar=rep(0,4))
    plot.new(); plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
    rect(0,0,1,1,col="#D9D9D9",border="#777777")
    text(.5,.5,if(g=="Fast food") "Fast\nfood" else g,cex=if(n<4) .80 else 1)
    par(fig=c(x0,x1,.245,.675),new=TRUE,mar=rep(0,4))
    vv <- lapply(mm$covariate,values)
    ymax <- max(.05,unlist(vv),na.rm=TRUE)
    ylim <- if(g=="Coffee") c(0,.10) else c(.0085,max(.0505,ymax*1.04))
    plot.new(); plot.window(c(.5,n+.5),ylim,xaxs="i",yaxs="i")
    for(j in seq_len(n)) if(length(vv[[j]])) {
      boxplot(vv[[j]],at=j,add=TRUE,axes=FALSE,boxwex=.72,
              col=adjustcolor(cols[g],alpha.f=.43),border=cols[g],
              outline=TRUE,staplewex=0,medlwd=2,
              whisklty=1,pch=16,cex=.55,outcol=adjustcolor(cols[g],alpha.f=.5))
    }
    axis(1,at=seq_len(n),labels=FALSE,tck=-.015,col="#777777")
    text(seq_len(n),par("usr")[3]-.0012,mm$label,srt=48,adj=1,xpd=NA,cex=.88,col="#494949")
    if(i==1 || g=="Coffee") {
      ticks <- if(g=="Coffee") c(0,.05,.10) else seq(.01,.05,.01)
      axis(2,at=ticks,labels=sprintf("%.2f",ticks),las=1,tck=-.025,col="#777777",cex.axis=.9)
    }
    box(col="#888888")
    if(i==1) mtext("Variance explained per bacteria",2,line=2.7,cex=.95)
  }
}
save_plot <- function(m,stem,width) {
  png(file.path(out,paste0(stem,".png")),width=width,height=8.6,units="in",res=200,type="cairo")
  draw(m); dev.off()
  pdf(file.path(out,paste0(stem,".pdf")),width=width,height=8.6,useDingbats=FALSE)
  draw(m); dev.off()
}
save_plot(meta,"single_food_reference",13.5)
save_plot(allmeta,"single_food_all",15.8)
cat("Created PNG/PDF figures and summary TSV files in",out,"\n")

