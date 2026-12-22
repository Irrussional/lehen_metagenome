suppressPackageStartupMessages({library(ape); library(phangorn)})
here <- paste0(Sys.getenv("LEHEN_ROOT", "."), "/1_AZA_new/25_structural_ADH_analysis/specificity")
d <- file.path(here, "iqtree_fe_adh")
ko <- read.delim(file.path(here, "clean49/outgroup_candidates_KO.tsv"))
gc <- read.delim("10_metabolic_guild_assignment/guild_calls_49.tsv")
orf <- function(t) sub("^cohort__", "", t)
nm <- function(t) { m <- sub("~.*$", "", orf(t)); paste0(gc$display_name[match(m, gc$mag_id)], " (", orf(t), ")") }
MAZEI <- "0012A__spades_metabat2__bin.25"
out <- character(0); say <- function(...) { s <- sprintf(...); out <<- c(out, s); cat(s, "\n") }
inside_all <- NULL
for (s in "adh188") {
  say("==== %s ====", s); mem <- list()
  mem_ok <- function() Filter(Negate(is.null), mem)
  for (seed in if (s == "adh188") 1:10 else 1:5) {
    pre <- if (s == "adh188" && seed == 1) "adh188_s1" else sprintf("%s_s%d_fx", s, seed)
    f <- file.path(d, paste0(pre, ".treefile")); if (!file.exists(f) || !file.exists(file.path(d, paste0(pre, ".contree")))) { say("seed %d: missing or unfinished", seed); next }
    lnl <- sub(".*: ", "", grep("^Log-likelihood of the tree", readLines(sub("treefile$", "iqtree", f)), value = TRUE)[1])
    mdl <- sub(".*: ", "", grep("^(Best-fit model according to BIC|Model of substitution)", readLines(sub("treefile$", "iqtree", f)), value = TRUE)[1])
    tr <- read.tree(f)
    orig <- sub('^>', '', sub(' .*', '', grep('^>', readLines(file.path(d, paste0(s, '_trim.afa'))), value = TRUE)))
    k <- match(tr$tip.label, gsub('~', '_', orig, fixed = TRUE)); stopifnot(!anyNA(k)); tr$tip.label <- orig[k]
    og <- tr$tip.label[orf(tr$tip.label) %in% ko$orf_id[ko$ko %in% c("K01735", "K13829")]]
    mono <- is.monophyletic(unroot(tr), og)
    if (mono) tr <- root(tr, outgroup = og, resolve.root = TRUE) else tr <- midpoint(tr)
    panel <- grep("^panel__", tr$tip.label, value = TRUE)
    n <- getMRCA(tr, panel); lab <- tr$node.label[n - Ntip(tr)]
    tips <- tr$tip.label[unlist(Descendants(tr, n, "tips"))]
    coh <- sort(grep("^cohort__", tips, value = TRUE)); mem[[seed]] <- coh
    say("seed %d: model %s, lnL %s; DHQS outgroup monophyletic %s; clade %d tips, %d cohort; SH-aLRT/UFBoot %s; DhaT inside %s; M. mazei bin.25 inside %s",
        seed, mdl, lnl, mono, length(tips), length(coh), lab, any(grepl("^negctrl__", tips)), any(grepl(MAZEI, coh, fixed = TRUE)))
  }
  mem <- mem_ok(); if (!length(mem)) next
  same <- length(unique(lapply(mem, paste, collapse = "|"))) == 1
  say("clade membership identical across seeds: %s", same)
  core <- Reduce(intersect, mem); any_in <- sort(unique(unlist(mem)))
  say("cohort Fe-ADHs inside in every seed (%d):", length(core)); for (t in core) say("   %s", nm(t))
  if (!same) { say("inside in some seeds only:"); for (t in setdiff(any_in, core)) say("   %s", nm(t)) }
  inside_all <- if (is.null(inside_all)) core else intersect(inside_all, core)
}
say("==== inside in every tree (%d) ====", length(inside_all)); for (t in inside_all) say("   %s", nm(t))
writeLines(out, file.path(d, "summary_feadh_trees.txt"))
