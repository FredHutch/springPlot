#
#  Cell type module scores (Seurat AddModuleScore), in the style of CellCycleScoring
#
#  cellTypeScoring(obj, modules) : one '<module>.Score' column per gene set and
#      'CellType' = the module with the highest score ('NULL' if every score is
#      below 0, 'Undecided' on an exact tie)
#  cellTypeModulesCD34 : stem / myeloid / erythroid / basophil / lymphoid sets used
#      for the BM5-based work; gives the Stem.Score that springStages uses for its root
#  cellTypeModulesBM   : the CD34 sets plus Azimuth-derived sets for CLP, B, monocyte,
#      T and NK cells, for whole marrow (was CellTypeScoring4)
#  modulePlot(obj, 'Stem.Score') : a score on the spring layout
#
#  CellTypeScoring2/3/NHP/4 and setModule keep the old interface (ForceObject/scripts/CellType.R).
#
#  Mark Enstrom
#
cellTypeModulesCD34 = list(
  Stem = c('AVP', 'FAM30A', 'AC011139.1', 'HOPX', 'CDH7', 'HLF', 'MEG3', 'TCEAL2', 'CRHBP', 'GRASP',
           'MAFF', 'SELENOM', 'PTGER4', 'SLC1A6'),
  my1  = c('IGLL1', 'C1QTNF4', 'MZB1', 'LGALS1', 'CD48', 'HCST', 'LSP1', 'RAB32', 'SMIM24', 'SPINK2',
           'TNFSF13B', 'TRBC2'),
  my2  = c('MPO', 'CTSG', 'AZU1', 'ELANE', 'CEBPD', 'CFD', 'CST7', 'CSTA', 'HGF', 'FNDC3B', 'IGFBP2',
           'KBTBD11', 'MNDA', 'PLPPR3', 'PRTN3', 'RNASE2', 'RNASE3', 'SERPINB10'),
  er1  = c('FCER1A', 'SLC40A1', 'ITGA2B', 'GATA2', 'CPPED1', 'HEMGN', 'PBX1', 'TESPA1', 'TIMP3', 'ZBTB16',
           'ZNF385D', 'CNRIP1', 'CYTOR', 'KLF1', 'TPM1'),
  er2  = c('HBB', 'HBD', 'KLF1', 'BLVRB', 'CNRIP1', 'ANK1', 'APOC1', 'CA1', 'CSF1', 'CSF2RB', 'CYTOR', 'GATA1',
           'ITGA2B', 'KCNH2', 'NECAB1', 'PPP1R14A', 'PRKAR2B', 'PVT1', 'TFR2', 'TPM1', 'TRIB2'),
  bas  = c('CLC', 'HDC', 'MS4A3', 'AFF2', 'ALOX5AP', 'ANGPT2', 'CSF2RB', 'FAM83F', 'GATA2', 'IKZF2', 'KCNH2',
           'LTBP1', 'MS4A2', 'PRG2', 'RHEX', 'SLC45A3'),
  ly   = c('DNTT', 'JCHAIN', 'CD79B', 'VPREB1', 'AKAP12'))

cellTypeModulesBM = c(
  setNames(cellTypeModulesCD34[c('Stem', 'my1', 'my2', 'er1', 'er2', 'bas')], c('hsc', 'my1', 'my2', 'er1', 'er2', 'bas')),
  list(
    clp       = c('ACY3', 'PRSS2', 'C1QTNF4', 'SPINK2', 'SMIM24', 'NREP', 'CD34', 'DNTT', 'FLT3', 'SPNS3'),
    pro_b     = c('CYGB', 'UMODL1', 'EBF1', 'MME', 'VPREB1', 'DNTT', 'UHRF1', 'BLNK', 'AGPS'),
    pre_b     = c('NPY', 'LCN6', 'RAG2', 'HMHB1', 'ARPP21', 'AKAP12', 'RAG1', 'CYGB', 'SLC8A1-AS1'),
    cd14_mono = c('FOLR3', 'CLEC4E', 'MCEMP1', 'RBP7', 'CDA', 'FPR1', 'CD300E', 'C5AR1', 'CD93', 'APOBEC3A'),
    cd4_mem   = c('MAL', 'TRAT1', 'CAMK4', 'AQP3', 'IL7R', 'BCL11B', 'LEF1', 'FLT3LG'),
    cd4.naive = c('TSHZ2', 'MAL', 'CCR7', 'CAMK4', 'LEF1', 'BCL11B', 'FHIT', 'RCAN3', 'SH3YL1', 'PIK3IP1'),
    cd8_err2  = c('ZNF683', 'PRSS23', 'KLRC2', 'FCRL6', 'S1PR5', 'GZMH', 'FGFBP2', 'PATL2', 'CD3G'),
    cd8_mem   = c('CD8B', 'CD8A', 'GZMK', 'IL7R', 'BCL11B', 'CD3E', 'CD6', 'SPOCK2'),
    tran_b    = c('BMP3', 'CFAP73', 'ARPP21', 'IGLC5', 'APBB2', 'HRK', 'DTX1', 'AKAP12', 'IGLC6', 'MME'),
    memory_b  = c('FCRL2', 'TNFRSF13B', 'ARHGAP24', 'PNOC', 'FCER2', 'FCRLA', 'BLK', 'HLA-DOB', 'MS4A1', 'TNFRSF13C'),
    nk        = c('SPTSSB', 'NCAM1', 'KLRC1', 'XCL1', 'IL18RAP', 'XCL2', 'IL2RB', 'KLRF1', 'TNFRSF18', 'KLRD1')))

#---------------------------------------------------------------------------------------------------------
# cellTypeScoring
#
#   modules: named list of gene sets; scores go to '<name>.Score'
#   labels : optional names to use in CellType, one per module (default the module names)
#   Control genes per expression bin = size of the smallest set, as CellCycleScoring
#   does. Genes not in the data are dropped with a message. AddModuleScore's fixed
#   seed makes the scores repeatable; the first set's score depends only on that set
#   and the control count, so Stem.Score is unchanged by edits to the other sets.
#   ... is passed to AddModuleScore (e.g. assay, seed)
#---------------------------------------------------------------------------------------------------------
cellTypeScoring <- function(object, modules = cellTypeModulesCD34, labels = names(modules), set.ident = FALSE, ...) {
  missing = setdiff(unlist(modules), rownames(object))
  if (length(missing) > 0) message('cellTypeScoring: not in the data, skipped: ', paste(unique(missing), collapse = ', '))
  modules = lapply(modules, function(g) unique(intersect(g, rownames(object))))
  if (any(lengths(modules) == 0)) stop('cellTypeScoring: no genes found for ', paste(names(modules)[lengths(modules) == 0], collapse = ', '))
  scored = AddModuleScore(object, features = modules, name = 'Cell.Type', ctrl = min(lengths(modules)), ...)
  scores = as.matrix(scored@meta.data[, paste0('Cell.Type', seq_along(modules))])
  colnames(scores) = paste0(names(modules), '.Score')
  best = apply(scores, 1, max)
  nBest = rowSums(scores == best)
  type = ifelse(best < 0, 'NULL', ifelse(nBest > 1, 'Undecided', labels[max.col(scores, ties.method = 'first')]))
  for (s in colnames(scores)) object[[s]] = scores[, s]
  object$CellType = factor(type)
  if (set.ident) {
    object$old.ident = Idents(object)
    Idents(object) = 'CellType'
  }
  object
}

#---------------------------------------------------------------------------------------------------------
# modulePlot
#
#   one score (e.g. 'Stem.Score') on a 2D reduction, highest cells drawn last;
#   0 (or below) to the 95th percentile shaded light to dark green
#---------------------------------------------------------------------------------------------------------
modulePlot <- function(object, mod, reduction = 'spring', filename = '') {
  if (!mod %in% colnames(object@meta.data)) stop("modulePlot: no '", mod, "' column")
  p = suppressMessages(FeaturePlot(object, mod, reduction = reduction, order = TRUE) +
    ggplot2::scale_colour_gradient(low = '#d9f0d3', high = '#00441b',
                                   limits = c(0, quantile(object[[mod, drop = TRUE]], 0.95)), oob = scales::squish))
  if (filename != '') ggplot2::ggsave(filename, p, width = 7, height = 6)
  p
}

#---------------------------------------------------------------------------------------------------------
# old interface (ForceObject/scripts/CellType.R): same columns and CellType labels
#---------------------------------------------------------------------------------------------------------
setModule <- function(obj, features, modName) {
  AddModuleScore(object = obj, features = list(features), ctrl = 75, name = modName)
}

CellTypeScoring2 <- function(object, stem.features, my1.features, my2.features, er1.features, er2.features,
                             bas.features, ly.features, set.ident = FALSE, ...) {
  cellTypeScoring(object, list(Stem = stem.features, my1 = my1.features, my2 = my2.features, er1 = er1.features,
                               er2 = er2.features, bas = bas.features, ly = ly.features),
                  labels = c('Stem', 'My1', 'My2', 'Er1', 'Er2', 'Bas', 'Lym'), set.ident = set.ident, ...)
}

CellTypeScoring3 <- function(object, stem.features, my1.features, my2.features, er1.features, er2.features,
                             bas.features, ly1.features, ly2.features, set.ident = FALSE, ...) {
  cellTypeScoring(object, list(Stem = stem.features, my1 = my1.features, my2 = my2.features, er1 = er1.features,
                               er2 = er2.features, bas = bas.features, ly1 = ly1.features, ly2 = ly2.features),
                  labels = c('Stem', 'My1', 'My2', 'Er1', 'Er2', 'Bas', 'Ly1', 'Ly2'), set.ident = set.ident, ...)
}

CellTypeScoringNHP <- function(object, stem.features, my1.features, my2.features, er.features,
                               bas.features, ly1.features, ly2.features, set.ident = FALSE, ...) {
  cellTypeScoring(object, list(Stem = stem.features, my1 = my1.features, my2 = my2.features, er = er.features,
                               bas = bas.features, ly1 = ly1.features, ly2 = ly2.features),
                  labels = c('Stem', 'My1', 'My2', 'Er', 'Bas', 'Lym1', 'Lym2'), set.ident = set.ident, ...)
}

CellTypeScoring4 <- function(seurat_obj) {
  cellTypeScoring(seurat_obj, cellTypeModulesBM)
}
