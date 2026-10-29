#
#  Spring force-directed layout as a Seurat dimensional reduction ('spring')
#
#  Needs: an SNN graph (FindNeighbors) on the default assay, and a 'pca' reduction
#  for the starting layout (otherwise seurat_clusters, see springStart).
#  The spring strength between two cells is their SNN weight squared, kept sparse.
#
#  Mark Enstrom
#
library(Rcpp)
library(Matrix)
sourceCpp('../c_for_R/spring_sparse.cpp')   # path relative to the R_for_ai project

#---------------------------------------------------------------------------------------------------------
# springEdges
#
#   upper triangle of SNN^2 as a sparse matrix (each undirected edge once, no diagonal)
#---------------------------------------------------------------------------------------------------------
springEdges <- function(seuratObj) {
  snn = seuratObj[[paste0(DefaultAssay(seuratObj), '_snn')]]
  if (is.null(snn)) stop("springEdges: object does not have a SNN graph, run FindNeighbors first")
  w = as(snn, 'dgCMatrix')
  w@x = w@x^2
  triu(w, k = 1)
}

#---------------------------------------------------------------------------------------------------------
# springStart
#
#   start from PC1/PC2 of the 'pca' reduction, centred and scaled to +-400
#   (aspect ratio kept), with a small jitter so identical cells don't overlap.
#   Without a 'pca' reduction, fall back to placing each cluster on a circle.
#---------------------------------------------------------------------------------------------------------
springStart <- function(seuratObj, seed = 42) {
  set.seed(seed)
  if ('pca' %in% Reductions(seuratObj)) {
    pts = Embeddings(seuratObj, 'pca')[, 1:2]
    pts = scale(pts, scale = FALSE) / max(abs(pts)) * 400
    pts = pts + runif(length(pts), -1, 1)
  } else {
    if (is.null(seuratObj$seurat_clusters)) stop("springStart: needs a 'pca' reduction or seurat_clusters")
    message("springStart: no 'pca' reduction, starting clusters on a circle")
    id = as.integer(seuratObj$seurat_clusters)
    th = (id - 1) / max(id) * 2 * pi
    pts = cbind(400 * cos(th) + runif(length(id), -40, 40),
                400 * sin(th) + runif(length(id), -40, 40))
  }
  dimnames(pts) = list(colnames(seuratObj), c('SPRING_1', 'SPRING_2'))
  pts
}

#---------------------------------------------------------------------------------------------------------
# addSpringToSeurat
#
#   add the 'spring' reduction with starting positions and the sparse spring matrix
#---------------------------------------------------------------------------------------------------------
addSpringToSeurat <- function(seuratObj, seed = 42) {
  seuratObj[['spring']] = CreateDimReducObject(
    embeddings = springStart(seuratObj, seed),
    assay = DefaultAssay(seuratObj),
    global = TRUE,
    key = 'SPRING_',
    misc = list(edges = springEdges(seuratObj), history = list('create'))
  )
  seuratObj
}

#---------------------------------------------------------------------------------------------------------
# runSpring
#
#   run up to `iterations` for each value of DT, in order, as one simulation
#   (velocity carries over between DT steps). Larger DT = smaller moves.
#   A DT step ends early once the mean force changes by less than stopTol
#   (relative) over 20 iterations; stopTol = 0 runs every iteration.
#   threads = 0 uses all cores (small layouts use fewer automatically).
#---------------------------------------------------------------------------------------------------------
runSpring <- function(seuratObj, DT = c(5, 10, 25, 50, 100, 200, 400, 800), iterations = 100,
                      stopTol = 0.01, threads = 0, verbose = TRUE) {
  red = seuratObj[['spring']]
  e = summary(red@misc$edges)
  r = springLayout(Embeddings(red), e$i - 1L, e$j - 1L, e$x,
                   rep(as.numeric(DT), each = iterations), stopTol, threads, verbose)
  run = sprintf('%i x DT %s, ran %i', iterations, paste(DT, collapse = ','), r$iterations)
  dimnames(r$pts) = dimnames(Embeddings(red))

  seuratObj[['spring']] = CreateDimReducObject(
    embeddings = r$pts,
    assay = DefaultAssay(red),
    global = TRUE,
    key = 'SPRING_',
    misc = list(edges = red@misc$edges,
                history = c(red@misc$history, sprintf('%s, force %.4f', run, r$force)))
  )
  seuratObj
}

#---------------------------------------------------------------------------------------------------------
# continueSpringRun2
#
#   compatibility with older scripts: runCount iterations at one DT
#---------------------------------------------------------------------------------------------------------
continueSpringRun2 <- function(seuratObj, runCount = 100, DT = 10000) {
  runSpring(seuratObj, DT = DT, iterations = runCount)
}
