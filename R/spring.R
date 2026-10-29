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
#   start from PC1/PC2 of the 'pca' reduction, spread evenly over a disc:
#   each cell keeps its PCA direction and its rank in distance from the
#   centre, and the ranks are spaced so density is even. Long PCA tails then
#   can't crush the other cells into the middle. The disc radius grows with
#   sqrt(cells) so density is the same for any dataset size.
#   Without a 'pca' reduction, fall back to placing each cluster on a circle.
#---------------------------------------------------------------------------------------------------------
springStart <- function(seuratObj, seed = 42) {
  set.seed(seed)
  n = ncol(seuratObj)
  R = 6.5 * sqrt(n)
  if ('pca' %in% Reductions(seuratObj)) {
    pts = scale(Embeddings(seuratObj, 'pca')[, 1:2], scale = FALSE)
    r = sqrt(rowSums(pts^2))
    rNew = R * sqrt((rank(r, ties.method = 'random') - 0.5) / n)
    pts = pts / pmax(r, 1e-12) * rNew
  } else {
    if (is.null(seuratObj$seurat_clusters)) stop("springStart: needs a 'pca' reduction or seurat_clusters")
    message("springStart: no 'pca' reduction, starting clusters on a circle")
    id = as.integer(seuratObj$seurat_clusters)
    th = (id - 1) / max(id) * 2 * pi
    pts = cbind(R * cos(th) + runif(n, -R / 10, R / 10),
                R * sin(th) + runif(n, -R / 10, R / 10))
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
#   cycles runs the whole DT schedule that many times in one simulation. Going
#   back to small DT "reheats" the layout so clusters can rearrange out of a
#   poor arrangement before cooling again; 2 cycles is clearly better than 1.
#   threads = 0 uses all cores (small layouts use fewer automatically).
#---------------------------------------------------------------------------------------------------------
runSpring <- function(seuratObj, DT = c(5, 10, 25, 50, 100, 200, 400, 800), iterations = 100,
                      cycles = 2, stopTol = 0.01, threads = 0, verbose = TRUE) {
  red = seuratObj[['spring']]
  e = summary(red@misc$edges)
  r = springLayout(Embeddings(red), e$i - 1L, e$j - 1L, e$x,
                   rep(rep(as.numeric(DT), each = iterations), cycles), stopTol, threads, verbose)
  run = sprintf('%i cycle(s) of %i x DT %s, ran %i', cycles, iterations, paste(DT, collapse = ','), r$iterations)
  dimnames(r$pts) = dimnames(Embeddings(red))
  r$pts = sweep(r$pts, 2, colMeans(r$pts))   # the speed limit lets the whole layout drift; recentre on 0,0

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
  runSpring(seuratObj, DT = DT, iterations = runCount, cycles = 1)
}
