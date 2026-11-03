#
#  Spring force-directed layout as a Seurat dimensional reduction ('spring')
#
#  Needs: an SNN graph (FindNeighbors) on the default assay, and a 'pca' reduction
#  for the starting layout (otherwise seurat_clusters, see springStart).
#  The spring strength between two cells is their SNN weight squared, kept sparse.
#
#  springPlot(obj)     : standard layout, any dataset, no pulling
#  springPlotCD34(obj) : CD34+ datasets with Azimuth bone marrow labels. Cells start
#      at their type's position in cd34Template and are pulled toward it while the
#      pull fades out, then the layout is rotated to best match the template, so
#      different CD34+ datasets come out in the same arrangement.
#  runSpring(obj) continues either layout.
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
springRadius <- function(n) 6.5 * sqrt(n)

springStart <- function(seuratObj, seed = 42) {
  set.seed(seed)
  n = ncol(seuratObj)
  R = springRadius(n)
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
# cd34Template
#
#   position of each Azimuth bone marrow (l2) cell type, in units of the disc radius:
#   HSC at the bottom centre, erythroid/Mk up and left, LMPP/GMP/CLP up and right,
#   then later myeloid/DC further up and later B lineage further right.
#   Edit to taste; types not listed get no pull.
#---------------------------------------------------------------------------------------------------------
cd34Template = data.frame(row.names = 'type', rbind(
  data.frame(type = 'HSC',            x =  0.00, y = -0.80),
  data.frame(type = 'LMPP',           x =  0.25, y = -0.45),
  data.frame(type = 'EMP',            x = -0.25, y = -0.45),
  data.frame(type = 'Early Eryth',    x = -0.50, y = -0.05),
  data.frame(type = 'Late Eryth',     x = -0.70, y =  0.35),
  data.frame(type = 'Prog Mk',        x = -0.20, y =  0.00),
  data.frame(type = 'Platelet',       x = -0.25, y =  0.35),
  data.frame(type = 'BaEoMa',         x = -0.55, y = -0.45),
  data.frame(type = 'GMP',            x =  0.30, y = -0.05),
  data.frame(type = 'CD14 Mono',      x =  0.30, y =  0.40),
  data.frame(type = 'CD16 Mono',      x =  0.30, y =  0.75),
  data.frame(type = 'Macrophage',     x =  0.05, y =  0.70),
  data.frame(type = 'pre-mDC',        x =  0.50, y =  0.20),
  data.frame(type = 'cDC2',           x =  0.50, y =  0.55),
  data.frame(type = 'ASDC',           x =  0.65, y =  0.45),
  data.frame(type = 'pre-pDC',        x =  0.60, y =  0.00),
  data.frame(type = 'pDC',            x =  0.75, y =  0.25),
  data.frame(type = 'CLP',            x =  0.55, y = -0.35),
  data.frame(type = 'pro B',          x =  0.75, y = -0.30),
  data.frame(type = 'pre B',          x =  0.90, y = -0.15),
  data.frame(type = 'transitional B', x =  1.00, y =  0.05),
  data.frame(type = 'Naive B',        x =  1.00, y =  0.30),
  data.frame(type = 'Memory B',       x =  0.95, y =  0.50),
  data.frame(type = 'Plasma',         x =  0.85, y =  0.75),
  data.frame(type = 'T/NK',           x =  0.85, y = -0.55)))

# Azimuth labels to template types: all T and NK labels share one position
templateType <- function(labels) {
  labels = as.character(labels)
  labels[grepl('^CD4|^CD8|MAIT|NK|gdT|^T |Treg|dnT', labels)] = 'T/NK'
  labels
}

#---------------------------------------------------------------------------------------------------------
# cd34TemplateStart
#
#   template target for each cell, pull weight (label score x typical spring strength
#   of a cell) and a starting layout at the targets. Cells whose type is not in the
#   template start at their SNN neighbours' targets and get no pull.
#   smooth (0-1) blends each target with its SNN neighbours' targets, repeatedly, so
#   cells bordering another type get a target part way toward it: HSC next to LMPP
#   or EMP move up their branch while core HSC stay put. 0 = one point per type.
#---------------------------------------------------------------------------------------------------------
cd34TemplateStart <- function(seuratObj, labels, edges, seed = 42, smooth = 0) {
  n = ncol(seuratObj)
  R = springRadius(n)
  type = templateType(seuratObj[[labels, drop = TRUE]])
  has = type %in% rownames(cd34Template)
  if (!any(has)) stop("cd34TemplateStart: no labels in '", labels, "' match cd34Template")
  scoreCol = paste0(labels, '.score')
  score = if (scoreCol %in% colnames(seuratObj@meta.data)) seuratObj[[scoreCol, drop = TRUE]] else rep(1, n)

  W = edges + t(edges)
  target = matrix(0, n, 2)
  target[has, ] = as.matrix(cd34Template[type[has], ]) * R
  if (any(!has)) {
    Wh = W[!has, has, drop = FALSE]
    rs = rowSums(Wh)
    target[!has, ] = as.matrix(Wh %*% target[has, ]) / pmax(rs, 1e-12)
  }
  if (smooth > 0) {
    P = Diagonal(x = 1 / pmax(rowSums(W), 1e-12)) %*% W
    t0 = target
    for (k in 1:30) target = (1 - smooth) * t0 + smooth * as.matrix(P %*% target)
  }
  start = target
  set.seed(seed)
  th = runif(n, 0, 2 * pi)
  rr = 0.08 * R * sqrt(runif(n))
  start = start + cbind(rr * cos(th), rr * sin(th))
  dimnames(start) = list(colnames(seuratObj), c('SPRING_1', 'SPRING_2'))

  list(start = start, target = target, type = type,
       weight = ifelse(has, score, 0) * median(rowSums(W)))
}

#---------------------------------------------------------------------------------------------------------
# alignToTemplate
#
#   rotate (or reflect) and shift the layout so the centres of the cell types best
#   match their template positions (weighted by type size). Not scaled, so distances
#   stay as the simulation left them and later runs start in equilibrium.
#---------------------------------------------------------------------------------------------------------
alignToTemplate <- function(pts, type, minCells = 10) {
  R = springRadius(nrow(pts))
  tab = table(type)
  use = names(tab)[tab >= minCells & names(tab) %in% rownames(cd34Template)]
  X = t(sapply(use, function(u) colMeans(pts[type == u, , drop = FALSE])))
  Y = as.matrix(cd34Template[use, ]) * R
  w = as.numeric(tab[use]) / sum(tab[use])
  mx = colSums(X * w)
  my = colSums(Y * w)
  s = svd(t(sweep(X, 2, mx)) %*% (sweep(Y, 2, my) * w))
  Q = s$u %*% t(s$v)
  out = sweep(sweep(pts, 2, mx) %*% Q, 2, my, '+')
  dimnames(out) = dimnames(pts)
  out
}

#---------------------------------------------------------------------------------------------------------
# addSpringToSeurat
#
#   add the 'spring' reduction with starting positions and the sparse spring matrix.
#   labels: optional cell type column (e.g. 'predicted.celltype.l2') to use the
#   template layout; its '.score' column, if present, scales each cell's pull.
#   smooth: see cd34TemplateStart.
#---------------------------------------------------------------------------------------------------------
addSpringToSeurat <- function(seuratObj, seed = 42, labels = NULL, smooth = 0) {
  edges = springEdges(seuratObj)
  misc = list(edges = edges, history = list('create'))
  if (is.null(labels)) {
    start = springStart(seuratObj, seed)
  } else {
    tm = cd34TemplateStart(seuratObj, labels, edges, seed, smooth)
    start = tm$start
    misc = c(misc, list(target = tm$target, weight = tm$weight, type = tm$type))
    misc$history = list(paste('create from template,', labels))
  }
  seuratObj[['spring']] = CreateDimReducObject(
    embeddings = start,
    assay = DefaultAssay(seuratObj),
    global = TRUE,
    key = 'SPRING_',
    misc = misc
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
#   pull: template pull strength, used only if addSpringToSeurat was given labels,
#   and only on the first run. It fades from full to pullEnd x full over the first
#   cycle (over the first half if cycles = 1) and stays there. pullEnd = 0 leaves
#   the final layout to the graph alone; a little keeps the template shape.
#   Every template run ends rotated to the template.
#---------------------------------------------------------------------------------------------------------
runSpring <- function(seuratObj, DT = c(5, 10, 25, 50, 100, 200, 400, 800), iterations = 100,
                      cycles = 2, stopTol = 0.01, threads = 0, verbose = TRUE, pull = 0.5, pullEnd = 0) {
  red = seuratObj[['spring']]
  e = summary(red@misc$edges)
  dt = rep(rep(as.numeric(DT), each = iterations), cycles)
  run = sprintf('%i cycle(s) of %i x DT %s', cycles, iterations, paste(DT, collapse = ','))
  template = !is.null(red@misc$target)
  if (template && pull > 0 && length(red@misc$history) == 1) {
    fadeLen = if (cycles > 1) length(dt) / cycles else length(dt) %/% 2
    fade = c(seq(1, pullEnd, length.out = fadeLen), rep(pullEnd, length(dt) - fadeLen))
    r = springLayout(Embeddings(red), e$i - 1L, e$j - 1L, e$x, dt, stopTol, threads, verbose,
                     red@misc$target, pull * red@misc$weight, fade)
    run = sprintf('%s, template pull %g to %g', run, pull, pull * pullEnd)
  } else {
    r = springLayout(Embeddings(red), e$i - 1L, e$j - 1L, e$x, dt, stopTol, threads, verbose)
  }
  run = sprintf('%s, ran %i', run, r$iterations)
  dimnames(r$pts) = dimnames(Embeddings(red))
  if (template) {
    r$pts = alignToTemplate(r$pts, red@misc$type)
  } else {
    r$pts = sweep(r$pts, 2, colMeans(r$pts))   # the speed limit lets the whole layout drift; recentre on 0,0
  }

  seuratObj[['spring']] = CreateDimReducObject(
    embeddings = r$pts,
    assay = DefaultAssay(red),
    global = TRUE,
    key = 'SPRING_',
    misc = c(list(edges = red@misc$edges,
                  history = c(red@misc$history, sprintf('%s, force %.4f', run, r$force))),
             red@misc[c('target', 'weight', 'type')][template])
  )
  seuratObj
}

#---------------------------------------------------------------------------------------------------------
# springPlot
#
#   standard spring layout for any dataset: PCA disc start, no template pull.
#   ... is passed to runSpring (DT, iterations, cycles, threads, ...)
#---------------------------------------------------------------------------------------------------------
springPlot <- function(seuratObj, seed = 42, ...) {
  runSpring(addSpringToSeurat(seuratObj, seed), ...)
}

#---------------------------------------------------------------------------------------------------------
# springPlotCD34
#
#   CD34+ layout in a fixed arrangement (cd34Template): HSC at the bottom,
#   erythroid up-left, myeloid up, lymphoid right. Needs Azimuth bone marrow
#   labels. Defaults let the pull fade out completely; for a stronger tree
#   shape in figures use smooth = 0.9, pullEnd = 0.2 (a little less accurate).
#   ... is passed to runSpring (DT, iterations, cycles, threads, ...)
#---------------------------------------------------------------------------------------------------------
springPlotCD34 <- function(seuratObj, labels = 'predicted.celltype.l2', smooth = 0, pull = 0.5,
                           pullEnd = 0, seed = 42, ...) {
  if (!labels %in% colnames(seuratObj@meta.data)) {
    stop("springPlotCD34: no '", labels, "' column; map the dataset with Azimuth (bonemarrowref) first")
  }
  runSpring(addSpringToSeurat(seuratObj, seed, labels, smooth), pull = pull, pullEnd = pullEnd, ...)
}

#---------------------------------------------------------------------------------------------------------
# continueSpringRun2
#
#   compatibility with older scripts: runCount iterations at one DT
#---------------------------------------------------------------------------------------------------------
continueSpringRun2 <- function(seuratObj, runCount = 100, DT = 10000) {
  runSpring(seuratObj, DT = DT, iterations = runCount, cycles = 1)
}
