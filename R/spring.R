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
#  springPlotRef(obj, ref) : place a dataset in a reference layout (e.g. BM5 from
#      springReference). Each cell is pulled toward the reference position of its
#      most similar reference cells, by how well it maps, while the pull fades to
#      a small hold; poorly mapped cells (e.g. AML blasts) are left to their own graph.
#      Stored in reference units, so every dataset shares the reference axes.
#  runSpring(obj) continues any of these layouts.
#  springCycleFree(obj) : rebuild the 'pca' reduction and SNN graph from cycle-free genes
#      (optionally regressing CC.Difference), so the layout, the mapping to a reference
#      and the pseudotime graph are not organised by cell-cycle phase. Run before
#      springReference / springPlotRef.
#  springStages(ref), springAssignStages(obj, ref), springStageTable(list(...)) :
#      maturation stages (LT_HSC, trunk stages, branch stages) on the reference and
#      counts of cells per stage for datasets mapped to it.
#  springFlow(obj) : steady-state cell flow through the trunk stages from their cycling
#      fractions; divisions from the HSC pool to the branches (k) and days in the trunk.
#  springTrunkDivisions(obj, fl) : that flow's division count spread over the cells, as
#      spring.div / spring.div.bin, so it can be plotted on the layout.
#  springSimulate(obj, fl) : that flow run forward as individual cells, to be checked
#      against the one thing the flow never used - the density along spring.pt.
#
#  Mark Enstrom
#
#  Package springPlot: dependencies are declared in DESCRIPTION / NAMESPACE (Seurat is
#  attached with the package), springLayout comes from src/spring_sparse.cpp and the
#  module scores (Stem.Score roots springStages) from celltype.R.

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
# springMapToReference
#
#   project query cells into the reference PCA (Seurat anchors, which also remove
#   batch differences) and give each cell the distance-weighted mean spring position
#   of its k nearest reference cells, in reference units.
#   idx, w: the k reference neighbours of each query cell and their weights
#   rho : mean distance to those k cells / the reference's own typical value
#         (about 1.2 for a normal CD34+ query, 2-5 for cells the reference lacks)
#   conf: mapping confidence from rho, 1 up to rho = 1.5 then falling as rho^-4
#   reserved: where cells the reference lacks are sent (reference units). By default
#         the point on a ring 1.15 reference radii from the reference centre that is
#         farthest from any reference cell; or give c(x, y) in reference radii
#         from that centre.
#---------------------------------------------------------------------------------------------------------
springMapToReference <- function(query, ref, dims = 1:30, k = 15, reserved = NULL) {
  if (!'spring' %in% Reductions(ref)) stop("springMapToReference: reference has no 'spring' layout, see springReference")
  query@tools$TransferData = NULL   # stale Azimuth weights break IntegrateEmbeddings
  anchors = FindTransferAnchors(reference = ref, query = query, reference.reduction = 'pca',
                                dims = dims, verbose = FALSE)
  query = IntegrateEmbeddings(anchors, reference = ref, query = query,
                              new.reduction.name = 'ref.pca', verbose = FALSE)
  refPca = Embeddings(ref, 'pca')[, dims]
  nq = RANN::nn2(refPca, Embeddings(query, 'ref.pca')[, dims], k = k)
  nr = RANN::nn2(refPca, k = k + 1)
  rho = rowMeans(nq$nn.dists) / median(rowMeans(nr$nn.dists[, -1]))
  s = apply(nq$nn.dists, 1, median)
  w = exp(-nq$nn.dists^2 / (2 * pmax(s, 1e-12)^2))
  w = w / rowSums(w)
  rs = Embeddings(ref, 'spring')
  idx = nq$nn.idx
  pos = cbind(rowSums(w * matrix(rs[nq$nn.idx, 1], ncol = k)),
              rowSums(w * matrix(rs[nq$nn.idx, 2], ncol = k)))
  dimnames(pos) = list(colnames(query), c('SPRING_1', 'SPRING_2'))
  Rref = springRadius(ncol(ref))
  centre = colMeans(rs)
  if (is.null(reserved)) {
    th = seq(0, 2 * pi, length.out = 73)[-73]
    ring = sweep(1.15 * Rref * cbind(cos(th), sin(th)), 2, centre, '+')
    reserved = ring[which.max(RANN::nn2(rs, ring, k = 1)$nn.dists), ]
  } else {
    reserved = centre + reserved * Rref
  }
  list(pos = pos, rho = rho, conf = pmin(1, (1.5 / rho)^4), nRef = ncol(ref), reserved = reserved,
       idx = idx, w = w)
}

# rotate (or reflect) and shift pts to best match per-cell targets, weighted; not scaled
alignToTargets <- function(pts, target, weight) {
  w = weight / sum(weight)
  mx = colSums(pts * w)
  my = colSums(target * w)
  s = svd(t(sweep(pts, 2, mx)) %*% (sweep(target, 2, my) * w))
  out = sweep(sweep(pts, 2, mx) %*% (s$u %*% t(s$v)), 2, my, '+')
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
#   map: optional springMapToReference result to start and pull cells at their
#   reference positions instead. Each cell is pulled to its reference position by
#   conf and to the reserved region by unmappedPull x (1 - conf), combined into one
#   pull toward the weighted mean. The simulation runs at this dataset's own scale
#   (springRadius) and misc$scale converts to and from reference units.
#---------------------------------------------------------------------------------------------------------
addSpringToSeurat <- function(seuratObj, seed = 42, labels = NULL, smooth = 0, map = NULL, unmappedPull = 0.5) {
  edges = springEdges(seuratObj)
  misc = list(edges = edges, history = list('create'))
  if (!is.null(map)) {
    n = ncol(seuratObj)
    sc = springRadius(n) / springRadius(map$nRef)
    k1 = map$conf
    k2 = unmappedPull * (1 - map$conf)
    target = (k1 * map$pos + k2 * matrix(map$reserved, n, 2, byrow = TRUE)) / pmax(k1 + k2, 1e-12)
    dimnames(target) = dimnames(map$pos)
    set.seed(seed)
    th = runif(n, 0, 2 * pi)
    rr = 0.02 * springRadius(n) * sqrt(runif(n))
    start = target + cbind(rr * cos(th), rr * sin(th)) / sc
    W = edges + t(edges)
    misc = c(misc, list(target = target * sc, weight = (k1 + k2) * median(rowSums(W)), scale = sc))
    misc$history = list('create from reference')
  } else if (is.null(labels)) {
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
#   Reference layouts (springPlotRef) work the same way, except that later runs keep
#   the final pull (misc$hold) so the layout stays in the reference frame, and the
#   result is rotated to the reference positions and stored in reference units.
#---------------------------------------------------------------------------------------------------------
runSpring <- function(seuratObj, DT = c(5, 10, 25, 50, 100, 200, 400, 800), iterations = 100,
                      cycles = 2, stopTol = 0.01, threads = 0, verbose = TRUE, pull = 0.5, pullEnd = 0) {
  red = seuratObj[['spring']]
  misc = red@misc
  e = summary(misc$edges)
  dt = rep(rep(as.numeric(DT), each = iterations), cycles)
  run = sprintf('%i cycle(s) of %i x DT %s', cycles, iterations, paste(DT, collapse = ','))
  template = !is.null(misc$target)
  reference = !is.null(misc$scale)
  sc = if (reference) misc$scale else 1
  pts = Embeddings(red) * sc
  if (template && pull > 0 && length(misc$history) == 1) {
    fadeLen = if (cycles > 1) length(dt) / cycles else length(dt) %/% 2
    fade = c(seq(1, pullEnd, length.out = fadeLen), rep(pullEnd, length(dt) - fadeLen))
    r = springLayout(pts, e$i - 1L, e$j - 1L, e$x, dt, stopTol, threads, verbose,
                     misc$target, pull * misc$weight, fade)
    run = sprintf('%s, %s pull %g to %g', run, if (reference) 'reference' else 'template', pull, pull * pullEnd)
    if (reference) misc$hold = pull * pullEnd
  } else if (reference && !is.null(misc$hold) && misc$hold > 0) {
    r = springLayout(pts, e$i - 1L, e$j - 1L, e$x, dt, stopTol, threads, verbose,
                     misc$target, misc$hold * misc$weight)
    run = sprintf('%s, reference pull %g', run, misc$hold)
  } else {
    r = springLayout(pts, e$i - 1L, e$j - 1L, e$x, dt, stopTol, threads, verbose)
  }
  run = sprintf('%s, ran %i', run, r$iterations)
  dimnames(r$pts) = dimnames(Embeddings(red))
  if (reference) {
    r$pts = alignToTargets(r$pts, misc$target, misc$weight + 1e-6) / sc
  } else if (template) {
    r$pts = alignToTemplate(r$pts, misc$type)
  } else {
    r$pts = sweep(r$pts, 2, colMeans(r$pts))   # the speed limit lets the whole layout drift; recentre on 0,0
  }

  misc$history = c(misc$history, sprintf('%s, force %.4f', run, r$force))
  seuratObj[['spring']] = CreateDimReducObject(
    embeddings = r$pts,
    assay = DefaultAssay(red),
    global = TRUE,
    key = 'SPRING_',
    misc = misc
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
# springReference
#
#   build a reference landscape once, e.g.
#     bm5 = springReference(readRDS('map_pycite_bm5_V5.RDS')); saveRDS(bm5, 'bm5_spring_ref.RDS')
#   Uses the CD34 template layout (... goes to springPlotCD34). Mapping needs the
#   reference's 'pca' reduction with feature loadings and its normalized data.
#---------------------------------------------------------------------------------------------------------
springReference <- function(refObj, ...) {
  if (!'pca' %in% Reductions(refObj) || length(Loadings(refObj, 'pca')) == 0) {
    stop("springReference: needs a 'pca' reduction with feature loadings (RunPCA)")
  }
  springPlotCD34(refObj, ...)
}

#---------------------------------------------------------------------------------------------------------
# springPlotRef
#
#   lay out a dataset in the reference landscape (see springMapToReference).
#   Cells start at their reference positions and are pulled there by mapping
#   confidence; the pull fades from pull to pull x pullEnd over the first cycle and
#   then holds. Tested on CD34+ data: pullEnd 0.03 keeps about 95% of the neighbour
#   accuracy of the dataset's own springPlot while staying in the reference frame;
#   0 lets the layout drift as far as a free one.
#   Adds meta.data 'spring.ref.conf' (mapping confidence, 0-1): low values are cells
#   the reference does not contain. Those are pulled (unmappedPull, relative to
#   pull) toward a reserved region outside the reference layout, so they can't
#   settle where a normal lineage sits; see springMapToReference for 'reserved'.
#   ... is passed to runSpring (DT, iterations, cycles, threads, ...)
#---------------------------------------------------------------------------------------------------------
springPlotRef <- function(seuratObj, ref, pull = 1, pullEnd = 0.03, unmappedPull = 0.5, reserved = NULL,
                          dims = 1:30, k = 15, seed = 42, map = NULL, ...) {
  if (is.null(map)) map = springMapToReference(seuratObj, ref, dims, k, reserved)
  seuratObj$spring.ref.conf = map$conf
  runSpring(addSpringToSeurat(seuratObj, seed, map = map, unmappedPull = unmappedPull),
            pull = pull, pullEnd = pullEnd, ...)
}

#---------------------------------------------------------------------------------------------------------
# Maturation stages on a reference (e.g. BM5), and stage counts for mapped datasets
#
#   springStages(ref)            : pseudotime, fates, branches and stages for the reference cells
#   springAssignStages(obj, ref) : give each query cell the stage of its nearest reference cells
#   springStageTable(list(...))  : cells and fractions per stage for several datasets
#
#   pseudotime: graph distance from the root (top 5% rootScore among 'HSC'; Stem.Score
#     is computed with cellTypeScoring if missing) along the
#     spring graph, edge length = distance in a PCA without cell-cycle genes (cycling
#     cells otherwise look far away and the B lineage comes out backwards); 99th pct = 1
#   fates: chance that a random walk on the spring graph reaches each lineage's end
#     cells (its latest 15% by pseudotime) first
#   branch: a fate of 0.5 or more (more likely than not to end there), otherwise trunk
#   priming (trunk cells): fates relative to their mean in HSC, renormalised; a
#     relative fate of 0.3 or more (0.17 = unbiased, 6 fates) names the primed lineage
#   trunk stages: pseudotime cut where groups of markers switch (springTrunkMarkers),
#     plus cycling_HSC: cycling trunk cells with an HSC-level Stem.Score (markCyclingHSC);
#     branch stages: 0.1-wide pseudotime bins along each branch, merged up to 20 cells
#---------------------------------------------------------------------------------------------------------
springLineages = list(Erythroid = c('Early Eryth', 'Late Eryth'), Megakaryocyte = 'Prog Mk', BaEoMa = 'BaEoMa',
                      Myeloid = c('GMP', 'CD14 Mono', 'CD16 Mono', 'Macrophage'), pDC = c('pre-pDC', 'pDC'),
                      B = c('pro B', 'pre B', 'transitional B'))

# each trunk stage ends at the median pseudotime where its markers switch
# (gene or 'adt:protein', and the direction of change); the last stage has no end
springTrunkMarkers = list(
  LT_HSC             = c(CDK6 = 'up'),                                      # leaves quiescence
  very_early_trunk_1 = c(HLF = 'down', 'adt:CD90' = 'down', MLLT3 = 'down'),
  very_early_trunk_2 = c(AVP = 'down', CRHBP = 'down', 'adt:CD38' = 'up', 'adt:CD71' = 'up', 'adt:CD117' = 'up'),
  early_trunk_1      = c('adt:CD45RA' = 'up'),
  early_trunk_2      = c(DNTT = 'up', MKI67 = 'up'),                        # lymphoid priming, cycling
  late_trunk         = character(0))

# random-walk absorption on graph W: values at pinned cells fixed, harmonic elsewhere
harmonicFill <- function(W, pinned, values) {
  u = !pinned
  values[u, ] = as.matrix(solve(Diagonal(x = rowSums(W[u, , drop = FALSE])) - W[u, u],
                                W[u, pinned] %*% values[pinned, , drop = FALSE]))
  values
}

# the ADT assay's data matrix, or NULL when there is none; the assay is named 'adt'
# in the BM5 and BM6 objects and 'ADT' in BM4
springAdt <- function(obj) {
  a = intersect(c('adt', 'ADT'), Assays(obj))
  if (length(a)) LayerData(obj[[a[1]]], 'data') else NULL
}

# the cells pseudotime is measured from: the top `q` of rootScore among cells carrying
# `labelValue` in the `labels` column. BM5 has Azimuth labels ('predicted.celltype.l2',
# 'HSC'); BM4 and BM6 have only CellType from cellTypeScoring, where the same cells are
# labelled 'Stem'
springRootCells <- function(obj, labels = 'predicted.celltype.l2', rootScore = 'Stem.Score',
                            labelValue = 'HSC', q = 0.95) {
  if (!labels %in% colnames(obj@meta.data)) stop("springRootCells: no '", labels, "' column")
  if (!rootScore %in% colnames(obj@meta.data)) stop("springRootCells: no '", rootScore, "' column")
  i = which(as.character(obj[[labels, drop = TRUE]]) == labelValue)
  if (!length(i)) stop("springRootCells: no cells labelled '", labelValue, "' in ", labels)
  sc = obj[[rootScore, drop = TRUE]]
  i[sc[i] >= quantile(sc[i], q)]
}

# pseudotime: mean weighted graph distance from the root cells, over the edge set `edges`
# (upper triangle, as springEdges returns it) with edge length the distance between the
# two cells in `pc`; rescaled so that the 99th percentile is 1 and capped there.
# Unreachable cells come back as 1 with a warning - splitting the graph is a real result,
# not an error, and the caller can see it in the count
springPtOn <- function(edges, pc, root) {
  es = summary(edges)
  g = igraph::graph_from_data_frame(
    data.frame(es$i, es$j, weight = sqrt(rowSums((pc[es$i, ] - pc[es$j, ])^2))),
    directed = FALSE, vertices = data.frame(1:nrow(pc)))
  d = colMeans(igraph::distances(g, v = root, to = igraph::V(g), weights = igraph::E(g)$weight))
  if (any(!is.finite(d))) warning('springPtOn: ', sum(!is.finite(d)), ' cells unreachable from the root')
  unname(pmin(d / quantile(d[is.finite(d)], 0.99), 1))
}

# where each trunk stage ends: the median pseudotime at which its markers switch
# (switchPoint over the trunk cells only). Returns the ends, and with perMarker = TRUE
# also every marker's own switch point and its percentile of the trunk, which is what
# shows whether a boundary rests on one gene. Nothing here forces the ends to increase -
# a marker can overtake the boundary before it, and the caller decides what that means
springTrunkEnds <- function(obj, pt, trunk, trunkMarkers = springTrunkMarkers, perMarker = FALSE) {
  X = LayerData(obj, 'data')
  A = springAdt(obj)
  val = function(f) {
    if (startsWith(f, 'adt:')) { p = sub('^adt:', '', f)
      if (is.null(A) || !p %in% rownames(A)) NA else A[p, trunk] }
    else if (f %in% rownames(X)) X[f, trunk] else NA
  }
  sw = function(f, dir) { v = val(f); if (all(is.na(v))) NA else switchPoint(v, pt[trunk], dir) }
  ms = head(trunkMarkers, -1)
  ends = sapply(ms, function(mk) median(sapply(names(mk), function(f) sw(f, mk[[f]])), na.rm = TRUE))
  if (!perMarker) return(ends)
  tab = do.call(rbind, lapply(names(ms), function(s) do.call(rbind, lapply(names(ms[[s]]), function(f) {
    x = sw(f, ms[[s]][[f]])
    data.frame(boundary = s, marker = f, dir = ms[[s]][[f]], switch = x,
               pct = 100 * mean(pt[trunk] <= x))
  }))))
  list(ends = ends, markers = tab)
}

# pseudotime where the running mean of v (cells in pseudotime order) first crosses its
# midpoint and stays across for `hold` cells
switchPoint <- function(v, pt, dir, win = 201, hold = 150) {
  o = order(pt)
  m = stats::filter(as.numeric(v[o]), rep(1 / win, win), sides = 2)
  ok = which(!is.na(m))
  m = m[ok]
  mid = (quantile(m, 0.05) + quantile(m, 0.95)) / 2
  side = as.numeric(if (dir == 'down') m < mid else m > mid)
  k = which(stats::filter(side, rep(1, hold), sides = 1) == hold)[1] - hold + 1
  if (is.na(k)) NA else pt[o][ok[k]]
}

springStages <- function(ref, labels = 'predicted.celltype.l2', rootScore = 'Stem.Score', lineages = springLineages,
                         trunkMarkers = springTrunkMarkers, dims = 30, regress = ref@misc$springCycleFree$regress) {
  lab = as.character(ref[[labels, drop = TRUE]])
  n = ncol(ref)
  e = ref[['spring']]@misc$edges
  W = e + t(e)
  #
  # cycle-free PCA on the variable features
  #
  ref = ensureCycleAndStem(ref)
  pc = cycleFreePCA(ref, dims, regress = regress)
  #
  # pseudotime
  #
  hsc = which(lab == 'HSC')
  root = springRootCells(ref, labels, rootScore)
  pt = springPtOn(e, pc, root)
  #
  # fates, branch, priming
  #
  term = rep(NA_character_, n)
  for (L in names(lineages)) {
    i = which(lab %in% lineages[[L]])
    if (length(i) == 0) next
    term[i[order(-pt[i])][1:max(8, ceiling(0.15 * length(i)))]] = L
  }
  fate = harmonicFill(W, !is.na(term), sapply(names(lineages), function(L) as.numeric(term %in% L)))
  maxF = apply(fate, 1, max)
  branch = ifelse(maxF >= 0.5, colnames(fate)[max.col(fate)], 'Trunk')
  base = colMeans(fate[hsc, , drop = FALSE])
  rel = sweep(fate, 2, base, '/')
  rel = rel / rowSums(rel)
  priming = ifelse(branch != 'Trunk', NA,
                   ifelse(apply(rel, 1, max) >= 0.3, colnames(rel)[max.col(rel)], 'none'))
  #
  # trunk stages from marker switch points
  #
  tr = branch == 'Trunk'
  ends = springTrunkEnds(ref, pt, tr, trunkMarkers)
  if (any(is.na(ends)) || is.unsorted(ends)) stop('springStages: trunk marker switch points missing or out of order: ',
                                                  paste(names(ends), round(ends, 3), collapse = ', '))
  stage = rep(NA_character_, n)
  stage[tr] = names(trunkMarkers)[findInterval(pt[tr], c(-Inf, ends), left.open = TRUE)]
  ch = markCyclingHSC(ref, stage, names(trunkMarkers))
  stage = ch$stage
  #
  # branch stages: 0.1-wide pseudotime bins, merged forward until each has 20 cells
  #
  levels = append(names(trunkMarkers), 'cycling_HSC', after = 1)
  for (L in names(lineages)) {
    i = which(branch == L)
    if (length(i) == 0) next
    bin = floor(pt[i] * 10)
    grp = integer(length(i)); k = 1; count = 0
    for (bv in sort(unique(bin))) {
      grp[bin == bv] = k
      count = count + sum(bin == bv)
      if (count >= 20) { k = k + 1; count = 0 }
    }
    if (count > 0 && k > 1) grp[grp == k] = k - 1        # small last group joins the one before
    stage[i] = paste0(L, '_', grp)
    levels = c(levels, paste0(L, '_', sort(unique(grp))))
  }
  ref$spring.pt = pt
  ref$spring.branch = branch
  ref$spring.stage = factor(stage, levels)
  ref$spring.priming = priming
  for (L in colnames(fate)) ref[[paste0('spring.fate.', L)]] = fate[, L]
  ref@misc$springStages = list(levels = levels, trunkStages = names(trunkMarkers), trunkEnds = ends,
                               lineages = lineages, hscBase = base, cyclingHSCThreshold = ch$threshold)
  ref
}

# PCA on the variable features without cell-cycle genes (cc.genes.updated.2019 and genes
# correlated |r| > 0.3 with S.Score + G2M.Score); cells x dims
#
#   cells       a subset of cells to work within, variable features found again on them
#               alone (the whole object's features describe the trunk, not what varies
#               inside one stage)
#   drop        regex of further features to leave out, e.g. '^(RP[LS]|MT-)' - the
#               ribosomal and mitochondrial genes that otherwise lead PC1 whenever the
#               groups compared differ in total counts
#   regress     meta.data columns for ScaleData to regress out, e.g. 'nCount_RNA'
#   keepScaled  attach the scaled matrix the PCA was actually run on as attr 'scaled',
#               with its features as attr 'features'. Variance shares and loadings have
#               to be computed against this matrix, not against the object's own
#               scale.data layer, which holds every gene that was ever scaled
cycleFreePCA <- function(obj, dims = 30, cells = NULL, drop = NULL, regress = NULL,
                         keepScaled = FALSE) {
  if (!is.null(cells)) {
    obj = FindVariableFeatures(suppressWarnings(subset(obj, cells = cells)), verbose = FALSE)
  }
  X = LayerData(obj, 'data')
  vf = VariableFeatures(obj)
  ccs = obj$S.Score + obj$G2M.Score
  r = apply(as.matrix(X[vf, ]), 1, function(v) suppressWarnings(cor(v, ccs)))
  keep = setdiff(vf, c(unlist(cc.genes.updated.2019), names(which(abs(r) > 0.3))))
  if (!is.null(drop)) keep = keep[!grepl(drop, keep)]
  sdata = ScaleData(obj, features = keep, vars.to.regress = regress, verbose = FALSE)
  Z = as.matrix(LayerData(sdata, 'scale.data')[keep, ])
  Z = Z[apply(Z, 1, var) > 0, , drop = FALSE]
  pc = irlba::prcomp_irlba(t(Z), n = dims, center = FALSE)$x
  rownames(pc) = colnames(obj)
  if (keepScaled) { attr(pc, 'scaled') = Z; attr(pc, 'features') = rownames(Z) }
  pc
}

# Phase (CellCycleScoring) and Stem.Score (cellTypeScoring, CD34 gene sets) if missing
ensureCycleAndStem <- function(obj) {
  if (!all(c('S.Score', 'G2M.Score', 'Phase') %in% colnames(obj@meta.data))) {
    obj = CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes,
                           g2m.features = cc.genes.updated.2019$g2m.genes)
  }
  if (!'Stem.Score' %in% colnames(obj@meta.data)) obj = cellTypeScoring(obj, cellTypeModulesCD34)
  obj
}

#---------------------------------------------------------------------------------------------------------
# springCycleFree
#
#   Replace the object's 'pca' reduction and SNN graph with ones built from cycle-free
#   genes: the variable features less the cell-cycle genes and the genes correlated with
#   the cycle scores (|r| > 0.3), as in cycleFreePCA. The spring layout (springEdges),
#   the mapping of a query to a reference (springMapToReference, through 'pca' and its
#   loadings) and the pseudotime graph (springStages) all read these, so a reference and
#   its queries built after this are not organised by cell-cycle phase. The original
#   reduction is kept as 'pca.orig'.
#
#   regress  meta.data columns for ScaleData to regress out of the cycle-free genes as
#            well, e.g. 'CC.Difference' (S.Score - G2M.Score, made here if missing):
#            removes the S vs G2M difference but keeps cycling vs non-cycling. Stored
#            in misc$springCycleFree, where springStages picks it up for its distances.
#   k        neighbours for FindNeighbors
#---------------------------------------------------------------------------------------------------------
springCycleFree <- function(obj, dims = 30, regress = NULL, k = 20) {
  obj = ensureCycleAndStem(obj)
  if ('CC.Difference' %in% regress) obj$CC.Difference = obj$S.Score - obj$G2M.Score
  f = attr(cycleFreePCA(obj, dims, regress = regress, keepScaled = TRUE), 'features')
  if ('pca' %in% Reductions(obj)) obj[['pca.orig']] = obj[['pca']]
  VariableFeatures(obj) = f      # FindTransferAnchors matches features to the loadings
  obj = ScaleData(obj, features = f, vars.to.regress = regress, verbose = FALSE)
  obj = RunPCA(obj, features = f, npcs = dims, verbose = FALSE)
  obj = FindNeighbors(obj, reduction = 'pca', dims = 1:dims, k.param = k, verbose = FALSE)
  obj@misc$springCycleFree = list(features = f, regress = regress, dims = dims, k = k)
  obj
}

#---------------------------------------------------------------------------------------------------------
# markCyclingHSC
#
#   cycling HSC: trunk cells in S or G2M phase that keep the HSC programme, i.e. a
#   Stem.Score at least the 10th percentile of the dataset's own (quiescent) LT_HSC
#   cells. The spring graph keeps cycling cells together, so these sit up the trunk
#   among cycling progenitors and pseudotime alone would call them very_early_trunk.
#   With fewer than minLT LT_HSC cells (e.g. AML) the reference threshold is used.
#   returns list(stage, threshold)
#---------------------------------------------------------------------------------------------------------
markCyclingHSC <- function(obj, stage, trunkStages, q = 0.10, minLT = 30, fallback = NA) {
  s = obj$Stem.Score
  lt = stage %in% 'LT_HSC'
  thr = if (sum(lt) >= minLT) unname(quantile(s[lt], q)) else fallback
  if (is.na(thr)) stop('markCyclingHSC: too few LT_HSC cells and no reference threshold')
  ch = stage %in% trunkStages & obj$Phase != 'G1' & s >= thr
  stage[ch] = 'cycling_HSC'
  list(stage = stage, threshold = thr)
}

#---------------------------------------------------------------------------------------------------------
# springAssignStages
#
#   each query cell gets the weighted-majority stage, branch and priming of its k
#   nearest reference cells, and their weighted mean pseudotime (springMapToReference).
#   Cells with mapping confidence below minConf get 'not in reference'.
#   cycling_HSC is decided from the query's own cells (markCyclingHSC), not by vote:
#   reference cycling HSCs count as their pseudotime stage in the vote. Phase and
#   Stem.Score are computed if missing (this also sets CellType, see cellTypeScoring).
#   Pass map to reuse a springMapToReference result.
#---------------------------------------------------------------------------------------------------------
springAssignStages <- function(query, ref, map = NULL, minConf = 0.2, dims = 1:30, k = 15) {
  if (is.null(ref$spring.stage)) stop('springAssignStages: run springStages on the reference first')
  if (is.null(map)) map = springMapToReference(query, ref, dims, k)
  ss = ref@misc$springStages
  query = ensureCycleAndStem(query)
  vote = function(x) {
    x = matrix(as.character(x)[map$idx], ncol = ncol(map$idx))
    x[is.na(x)] = 'NA'
    u = sort(unique(as.vector(x)))
    s = sapply(u, function(v) rowSums(map$w * (x == v)))
    out = u[max.col(matrix(s, ncol = length(u)), ties.method = 'first')]
    out[out == 'NA'] = NA
    out
  }
  lost = map$conf < minConf
  lv = c(ss$levels, 'not in reference')
  query$spring.ref.conf = map$conf
  query$spring.pt = rowSums(map$w * matrix(ref$spring.pt[map$idx], ncol = ncol(map$idx)))
  refStage = as.character(ref$spring.stage)
  i = refStage %in% 'cycling_HSC'
  refStage[i] = ss$trunkStages[findInterval(ref$spring.pt[i], c(-Inf, ss$trunkEnds), left.open = TRUE)]
  stage = ifelse(lost, 'not in reference', vote(refStage))
  stage = markCyclingHSC(query, stage, ss$trunkStages, fallback = ss$cyclingHSCThreshold)$stage
  query$spring.stage = factor(stage, lv)
  query$spring.branch = ifelse(lost, 'not in reference', vote(ref$spring.branch))
  query$spring.priming = ifelse(lost | query$spring.branch != 'Trunk', NA, vote(ref$spring.priming))
  query
}

#---------------------------------------------------------------------------------------------------------
# springStageTable
#
#   objs: named list of Seurat objects with spring.stage (reference and/or queries)
#   returns list(counts, fraction): stage x dataset matrices
#---------------------------------------------------------------------------------------------------------
springStageTable <- function(objs) {
  lv = unique(unlist(lapply(objs, function(o) levels(o$spring.stage))))
  counts = sapply(objs, function(o) table(factor(as.character(o$spring.stage), lv)))
  list(counts = counts, fraction = sweep(counts, 2, colSums(counts), '/'))
}

#---------------------------------------------------------------------------------------------------------
# springFlow
#
#   steady-state cell flow through the trunk, from the cycling fractions per stage and
#   where the branches leave the trunk. All flows are cells/day at the scale of the
#   sample (multiply by total CD34+ cells / ncol(obj) for the body).
#
#   births: a stage with fraction f in S/G2M, S+G2+M lasting phaseHours, has cycle time
#     Tc from f = 2 - 2^(1 - T/Tc) (age structure of an amplifying population) and
#     makes n * log(2) / Tc new cells/day
#   HSC pool: LT_HSC + cycling_HSC; with nothing above it, at steady state it exports
#     what it makes, which is the first input row ('HSC pool'); F0 gives other inputs
#   exits: from each trunk stage (very_early_trunk_1 ... late_trunk, in order) cells go
#     to later trunk stages or to a lineage in proportion to their edge weight in the
#     graph ('cyclefree': SNN on cycleFreePCA, or 'spring': the layout's graph)
#   per stage: out = in + births, divisions = log2(out / in), days = mean residence
#   k: divisions from entering the trunk to leaving it, averaged over the cells leaving
#   branch stages: own births, input from the trunk, output (leaving the CD34+ sample if
#     no death) and divisions inside = log2(output / input)
#
#   needs spring.stage (springStages or springAssignStages), Phase and the spring graph
#   returns list(k, trunk, branches, exits, hsc)
#---------------------------------------------------------------------------------------------------------
springFlow <- function(obj, F0 = c(10, 5, 2, 1, 0.5), phaseHours = 11, graph = c('cyclefree', 'spring'), dims = 30) {
  graph = match.arg(graph)
  if (is.null(obj$spring.stage)) stop('springFlow: no spring.stage, run springStages or springAssignStages first')
  obj = ensureCycleAndStem(obj)
  st = as.character(obj$spring.stage)
  cyc = obj$Phase != 'G1'
  chain = setdiff(names(springTrunkMarkers), 'LT_HSC')
  lin = unique(sub('_[0-9]+$', '', grep('_[0-9]+$', setdiff(st, c(chain, NA)), value = TRUE)))
  grp = ifelse(grepl('_[0-9]+$', st) & !st %in% chain, sub('_[0-9]+$', '', st), st)
  if (graph == 'spring') {
    e = obj[['spring']]@misc$edges
    W = e + t(e)
  } else {
    pc = cycleFreePCA(obj, dims)
    obj[['pcafree']] = CreateDimReducObject(pc, key = 'pcafree_', assay = DefaultAssay(obj))
    obj = FindNeighbors(obj, reduction = 'pcafree', dims = 1:dims, graph.name = c('free_nn', 'free_snn'), verbose = FALSE)
    W = as(obj[['free_snn']], 'dgCMatrix')
    W@x = W@x^2
    diag(W) = 0
  }
  T = phaseHours / 24
  births = function(f) ifelse(f >= 1, log(2) / T, log(2) * (1 - log2(2 - f)) / T)   # per cell per day
  exits = t(sapply(seq_along(chain), function(i) {
    a = st %in% chain[i]
    nxt = if (i < length(chain)) sum(W[a, st %in% chain[-(1:i)]]) else 0
    br = sapply(lin, function(L) sum(W[a, grp %in% L]))
    c(next_trunk = nxt, br) / (nxt + sum(br))
  }))
  rownames(exits) = chain
  n = sapply(chain, function(s) sum(st %in% s))
  f = sapply(chain, function(s) mean(cyc[st %in% s]))
  b = n * births(f)
  isH = st %in% c('LT_HSC', 'cycling_HSC')
  hsc = c(cells = sum(isH), cycling = mean(cyc[isH]), births = sum(isH) * births(mean(cyc[isH])))
  run = function(F0) {
    Fin = F0; G = 0; out = setNames(numeric(length(lin)), lin); kL = out
    trunk = data.frame(cells = n, cycling = f, births = b, input = 0, output = 0, divisions = 0, days = 0)
    for (i in seq_along(chain)) {
      Fout = Fin + b[i]
      m = log2(Fout / Fin)
      G = G + m
      trunk[i, c('input', 'output', 'divisions', 'days')] = c(Fin, Fout, m, n[i] / ((Fout - Fin) / log(Fout / Fin)))
      ex = Fout * exits[i, lin]
      kL = kL + ex * G
      out = out + ex
      Fin = Fout * exits[i, 'next_trunk']
    }
    list(trunk = trunk, out = out, kL = kL / out, k = sum(kL) / sum(out))
  }
  F0 = c(`HSC pool` = unname(hsc['births']), setNames(F0, F0))
  runs = lapply(F0, run)
  k = data.frame(input = F0, k = sapply(runs, `[[`, 'k'), days = sapply(runs, function(x) sum(x$trunk$days)),
                 trunk_output = sapply(runs, function(x) sum(x$out)), t(sapply(runs, `[[`, 'kL')), check.names = FALSE)
  r1 = runs[[1]]
  branches = t(sapply(lin, function(L) {
    s = unique(st[grp %in% L])
    own = sum(sapply(s, function(x) sum(st %in% x) * births(mean(cyc[st %in% x]))))
    c(cells = sum(grp %in% L), births = own, input = r1$out[[L]], output = r1$out[[L]] + own,
      divisions = log2((r1$out[[L]] + own) / r1$out[[L]]))
  }))
  list(k = k, trunk = r1$trunk, branches = as.data.frame(branches), exits = exits, hsc = hsc)
}

#---------------------------------------------------------------------------------------------------------
# springTrunkDivisions
#
#   per-cell division count: how many divisions a cell's ancestors have made since the
#   cell left the HSC pool. springFlow gives this per stage (log2(output / input)); this
#   spreads it over the cells so it can be plotted.
#
#   trunk cells: the cumulative division count at the stage boundaries, interpolated
#     linearly in spring.pt inside each stage (divisions accrue through a stage, not at
#     its edge). LT_HSC and cycling_HSC are the starting pool, so 0.
#   branch cells (branches = TRUE): the divisions made before leaving the trunk, averaged
#     over the trunk stages that feed this lineage weighted by the flux each one sends
#     (the per-lineage k of springFlow), plus the lineage's own internal divisions
#     interpolated over the branch's pseudotime range.
#   cells with no stage ('not in reference') stay NA.
#
#   input: cells/day entering the trunk. The default is the run springFlow returns in
#     $trunk (the HSC pool exporting its own births); any other value re-runs the flow
#     recursion on the same births and exit fractions, which is what the F0 rows of
#     fl$k do. Division counts depend on this choice - a smaller input means more
#     divisions for the same output.
#
#   adds spring.div (numeric) and spring.div.bin (factor, for DimPlot)
#---------------------------------------------------------------------------------------------------------
springTrunkDivisions <- function(obj, fl, input = NULL, branches = TRUE, breaks = c(0, 1, 2, 3, 4, 5, 7, Inf)) {
  if (is.null(obj$spring.pt) || is.null(obj$spring.stage)) stop('springTrunkDivisions: needs spring.pt and spring.stage')
  ss = obj@misc$springStages
  if (is.null(ss)) stop('springTrunkDivisions: object has no misc$springStages, run springStages on it')
  chain = rownames(fl$trunk)
  ends = ss$trunkEnds
  st = as.character(obj$spring.stage)
  pt = obj$spring.pt
  ptMax = max(pt[st %in% chain], na.rm = TRUE)
  edges = c(unname(ends), ptMax)                 # stage i runs from edges[i] to edges[i + 1]

  # flow recursion again, so a different input can be used; births and exits are fl's
  b = fl$trunk$births
  nxt = fl$exits[, 'next_trunk']
  Fin = if (is.null(input)) fl$trunk$input[1] else input
  div = Fout = numeric(length(chain))
  for (i in seq_along(chain)) {
    Fout[i] = Fin + b[i]
    div[i] = log2(Fout[i] / Fin)
    Fin = Fout[i] * nxt[i]
  }
  G = c(0, cumsum(div))                          # divisions at each stage boundary

  d = rep(NA_real_, ncol(obj))
  d[st %in% c('LT_HSC', 'cycling_HSC')] = 0
  for (i in seq_along(chain)) {
    s = which(st == chain[i] & !is.na(pt))
    if (!length(s)) next
    u = (pmin(pmax(pt[s], edges[i]), edges[i + 1]) - edges[i]) / max(edges[i + 1] - edges[i], 1e-9)
    d[s] = G[i] + u * div[i]
  }

  if (branches) {
    lin = setdiff(colnames(fl$exits), 'next_trunk')
    grp = ifelse(grepl('_[0-9]+$', st) & !st %in% chain, sub('_[0-9]+$', '', st), st)
    for (L in lin) {
      s = which(grp == L & !is.na(pt))
      if (!length(s)) next
      flux = Fout * fl$exits[, L]                # cells/day this lineage takes from each stage
      if (sum(flux) <= 0) next
      atExit = sum(flux * G[-1]) / sum(flux)     # divisions already made on leaving the trunk
      own = fl$branches[L, 'births']
      inside = log2((sum(flux) + own) / sum(flux))
      r = range(pt[s])
      u = if (diff(r) > 0) (pt[s] - r[1]) / diff(r) else 0
      d[s] = atExit + u * inside
    }
  }

  obj$spring.div = d
  obj$spring.div.bin = cut(d, breaks = breaks, include.lowest = TRUE, right = FALSE,
                           labels = paste0(head(breaks, -1), '-', ifelse(is.infinite(tail(breaks, -1)), 'max',
                                                                        tail(breaks, -1))))
  obj
}

#---------------------------------------------------------------------------------------------------------
# springSimulate
#
#   forward simulation of cells through the trunk from springFlow's parameters. One cell is
#   one agent with a position in spring.pt, a division timer, a division count and a clone
#   label; the population is advanced in steps of dt days.
#
#   per step: new cells enter at the foot of the trunk (Poisson, mean input * dt), every cell
#     moves v(pt) * dt along pt, divides when its timer runs out (both cells keep the parent's
#     count + 1 and draw new timers), dies with probability death * dt, and on reaching the end
#     of its stage either enters the next stage or leaves down a branch, drawn from fl$exits
#
#   growth rate: lambda = births / cells per stage, which is exactly (Fout - Fin) / cells, so
#     the flux amplifies as exp(lambda * t) and the standing count per stage and the fluxes
#     reproduce springFlow in expectation - they are consistency checks, not predictions
#   cv: coefficient of variation of the cell cycle time, the one thing the cycling fraction
#     cannot measure. Cycle times are gamma with this cv and a mean set by Euler-Lotka
#     (2 * E[exp(-lambda * T)] = 1), so the growth rate is lambda whatever cv is - but the
#     divisions a cell has actually made depends on it: cv -> 0 (a clock) gives springFlow's
#     k = log2(fold), cv = 1 (memoryless) gives 2 * ln(fold) = 1.386 * k, because an
#     amplifying population is dominated by its most-divided lineages
#   speed  'stage'    v = stage width / springFlow's residence time (so the per-stage standing
#                     count is forced; the shape of the density inside each stage, and whether
#                     it is continuous across the boundaries, are free)
#          'constant' one v for the whole trunk, the same total transit time - the null in which
#                     density follows flux alone
#          'density'  v = F(pt) / rho(pt) with rho the observed density and F built up from it
#                     by dF = lambda * rho * dpt. This one is fitted to the density, so the
#                     density is no longer a test and the output is the residence-time profile
#   exitAt 'end'   all the branching from a stage happens at its far edge, as in springFlow
#          'along' cells leave anywhere in the stage, at a constant hazard per unit pt that
#                  reproduces the same surviving fraction. late_trunk is 0.37 pt wide and 96%
#                  of all exits are from it, so this changes the density a lot and 'end'
#                  piles cells up at the branch point where the data has few
#   blockAt: beyond this pt, speed is multiplied by blockLeak, the division rate by blockDiv and
#     blockDeath is added to the death rate - the AML pile-up test. Note that a block with no
#     extra death or slower division has no steady state: the compartment grows without bound
#   nclone: draw each entering cell's label from this many HSC clones (0 = every entering cell
#     its own clone) - the barcode test
#
#   burn days are discarded, then the population is sampled every snap days for record days;
#   the density and the stage counts are averaged over those samples, since all cells of one
#   founder travel together and a single snapshot is very noisy. The whole cascade hangs off a
#   Poisson inflow, so the standing count has a ~20% sampling error over 100 days at input 1 -
#   use record in the thousands of days (or a larger input) before reading the counts closely.
#
#   needs spring.pt, spring.stage and a springFlow result; the stage boundaries come from
#   misc$springStages$trunkEnds on a reference, from `ends`, or from the object's own stages
#   returns list(cells, stageCounts, density, profile, exits, k, divisions, clones, transit, params);
#   cells is the last snapshot (very noisy), profile the time average over the record window
#---------------------------------------------------------------------------------------------------------
# stableResidual: time to the next division for a cell entering the trunk. A newly made cell
#   would be wrong - founders would all be in phase and each cohort would grow in steps rather
#   than as exp(lambda t). This draws from the stable age structure of a population growing at
#   lambda, where age density is proportional to exp(-lambda a) P(T > a): the joint density of
#   (cycle length T, age a) is f(T) exp(-lambda a) on 0 < a < T, so T is size-biased by
#   (1 - exp(-lambda T)) and a is exponential truncated to [0, T].
#---------------------------------------------------------------------------------------------------------
stableResidual <- function(n, shape, scale, lambda) {
  r = numeric(0)
  while (length(r) < n) {
    m = 3 * (n - length(r)) + 10
    T = rgamma(m, shape = shape, scale = scale)
    T = T[runif(m) < (1 - exp(-lambda * T))]
    u = runif(length(T))
    r = c(r, T + log(1 - u * (1 - exp(-lambda * T))) / lambda)
  }
  r[seq_len(n)]
}

#---------------------------------------------------------------------------------------------------------
springSimulate <- function(obj, fl, ends = NULL, input = 1, record = 100, burn = NULL, dt = 0.01, cv = 0.3, death = 0,
                           speed = c('stage', 'constant', 'density'), exitAt = c('end', 'along'), blockAt = NA, blockLeak = 0,
                           blockDiv = 1, blockDeath = 0, nclone = 0, snap = 0.5, maxCells = 2e5,
                           bw = NULL, seed = 42) {
  speed = match.arg(speed); exitAt = match.arg(exitAt)
  if (is.null(obj$spring.pt) || is.null(obj$spring.stage)) stop('springSimulate: needs spring.pt and spring.stage')
  if (cv <= 0) cv = 1e-3
  set.seed(seed)
  chain = rownames(fl$trunk)
  lin = setdiff(colnames(fl$exits), 'next_trunk')
  stg = as.character(obj$spring.stage)
  ptAll = obj$spring.pt
  keep = stg %in% chain & !is.na(ptAll)
  ns = length(chain)
  if (is.null(ends)) {                                   # the reference stores the measured cuts
    ss = obj@misc$springStages
    if (!is.null(ss$trunkEnds)) {
      ends = unname(ss$trunkEnds)
    } else {                                             # mapped object: the stages overlap in pt,
      m = sapply(chain, function(x) median(ptAll[stg == x & !is.na(ptAll)]))   # so cut between
      ends = cummax(c(min(ptAll[keep]), (head(m, -1) + tail(m, -1)) / 2))      # their medians
      warning('springSimulate: no misc$springStages$trunkEnds - cutting between the stage medians; pass the reference\'s ends instead')
    }
  }
  edges = c(unname(ends), max(ptAll[keep]))              # stage i runs from edges[i] to edges[i + 1]
  width = diff(edges)
  if (is.null(bw)) bw = edges[ns + 1] / 40

  lambda = fl$trunk$births / fl$trunk$cells               # growth rate per cell per day
  shape = 1 / cv^2                                        # gamma cycle time, mean from Euler-Lotka
  scale = (2^(cv^2) - 1) / lambda                         #   2 * E[exp(-lambda T)] = 1
  nxt = fl$exits[, 'next_trunk']
  Fin = input; dayStage = numeric(ns)
  for (i in seq_len(ns)) {                                # springFlow's recursion, at this input
    Fout = Fin + fl$trunk$births[i]
    dayStage[i] = fl$trunk$cells[i] / ((Fout - Fin) / log(Fout / Fin))
    Fin = Fout * nxt[i]
  }

  # the speed, on a fine grid so the three options share one code path in the loop
  gp = seq(edges[1], edges[ns + 1], length.out = 2001)
  dx = diff(gp)[1]
  gs = pmin(findInterval(gp, edges, all.inside = TRUE), ns)
  if (speed == 'stage') {
    vg = (width / dayStage)[gs]
  } else if (speed == 'constant') {
    vg = rep(sum(width) / sum(dayStage), length(gp))
  } else {
    kd = density(ptAll[keep], bw = bw, from = edges[1], to = edges[ns + 1], n = length(gp))
    rho = kd$y / sum(kd$y * dx) * sum(keep)               # observed cells per unit pt
    Fg = numeric(length(gp)); f = input
    for (j in seq_along(gp)) {                            # dF = lambda * rho * dpt, less the branch exits
      if (j > 1 && gs[j] != gs[j - 1]) f = f * nxt[gs[j - 1]]
      Fg[j] = f
      f = f + lambda[gs[j]] * rho[j] * dx
    }
    vg = Fg / pmax(rho, 1e-9)
  }

  if (is.null(burn)) burn = ceiling(4 * sum(dayStage))
  nb = round(burn / dt); steps = nb + round(record / dt)
  every = max(1L, round(snap / dt))
  P = cbind(nxt, fl$exits[, lin, drop = FALSE])           # destination on leaving a stage
  cum = t(apply(P, 1, cumsum)); nd = ncol(cum)
  #  exitAt = 'along': instead of all the branching happening at the stage's far edge, cells
  #  leave anywhere in the stage. A constant hazard per unit pt reproduces the stage's measured
  #  surviving fraction at its far edge; the last stage, where nothing survives, uses
  #  1 / (distance left) so that every cell has gone by the end.
  hcon = c(-log(pmax(head(nxt, -1), 1e-12)) / head(width, -1), 0)
  cumL = t(apply(fl$exits[, lin, drop = FALSE], 1, function(x) cumsum(x) / sum(x)))
  pt = numeric(0); sg = integer(0); tn = numeric(0); dv = numeric(0); cl = integer(0)
  exL = exD = exC = list()
  hist = numeric(length(gp)); scnt = numeric(ns)
  nex = 0L; nsn = 0L; nextClone = 0L; blown = FALSE
  for (s in seq_len(steps)) {
    nin = rpois(1, input * dt)
    if (nin) {
      ids = if (nclone > 0) sample.int(nclone, nin, replace = TRUE) else nextClone + seq_len(nin)
      if (nclone <= 0) nextClone = nextClone + nin
      pt = c(pt, rep(edges[1], nin)); sg = c(sg, rep(1L, nin))
      tn = c(tn, stableResidual(nin, shape, scale[1], lambda[1]))
      dv = c(dv, numeric(nin)); cl = c(cl, as.integer(ids))
    }
    if (!length(pt)) next
    blocked = if (is.na(blockAt)) FALSE else pt >= blockAt
    vc = vg[findInterval(pt, gp, all.inside = TRUE)]
    if (!identical(blocked, FALSE)) vc[blocked] = vc[blocked] * blockLeak
    pt = pt + vc * dt
    # divide: the timer runs at blockDiv beyond the block, so the cycle lengthens there
    rate = if (identical(blocked, FALSE)) 1 else ifelse(blocked, blockDiv, 1)
    tn = tn - dt * rate
    d = which(tn <= 0)
    if (length(d)) {
      dv[d] = dv[d] + 1
      tn[d] = rgamma(length(d), shape = shape, scale = scale[sg[d]])
      pt = c(pt, pt[d]); sg = c(sg, sg[d]); dv = c(dv, dv[d]); cl = c(cl, cl[d])
      tn = c(tn, rgamma(length(d), shape = shape, scale = scale[sg[d]]))
    }
    if (death > 0 || blockDeath > 0) {
      mu = death + (if (is.na(blockAt)) 0 else ifelse(pt >= blockAt, blockDeath, 0))
      a = runif(length(pt)) >= mu * dt
      pt = pt[a]; sg = sg[a]; tn = tn[a]; dv = dv[a]; cl = cl[a]
    }
    if (exitAt == 'along') {
      hz = ifelse(sg < ns, hcon[pmin(sg, ns)], 1 / pmax(edges[ns + 1] - pt, 1e-6))
      vn = vg[findInterval(pt, gp, all.inside = TRUE)]   # vc predates the divisions, so redo it
      if (!is.na(blockAt)) vn[pt >= blockAt] = vn[pt >= blockAt] * blockLeak
      e = which(runif(length(pt)) < 1 - exp(-hz * vn * dt))
      if (length(e)) {
        u = 1 - runif(length(e))
        dl = pmin(rowSums(u > cumL[sg[e], , drop = FALSE]) + 1L, length(lin))
        if (s > nb) { nex = nex + 1L; exL[[nex]] = dl; exD[[nex]] = dv[e]; exC[[nex]] = cl[e] }
        pt = pt[-e]; sg = sg[-e]; tn = tn[-e]; dv = dv[-e]; cl = cl[-e]
      }
    }
    w = which(pt >= edges[sg + 1])
    if (length(w)) {
      u = 1 - runif(length(w))                            # (0, 1], so a stage with nxt = 0 always exits
      dest = if (exitAt == 'along') rep(1L, length(w))     # the branching already happened inside
             else pmin(rowSums(u > cum[sg[w], , drop = FALSE]) + 1L, nd)
      dest[sg[w] >= ns] = 2L                              # nothing continues past the last stage
      go = w[dest == 1L]; out = w[dest > 1L]
      if (length(go)) {
        tn[go] = tn[go] * scale[sg[go] + 1L] / scale[sg[go]]   # same phase, the new stage's cycle length
        sg[go] = sg[go] + 1L
      }
      if (length(out)) {
        if (s > nb) {
          nex = nex + 1L
          exL[[nex]] = dest[dest > 1L] - 1L; exD[[nex]] = dv[out]; exC[[nex]] = cl[out]
        }
        pt = pt[-out]; sg = sg[-out]; tn = tn[-out]; dv = dv[-out]; cl = cl[-out]
      }
    }
    if (s > nb && s %% every == 0L) {                      # a histogram, so a long record stays cheap
      nsn = nsn + 1L
      hist = hist + tabulate(findInterval(pt, gp, all.inside = TRUE), nbins = length(gp))
      scnt = scnt + tabulate(sg, nbins = ns)
    }
    if (length(pt) > maxCells) { blown = TRUE; break }
  }
  if (blown) warning(sprintf('springSimulate: population passed maxCells (%g) at day %.1f - no steady state with these parameters',
                             maxCells, s * dt))

  eL = unlist(exL); eD = unlist(exD); eC = unlist(exC)
  fL = factor(lin[eL], lin)
  exits = data.frame(lineage = lin,
                     per_day = if (length(eL)) as.numeric(table(fL)) / record else 0,
                     divisions = if (length(eD)) as.numeric(tapply(eD, fL, mean)) else NA_real_,
                     row.names = NULL)
  kdS = if (sum(hist) > 0) density(gp, weights = hist / sum(hist), bw = bw, from = edges[1],
                                   to = edges[ns + 1], n = 512)
        else list(x = seq(edges[1], edges[ns + 1], length.out = 512), y = rep(NA_real_, 512))
  kdO = density(ptAll[keep], bw = bw, from = edges[1], to = edges[ns + 1], n = 512)
  transit = data.frame(pt = gp, speed = vg, days = c(0, cumsum(dx / vg)[-length(gp)]))
  list(cells = data.frame(pt = pt, stage = chain[sg], divisions = dv, clone = cl),
       stageCounts = data.frame(stage = chain, observed = fl$trunk$cells,
                                simulated = scnt / max(nsn, 1),
                                row.names = NULL),
       density = data.frame(pt = kdS$x, simulated = kdS$y / sum(kdS$y), observed = kdO$y / sum(kdO$y)),
       profile = data.frame(pt = gp, cells = hist / max(nsn, 1)),   # time-averaged, unsmoothed
       exits = exits, k = if (length(eD)) mean(eD) else NA_real_,
       divisions = if (length(eD)) eD else numeric(0),
       clones = if (length(eC)) sort(table(eC), decreasing = TRUE) else table(integer(0)),
       transit = transit,
       params = list(input = input, record = record, burn = burn, dt = dt, cv = cv, death = death,
                     speed = speed, exitAt = exitAt, blockAt = blockAt, blockLeak = blockLeak, blockDiv = blockDiv,
                     blockDeath = blockDeath, nclone = nclone, snap = snap, snapshots = nsn,
                     blown = blown, bw = bw, edges = edges, lambda = lambda, days = dayStage, seed = seed))
}

#---------------------------------------------------------------------------------------------------------
# continueSpringRun2
#
#   compatibility with older scripts: runCount iterations at one DT
#---------------------------------------------------------------------------------------------------------
continueSpringRun2 <- function(seuratObj, runCount = 100, DT = 10000) {
  runSpring(seuratObj, DT = DT, iterations = runCount, cycles = 1)
}
