//
//  spring_sparse.cpp
//
//  Force-directed layout for Seurat SNN graphs.
//
//  Forces between points i and j (d = distance):
//    spring   : w_ij * (pj - pi)              only along SNN edges (sparse)
//    repulsion: FORCE_E / d^2, pushing apart   all pairs, d clamped to >= MIN_D
//    far pull : FAR_K * (d - FAR_D), pulling   all pairs with d > FAR_D
//    template : pull_i * scale * (target_i - pi)   optional, each point toward its own target
//
//  Each iteration: v += a / dt, clamp |v| per axis, p += v, v *= DAMPING.
//  Larger dt = smaller steps, so an increasing dt sequence cools the layout.
//
//  The all-pairs repulsion is split across threads (std::thread); each thread
//  sums into its own buffer and the buffers are added in a fixed order, so a
//  given thread count always gives the same result.
//
//  Mark Enstrom
//

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <thread>
using namespace Rcpp;

static const double FORCE_E = 125.0;
static const double MIN_D   = 0.5;
static const double FAR_D   = 1000.0;
static const double FAR_K   = 0.1;
static const double MAX_V   = 1000.0;
static const double DAMPING = 0.7;
static const int    STAGE_CHECK = 20;

//-----------------------------------------------------------------
// repulsion and far pull for rows first, first + stride, ...
// against all later points; adds into ax, ay
//-----------------------------------------------------------------
static void repulsionRows(int n, const double *px, const double *py,
                          int first, int stride, double *ax, double *ay)
{
  for (int i = first; i < n; i += stride) {
    double xi = px[i], yi = py[i];
    double axi = 0.0, ayi = 0.0;
    for (int j = i + 1; j < n; j++) {
      double dx = px[j] - xi;
      double dy = py[j] - yi;
      double d2 = dx * dx + dy * dy;
      double d  = std::sqrt(d2);
      if (d < MIN_D) {
        // too close: push apart along a fixed diagonal at minimum distance
        dx = (dx > 0 ? 1.0 : -1.0) * MIN_D * M_SQRT1_2;
        dy = (dy > 0 ? 1.0 : -1.0) * MIN_D * M_SQRT1_2;
        d  = MIN_D;
        d2 = MIN_D * MIN_D;
      }
      double f = -FORCE_E / d2;
      if (d > FAR_D) f += FAR_K * (d - FAR_D);
      double fx = f * dx / d;
      double fy = f * dy / d;
      axi += fx; ayi += fy;
      ax[j] -= fx; ay[j] -= fy;
    }
    ax[i] += axi; ay[i] += ayi;
  }
}

//-----------------------------------------------------------------
// accumulate forces into ax, ay; return mean |ax| + |ay|
//
//   work : 2 * n * nThreads doubles of scratch space when nThreads > 1
//-----------------------------------------------------------------
static double forces(int n, const double *px, const double *py,
                     const int *ei, const int *ej, const double *ew, int nEdges,
                     double *ax, double *ay, int nThreads, double *work)
{
  std::fill(ax, ax + n, 0.0);
  std::fill(ay, ay + n, 0.0);
  //
  // springs, only along graph edges
  //
  for (int e = 0; e < nEdges; e++) {
    int i = ei[e], j = ej[e];
    double fx = ew[e] * (px[j] - px[i]);
    double fy = ew[e] * (py[j] - py[i]);
    ax[i] += fx; ay[i] += fy;
    ax[j] -= fx; ay[j] -= fy;
  }
  //
  // repulsion and far pull, all pairs. Rows are interleaved across
  // threads so each gets a similar share of the triangle.
  //
  if (nThreads <= 1) {
    repulsionRows(n, px, py, 0, 1, ax, ay);
  } else {
    std::vector<std::thread> pool;
    for (int t = 0; t < nThreads; t++) {
      pool.emplace_back([=] {
        double *tx = work + 2 * (size_t)n * t;
        double *ty = tx + n;
        std::fill(tx, tx + 2 * (size_t)n, 0.0);
        repulsionRows(n, px, py, t, nThreads, tx, ty);
      });
    }
    for (auto &th : pool) th.join();
    for (int t = 0; t < nThreads; t++) {
      const double *tx = work + 2 * (size_t)n * t;
      const double *ty = tx + n;
      for (int i = 0; i < n; i++) { ax[i] += tx[i]; ay[i] += ty[i]; }
    }
  }

  double total = 0.0;
  for (int i = 0; i < n; i++) total += std::fabs(ax[i]) + std::fabs(ay[i]);
  return total / n;
}

//-----------------------------------------------------------------
// springLayout
//
//   pts   : n x 2 starting positions (not modified)
//   ei,ej : 0-based edge endpoints, each undirected edge listed once
//   ew    : edge spring strengths
//   dt    : one delta-time per iteration (length = iteration count);
//           a run of equal values is one stage of the cooling schedule
//   threads : threads for the repulsion; 0 = all cores
//   target : optional n x 2 target position for each point
//   pull   : optional strength of each point's pull toward its target (0 = none)
//   pullScale : optional multiplier on pull for each iteration (same length as dt),
//           e.g. fading to 0 so the final layout is set by the graph alone
//   stopTol : early stop. Every STAGE_CHECK iterations within a stage, if
//           mean force changed by less than stopTol (relative) and no point
//           hit the speed limit, skip the rest of the stage. 0 = run every
//           iteration.
//
//   returns list(pts = new positions, force = mean force of last iteration,
//                iterations = iterations actually run)
//-----------------------------------------------------------------
// [[Rcpp::export]]
List springLayout(NumericMatrix pts, IntegerVector ei, IntegerVector ej,
                  NumericVector ew, NumericVector dt, double stopTol = 0.01,
                  int threads = 0, bool verbose = true,
                  Nullable<NumericMatrix> target = R_NilValue,
                  Nullable<NumericVector> pull = R_NilValue,
                  Nullable<NumericVector> pullScale = R_NilValue)
{
  int n = pts.nrow();
  int nEdges = ei.size();
  if (pts.ncol() != 2) stop("pts must have 2 columns");
  if (ej.size() != nEdges || ew.size() != nEdges) stop("ei, ej, ew must be the same length");
  for (int e = 0; e < nEdges; e++) {
    if (ei[e] < 0 || ei[e] >= n || ej[e] < 0 || ej[e] >= n) stop("edge index out of range");
  }

  bool hasPull = target.isNotNull() && pull.isNotNull();
  NumericMatrix tgt(hasPull ? n : 0, 2);
  NumericVector pk(hasPull ? n : 0);
  NumericVector ps(dt.size(), 1.0);
  if (hasPull) {
    tgt = NumericMatrix(target);
    pk  = NumericVector(pull);
    if (tgt.nrow() != n || tgt.ncol() != 2 || pk.size() != n) stop("target must be n x 2 and pull length n");
    if (pullScale.isNotNull()) {
      ps = NumericVector(pullScale);
      if (ps.size() != dt.size()) stop("pullScale must be the same length as dt");
    }
  }

  NumericMatrix out = clone(pts);
  double *px = &out[0];
  double *py = &out[n];
  std::vector<double> vx(n, 0.0), vy(n, 0.0), ax(n), ay(n);
  int nThreads = threads > 0 ? threads : (int)std::max(1u, std::thread::hardware_concurrency());
  nThreads = std::min(nThreads, std::max(1, n / 500));   // small layouts: threads not worth it
  std::vector<double> work(nThreads > 1 ? 2 * (size_t)n * nThreads : 0);
  if (verbose) Rprintf("spring layout: %d points, %d edges, %d thread%s\n", n, nEdges, nThreads, nThreads > 1 ? "s" : "");
  double tf = 0.0;
  double refForce = 0.0;
  int nIter = dt.size(), stageStart = 0, ran = 0;

  for (int it = 0; it < nIter; it++) {
    if (it % 10 == 0) checkUserInterrupt();
    if (it > 0 && dt[it] != dt[it - 1]) stageStart = it;
    tf = forces(n, px, py, ei.begin(), ej.begin(), ew.begin(), nEdges, ax.data(), ay.data(), nThreads, work.data());
    if (hasPull && ps[it] > 0.0) {
      for (int i = 0; i < n; i++) {
        double k = pk[i] * ps[it];
        ax[i] += k * (tgt(i, 0) - px[i]);
        ay[i] += k * (tgt(i, 1) - py[i]);
      }
    }
    ran++;
    bool clamped = false;
    for (int i = 0; i < n; i++) {
      double nvx = vx[i] + ax[i] / dt[it];
      double nvy = vy[i] + ay[i] / dt[it];
      if (std::fabs(nvx) > MAX_V || std::fabs(nvy) > MAX_V) clamped = true;
      vx[i] = std::max(-MAX_V, std::min(MAX_V, nvx));
      vy[i] = std::max(-MAX_V, std::min(MAX_V, nvy));
      px[i] += vx[i];
      py[i] += vy[i];
      vx[i] *= DAMPING;
      vy[i] *= DAMPING;
    }
    //
    // early stop: force has levelled off in this stage, jump to the next one.
    // Not while any point is at the speed limit: then a flat force means the
    // layout is thrashing, not settled.
    //
    int k = it - stageStart;
    if (k % STAGE_CHECK == 0) {
      if (k > 0 && !clamped && std::fabs(refForce - tf) < stopTol * refForce) {
        int next = it + 1;
        while (next < nIter && dt[next] == dt[it]) next++;
        if (verbose) Rprintf("iter %5d  dt = %8.2f  mean force = %.6f  (stage levelled off)\n", it + 1, dt[it], tf);
        it = next - 1;
        continue;
      }
      refForce = tf;
    }
    if (verbose && ((it + 1) % 100 == 0 || it + 1 == nIter)) {
      Rprintf("iter %5d  dt = %8.2f  mean force = %.6f\n", it + 1, dt[it], tf);
    }
  }
  return List::create(Named("pts") = out, Named("force") = tf, Named("iterations") = ran);
}

