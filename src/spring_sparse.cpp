//
//  spring_sparse.cpp
//
//  Force-directed layout for Seurat SNN graphs.
//
//  Forces between points i and j (d = distance):
//    spring   : w_ij * (pj - pi)              only along SNN edges (sparse)
//    repulsion: FORCE_E / d^2, pushing apart   all pairs, d clamped to >= MIN_D
//    far pull : FAR_K * (d - FAR_D), pulling   all pairs with d > FAR_D
//
//  Each iteration: v += a / dt, clamp |v| per axis, p += v, v *= DAMPING.
//  Larger dt = smaller steps, so an increasing dt sequence cools the layout.
//
//  Mark Enstrom
//

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

static const double FORCE_E = 125.0;
static const double MIN_D   = 0.5;
static const double FAR_D   = 1000.0;
static const double FAR_K   = 0.1;
static const double MAX_V   = 1000.0;
static const double DAMPING = 0.7;
static const int    STAGE_CHECK = 20;

//-----------------------------------------------------------------
// accumulate forces into ax, ay; return mean |ax| + |ay|
//-----------------------------------------------------------------
static double forces(int n, const double *px, const double *py,
                     const int *ei, const int *ej, const double *ew, int nEdges,
                     double *ax, double *ay)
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
  // repulsion and far pull, all pairs
  //
  for (int i = 0; i < n; i++) {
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
//   stopTol : early stop. Every STAGE_CHECK iterations within a stage, if
//           mean force changed by less than stopTol (relative), skip the
//           rest of the stage. 0 = run every iteration.
//
//   returns list(pts = new positions, force = mean force of last iteration,
//                iterations = iterations actually run)
//-----------------------------------------------------------------
// [[Rcpp::export]]
List springLayout(NumericMatrix pts, IntegerVector ei, IntegerVector ej,
                  NumericVector ew, NumericVector dt, double stopTol = 0.01,
                  bool verbose = true)
{
  int n = pts.nrow();
  int nEdges = ei.size();
  if (pts.ncol() != 2) stop("pts must have 2 columns");
  if (ej.size() != nEdges || ew.size() != nEdges) stop("ei, ej, ew must be the same length");
  for (int e = 0; e < nEdges; e++) {
    if (ei[e] < 0 || ei[e] >= n || ej[e] < 0 || ej[e] >= n) stop("edge index out of range");
  }

  NumericMatrix out = clone(pts);
  double *px = &out[0];
  double *py = &out[n];
  std::vector<double> vx(n, 0.0), vy(n, 0.0), ax(n), ay(n);
  double tf = 0.0;
  double refForce = 0.0;
  int nIter = dt.size(), stageStart = 0, ran = 0;

  for (int it = 0; it < nIter; it++) {
    if (it % 10 == 0) checkUserInterrupt();
    if (it > 0 && dt[it] != dt[it - 1]) stageStart = it;
    tf = forces(n, px, py, ei.begin(), ej.begin(), ew.begin(), nEdges, ax.data(), ay.data());
    ran++;
    for (int i = 0; i < n; i++) {
      vx[i] = std::max(-MAX_V, std::min(MAX_V, vx[i] + ax[i] / dt[it]));
      vy[i] = std::max(-MAX_V, std::min(MAX_V, vy[i] + ay[i] / dt[it]));
      px[i] += vx[i];
      py[i] += vy[i];
      vx[i] *= DAMPING;
      vy[i] *= DAMPING;
    }
    //
    // early stop: force has levelled off in this stage, jump to the next one
    //
    int k = it - stageStart;
    if (k % STAGE_CHECK == 0) {
      if (k > 0 && std::fabs(refForce - tf) < stopTol * refForce) {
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

