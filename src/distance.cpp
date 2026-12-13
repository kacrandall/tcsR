#include <Rcpp.h>
using namespace Rcpp;

// Sequences are encoded as integer bit masks per site:
// A = 1, C = 2, G = 4, T = 8 (IUPAC ambiguity codes are unions of these),
// gap as a fifth state = 16, missing = 0.
// Two sites differ when neither is missing and their masks share no bit.

// [[Rcpp::export(name = ".pairwise_diff")]]
IntegerMatrix pairwise_diff(const IntegerMatrix& x) {
  const int n = x.nrow(), L = x.ncol();
  IntegerMatrix d(n, n);
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      int k = 0;
      for (int s = 0; s < L; ++s) {
        const int a = x(i, s), b = x(j, s);
        if (a != 0 && b != 0 && (a & b) == 0) ++k;
      }
      d(i, j) = k;
      d(j, i) = k;
    }
  }
  return d;
}

// Differences between one sequence and every row of a matrix.
// [[Rcpp::export(name = ".diff_to_all")]]
IntegerVector diff_to_all(const IntegerMatrix& x, const IntegerVector& s,
                          int nrows) {
  const int L = x.ncol();
  IntegerVector d(nrows);
  for (int i = 0; i < nrows; ++i) {
    int k = 0;
    for (int j = 0; j < L; ++j) {
      const int a = x(i, j), b = s[j];
      if (a != 0 && b != 0 && (a & b) == 0) ++k;
    }
    d[i] = k;
  }
  return d;
}

// Breadth-first graph distances from `src` (1-based) over an adjacency list
// of 1-based neighbour vectors. Unreachable nodes get -1.
// [[Rcpp::export(name = ".bfs_dist")]]
IntegerVector bfs_dist(const List& adj, int src, int n) {
  IntegerVector dist(n, -1);
  std::vector<int> queue;
  queue.reserve(n);
  dist[src - 1] = 0;
  queue.push_back(src - 1);
  for (size_t head = 0; head < queue.size(); ++head) {
    const int u = queue[head];
    const IntegerVector nb = adj[u];
    for (int k = 0; k < nb.size(); ++k) {
      const int v = nb[k] - 1;
      if (dist[v] < 0) {
        dist[v] = dist[u] + 1;
        queue.push_back(v);
      }
    }
  }
  return dist;
}
