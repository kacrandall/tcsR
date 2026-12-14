#include <Rcpp.h>
#include <unordered_map>
#include <vector>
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

// ---------------------------------------------------------------------------
// Bit-packed sequences, for large data such as whole genomes.
//
// A sequence of L sites is stored as 6 bit planes of W = ceil(L / 32) 32-bit
// words: planes 0-4 hold bit b of each site's mask (A, C, G, T, gap) and
// plane 5 marks non-missing sites. Two sites differ when both are
// non-missing and share no state bit, so 32 sites are compared at once:
//   differ = nzA & nzB & ~((A0 & B0) | ... | (A4 & B4)).
// A packed set is an integer matrix with one row per sequence and 6 * W
// columns (column-major, so scanning many rows for one word is contiguous).

static inline int popc(unsigned int x) { return __builtin_popcount(x); }

// [[Rcpp::export(name = ".pack_seqs")]]
IntegerMatrix pack_seqs(const IntegerMatrix& x) {
  const int n = x.nrow(), L = x.ncol(), W = (L + 31) / 32;
  IntegerMatrix p(n, 6 * W);
  unsigned int* pp = reinterpret_cast<unsigned int*>(p.begin());
  for (int s = 0; s < L; ++s) {
    const int w = s / 32;
    const unsigned int bit = 1u << (s % 32);
    for (int i = 0; i < n; ++i) {
      const int a = x(i, s);
      if (a == 0) continue;
      for (int b = 0; b < 5; ++b)
        if (a & (1 << b)) pp[i + (size_t)n * (b * W + w)] |= bit;
      pp[i + (size_t)n * (5 * W + w)] |= bit;
    }
  }
  return p;
}

// Differences between packed sequence `s` (a vector of 6 * W words) and
// rows `rows` (1-based) of packed matrix `p`, or rows 1..nrows when `rows`
// is empty.
// [[Rcpp::export(name = ".diff_packed")]]
IntegerVector diff_packed(const IntegerMatrix& p, const IntegerVector& s,
                          const IntegerVector& rows, int nrows) {
  const int n = p.nrow(), W = p.ncol() / 6;
  const unsigned int* pp = reinterpret_cast<const unsigned int*>(p.begin());
  const unsigned int* sp = reinterpret_cast<const unsigned int*>(s.begin());
  const bool all = rows.size() == 0;
  const int m = all ? nrows : rows.size();
  IntegerVector d(m);
  std::vector<int> idx(m);
  for (int i = 0; i < m; ++i) idx[i] = all ? i : rows[i] - 1;
  for (int w = 0; w < W; ++w) {
    const unsigned int s0 = sp[w], s1 = sp[W + w], s2 = sp[2 * W + w],
      s3 = sp[3 * W + w], s4 = sp[4 * W + w], sn = sp[5 * W + w];
    if (sn == 0u) continue;
    const unsigned int* c0 = pp + (size_t)n * w;
    const unsigned int* c1 = pp + (size_t)n * (W + w);
    const unsigned int* c2 = pp + (size_t)n * (2 * W + w);
    const unsigned int* c3 = pp + (size_t)n * (3 * W + w);
    const unsigned int* c4 = pp + (size_t)n * (4 * W + w);
    const unsigned int* cn = pp + (size_t)n * (5 * W + w);
    for (int i = 0; i < m; ++i) {
      const int r = idx[i];
      const unsigned int both = cn[r] & sn;
      if (!both) continue;
      const unsigned int share = (c0[r] & s0) | (c1[r] & s1) | (c2[r] & s2) |
        (c3[r] & s3) | (c4[r] & s4);
      d[i] += popc(both & ~share);
    }
  }
  return d;
}

// All pairwise differences among the rows of a packed matrix.
// [[Rcpp::export(name = ".pairwise_packed")]]
IntegerMatrix pairwise_packed(const IntegerMatrix& p) {
  const int n = p.nrow(), W = p.ncol() / 6;
  const unsigned int* pp = reinterpret_cast<const unsigned int*>(p.begin());
  // Row-major copy so that each pair reads two contiguous blocks.
  std::vector<unsigned int> r((size_t)n * 6 * W);
  for (int c = 0; c < 6 * W; ++c)
    for (int i = 0; i < n; ++i) r[(size_t)i * 6 * W + c] = pp[i + (size_t)n * c];
  IntegerMatrix d(n, n);
  for (int i = 0; i < n; ++i) {
    const unsigned int* a = &r[(size_t)i * 6 * W];
    for (int j = i + 1; j < n; ++j) {
      const unsigned int* b = &r[(size_t)j * 6 * W];
      int k = 0;
      for (int w = 0; w < W; ++w) {
        const unsigned int both = a[5 * W + w] & b[5 * W + w];
        if (!both) continue;
        const unsigned int share = (a[w] & b[w]) | (a[W + w] & b[W + w]) |
          (a[2 * W + w] & b[2 * W + w]) | (a[3 * W + w] & b[3 * W + w]) |
          (a[4 * W + w] & b[4 * W + w]);
        k += popc(both & ~share);
      }
      d(i, j) = k;
      d(j, i) = k;
    }
  }
  return d;
}

// Columns with more than one distinct non-missing state (1-based), and the
// number of missing sites in each row, in one pass without copies.
// [[Rcpp::export(name = ".site_row_summary")]]
List site_row_summary(const IntegerMatrix& x) {
  const int n = x.nrow(), L = x.ncol();
  IntegerVector nmiss(n);
  std::vector<int> var;
  for (int s = 0; s < L; ++s) {
    int first = 0;
    bool v = false;
    for (int i = 0; i < n; ++i) {
      const int a = x(i, s);
      if (a == 0) { ++nmiss[i]; continue; }
      if (first == 0) first = a;
      else if (a != first) v = true;
    }
    if (v) var.push_back(s + 1);
  }
  return List::create(Named("sites") = wrap(var), Named("nmiss") = nmiss);
}

// For each row, the index (1-based) of the first identical row.
// [[Rcpp::export(name = ".first_identical_row")]]
IntegerVector first_identical_row(const IntegerMatrix& x) {
  const int n = x.nrow(), L = x.ncol();
  std::vector<unsigned long long> h(n, 1469598103934665603ULL);
  for (int s = 0; s < L; ++s)
    for (int i = 0; i < n; ++i) {
      h[i] ^= (unsigned long long)(x(i, s) + 1);
      h[i] *= 1099511628211ULL;
    }
  std::unordered_map<unsigned long long, std::vector<int> > seen;
  IntegerVector first(n);
  for (int i = 0; i < n; ++i) {
    std::vector<int>& cand = seen[h[i]];
    int hit = -1;
    for (size_t c = 0; c < cand.size() && hit < 0; ++c) {
      const int j = cand[c];
      bool same = true;
      for (int s = 0; s < L && same; ++s) same = x(i, s) == x(j, s);
      if (same) hit = j;
    }
    if (hit < 0) { cand.push_back(i); hit = i; }
    first[i] = hit + 1;
  }
  return first;
}
