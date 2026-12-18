#include <Rcpp.h>

#include <functional>
#include <queue>
#include <utility>
#include <vector>

using namespace Rcpp;

//' Lengths of the shortest paths from some nodes of a graph
//'
//' Dijkstra's algorithm from each source, with a binary heap, on the
//' adjacency lists of the graph: \eqn{O(S E \log V)}{O(S E log V)} for
//' \eqn{S} sources, \eqn{E} edges and \eqn{V} nodes, against
//' \eqn{O(V^3)}{O(V^3)} for all the pairs by Floyd and Warshall's
//' algorithm. The graphs of the prior structures are sparse (\eqn{E}
//' about \eqn{3V}).
//'
//' @param from,to the nodes at the ends of the edges, numbered from 1; an
//'   edge joins its ends both ways, and two nodes may be joined by several
//'   edges.
//' @param lengths the lengths of the edges, non-negative; an edge of length
//'   `NaN` (or `NA`) is left out.
//' @param n the number of nodes.
//' @param sources the nodes from which the paths start, numbered from 1.
//' @returns The matrix of the lengths of the shortest paths, one row per
//'   source and one column per node, `NA` when there is no path.
//' @noRd
// [[Rcpp::export]]
NumericMatrix cpp_graph_paths(IntegerVector from, IntegerVector to,
                              NumericVector lengths, int n,
                              IntegerVector sources) {
  const R_xlen_t m = from.size();
  if (to.size() != m || lengths.size() != m) {
    stop("'from', 'to' and 'lengths' must have the same length");
  }
  if (n < 0) {
    stop("'n' must be non-negative");
  }
  // the adjacency lists in compressed form: the edges leaving node u are
  // those from start[u] to start[u + 1] - 1, both ways
  std::vector<R_xlen_t> start(n + 1, 0);
  for (R_xlen_t e = 0; e < m; e++) {
    if (from[e] == NA_INTEGER || to[e] == NA_INTEGER || from[e] < 1 ||
        from[e] > n || to[e] < 1 || to[e] > n) {
      stop("the ends of the edges must be nodes");
    }
    if (ISNAN(lengths[e])) {
      continue;
    }
    if (lengths[e] < 0) {
      stop("the lengths of the edges must be non-negative");
    }
    start[from[e]]++;
    start[to[e]]++;
  }
  for (int u = 0; u < n; u++) {
    start[u + 1] += start[u];
  }
  std::vector<int> target(start[n]);
  std::vector<double> weight(start[n]);
  std::vector<R_xlen_t> next(start.begin(), start.end() - 1);
  for (R_xlen_t e = 0; e < m; e++) {
    if (ISNAN(lengths[e])) {
      continue;
    }
    const int a = from[e] - 1;
    const int b = to[e] - 1;
    target[next[a]] = b;
    weight[next[a]++] = lengths[e];
    target[next[b]] = a;
    weight[next[b]++] = lengths[e];
  }
  const R_xlen_t count = sources.size();
  for (R_xlen_t k = 0; k < count; k++) {
    if (sources[k] == NA_INTEGER || sources[k] < 1 || sources[k] > n) {
      stop("the sources must be nodes");
    }
  }
  NumericMatrix result(count, n);
  std::vector<double> distance(n);
  typedef std::pair<double, int> item;
  for (R_xlen_t k = 0; k < count; k++) {
    std::fill(distance.begin(), distance.end(), R_PosInf);
    const int source = sources[k] - 1;
    distance[source] = 0;
    std::priority_queue<item, std::vector<item>, std::greater<item> > heap;
    heap.push(item(0.0, source));
    while (!heap.empty()) {
      const item top = heap.top();
      heap.pop();
      const int u = top.second;
      if (top.first > distance[u]) {
        // an outdated entry: u was reached by a shorter path since
        continue;
      }
      for (R_xlen_t e = start[u]; e < start[u + 1]; e++) {
        const double through_u = distance[u] + weight[e];
        const int v = target[e];
        if (through_u < distance[v]) {
          distance[v] = through_u;
          heap.push(item(through_u, v));
        }
      }
    }
    for (int v = 0; v < n; v++) {
      result(k, v) = distance[v] == R_PosInf ? NA_REAL : distance[v];
    }
  }
  return result;
}
