// Incremental echelon form on a small prime field. Keep one normalized
// pivot per column and process the remainder in a reusable integer buffer.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <vector>

extern "C" int pivots(int m, int n, const int *start, const int *col,
                      const int *value, int p, const int64_t *inverse,
                      int *witness, int verbose) {
  int rank = 0;
  try {
    // At most n products per entry between reductions, including the
    // original residue. Keep strictly inside signed 64-bit arithmetic.
    if (int64_t(p) * p > INT64_MAX / (int64_t(n) + 1))
      return -1;
    std::vector<std::vector<std::pair<int, int>>> piv(n);
    std::vector<int64_t> row(n, 0);
    for (int i = 0; i < m; i++) {
      if (start[i] == start[i + 1])
        continue;
      int last = col[start[i + 1] - 1];
      for (int k = start[i]; k < start[i + 1]; k++) {
        int j = col[k];
        if (j < 0 || j >= n || value[k] <= 0 || value[k] >= p ||
            (k > start[i] && j <= col[k - 1]))
          return -1;
        row[j] = value[k];
      }
      for (int j = col[start[i]]; j <= last; j++) {
        if (row[j] == 0)
          continue;
        int a = row[j] % p;
        row[j] = 0;
        if (!a)
          continue;
        auto &r = piv[j];
        if (r.empty()) {
          r.emplace_back(j, 1);
          for (int k = j + 1; k <= last; k++) {
            if (row[k] == 0)
              continue;
            int v = int((row[k] % p) * inverse[a] % p);
            row[k] = 0;
            if (v)
              r.emplace_back(k, v);
          }
          witness[2 * rank] = i;
          witness[2 * rank + 1] = j;
          rank++;
          if (verbose && rank % 5000 == 0)
            std::fprintf(stderr, "%d pivots @ row %d: %zu terms\n", rank, i,
                         r.size());
          break;
        }
        last = std::max(last, r.back().first);
        for (size_t k = 1; k < r.size(); k++)
          row[r[k].first] += int64_t(p - a) * r[k].second;
      }
    }
  } catch (const std::bad_alloc &) {
    return -rank - 2;
  }
  return rank;
}
