// Exact Poisson optimum C_n^P (double precision) by the recursion of Aldous, Angel and
// Berestycki over integer partitions:
//   C(pi) = positive root z of  (1/2) sum_{block pairs a<b} i_a i_b [z - C(pi merged at a,b)]_+^2 = z,
//   C(one block) = 0.
// Partitions are enumerated in decreasing lexicographic order (merging two blocks gives a
// lexicographically larger partition, so every successor is computed before it is needed) and
// indexed by their lexicographic rank, computed from the multiplicity vector in O(#distinct parts).
// Usage: cp_exact NMIN NMAX STEP     (prints n and C_n^P for n = NMIN, NMIN+STEP, ..., NMAX)
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using u64 = std::uint64_t;

int n;
std::vector<std::vector<u64>> Nle;          // Nle[r][m] = #partitions of r with parts <= m
std::vector<std::vector<std::vector<u64>>> S; // S[u][m][r] = sum_{q<m} Nle[r-q*u][u-1]

// rank of the partition with multiplicities mult[1..n] in increasing lexicographic order of
// nonincreasing part sequences: sum over parts lambda_t of Nle[remaining before t][lambda_t - 1]
u64 rank_of(const int* mult) {
    u64 r = 0; int rem = n;
    for (int u = n; u >= 1; u--) if (mult[u]) { r += S[u][mult[u]][rem]; rem -= u * mult[u]; }
    return r;
}

int main(int argc, char** argv) {
    assert(argc == 4);
    int nmin = std::atoi(argv[1]), nmax = std::atoi(argv[2]), step = std::atoi(argv[3]);
    assert(nmin >= 2 && nmax >= nmin && step >= 1);
    for (n = nmin; n <= nmax; n += step) {
        Nle.assign(n + 1, std::vector<u64>(n + 1, 0));
        for (int m = 0; m <= n; m++) Nle[0][m] = 1;
        for (int r = 1; r <= n; r++) for (int m = 1; m <= n; m++)
            Nle[r][m] = Nle[r][m - 1] + (r >= m ? Nle[r - m][m] : 0);
        S.assign(n + 1, {});
        for (int u = 1; u <= n; u++) {
            S[u].assign(n / u + 1, std::vector<u64>(n + 1, 0));
            for (int m = 1; m <= n / u; m++) for (int r = 0; r <= n; r++)
                S[u][m][r] = S[u][m - 1][r] + (r - (m - 1) * u >= 0 ? Nle[r - (m - 1) * u][u - 1] : 0);
        }
        u64 total = Nle[n][n];
        std::vector<double> C(total, -1.0);
        // enumerate partitions in decreasing lexicographic order: a[0..k-1] nonincreasing
        std::vector<int> a(n + 1, 0), mult(n + 2, 0);
        int k = 1; a[0] = n; mult[n] = 1;
        u64 index = total;  // rank of current partition = index - 1
        std::vector<int> vals; std::vector<double> wts, succ;
        while (true) {
            index--;
            assert(rank_of(mult.data()) == index);
            if (k == 1) C[index] = 0.0;
            else {
                vals.clear(); wts.clear(); succ.clear();
                for (int u = 1; u <= n; u++) if (mult[u]) vals.push_back(u);
                double vmax = 0;
                for (std::size_t x = 0; x < vals.size(); x++) for (std::size_t y = x; y < vals.size(); y++) {
                    int u = vals[x], w = vals[y];
                    double weight = (x == y) ? 0.5 * mult[u] * (mult[u] - 1) * double(u) * u
                                             : double(mult[u]) * mult[w] * double(u) * w;
                    if (weight == 0) continue;
                    mult[u]--; mult[w]--; mult[u + w]++;
                    double v = C[rank_of(mult.data())];
                    mult[u]++; mult[w]++; mult[u + w]--;
                    assert(v >= 0);
                    wts.push_back(weight); succ.push_back(v); if (v > vmax) vmax = v;
                }
                auto g = [&](double z, double& dg) {
                    double s = 0; dg = -1;
                    for (std::size_t q = 0; q < wts.size(); q++) if (z > succ[q]) {
                        double d = z - succ[q]; s += 0.5 * wts[q] * d * d; dg += wts[q] * d; }
                    return s - z;
                };
                double z = vmax > 1 ? vmax : 1, dg;
                while (g(z, dg) <= 0) z *= 2;
                // Newton from the right of the root of a convex function: monotone decreasing
                for (int it = 0; it < 200; it++) {
                    double val = g(z, dg);
                    double zn = z - val / dg;
                    if (!(zn < z)) break;
                    z = zn;
                }
                C[index] = z;
            }
            if (k == n) break;  // all ones is the last partition
            // next partition in decreasing lexicographic order
            int rem = 0;
            while (a[k - 1] == 1) { rem++; mult[1]--; k--; }
            int x = a[k - 1] - 1; mult[a[k - 1]]--; a[k - 1] = x; mult[x]++; rem++;
            while (rem > 0) { int y = rem < x ? rem : x; a[k++] = y; mult[y]++; rem -= y; }
        }
        assert(index == 0);
        std::printf("%d %.12f\n", n, C[0]);  // rank 0 is the all-singletons partition
        std::fflush(stdout);
    }
}
