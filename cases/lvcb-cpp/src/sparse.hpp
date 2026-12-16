#pragma once
#include "model.hpp"
#include <set>
#ifdef __AVX512F__
#include <immintrin.h>
#endif
namespace arc {
// Upper triangular block Cholesky. One block represents a complete column
// through depth. Factorization visits the filled graph once per pivot.
template <int B> struct ColumnFactor {
    // Pad seven layers to a full vector. The last lane is always zero.
    static constexpr int stride = B == 7 ? 8 : B;
    struct alignas(stride * sizeof(double)) Block : std::array<double, B * stride> {};
    vector<int> order, rank, offset, neighbor;
    vector<Block> A;
    vector<int> slot;
    int columns;
    void pattern(int n, const vector<std::pair<int, int>> &links) {
        columns = n / B;
        vector<std::set<int>> graph(columns);
        for (auto [a, b] : links) {
            int i = a % columns, j = b % columns;
            if (i != j) {
                graph[i].insert(j);
                graph[j].insert(i);
            }
        }
        std::set<std::pair<int, int>> queue;
        for (int i = 0; i < columns; i++)
            queue.emplace(graph[i].size(), i);
        rank.resize(columns);
        // Exact minimum degree on the much smaller projected graph.
        for (int k = 0; k < columns; k++) {
            int i = queue.begin()->second;
            queue.erase(queue.begin());
            rank[i] = k;
            order.push_back(i);
            for (int a : graph[i]) {
                queue.erase({int(graph[a].size()), a});
                graph[a].erase(i);
                for (int b : graph[i])
                    if (a != b)
                        graph[a].insert(b);
                queue.emplace(graph[a].size(), a);
            }
        }
        for (int i : order) {
            offset.push_back(neighbor.size());
            neighbor.push_back(rank[i]);
            for (int j : graph[i])
                neighbor.push_back(rank[j]);
            std::sort(neighbor.begin() + offset.back(), neighbor.end());
        }
        offset.push_back(neighbor.size());
        A.resize(neighbor.size());
        slot.resize(columns);
    }
    struct Address {
        int block, lane;
    };
    vector<Address> locations;
    Address locate(int i, int j) const {
        int a = rank[i % columns], b = rank[j % columns], r = i / columns, s = j / columns;
        if (a > b || (a == b && r > s)) {
            std::swap(a, b);
            std::swap(r, s);
        }
        auto p =
            std::lower_bound(neighbor.begin() + offset[a], neighbor.begin() + offset[a + 1], b);
        check(p != neighbor.begin() + offset[a + 1] && *p == b, "missing symbolic entry");
        return {int(p - neighbor.begin()), stride * r + s};
    }
    static void update(Block &dst, const Block &a, const Block &b) {
        // dst -= transpose(a) * b. Hold the whole result in registers.
#ifdef __AVX512F__
        if constexpr (B == 7) {
            __m512d v[7];
            for (int i = 0; i < 7; i++)
                v[i] = _mm512_load_pd(&dst[8 * i]);
            for (int k = 0; k < 7; k++) {
                auto row = _mm512_load_pd(&b[8 * k]);
                for (int i = 0; i < 7; i++)
                    v[i] = _mm512_fnmadd_pd(_mm512_set1_pd(a[8 * k + i]), row, v[i]);
            }
            for (int i = 0; i < 7; i++)
                _mm512_store_pd(&dst[i * 8], v[i]);
            return;
        }
#endif
        Block tmp = dst;
        for (int k = 0; k < B; k++)
            for (int i = 0; i < B; i++) {
                const double x = a[k * stride + i];
                for (int j = 0; j < stride; j++)
                    tmp[i * stride + j] -= x * b[k * stride + j];
            }
        dst = tmp;
    }
    void factor() {
        for (int i = 0; i < columns; ++i) {
            int p = offset[i], end = offset[i + 1];
            auto &d = A[p];
            for (int k = 0; k < B; k++) {
                double &v = d[k * stride + k];
                check(v > 0, "indefinite factor");
                v = 1 / std::sqrt(v);
                for (int j = k + 1; j < B; j++)
                    d[k * stride + j] *= v;
                for (int j = k + 1; j < B; j++)
                    for (int h = j; h < B; h++)
                        d[j * stride + h] -= d[k * stride + j] * d[k * stride + h];
            }
            for (int q = p + 1; q < end; q++) {
                auto &v = A[q];
                slot[neighbor[q]] = q;
                for (int k = 0; k < B; k++) {
                    for (int j = 0; j < stride; j++)
                        v[k * stride + j] *= d[k * stride + k];
                    for (int j = k + 1; j < B; j++)
                        for (int h = 0; h < stride; h++)
                            v[j * stride + h] -= d[k * stride + j] * v[k * stride + h];
                }
            }
            for (int q = p + 1; q < end; q++) {
                int row = neighbor[q], r = offset[row];
                for (int k = q; k < end; k++) {
                    while (neighbor[r] < neighbor[k])
                        ++r;
                    update(A[r], A[q], A[k]);
                }
            }
        }
    }
    void apply(const Array &b, Array &x) const {
        Array y(columns * stride);
        for (int i = 0; i < columns; i++)
            for (int j = 0; j < B; j++)
                y[stride * i + j] = b[order[i] + j * columns];
        for (int i = 0; i < columns; i++) {
            double *z = y.data() + i * stride;
            const auto &d = A[offset[i]];
            for (int k = 0; k < B; k++) {
                z[k] *= d[k * stride + k];
                for (int j = k + 1; j < B; j++)
                    z[j] -= d[k * stride + j] * z[k];
            }
            for (int q = offset[i] + 1; q < offset[i + 1]; q++) {
                double *w = y.data() + neighbor[q] * stride;
#ifdef __AVX512F__
                if constexpr (B == 7) {
                    auto row = _mm512_loadu_pd(w);
                    for (int k = 0; k < 7; k++)
                        row = _mm512_fnmadd_pd(_mm512_set1_pd(z[k]), _mm512_load_pd(&A[q][8 * k]),
                                               row);
                    _mm512_storeu_pd(w, row);
                    continue;
                }
#endif
                for (int k = 0; k < B; k++)
                    for (int j = 0; j < stride; j++)
                        w[j] -= A[q][k * stride + j] * z[k];
            }
        }
        for (int i = columns - 1; i >= 0; --i) {
            double *z = y.data() + i * stride;
            const auto &d = A[offset[i]];
#ifdef __AVX512F__
            if constexpr (B == 7) {
                __m512d sums[7];
                for (auto &s : sums)
                    s = _mm512_setzero_pd();
                for (int q = offset[i] + 1; q < offset[i + 1]; q++) {
                    auto w = _mm512_loadu_pd(y.data() + neighbor[q] * stride);
                    for (int k = 0; k < 7; k++)
                        sums[k] = _mm512_fmadd_pd(_mm512_load_pd(&A[q][8 * k]), w, sums[k]);
                }
                for (int k = 0; k < 7; k++)
                    z[k] -= _mm512_reduce_add_pd(sums[k]);
            } else
#endif
                for (int q = offset[i] + 1; q < offset[i + 1]; q++) {
                    const double *w = y.data() + neighbor[q] * stride;
                    for (int k = 0; k < B; k++)
                        for (int j = 0; j < B; j++)
                            z[k] -= A[q][k * stride + j] * w[j];
                }
            for (int k = B - 1; k >= 0; --k) {
                for (int j = k + 1; j < B; j++)
                    z[k] -= d[k * stride + j] * z[j];
                z[k] *= d[k * stride + k];
                x[order[i] + k * columns] = z[k];
            }
        }
    }
};
struct Sparse {
    struct Link {
        int a, b;
        double value = 0;
    };
    int n, factors = 0;
    double factorTime = 0;
    Array diag;
    vector<Link> edges;
    std::map<std::pair<int, int>, int> ids;
    ColumnFactor<1> simple;
    ColumnFactor<7> block;
    bool blocked = false;
    explicit Sparse(int n) : n(n), diag(n) {}
    int link(int a, int b) {
        if (a > b)
            std::swap(a, b);
        auto [it, added] = ids.emplace(std::make_pair(a, b), edges.size());
        if (added)
            edges.push_back({a, b});
        return it->second;
    }
    void symbolic(int width = 1) {
        vector<std::pair<int, int>> links;
        for (auto &e : edges)
            links.emplace_back(e.a, e.b);
        blocked = width == 7;
        if (blocked)
            block.pattern(n, links);
        else
            simple.pattern(n, links);
        ids.clear();
    }
    void zero() {
        std::fill(diag.begin(), diag.end(), 0);
        for (auto &e : edges)
            e.value = 0;
    }
    void resistor(int id, double g) {
        auto &e = edges[id];
        e.value -= g;
        diag[e.a] += g;
        diag[e.b] += g;
    }
    template <int B> void factorWith(ColumnFactor<B> &C) {
        for (auto &v : C.A)
            v.fill(0);
        // Map the coalesced links to block lanes just once per topology.
        if (C.locations.empty()) {
            for (int i = 0; i < n; i++)
                C.locations.push_back(C.locate(i, i));
            for (auto &e : edges)
                C.locations.push_back(C.locate(e.a, e.b));
        }
        auto it = C.locations.begin();
        auto put = [&](double value) {
            auto pos = *it++;
            C.A[pos.block][pos.lane] = value;
        };
        for (double x : diag)
            put(x);
        for (const auto &e : edges)
            put(e.value);
        C.factor();
    }
    void factor() {
        double start = seconds();
        if (blocked)
            factorWith(block);
        else
            factorWith(simple);
        ++factors;
        factorTime += seconds() - start;
    }
    void apply(const Array &r, Array &z) const {
        if (blocked)
            block.apply(r, z);
        else
            simple.apply(r, z);
    }
    void multiply(const Array &x, Array &y) const {
        for (int i = 0; i < n; i++)
            y[i] = diag[i] * x[i];
        for (auto &e : edges) {
            y[e.a] += e.value * x[e.b];
            y[e.b] += e.value * x[e.a];
        }
    }
    static double inner(const Array &a, const Array &b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    }
    Array solve(const Array &b, bool exact = false, double tol = 1.e-7) {
        Array x(n);
        if (!factors || exact) {
            if (!factors)
                factor();
            apply(b, x);
            return x;
        }
        double norm = inner(b, b);
        if (norm == 0)
            return x;
        Array r = b, z(n), p(n), q(n);
        double old = 0;
        for (int k = 0; k < 8; k++) {
            apply(r, z);
            double rz = inner(r, z);
            if (!(rz > 0))
                break;
            double beta = k ? rz / old : 0;
            for (int i = 0; i < n; i++)
                p[i] = z[i] + beta * p[i];
            multiply(p, q);
            double a = rz / inner(p, q);
            for (int i = 0; i < n; i++) {
                x[i] += a * p[i];
                r[i] -= a * q[i];
            }
            if (inner(r, r) <= tol * tol * norm)
                return x;
            old = rz;
        }
        factor();
        apply(b, x);
        return x;
    }
};
} // namespace arc
