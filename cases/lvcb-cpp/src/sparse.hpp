#pragma once
#include "model.hpp"
#include <set>
namespace arc {
// Upper triangular block Cholesky. One block represents a complete column
// through depth. Factorization visits the filled graph once per pivot.
template <int B> struct ColumnFactor {
    using Block = std::array<double, B * B>;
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
    double &entry(int i, int j) {
        int a = rank[i % columns], b = rank[j % columns], r = i / columns, s = j / columns;
        if (a > b || (a == b && r > s)) {
            std::swap(a, b);
            std::swap(r, s);
        }
        auto p =
            std::lower_bound(neighbor.begin() + offset[a], neighbor.begin() + offset[a + 1], b);
        return A[p - neighbor.begin()][B * r + s];
    }
    static void update(Block &dst, const Block &a, const Block &b) {
        // dst -= transpose(a) * b
        for (int k = 0; k < B; k++)
            for (int i = 0; i < B; i++) {
                const double x = a[k * B + i];
                for (int j = 0; j < B; j++)
                    dst[i * B + j] -= x * b[k * B + j];
            }
    }
    void factor() {
        for (int i = 0; i < columns; ++i) {
            int p = offset[i], end = offset[i + 1];
            auto &d = A[p];
            for (int k = 0; k < B; k++) {
                double &v = d[k * B + k];
                check(v > 0, "indefinite factor");
                v = 1 / std::sqrt(v);
                for (int j = k + 1; j < B; j++)
                    d[k * B + j] *= v;
                for (int j = k + 1; j < B; j++)
                    for (int h = j; h < B; h++)
                        d[j * B + h] -= d[k * B + j] * d[k * B + h];
            }
            for (int q = p + 1; q < end; q++) {
                auto &v = A[q];
                slot[neighbor[q]] = q;
                for (int k = 0; k < B; k++) {
                    for (int j = 0; j < B; j++)
                        v[k * B + j] *= d[k * B + k];
                    for (int j = k + 1; j < B; j++)
                        for (int h = 0; h < B; h++)
                            v[j * B + h] -= d[k * B + j] * v[k * B + h];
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
        Array y(b.size());
        for (int i = 0; i < columns; i++)
            for (int j = 0; j < B; j++)
                y[B * i + j] = b[order[i] + j * columns];
        for (int i = 0; i < columns; i++) {
            double *z = y.data() + i * B;
            const auto &d = A[offset[i]];
            for (int k = 0; k < B; k++) {
                z[k] *= d[k * B + k];
                for (int j = k + 1; j < B; j++)
                    z[j] -= d[k * B + j] * z[k];
            }
            for (int q = offset[i] + 1; q < offset[i + 1]; q++) {
                double *w = y.data() + neighbor[q] * B;
                for (int k = 0; k < B; k++)
                    for (int j = 0; j < B; j++)
                        w[j] -= A[q][k * B + j] * z[k];
            }
        }
        for (int i = columns - 1; i >= 0; --i) {
            double *z = y.data() + i * B;
            const auto &d = A[offset[i]];
            for (int q = offset[i] + 1; q < offset[i + 1]; q++) {
                const double *w = y.data() + neighbor[q] * B;
                for (int k = 0; k < B; k++)
                    for (int j = 0; j < B; j++)
                        z[k] -= A[q][k * B + j] * w[j];
            }
            for (int k = B - 1; k >= 0; --k) {
                for (int j = k + 1; j < B; j++)
                    z[k] -= d[k * B + j] * z[j];
                z[k] *= d[k * B + k];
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
        for (int i = 0; i < n; i++)
            C.entry(i, i) = diag[i];
        for (auto &e : edges)
            C.entry(e.a, e.b) = e.value;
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
    Array solve(const Array &b, bool exact = false) {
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
            if (inner(r, r) <= 1.e-20 * norm)
                return x;
            old = rz;
        }
        factor();
        apply(b, x);
        return x;
    }
};
} // namespace arc
