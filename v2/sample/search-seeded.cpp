// Based on Sisyphus-usiy/golomb-r11, db1368fabd005c24ef92cfa630a2bb7933b68584
// (MIT, see LICENSE-upstream). Extended through order 13 with prefix certificates.
// Generate a binary chamber cover and exact LP witnesses. Build as C++17.
#include <array>
#include <bit>
#include <cstdint>

namespace reference_pruning {
inline constexpr int distances = 91;
inline constexpr int gaps = 13;
inline constexpr int minimum_reversals = 8;
inline constexpr std::array<std::array<int, 2>, 51> reference = {{{78,2}, {88,73}, {89,65}, {56,88}, {67,38}, {48,84}, {27,79}, {37,66}, {59,3}, {79,48}, {76,55}, {26,65}, {13,70}, {25,82}, {36,25}, {81,13}, {73,2}, {56,73}, {3,58}, {16,60}, {47,88}, {66,26}, {85,71}, {86,37}, {87,59}, {27,84}, {46,70}, {47,2}, {56,2}, {46,36}, {27,58}, {63,85}, {80,49}, {14,36}, {46,14}, {84,38}, {63,82}, {27,59}, {63,14}, {46,71}, {29,61}, {8,21}, {5,40}, {53,8}, {77,85}, {67,87}, {56,47}, {83,58}, {47,14}, {46,0}, {79,49}}};

inline std::uint64_t kept(int longer, int shorter) {
    static const auto masks = [] {
        std::array<std::array<int, gaps>, distances> intervals{};
        int index = 0;
        for (int lo = 0; lo < gaps; ++lo)
            for (int hi = lo + 1; hi <= gaps; ++hi, ++index)
                for (int g = lo; g < hi; ++g) intervals[index][g] = 1;
        std::array<std::array<std::uint64_t, distances>, distances> result{};
        for (int u = 0; u < distances; ++u) for (int v = 0; v < distances; ++v) {
            for (unsigned k = 0; k < reference.size(); ++k) {
                const auto [a, b] = reference[k];
                // Every gap is positive. Coefficientwise dominance preserves
                // the unit separation of the imposed signed comparison.
                bool implies = true;
                for (int g = 0; g < gaps; ++g)
                    if (intervals[a][g] - intervals[b][g] < intervals[u][g] - intervals[v][g])
                        implies = false;
                if (implies) result[u][v] |= std::uint64_t{1} << k;
            }
        }
        return result;
    }();
    return masks[longer][shorter];
}

inline bool impossible(std::uint64_t retained) {
    constexpr auto last_mask = (std::uint64_t{1} << 26) - 1;
    return std::popcount(retained & last_mask) > 26 - minimum_reversals ||
           std::popcount(retained >> 26) > 25 - 10;
}
}

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

using Int = std::int64_t;
using Mask = __uint128_t;
using Wide = __int128_t;

struct MaskHash {
    std::size_t operator()(Mask x) const noexcept {
        auto low = static_cast<std::uint64_t>(x);
        auto high = static_cast<std::uint64_t>(x >> 64);
        return low ^ (high * UINT64_C(0x9e3779b97f4a7c15));
    }
};

std::string decimal_mask(Mask x) {
    std::string out;
    do {
        out.push_back(static_cast<char>('0' + x % 10));
        x /= 10;
    } while (x);
    std::reverse(out.begin(), out.end());
    return out;
}

struct Options {
    std::string prefix;
    int partition_depth = -1;
    std::vector<std::tuple<int,int,int>> imposed;
    bool probe = false;
    std::uint64_t seed = 0;
};
struct Found {};

constexpr Int state_limit = 1'000'000'000'000;
constexpr std::array<int, 15> targets{0, 0, 1, 3, 6, 11, 17, 25, 34, 44, 55, 72, 85, 106, 127};
const std::array<std::vector<int>, 15> witnesses{{
    {}, {}, {0,1}, {0,1,3}, {0,1,4,6}, {0,1,4,9,11}, {0,1,4,10,12,17},
    {0,1,4,10,18,23,25}, {0,1,4,9,15,22,32,34}, {0,1,5,12,25,27,35,41,44},
    {0,1,6,10,23,26,34,41,53,55}, {0,1,4,13,28,33,47,54,64,70,72},
    {0,2,6,24,29,40,43,55,68,75,76,85}, {0,2,5,25,37,43,59,70,85,89,98,99,106},
    {0,4,6,20,35,52,59,77,78,86,89,99,122,127}
}};

int triangular(int r) { return r * (r + 1) / 2; }

// For n<=14 a row has coefficients of magnitude <=91 and RHS <=4186.
// With D<=13 and |basis entries|<=1e12, dot products and deficiencies fit in
// int64. Ratio comparisons and pivot multiply-adds use signed int128.
Int checked(Wide value) {
    if (value < -state_limit || value > state_limit)
        throw std::overflow_error("basis exceeds checked arithmetic range");
    return static_cast<Int>(value);
}

Int quotient(Wide numerator, Int denominator) {
    if (denominator == 1) return checked(numerator);
    if (numerator >= std::numeric_limits<Int>::min() && numerator <= std::numeric_limits<Int>::max()) {
        Int v = static_cast<Int>(numerator);
        if (v % denominator != 0) throw std::logic_error("inexact pivot");
        return checked(v / denominator);
    }
    if (numerator % denominator != 0) throw std::logic_error("inexact wide pivot");
    return checked(numerator / denominator);
}

template<int D>
class Search {
    static constexpr int N = D + 1;
    static constexpr int M = N * D / 2;
    using Vec = std::array<Int, D>;
    using Coeff = std::array<int, D>;
    struct Row {
        Coeff a{};
        int rhs = 0, ref = 0;
        int interval = -1, subtract_interval = -1;
    };
    struct Interval { int lo, hi; };
    struct Pair { int u, v; };
    struct Basis {
        // B is the matrix of tight rows. inv = den * B^-1, den = |det B|.
        Int den = 1;
        std::array<Vec, D> inv{};
        Vec x{}, dual{};  // Scaled primal point and dual multipliers.
        std::array<int, D> row{};
    };
    struct Cut { Mask mask = 0; bool complement = false; Int violation = 0; };

    std::ostream& out;
    const int target;
    std::array<Interval, M> intervals{};
    std::vector<Row> active;
    std::vector<Pair> comparisons;
    std::unordered_map<Mask, int, MaskHash> packing_ids;
    Options options;
    std::mt19937_64 rng;
    std::vector<std::tuple<int, int, int>> path;
    std::string bits;
    std::vector<std::pair<Mask,bool>> early_cuts;
    bool subtree_started = false;
    int probe_depth = -1;

    bool writing() const { return options.partition_depth < 0 && !options.probe; }

    void emit_cut(Mask mask, bool complement) {
        out << (complement ? "C " : "P ") << decimal_mask(mask) << '\n';
    }

    void start_subtree() {
        if (!writing() || subtree_started) return;
        subtree_started = true;
        if (!options.prefix.empty()) {
            out << "H " << path.size();
            for (auto [u,v,sign] : path) out << ' ' << u << ' ' << v << ' ' << sign;
            out << '\n';
        }
        for (auto [mask,complement] : early_cuts) emit_cut(mask,complement);
        early_cuts.clear();
    }

    void report_partition_leaf() const {
        out << "{\"prefix\":\"" << bits << "\",\"path\":[";
        bool first = true;
        for (auto [u,v,sign] : path) {
            if (!first) out << ',';
            out << '[' << u << ',' << v << ',' << sign << ']';
            first = false;
        }
        out << "]}\n";
    }
    Int nodes = 0, leaves = 0, empty = 0, pivots = 0;
    int max_depth = 0;

    static Int dot(const Coeff& a, const Vec& x) {
        return std::inner_product(a.begin(), a.end(), x.begin(), Int{0});
    }

    Row order_row(int u, int v, int ref) const {
        Row row;
        row.rhs = 1;
        row.ref = ref;
        row.interval = u;
        row.subtract_interval = v;
        for (int j = 0; j < D; ++j) row.a[j] = active[u].a[j] - active[v].a[j];
        return row;
    }

    Basis root() {
        Basis b;
        for (int lo = 0; lo < D; ++lo) {
            for (int hi = lo + 1; hi <= D; ++hi) {
                int id = static_cast<int>(active.size());
                intervals[id] = {lo, hi};
                Row row;
                row.ref = id;
                row.interval = id;
                std::fill(row.a.begin() + lo, row.a.begin() + hi, 1);
                row.rhs = hi - lo == D ? 126 : targets[hi - lo + 1];
                active.push_back(row);
                if (hi == lo + 1) b.row[lo] = id;
            }
            b.inv[lo][lo] = b.x[lo] = b.dual[lo] = 1;
        }
        active.push_back(order_row(M - 1, 0, M));  // last gap >= first gap + 1
        if constexpr (N == 14) {
            active.push_back(Row{{-8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, -106, M + 1});
            active.push_back(Row{{8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 8, M + 2});
            active.push_back(Row{{0, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8}, -1008, M + 3});
            active.push_back(Row{{0, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8}, 908, M + 4});
            active.push_back(Row{{-8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 0}, -1000, M + 5});
            active.push_back(Row{{8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 0}, 848, M + 6});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8}, -168, M + 7});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8}, 16, M + 8});
            active.push_back(Row{{0, 0, -8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, -168, M + 9});
            active.push_back(Row{{0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 8, M + 10});
            active.push_back(Row{{0, 0, 0, 0, -8, 0, 0, 0, 0, 0, 0, 0, 0}, -191, M + 11});
            active.push_back(Row{{0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 0}, 16, M + 12});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, -8, 0, 0, 0, 0, 0, 0}, -184, M + 13});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0}, 8, M + 14});
            active.push_back(Row{{0, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 0}, -992, M + 15});
            active.push_back(Row{{0, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 0}, 796, M + 16});
            active.push_back(Row{{-8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 0, 0}, -976, M + 17});
            active.push_back(Row{{8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 0, 0}, 753, M + 18});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, -8}, -263, M + 19});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 8}, 40, M + 20});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, 0}, -243, M + 21});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0}, 16, M + 22});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, -8, 0, 0, 0, 0}, -250, M + 23});
            active.push_back(Row{{0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0}, 8, M + 24});
        }

        // Overlapping intervals cancel to two disjoint intervals; containment
        // already separates their lengths. Short supports win exact ties.
        for (int u = 0; u < M; ++u)
            for (int v = u + 1; v < M; ++v)
                if (intervals[u].hi <= intervals[v].lo) comparisons.push_back({u, v});
        auto key = [&](Pair p) {
            auto a = intervals[p.u], c = intervals[p.v];
            return std::make_tuple(a.hi - a.lo + c.hi - c.lo, c.hi - a.lo, p.u, p.v);
        };
        std::sort(comparisons.begin(), comparisons.end(),
                  [&](Pair a, Pair c) { return key(a) < key(c); });
        return b;
    }

    void length_leaf(const Basis& b) {
        ++leaves;
        if (!writing()) return;
        start_subtree();
        Int gcd = b.den;
        for (Int y : b.dual) gcd = std::gcd(gcd, y);
        out << "L " << b.den / gcd;
        for (int i = 0; i < D; ++i) {
            if (b.dual[i] < 0) throw std::logic_error("dual feasibility lost");
            if (b.dual[i]) out << ' ' << active[b.row[i]].ref << ' ' << b.dual[i] / gcd;
        }
        out << '\n';
    }

    void empty_leaf(const Basis& b, int entering, const Vec& transform) {
        ++empty;
        ++leaves;
        if (!writing()) return;
        start_subtree();
        out << "L 0 " << active[entering].ref << ' ' << b.den;
        for (int i = 0; i < D; ++i)
            if (transform[i]) out << ' ' << active[b.row[i]].ref << ' ' << -transform[i];
        out << '\n';
    }

    // Enter a violated row in the ordinary simplex for the dual
    // max b^t y, A^t y = 1, y >= 0. The minimum ratio preserves y >= 0.
    bool pivot(Basis& b, int entering, Int deficiency, bool record=true) {
        const auto& a = active[entering].a;
        Vec t{};
        for (int j = 0; j < D; ++j)
            for (int i = 0; i < D; ++i) t[i] += a[j] * b.inv[j][i];
        int k = -1;
        for (int i = 0; i < D; ++i) {
            if (t[i] <= 0) continue;
            if (k < 0 || Wide(b.dual[i]) * t[k] < Wide(b.dual[k]) * t[i] ||
                (Wide(b.dual[i]) * t[k] == Wide(b.dual[k]) * t[i] && b.row[i] < b.row[k])) k = i;
        }
        if (k < 0) {
            if (record) empty_leaf(b, entering, t);
            return false;
        }
        const Int h = checked(t[k]);
        for (int j = 0; j < D; ++j) {
            const Int column = b.inv[j][k];
            b.x[j] = quotient(Wide(h) * b.x[j] + Wide(deficiency) * column, b.den);
            for (int i = 0; i < D; ++i)
                if (i != k) b.inv[j][i] = quotient(Wide(h) * b.inv[j][i] - Wide(column) * t[i], b.den);
        }
        for (int i = 0; i < D; ++i)
            if (i != k) b.dual[i] = quotient(Wide(h) * b.dual[i] - Wide(b.dual[k]) * t[i], b.den);
        b.den = h;
        b.row[k] = entering;
        if (record) ++pivots;
        return true;
    }

    // Return true if the node closed. A dual bound can close it before a
    // primal feasible optimum is needed. Bland's rule handles degeneracy.
    Int evaluate_row(const Row& row, const Vec& gaps, const std::array<Int,N>& marks) const {
        if (row.interval < 0) return dot(row.a,gaps);
        const auto outer=intervals[row.interval];
        Int total=marks[outer.hi]-marks[outer.lo];
        if (row.subtract_interval >= 0) {
            const auto other=intervals[row.subtract_interval];
            total-=marks[other.hi]-marks[other.lo];
        }
        return total;
    }

    bool optimize(Basis& b) {
        for (int iteration = 0; ; ++iteration) {
            std::array<Int,N> marks{};
            std::partial_sum(b.x.begin(),b.x.end(),marks.begin()+1);
            if (marks.back() >= target * b.den) {
                length_leaf(b);
                return true;
            }
            Int best = 0;
            int entering = -1;
            for (int i = 0; i < static_cast<int>(active.size()); ++i) {
                const Row& r = active[i];
                Int deficiency = r.rhs * b.den - evaluate_row(r,b.x,marks);
                if (deficiency > best) {
                    best = deficiency;
                    entering = i;
                    if (iteration >= 24) break;
                }
            }
            if (entering < 0) return false;
            if (!pivot(b, entering, best)) return true;
        }
    }

    std::array<Int, M> differences(const Basis& b) const {
        std::array<Int, N> marks{};
        std::partial_sum(b.x.begin(), b.x.end(), marks.begin() + 1);
        std::array<Int, M> values{};
        for (int i = 0; i < M; ++i)
            values[i] = marks[intervals[i].hi] - marks[intervals[i].lo];
        return values;
    }

    Cut separate(const std::array<Int, M>& values, Int den) const {
        std::array<int, M> order{};
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int i, int j) {
            return std::tie(values[i], i) < std::tie(values[j], j);
        });
        Cut best;
        // The full ruler is the unique longest interval, so omit it from
        // the list of complementary distances measured down from the length.
        for (bool complement : {false, true}) {
            Int sum = 0;
            Mask mask = 0;
            for (int r = 1; r <= M - int(complement); ++r) {
                int id = complement ? order[M - 1 - r] : order[r - 1];
                sum += complement ? values[order.back()] - values[id] : values[id];
                mask |= Mask{1} << id;
                Int violation = triangular(r) * den - sum;
                if (violation > best.violation) best = {mask, complement, violation};
            }
        }
        return best;
    }

    void add_cut(const Cut& cut) {
        Mask key = cut.mask | (Mask(cut.complement) << 127);
        auto result = packing_ids.emplace(key, M + 1 + (N == 14 ? 24 : 0) + static_cast<int>(packing_ids.size()));
        if (result.second && writing()) {
            if (subtree_started) emit_cut(cut.mask,cut.complement);
            else early_cuts.emplace_back(cut.mask,cut.complement);
        }
        Row row;
        row.ref = result.first->second;
        int count = 0;
        for (int i = 0; i < M; ++i) {
            if (!(cut.mask & (Mask{1} << i))) continue;
            ++count;
            for (int j = 0; j < D; ++j)
                row.a[j] += cut.complement ? 1 - active[i].a[j] : active[i].a[j];
        }
        row.rhs = triangular(count);
        active.push_back(row);
    }

    // A dual-feasible basis supplies a lower bound after the first pivot
    // in either branch. Roundoff here can only change which valid split is
    // selected. The leaf tests, row signs and proofs all use exact integers.
    Pair rank_split(const Basis& b, const std::array<Int,M>& values, Pair fallback) const {
        std::array<Vec,N> prefix{};
        for (int j=0; j<D; ++j)
            for (int i=0; i<D; ++i) prefix[j+1][i] = prefix[j][i] + b.inv[j][i];
        const double remaining = static_cast<double>(
            target*b.den - std::accumulate(b.x.begin(),b.x.end(),Int{0}));
        double best_score = 0;
        Pair result = fallback;
        int examined = 0;
        for (Pair p : comparisons) {
            const Int delta = values[p.u] - values[p.v];
            if (std::abs(delta) >= b.den) continue;
            const auto left = intervals[p.u], right = intervals[p.v];
            double up = remaining, down = remaining;
            for (int i=0; i<D; ++i) {
                const Int t = prefix[left.hi][i] - prefix[left.lo][i]
                            - prefix[right.hi][i] + prefix[right.lo][i];
                if (t > 0) up = std::min(up, double(b.den-delta)*double(b.dual[i])/double(t));
                if (t < 0) down = std::min(down, double(b.den+delta)*double(b.dual[i])/double(-t));
                if (up+down == 0.0) break;
            }
            const double score = std::min(up,down) + 0.2*std::max(up,down);
            if (score > best_score) {
                best_score = score;
                result = p;
            }
            if (++examined == 10) break;
        }
        return result;
    }

    double probe_gain(const Basis& initial, Pair pair, bool reverse) {
        const double root = double(std::accumulate(initial.x.begin(),initial.x.end(),Int{0}))/initial.den;
        Basis b=initial;
        active.push_back(reverse ? order_row(pair.v,pair.u,-1) : order_row(pair.u,pair.v,-1));
        double bound=root;
        try {
            for (int step=0; step<3; ++step) {
                std::array<Int,N> marks{};
                std::partial_sum(b.x.begin(),b.x.end(),marks.begin()+1);
                if (marks.back()>=target*b.den) break;
                Int best=0;
                int row=-1;
                for (int i=0;i<static_cast<int>(active.size());++i) {
                    const auto& r=active[i];
                    const Int violation=r.rhs*b.den-evaluate_row(r,b.x,marks);
                    if (violation>best) { best=violation; row=i; }
                }
                if (row<0) break;
                if (!pivot(b,row,best,false)) {
                    bound=target;
                    break;
                }
                bound=double(std::accumulate(b.x.begin(),b.x.end(),Int{0}))/b.den;
            }
        } catch (const std::overflow_error&) {
            // Discard the speculative basis. The solver will still certify both branches.
            bound=root;
        }
        active.pop_back();
        return std::clamp(bound-root,0.0,std::max(0.0,target-root));
    }

    Pair probe_split(const Basis& b, const std::array<Int,M>& values, Pair fallback) {
        double best=0;
        Pair result=fallback;
        int checked=0;
        for (Pair pair:comparisons) {
            if (std::abs(values[pair.u]-values[pair.v])>=b.den) continue;
            double left=probe_gain(b,pair,false), right=probe_gain(b,pair,true);
            double score=std::min(left,right)+0.2*std::max(left,right);
            if (score>best) { best=score; result=pair; }
            if (++checked==7) break;
        }
        return result;
    }

    void visit(Basis b, int depth, std::uint64_t retained) {
        if (options.partition_depth == depth) { report_partition_leaf(); return; }
        if (depth == static_cast<int>(options.prefix.size())) start_subtree();
        const bool local = subtree_started;
        if (local || !writing()) ++nodes;
        if (local && nodes % 1000000 == 0) std::cerr << "visited " << nodes << " nodes\n";
        max_depth = std::max(max_depth, depth);
        if (N == 14 && target == 127 && local && reference_pruning::impossible(retained)) {
            out << "R\n";
            ++leaves;
            return;
        }
        const auto saved = active.size();
        bool branched = false;
        while (!optimize(b)) {
            auto values = differences(b);
            Cut cut = separate(values, b.den);
            if (cut.violation > 0) {
                add_cut(cut);
                continue;
            }
            Pair split{-1, -1};
            Int best = b.den;
            for (Pair p : comparisons) {
                Int distance = std::abs(values[p.u] - values[p.v]);
                if (distance < best) {
                    best = distance;
                    split = p;
                    if (distance == 0) break;
                }
            }
            // Use the legacy split above when constructing the manifest or
            // walking to its shard. Thus existing partition paths stay valid.
            const bool at_shard = depth >= static_cast<int>(options.prefix.size());
            if (split.u >= 0 && at_shard && options.partition_depth < 0 &&
                (depth <= 38 || (depth < 55 && depth % 3 == 0)))
            {
                const auto estimate=rank_split(b,values,split);
                const auto prefix_depth=static_cast<int>(options.prefix.size());
                split=depth<=prefix_depth+6 ? probe_split(b,values,estimate) : estimate;
            }
            if (split.u < 0) {
                auto sorted = values;
                std::sort(sorted.begin(), sorted.end());
                const auto total = std::accumulate(b.x.begin(),b.x.end(),Int{0});
                if (sorted.front() < b.den || total >= b.den * target)
                    throw std::logic_error("short witness failed length or positive difference");
                for (int i=1;i<M;++i) if (sorted[i]-sorted[i-1] < b.den)
                    throw std::logic_error("short witness failed separation");
                Int mark = 0;
                std::cerr << "COUNTEREXAMPLE 0";
                for (Int gap : b.x) {
                    mark += gap;
                    std::cerr << ' ' << mark << '/' << b.den;
                }
                std::cerr << '\n';
                throw Found{};
            }
            branched = true;
            if (local) out << "B " << split.u << ' ' << split.v << '\n';
            const int forced = depth < static_cast<int>(options.prefix.size())
                ? options.prefix[depth] - '0' : (options.probe ? static_cast<int>(rng() & 1) : -1);
            for (int side=0;side!=2;++side) {
                if (forced != -1 && forced != side) continue;
                const bool trace = !local;
                if (trace) {
                    bits.push_back(side ? '1' : '0');
                    path.emplace_back(split.u,split.v,side ? -1 : 1);
                }
                int u = side ? split.v : split.u;
                int v = side ? split.u : split.v;
                active.push_back(order_row(u,v,-1-depth));
                visit(b,depth+1,retained | reference_pruning::kept(u,v));
                active.pop_back();
                if (trace) { path.pop_back(); bits.pop_back(); }
            }
            break;
        }
        if (!branched) {
            if (options.partition_depth>=0) report_partition_leaf();
            if (options.probe) probe_depth=depth;
            if (writing() && !local) ++nodes;  // naturally closed prefix ancestor
        }
        active.resize(saved);
    }

public:
    Search(std::ostream& stream, int requested, Options opts = {})
        : out(stream), target(requested), options(std::move(opts)), rng(options.seed) {}

    int run() {
        if (writing()) {
            out << "RGCU " << N << ' ' << target << "\nW";
            for (int mark : witnesses[N]) out << ' ' << mark;
            out << '\n';
        }
        const std::vector<std::tuple<int,int,int>> seed_path = {{36,86,-1}, {46,70,-1}, {76,85,-1}, {63,81,-1}, {15,84,-1}, {3,84,-1}, {15,83,-1}, {3,83,-1}, {25,46,-1}, {79,90,1}, {61,87,1}, {37,62,-1}, {37,61,-1}, {38,62,-1}, {38,61,-1}, {39,62,-1}, {39,61,-1}, {44,84,1}, {43,89,1}, {27,43,-1}, {27,42,-1}, {27,41,-1}, {27,40,-1}, {28,43,-1}, {28,42,-1}, {28,41,-1}, {28,40,-1}, {29,43,-1}, {29,42,-1}, {29,41,-1}, {29,40,-1}, {27,62,-1}, {27,61,-1}, {28,62,-1}, {28,61,-1}, {29,62,-1}, {29,61,-1}, {34,80,1}, {33,87,1}, {13,33,-1}, {13,32,-1}, {14,33,-1}, {15,33,-1}, {14,43,-1}, {16,62,-1}, {16,61,-1}, {17,62,-1}, {17,61,-1}, {18,62,-1}, {18,61,-1}, {23,75,1}, {19,76,1}, {22,79,1}, {21,83,1}, {22,84,1}, {21,87,1}, {1,20,-1}, {1,19,-1}, {2,20,-1}, {2,19,-1}, {44,80,1}, {3,20,-1}, {4,22,-1}, {4,21,-1}, {5,22,-1}, {1,33,-1}, {1,32,-1}, {2,33,-1}, {3,33,-1}, {15,43,-1}, {2,43,-1}, {3,43,-1}, {4,62,-1}, {4,61,-1}, {5,62,-1}, {5,61,-1}, {6,62,-1}, {6,61,-1}, {11,69,1}, {10,80,1}, {9,84,1}, {74,89,1}, {53,84,1}, {52,87,1}, {37,52,-1}, {43,84,1}, {33,79,1}, {14,32,-1}, {15,32,-1}, {16,33,-1}, {14,42,-1}, {15,42,-1}, {16,43,-1}, {22,80,1}, {0,17,-1}, {1,18,-1}, {3,19,-1}, {4,20,-1}, {4,19,-1}, {5,21,-1}, {6,22,-1}, {2,32,-1}, {3,32,-1}, {4,33,-1}, {2,42,-1}, {3,42,-1}, {4,43,-1}, {63,89,-1}, {48,85,1}, {63,88,-1}, {2,88,1}, {46,55,-1}, {59,78,1}, {61,84,1}, {60,87,1}, {49,71,1}, {53,80,1}, {52,83,1}, {41,52,-1}, {39,60,-1}, {43,80,1}, {27,38,-1}, {21,79,1}, {2,18,-1}, {6,21,-1}, {4,32,-1}, {5,39,1}, {9,74,1}, {7,77,1}, {8,82,1}, {16,0,1}, {19,81,1}, {20,87,1}, {31,2,1}, {74,55,1}, {84,46,1}, {17,76,1}, {17,89,1}, {28,0,1}, {32,87,1}, {34,75,1}, {42,86,1}, {52,4,1}};
        if (N != 14 || target < 126 || options.imposed.size() < seed_path.size()
            || !std::equal(seed_path.begin(), seed_path.end(), options.imposed.begin()))
            throw std::invalid_argument("the search path must extend the verified seed region");
        auto b = root();
        for (auto [u,v,sign] : options.imposed) {
            if (u<0 || u>=M || v<0 || v>=M || u==v || (sign!=1 && sign!=-1))
                throw std::invalid_argument("invalid imposed comparison");
            const int depth=static_cast<int>(path.size());
            active.push_back(sign==1 ? order_row(u,v,-1-depth) : order_row(v,u,-1-depth));
            path.emplace_back(u,v,sign);
            bits.push_back(sign==1 ? '0' : '1');
        }
        std::uint64_t retained = 0;
        for (auto [u,v,s] : path) retained |= reference_pruning::kept(s==1?u:v,s==1?v:u);
        visit(b, static_cast<int>(path.size()), retained);
        if (writing()) {
            if (nodes != 2 * leaves - 1) throw std::logic_error("tree count mismatch");
            std::cerr << "n=" << N << " nodes=" << nodes << " leaves=" << leaves
                << " empty=" << empty << " cuts=" << packing_ids.size()
                << " max_depth=" << max_depth << " pivots=" << pivots << '\n';
        }
        return probe_depth;
    }
};

int dispatch(int n,int target,std::ostream& output, const Options& options) {
    switch(n) {
    case 5: return Search<4>(output,target,options).run();
    case 6: return Search<5>(output,target,options).run();
    case 7: return Search<6>(output,target,options).run();
    case 8: return Search<7>(output,target,options).run();
    case 9: return Search<8>(output,target,options).run();
    case 10: return Search<9>(output,target,options).run();
    case 11: return Search<10>(output,target,options).run();
    case 12: return Search<11>(output,target,options).run();
    case 13: return Search<12>(output,target,options).run();
    case 14: return Search<13>(output,target,options).run();
    default: throw std::invalid_argument("n must be 5 through 14");
    }
}

int main(int argc,char** argv) {
    try {
        if (argc<3) throw std::invalid_argument("search N OUTPUT [TARGET] [BITS], --partition N T DEPTH, or --probe N T SAMPLES SEED");
        bool partition=std::string(argv[1])=="--partition";
        bool probe=std::string(argv[1])=="--probe";
        int n = std::stoi(argv[partition || probe ? 2 : 1]);
        if (n<5 || n>14) throw std::invalid_argument("n must be 5 through 14");
        Options opts;
        if (partition || probe) {
            if (argc!=(partition ? 5 : 6)) throw std::invalid_argument("bad partition or probe arguments");
            int target=std::stoi(argv[3]);
            if(target<=0 || target>200) throw std::invalid_argument("target must be 1 through 200");
            if (partition) {
                opts.partition_depth=std::stoi(argv[4]);
                if (opts.partition_depth<0 || opts.partition_depth>30) throw std::invalid_argument("partition depth must be 0 through 30");
                dispatch(n,target,std::cout,opts);
            } else {
                int count=std::stoi(argv[4]);
                if(count<1) throw std::invalid_argument("positive probe count required");
                std::mt19937_64 seeds(std::stoull(argv[5]));
                opts.probe=true;
                for (int i=0;i<count;++i) {
                    opts.seed=seeds(); std::cout << dispatch(n,target,std::cout,opts) << '\n';
                }
            }
        } else {
            if (argc>6) throw std::invalid_argument("too many arguments");
            int target=argc>=4?std::stoi(argv[3]):targets[n];
            if(target<=0 || target>200) throw std::invalid_argument("target must be 1 through 200");
            if(argc>=5) opts.prefix=argv[4];
            if(opts.prefix.find_first_not_of("01")!=std::string::npos) throw std::invalid_argument("invalid binary prefix");
            if (argc==6) {
                std::istringstream input(argv[5]);
                int u,v,s;
                while (input >> std::ws, !input.eof()) {
                    if (!(input>>u>>v>>s)) throw std::invalid_argument("incomplete imposed path");
                    opts.imposed.emplace_back(u,v,s);
                }
                if(!input.eof() || opts.imposed.size()!=opts.prefix.size())
                    throw std::invalid_argument("imposed path length mismatch");
                for(std::size_t i=0;i<opts.prefix.size();++i)
                    if(std::get<2>(opts.imposed[i]) != (opts.prefix[i]=='0' ? 1 : -1))
                        throw std::invalid_argument("imposed sign/prefix mismatch");
            }
            std::ofstream file;
            std::ostream* out=&std::cout;
            if(std::string(argv[2])!="-") {
                file.exceptions(std::ios::badbit|std::ios::failbit);
                file.open(argv[2],std::ios::binary);
                out=&file;
            }
            auto start=std::chrono::steady_clock::now();
            dispatch(n,target,*out,opts);
            out->flush();
            if(!*out) throw std::runtime_error("certificate I/O failed");
            std::cerr << "search_ms=" << std::chrono::duration_cast<std::chrono::milliseconds>(
                std::chrono::steady_clock::now()-start).count() << '\n';
        }
        return 0;
    } catch(const Found&) { return 3; }
      catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
