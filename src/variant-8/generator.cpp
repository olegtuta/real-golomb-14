// Based on Sisyphus-usiy/golomb-r11, db1368fabd005c24ef92cfa630a2bb7933b68584
// (MIT, see LICENSE-upstream). Extended through order 13 with prefix certificates.
// Generate a binary chamber cover and exact LP witnesses. Build as C++17.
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
    struct Cut { Mask mask = 0; bool complement = false; Int violation = 0; int anchor = -1; };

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
    std::vector<Cut> early_cuts;
    bool subtree_started = false;
    int probe_depth = -1;
    std::uint64_t boundary_splits = 0, dual_boundary_pairs = 0;

    bool writing() const { return options.partition_depth < 0 && !options.probe; }

    void emit_cut(const Cut& cut) {
        if (cut.anchor >= 0) {
            out << "N " << cut.anchor << ' ' << (cut.complement ? -1 : 1)
                << ' ' << decimal_mask(cut.mask) << '\n';
        } else {
            out << (cut.complement ? "C " : "P ") << decimal_mask(cut.mask) << '\n';
        }
    }

    void start_subtree() {
        if (!writing() || subtree_started) return;
        subtree_started = true;
        if (!options.prefix.empty()) {
            out << "H " << path.size();
            for (auto [u,v,sign] : path) out << ' ' << u << ' ' << v << ' ' << sign;
            out << '\n';
        }
        for (const auto& cut : early_cuts) emit_cut(cut);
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
                row.rhs = hi - lo == D ? M : targets[hi - lo + 1];
                active.push_back(row);
                if (hi == lo + 1) b.row[lo] = id;
            }
            b.inv[lo][lo] = b.x[lo] = b.dual[lo] = 1;
        }
        active.push_back(order_row(M - 1, 0, M));  // last gap >= first gap + 1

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
            if (marks.back() > target * b.den) {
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

    Cut separate(const std::array<Int, M>& values, Int den, bool nested) const {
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
        if (nested) {
            for (int anchor=0; anchor<M; ++anchor) {
                const auto middle=intervals[anchor];
                if (middle.lo==0 && middle.hi==D) continue;
                for (bool below : {false, true}) {
                    Int sum=0;
                    Mask mask=0;
                    int count=0;
                    for (int k=0; k<M; ++k) {
                        const int i=order[below ? M-1-k : k];
                        if (i==anchor) continue;
                        const auto other=intervals[i];
                        const bool contained=below ? middle.lo<=other.lo && other.hi<=middle.hi
                                                   : other.lo<=middle.lo && middle.hi<=other.hi;
                        if (!contained) continue;
                        sum += below ? values[anchor]-values[i] : values[i]-values[anchor];
                        mask |= Mask{1}<<i;
                        const Int violation=triangular(++count)*den-sum;
                        if (violation>best.violation) best={mask,below,violation,anchor};
                    }
                }
            }
        }
        return best;
    }

    void add_cut(const Cut& cut) {
        Mask key = cut.mask | (Mask(cut.anchor+1) << 112) | (Mask(cut.complement) << 127);
        auto result = packing_ids.emplace(key, M + 1 + static_cast<int>(packing_ids.size()));
        if (result.second && writing()) {
            if (subtree_started) emit_cut(cut);
            else early_cuts.push_back(cut);
        }
        Row row;
        row.ref = result.first->second;
        int count = 0;
        for (int i = 0; i < M; ++i) {
            if (!(cut.mask & (Mask{1} << i))) continue;
            ++count;
            for (int j = 0; j < D; ++j)
                {
                if (cut.anchor < 0) {
                    row.a[j] += cut.complement ? 1-active[i].a[j] : active[i].a[j];
                } else {
                    const int delta=active[i].a[j]-active[cut.anchor].a[j];
                    row.a[j] += cut.complement ? -delta : delta;
                }
            }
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
                if (marks.back()>target*b.den) break;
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

    Pair split_on_bound_face(const Basis& b, const std::array<Int,M>& values, Pair fallback) const {
        const auto fixed = [&](Pair comparison) {
            const auto left = intervals[comparison.u], right = intervals[comparison.v];
            for (int i=0; i<D; ++i) {
                if (b.dual[i] != 0) continue;
                Int coefficient = 0;
                for (int j=left.lo; j<left.hi; ++j) coefficient += b.inv[j][i];
                for (int j=right.lo; j<right.hi; ++j) coefficient -= b.inv[j][i];
                if (coefficient != 0) return false;
            }
            return true;
        };
        if (fixed(fallback)) return fallback;
        int examined = 0;
        for (Pair pair:comparisons) {
            if ((pair.u == fallback.u && pair.v == fallback.v) ||
                std::abs(values[pair.u]-values[pair.v]) >= b.den) continue;
            if (fixed(pair)) return pair;
            if (++examined == 12) break;
        }
        return {-1,-1};
    }

    bool close_boundary_pair(const Basis& b, Pair pair, int depth) {
        const Row difference = order_row(pair.u, pair.v, -1-depth);
        Vec transform{};
        Int scale = 1;
        for (int i=0; i<D; ++i) {
            for (int j=0; j<D; ++j) transform[i] += difference.a[j]*b.inv[j][i];
            if (b.dual[i] < 0 || (b.dual[i] == 0 && transform[i] != 0)) return false;
            if (b.dual[i] > 0)
                scale = std::max(scale, (std::abs(transform[i])+b.dual[i]-1)/b.dual[i]);
        }
        Wide raw_denominator = Wide(b.den)*scale;
        if (raw_denominator > state_limit) return false;
        Int denominator = static_cast<Int>(raw_denominator);
        std::array<Vec,2> weights{};
        for (int side=0; side!=2; ++side) {
            const int sign = side ? -1 : 1;
            for (int i=0; i<D; ++i) {
                Wide weight = Wide(b.dual[i])*scale - sign*transform[i];
                if (weight < 0 || weight > state_limit) return false;
                weights[side][i] = static_cast<Int>(weight);
            }
        }
        out << "B " << pair.u << ' ' << pair.v << '\n';
        for (const auto& side : weights) {
            Int gcd = std::gcd(denominator, b.den);
            for (Int weight : side) gcd = std::gcd(gcd, weight);
            out << "L " << denominator/gcd << ' ' << difference.ref << ' ' << b.den/gcd;
            for (int i=0; i<D; ++i)
                if (side[i]) out << ' ' << active[b.row[i]].ref << ' ' << side[i]/gcd;
            out << '\n';
        }
        nodes += 2;
        leaves += 2;
        max_depth = std::max(max_depth, depth+1);
        ++dual_boundary_pairs;
        return true;
    }

    void visit(Basis b, int depth) {
        if (options.partition_depth == depth) { report_partition_leaf(); return; }
        if (depth == static_cast<int>(options.prefix.size())) start_subtree();
        const bool local = subtree_started;
        if (local || !writing()) ++nodes;
        if (local && nodes % 1'000'000 == 0) std::cerr << "visited " << nodes << " nodes\n";
        max_depth = std::max(max_depth, depth);
        const auto saved = active.size();
        bool branched = false;
        while (!optimize(b)) {
            auto values = differences(b);
            const int shard=static_cast<int>(options.prefix.size());
            const bool nested=writing() && depth>=shard && depth<=shard+12;
            Cut cut = separate(values, b.den, nested);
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
            bool chosen_on_boundary = false;
            if (split.u >= 0 && local &&
                std::accumulate(b.x.begin(), b.x.end(), Int{0}) == target*b.den) {
                const auto boundary = split_on_bound_face(b, values, split);
                if (boundary.u >= 0) {
                    split = boundary;
                    chosen_on_boundary = true;
                    ++boundary_splits;
                }
            }
            if (!chosen_on_boundary && split.u >= 0 && at_shard && options.partition_depth < 0 &&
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
                if (sorted.front() < b.den || total > b.den * target)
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
            if (chosen_on_boundary && close_boundary_pair(b, split, depth)) break;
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
                visit(b,depth+1);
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

    ~Search() { if (dual_boundary_pairs) std::cerr << "direct dual pairs " << dual_boundary_pairs << '\n'; if (boundary_splits) std::cerr << "bound-face splits " << boundary_splits << '\n'; }

    int run() {
        if (writing()) {
            out << "RGCX " << N << ' ' << target << "\nW";
            for (int mark : witnesses[N]) out << ' ' << mark;
            out << '\n';
        }
        auto b = root();
        for (auto [u,v,sign] : options.imposed) {
            if (u<0 || u>=M || v<0 || v>=M || u==v || (sign!=1 && sign!=-1))
                throw std::invalid_argument("invalid imposed comparison");
            const int depth=static_cast<int>(path.size());
            active.push_back(sign==1 ? order_row(u,v,-1-depth) : order_row(v,u,-1-depth));
            path.emplace_back(u,v,sign);
            bits.push_back(sign==1 ? '0' : '1');
        }
        visit(b, static_cast<int>(path.size()));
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
