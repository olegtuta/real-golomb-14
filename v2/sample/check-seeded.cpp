// Independent streaming verifier for a binary cover of real 1-separated Golomb rulers.
// No search implementation, LP solver or generator-provided result is used.
// The table of proper sub-ruler bounds is an explicit premise: the caller must
// verify the separate anchored dependency certificate for each table entry.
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
#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using I = std::int64_t;
using U128 = unsigned __int128;
constexpr I WEIGHT_LIMIT = 1'000'000'000'000LL;
constexpr int TERM_LIMIT = 1024;
constexpr std::array<int, 14> lengths{0,0,1,3,6,11,17,25,34,44,55,72,85,106};
constexpr int max_dim = 13;
constexpr int max_distance_count = (max_dim+1)*max_dim/2;
constexpr int max_rhs = max_distance_count*(max_distance_count+1)/2;
// For every allowed node row, |a_i| <= 91 and |rhs| <= 4186.
// Hence every weighted summand, intermediate sum and q*target fits in int64_t.
static_assert(WEIGHT_LIMIT <= std::numeric_limits<I>::max() / TERM_LIMIT / max_rhs);

void need(bool condition, const char *error) {
    if (!condition) throw std::runtime_error(error);
}

class Records {
    char *buf_ = nullptr;
    std::size_t size_ = 0;
    const char *pos_ = nullptr;
    const char *end_ = nullptr;

    void blanks() {
        while (pos_ < end_ && (*pos_ == ' ' || *pos_ == '\t')) ++pos_;
    }
public:
    std::uint64_t line = 0;
    ~Records() { std::free(buf_); }
    bool next() {
        auto size = getline(&buf_, &size_, stdin);
        if (size < 0) {
            need(!std::ferror(stdin), "input read error");
            return false;
        }
        ++line;
        pos_=buf_; end_=buf_+size;
        if (pos_ < end_ && end_[-1]=='\n') --end_;
        if (pos_ < end_ && end_[-1]=='\r') --end_;
        need(pos_ != end_, "empty record");
        return true;
    }
    void must_next() { need(next(), "unexpected end of certificate"); }
    char tag() {
        need(pos_ < end_, "missing tag");
        char t = *pos_++;
        need(pos_ == end_ || *pos_==' ' || *pos_=='\t', "malformed record tag");
        return t;
    }
    bool at_end() { blanks(); return pos_==end_; }
    void finish() { need(at_end(), "extra field"); }
    template<class N> N magnitude(N limit) {
        need(pos_<end_ && '0'<=*pos_ && *pos_<='9', "missing digit");
        N value = 0;
        do {
            unsigned digit = static_cast<unsigned>(*pos_++ - '0');
            need(N(digit)<=limit && value<=(limit-digit)/10, "integer exceeds supported range");
            value = value*10 + digit;
        } while (pos_<end_ && '0'<=*pos_ && *pos_<='9');
        need(pos_==end_ || *pos_==' ' || *pos_=='\t', "malformed integer");
        return value;
    }
    I number() {
        blanks();
        bool negative = pos_<end_ && *pos_=='-';
        if (negative) ++pos_;
        I value=magnitude<I>(WEIGHT_LIMIT);
        return negative ? -value : value;
    }
    U128 mask(int count) {
        blanks();
        return magnitude<U128>((U128(1)<<count)-1);
    }
    void header(int n,int target) {
        must_next();
        const char head[]="RGCU";
        for(char c: std::string(head)) need(pos_<end_ && *pos_++==c, "wrong magic");
        need(pos_<end_ && (*pos_==' ' || *pos_=='\t'), "malformed header");
        need(number()==n && number()==target, "wrong theorem");
        finish();
    }
};

template <int D>
class Verifier {
    static constexpr int N=D+1;
    static constexpr int M=D*(D+1)/2;
    using Row=std::array<int,N>; // coefficients of gaps, then the RHS at D
    Records& input;
    int target;
    std::string bits;
    std::array<I,N> witness{};
    std::vector<std::array<int,3>> prefix;
    std::vector<Row> rows;
    std::vector<Row> path;
    std::uint64_t branch_count=0, leaf_count=0, empty_count=0, cut_count=0;
    size_t max_depth = 0;

    void build_rows() {
        for(int lo=0;lo<D;++lo) for(int hi=lo+1;hi<=D;++hi) {
            Row r{};
            std::fill(r.begin()+lo,r.begin()+hi,1);
            // All M positive distances are unit-separated, so L >= M.
            r[D]=(hi-lo==D ? 126 : lengths[hi-lo+1]);
            rows.push_back(r);
        }
        Row mirror{};
        mirror[0]=-1; mirror[D-1]=1; mirror[D]=1;
        rows.push_back(mirror);
        if constexpr (N == 14) {
            rows.push_back(Row{-8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -106});
            rows.push_back(Row{8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8});
            rows.push_back(Row{0, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -1008});
            rows.push_back(Row{0, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 908});
            rows.push_back(Row{-8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 0, -1000});
            rows.push_back(Row{8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 0, 848});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, -168});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 16});
            rows.push_back(Row{0, 0, -8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -168});
            rows.push_back(Row{0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8});
            rows.push_back(Row{0, 0, 0, 0, -8, 0, 0, 0, 0, 0, 0, 0, 0, -191});
            rows.push_back(Row{0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 0, 16});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, -8, 0, 0, 0, 0, 0, 0, -184});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 8});
            rows.push_back(Row{0, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 0, -992});
            rows.push_back(Row{0, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 0, 796});
            rows.push_back(Row{-8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 0, 0, -976});
            rows.push_back(Row{8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 0, 0, 753});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, -8, -263});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 8, 40});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, 0, -243});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 16});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, -8, 0, 0, 0, 0, -250});
            rows.push_back(Row{0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0, 8});
        }
    }
    void check_witness() {
        input.must_next();
        need(input.tag()=='W',"no upper-bound witness");
        for (auto &x:witness) x=input.number();
        input.finish();
        need(witness.front()==0 && (N==14 ? witness.back()==127 : witness.back()==target),"witness has wrong endpoints");
        std::array<I,M> differences{};
        size_t k=0;
        for (int lo=0;lo<D;++lo) for (int hi=lo+1;hi<N;++hi)
            differences[k++]=witness[hi]-witness[lo];
        std::sort(differences.begin(),differences.end());
        need(differences.front()>=1,"witness is not ordered with unit gaps");
        need(std::adjacent_find(differences.begin(),differences.end())==differences.end(),
             "witness has duplicate pair distances");
        // Witness coordinates here are integers, so distinct means at least 1 apart.
    }
    int interval_index() {
        I value=input.number();
        need(0<=value && value<M,"invalid interval index");
        return static_cast<int>(value);
    }
    Row comparison(int u,int v,int sign) {
        need(u!=v && (sign==1 || sign==-1),"invalid comparison");
        Row result{};
        for(int j=0;j<D;++j) result[j]=sign*(rows[u][j]-rows[v][j]);
        result[D]=1;
        return result;
    }
    void read_prefix() {
        need(input.number()==static_cast<I>(bits.size()),"prefix length mismatch");
        for(char bit:bits) {
            int u=interval_index(), v=interval_index();
            int sign=(bit=='0'?1:-1);
            need(input.number()==sign,"prefix sign mismatch");
            prefix.push_back({u,v,sign});
            path.push_back(comparison(u,v,sign));
        }
        input.finish();
    }
    void register_cut(bool complement) {
        U128 mask=input.mask(M);
        input.finish();
        need(mask!=0,"empty distance mask");
        // L is the interval (0,D) with zero-based index D-1. Complementary
        // distances L-u exclude u=L. For proper intervals they are positive
        // and unit-separated, since L and all the selected u are distances.
        if(complement) need((mask & (U128(1)<<(D-1)))==0,"complement includes zero");
        Row r{};
        int count=0;
        for(int i=0;i<M;++i) if (mask & (U128(1)<<i)) {
            ++count;
            for (int j=0;j<D;++j) r[j]+=complement ? 1-rows[i][j] : rows[i][j];
        }
        r[D]=count*(count+1)/2;
        rows.push_back(r);
        ++cut_count;
    }
    void check_leaf() {
        I q=input.number();
        need(q>=0,"negative length coefficient");
        int terms=0;
        std::array<I,N> sum{};
        while(!input.at_end()) {
            I ref=input.number(), weight=input.number();
            need(weight>0 && ++terms<=TERM_LIMIT, "invalid leaf weight or term count");
            const Row *row;
            if(ref<0) {
                size_t k=static_cast<size_t>(-1-ref);
                need(k<path.size(),"leaf uses an unavailable path premise");
                row=&path[k];
            } else {
                need(static_cast<size_t>(ref)<rows.size(),"leaf uses an unknown row");
                row=&rows[static_cast<size_t>(ref)];
            }
            for(int j=0;j<N;++j) sum[j]+=weight*(*row)[j];
        }
        need(terms!=0,"empty leaf identity");
        for(int j=0;j<D;++j) need(sum[j]==q,"wrong gap coefficient in leaf identity");
        need(q ? sum[D]>=q*target : sum[D]>0,"leaf bound is insufficient");
        ++leaf_count;
        empty_count+=(q==0);
    }
    void tree(char t, std::uint64_t retained) {
        while (t=='P' || t=='C') {
            register_cut(t=='C');
            input.must_next(); t=input.tag();
        }
        max_depth=std::max(max_depth,path.size());
        if(t=='L') { check_leaf(); return; }
        if(t=='R') {
            input.finish();
            need(N==14 && target==127 && reference_pruning::impossible(retained),
                 "insufficient reference-reversal bound");
            ++leaf_count;
            return;
        }
        need(t=='B' && path.size()<512, "invalid split or excessive depth");
        int u=interval_index(),v=interval_index();
        input.finish();
        ++branch_count;
        path.push_back(comparison(u,v,1));
        input.must_next(); tree(input.tag(),retained | reference_pruning::kept(u,v));
        path.back()=comparison(u,v,-1);
        input.must_next(); tree(input.tag(),retained | reference_pruning::kept(v,u));
        path.pop_back();
    }
public:
    Verifier(Records& r,int t,std::string b):input(r),target(t),bits(std::move(b)) {}
    void run() {
        input.header(N,target);
        check_witness();
        build_rows();
        input.must_next();
        char t=input.tag();
        if(t=='H') { read_prefix(); input.must_next(); t=input.tag(); }
        else need(bits.empty(),"missing shard prefix");
        std::uint64_t retained=0;
        for (auto [u,v,s] : prefix) retained |= reference_pruning::kept(s==1?u:v,s==1?v:u);
        const std::vector<std::array<int,3>> seed_path = {{36,86,-1}, {46,70,-1}, {76,85,-1}, {63,81,-1}, {15,84,-1}, {3,84,-1}, {15,83,-1}, {3,83,-1}, {25,46,-1}, {79,90,1}, {61,87,1}, {37,62,-1}, {37,61,-1}, {38,62,-1}, {38,61,-1}, {39,62,-1}, {39,61,-1}, {44,84,1}, {43,89,1}, {27,43,-1}, {27,42,-1}, {27,41,-1}, {27,40,-1}, {28,43,-1}, {28,42,-1}, {28,41,-1}, {28,40,-1}, {29,43,-1}, {29,42,-1}, {29,41,-1}, {29,40,-1}, {27,62,-1}, {27,61,-1}, {28,62,-1}, {28,61,-1}, {29,62,-1}, {29,61,-1}, {34,80,1}, {33,87,1}, {13,33,-1}, {13,32,-1}, {14,33,-1}, {15,33,-1}, {14,43,-1}, {16,62,-1}, {16,61,-1}, {17,62,-1}, {17,61,-1}, {18,62,-1}, {18,61,-1}, {23,75,1}, {19,76,1}, {22,79,1}, {21,83,1}, {22,84,1}, {21,87,1}, {1,20,-1}, {1,19,-1}, {2,20,-1}, {2,19,-1}, {44,80,1}, {3,20,-1}, {4,22,-1}, {4,21,-1}, {5,22,-1}, {1,33,-1}, {1,32,-1}, {2,33,-1}, {3,33,-1}, {15,43,-1}, {2,43,-1}, {3,43,-1}, {4,62,-1}, {4,61,-1}, {5,62,-1}, {5,61,-1}, {6,62,-1}, {6,61,-1}, {11,69,1}, {10,80,1}, {9,84,1}, {74,89,1}, {53,84,1}, {52,87,1}, {37,52,-1}, {43,84,1}, {33,79,1}, {14,32,-1}, {15,32,-1}, {16,33,-1}, {14,42,-1}, {15,42,-1}, {16,43,-1}, {22,80,1}, {0,17,-1}, {1,18,-1}, {3,19,-1}, {4,20,-1}, {4,19,-1}, {5,21,-1}, {6,22,-1}, {2,32,-1}, {3,32,-1}, {4,33,-1}, {2,42,-1}, {3,42,-1}, {4,43,-1}, {63,89,-1}, {48,85,1}, {63,88,-1}, {2,88,1}, {46,55,-1}, {59,78,1}, {61,84,1}, {60,87,1}, {49,71,1}, {53,80,1}, {52,83,1}, {41,52,-1}, {39,60,-1}, {43,80,1}, {27,38,-1}, {21,79,1}, {2,18,-1}, {6,21,-1}, {4,32,-1}, {5,39,1}, {9,74,1}, {7,77,1}, {8,82,1}, {16,0,1}, {19,81,1}, {20,87,1}, {31,2,1}, {74,55,1}, {84,46,1}, {17,76,1}, {17,89,1}, {28,0,1}, {32,87,1}, {34,75,1}, {42,86,1}, {52,4,1}};
        need(N==14 && target>=126 && prefix.size()>=seed_path.size()
             && std::equal(seed_path.begin(),seed_path.end(),prefix.begin()),
             "the certificate path does not extend the verified seed region");
        tree(t,retained);
        need(branch_count+1==leaf_count && !input.next(),"incomplete tree or trailing records");
        std::cout<<"{\"n\":"<<N<<",\"target\":"<<target<<",\"bits\":\""<<bits
                 <<"\",\"nodes\":"<<(leaf_count+branch_count)<<",\"leaves\":"<<leaf_count
                 <<",\"empty\":"<<empty_count<<",\"max_depth\":"<<max_depth<<",\"cuts\":"<<cut_count
                 <<",\"seed_floor\":126,\"seed_row_count\":24,\"prefix\":[";
        for(size_t k=0;k<prefix.size();++k) {
            auto v=prefix[k];
            std::cout<<(k?",":"")<<"["<<v[0]<<","<<v[1]<<","<<v[2]<<"]";
        }
        std::cout<<"],\"required_sub_bounds\":{";
        for(int m=2;m<N;++m) std::cout<<(m>2?",":"")<<"\""<<m<<"\":"<<lengths[m];
        std::cout<<"},\"witness\":[";
        for(int i=0;i<N;++i) std::cout<<(i?",":"")<<witness[i];
        std::cout<<"]}\n";
    }
};

int parse_int(const char* s) {
    std::string value(s);
    int result=0;
    auto parsed=std::from_chars(value.data(),value.data()+value.size(),result);
    need(parsed.ec==std::errc{} && parsed.ptr==value.data()+value.size(),"bad CLI integer");
    return result;
}

int main_impl(int argc,char** argv,Records& r) {
    need(argc==4,"usage: check N TARGET PREFIX_BITS <certificate");
    int n=parse_int(argv[1]), target=parse_int(argv[2]);
    need(5<=n && n<=14 && 0<target && target<=(n==14 ? 127 : 106),"unsupported theorem size or target");
    std::string bits(argv[3]);
    need(bits.size()<=512 && bits.find_first_not_of("01")==std::string::npos,"invalid prefix bits");
    switch(n) {
        case 5: Verifier<4>(r,target,bits).run(); break;
        case 6: Verifier<5>(r,target,bits).run(); break;
        case 7: Verifier<6>(r,target,bits).run(); break;
        case 8: Verifier<7>(r,target,bits).run(); break;
        case 9: Verifier<8>(r,target,bits).run(); break;
        case 10: Verifier<9>(r,target,bits).run(); break;
        case 11: Verifier<10>(r,target,bits).run(); break;
        case 12: Verifier<11>(r,target,bits).run(); break;
        case 13: Verifier<12>(r,target,bits).run(); break;
        case 14: Verifier<13>(r,target,bits).run(); break;
    }
    return 0;
}
} // namespace

int main(int argc,char** argv) {
    static char buf[1<<20];
    std::setvbuf(stdin,buf,_IOFBF,sizeof(buf));
    Records records;
    try { return main_impl(argc,argv,records); }
    catch(const std::exception& e) {
        std::cerr<<"REJECT at record "<<records.line<<": "<<e.what()<<"\n"; return 1;
    }
}
