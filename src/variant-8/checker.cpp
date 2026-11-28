// Independent streaming verifier for a binary cover of real 1-separated Golomb rulers.
// No search implementation, LP solver or generator-provided result is used.
// The table of proper sub-ruler bounds is an explicit premise: the caller must
// verify the separate anchored dependency certificate for each table entry.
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
        const char head[]="RGCX";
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
    std::uint64_t nested_count=0;

    void build_rows() {
        for(int lo=0;lo<D;++lo) for(int hi=lo+1;hi<=D;++hi) {
            Row r{};
            std::fill(r.begin()+lo,r.begin()+hi,1);
            // All M positive distances are unit-separated, so L >= M.
            r[D]=(hi-lo==D ? M : lengths[hi-lo+1]);
            rows.push_back(r);
        }
        Row mirror{};
        mirror[0]=-1; mirror[D-1]=1; mirror[D]=1;
        rows.push_back(mirror);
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
    void register_nested_cut() {
        const int anchor=interval_index();
        const I sign=input.number();
        const U128 mask=input.mask(M);
        input.finish();
        need((sign==1 || sign==-1) && mask!=0, "invalid nested cut");
        Row result{};
        int count=0;
        for (int i=0; i<M; ++i) if (mask & (U128(1)<<i)) {
            bool proper=false;
            for (int j=0; j<D; ++j) {
                const int value=static_cast<int>(sign)*(rows[i][j]-rows[anchor][j]);
                need(value>=0, "nested cut uses a non-containing interval");
                proper |= value>0;
                result[j] += value;
            }
            need(proper, "nested cut includes its anchor");
            ++count;
        }
        result[D]=count*(count+1)/2;
        rows.push_back(result);
        ++cut_count;
        ++nested_count;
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
        need(q ? sum[D]>q*target : sum[D]>0,"leaf bound is insufficient");
        ++leaf_count;
        empty_count+=(q==0);
    }
    void tree(char t) {
        while (t=='P' || t=='C' || t=='N') {
            if (t=='N') register_nested_cut();
            else register_cut(t=='C');
            input.must_next(); t=input.tag();
        }
        max_depth=std::max(max_depth,path.size());
        if(t=='L') { check_leaf(); return; }
        need(t=='B' && path.size()<512, "invalid split or excessive depth");
        int u=interval_index(),v=interval_index();
        input.finish();
        ++branch_count;
        path.push_back(comparison(u,v,1));
        input.must_next(); tree(input.tag());
        path.back()=comparison(u,v,-1);
        input.must_next(); tree(input.tag());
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
        tree(t);
        need(branch_count+1==leaf_count && !input.next(),"incomplete tree or trailing records");
        std::cout<<"{\"n\":"<<N<<",\"target\":"<<target<<",\"strict_lower\":true,\"bits\":\""<<bits
                 <<"\",\"nodes\":"<<(leaf_count+branch_count)<<",\"leaves\":"<<leaf_count
                 <<",\"empty\":"<<empty_count<<",\"max_depth\":"<<max_depth<<",\"cuts\":"<<cut_count<<",\"nested_cuts\":"<<nested_count
                 <<",\"prefix\":[";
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
