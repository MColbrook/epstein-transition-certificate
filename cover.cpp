// Exhaustive cover for the continued Epstein energy. Build without fast-math.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef __FAST_MATH__
#error Exact certification requires compilation without fast-math
#endif

using Int = std::int64_t;
using Wide = __int128_t;
constexpr int degree=16, bins=8192, last=10*bins;
constexpr Int unit=Int(1)<<48, mat_unit=Int(1)<<36;
// Worst-case unsigned magnitudes in signed fixed-point comparisons.
constexpr Wide entry_limit = Wide(1)<<61;
constexpr Wide moment_limit = 2*Wide(364)*32*entry_limit;
constexpr Wide trace_limit = 12*moment_limit*32*mat_unit;
constexpr Wide intercept_limit = 2*Wide(728)*entry_limit*(bins+last)*(mat_unit/bins);
static_assert(trace_limit < (Wide(1)<<125));
static_assert(intercept_limit+Wide(unit)*mat_unit < (Wide(1)<<125));

struct I {
    double lo,hi;
    I(double x=0): lo(x),hi(x) {}
    I(double l,double h): lo(l),hi(h) {}
};
double down(double x) { return std::nextafter(x,-INFINITY); }
double up(double x) { return std::nextafter(x,INFINITY); }
I operator+(I x,I y) { return {down(x.lo+y.lo),up(x.hi+y.hi)}; }
I operator-(I x,I y) { return {down(x.lo-y.hi),up(x.hi-y.lo)}; }
I operator-(I x) { return {-x.hi,-x.lo}; }
I operator*(I x,I y) {
    std::array<double,4> p={x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi};
    auto mm=std::minmax_element(p.begin(),p.end());
    return {down(*mm.first),up(*mm.second)};
}
I operator/(I x,I y) {
    if (!(y.lo>0)) throw std::runtime_error("nonpositive denominator");
    return x*I(down(1/y.hi),up(1/y.lo));
}
template<class T> using Point=std::array<T,5>;
template<class T> using Form=std::array<T,6>; // 00,11,22,01,02,12
template<class T> using Pair=std::array<Form<T>,2>;
struct Box { Point<double> low,high; };
struct Bounds { Int lo,hi; };
struct Entry { Int value_lo,slope_lo,slope_hi; };
using TableRow=std::array<std::array<Entry,degree+1>,2>;
struct Tangent { Wide intercept=0; Pair<Wide> moment{}; };
std::vector<TableRow> table;
std::vector<Pair<I>> frames;
std::array<Int,degree+1> reference{};
std::uint64_t nodes=0,excluded=0,local=0,exterior=0;
int max_depth=0;
bool reverse_ties=false;
constexpr Wide infinity_slack = Wide(1)<<126;
Wide exterior_slack = infinity_slack;

std::string decimal(Wide n) {
    std::string result;
    do {
        result.push_back(char('0'+n%10));
        n/=10;
    } while (n);
    std::reverse(result.begin(),result.end());
    return result;
}

template<class T> Pair<T> geometry(const Point<T>& x) {
    const T a=x[0]*x[0]*x[1], b=x[1]/x[0], c=T(1)/(a*b);
    const T u=x[2], v=x[3], w=x[4], h=u*w-v;
    Form<T> g={a,a*u*u+b,a*v*v+b*w*w+c,a*u,a*v,a*u*v+b*w};
    Form<T> d={T(1)/a+u*u/b+h*h/c,T(1)/b+w*w/c,T(1)/c,-u/b-h*w/c,h/c,-w/c};
    return {g,d};
}
Form<I> reduction(const Point<I>& x) {
    const I u=x[2],v=x[3],w=x[4];
    const I a=I(1)/(x[0]*x[0]*x[0]), b=I(1)/(x[1]*x[1]*x[1]);
    const I h=a*((1-w)*(1-w)+b), k=a*(w*w+b);
    return {(1+u-v)*(1+u-v)+h,(u-v)*(u-v)+h,u*u+a,v*v+k,(v-1)*(v-1)+k,w*w+b};
}

std::vector<Form<int>> vectors;
void prepare_vectors() {
    for (int i=-4;i<=4;i++) for (int j=-4;j<=4;j++) for (int k=-4;k<=4;k++) {
        if (i<0 || (i==0 && j<0) || (i==0 && j==0 && k<=0)) continue;
        vectors.push_back({i*i,j*j,k*k,2*i*j,2*i*k,2*j*k});
    }
}

bool separated(const Pair<double>& center,const std::array<Pair<I>,32>& corners) {
    std::array<Tangent,degree+1> coeff{};
    for (int side=0;side<2;side++) for (const auto& v:vectors) {
        // Only chooses a subset and supporting planes. Any subset and grid nodes work.
        double q=0;
        for (int k=0;k<6;k++) q+=center[side][k]*v[k];
        if (!(q>=0.2 && q<=10)) continue;
        const int j=static_cast<int>(q*bins+.5);
        for (int i=0;i<=degree;i++) {
            const auto t=table.at(j)[side][i];
            auto& s=coeff[i];
            s.intercept+=2*(Wide(t.value_lo)*bins+Wide(t.slope_lo)*j);
            for (int k=0;k<6;k++) s.moment[side][k]+=2*Wide(t.slope_hi)*v[k];
        }
    }
    std::array<Pair<Bounds>,32> bounds{};
    for (int mask=0;mask<32;mask++) for (int side=0;side<2;side++)
        for (int k=0;k<6;k++) {
            const I g=corners[mask][side][k];
            if (!(g.lo>=-32 && g.hi<=32)) throw std::runtime_error("matrix range");
            bounds[mask][side][k]={Int(std::floor(g.lo*mat_unit)),Int(std::ceil(g.hi*mat_unit))};
        }
    Wide leaf_slack=infinity_slack;
    for (int i=0;i<=degree;i++) {
        const auto& s=coeff[i];
        const Wide budget=s.intercept*(mat_unit/bins)-Wide(reference[i])*mat_unit;
        for (const auto& corner:bounds) {
            Wide upper=0;
            for (int side=0;side<2;side++) for (int k=0;k<6;k++) {
                const Wide m=s.moment[side][k];
                upper+=m*(m<0 ? corner[side][k].lo : corner[side][k].hi);
            }
            if (upper>=budget) return false;
            leaf_slack=std::min(leaf_slack,budget-upper);
        }
    }
    exterior_slack=std::min(exterior_slack,leaf_slack);
    return true;
}
int component(int i,int j) {
    if (i==j) return i;
    if (i>j) std::swap(i,j);
    return i==0 ? 2+j : 5;
}
bool near(const Form<I>& inverse,const Form<I>& g) {
    double upper=0;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
        I v=-(i==j);
        for (int k=0;k<3;k++) v=v+inverse[component(i,k)]*g[component(k,j)];
        double abs=std::max(std::abs(v.lo),std::abs(v.hi));
        upper=up(upper+up(abs*abs));
        if (upper>=1.0/1024) return false;
    }
    return true;
}
bool in_local_ball(const std::array<Pair<I>,32>& corners) {
    for (const auto& ref:frames) {
        bool ok=true;
        for (const auto& c:corners) if (!near(ref[1],c[0]) || !near(ref[0],c[1])) {
            ok=false; break;
        }
        if (ok) return true;
    }
    return false;
}
void certify(const Box& b,int depth) {
    nodes++;
    max_depth=std::max(max_depth,depth);
    if (depth>170) throw std::runtime_error("unresolved box at depth cap");
    if ((I(b.high[0])*b.high[0]*b.high[1]).hi<0.625) { excluded++; return; }
    Point<double> mid;
    int split=reverse_ties ? 4:0;
    for (int j=0;j<5;j++) {
        mid[j]=(b.low[j]+b.high[j])/2;
        int axis=reverse_ties ? 4-j:j;
        if (b.high[axis]-b.low[axis]>b.high[split]-b.low[split]) split=axis;
    }
    std::array<Pair<I>,32> corners;
    Form<double> upper{};
    for (int mask=0;mask<32;mask++) {
        Point<I> p;
        for (int j=0;j<5;j++) p[j]=(mask&(1<<j)) ? b.high[j]:b.low[j];
        auto c=reduction(p);
        for (int j=0;j<6;j++) upper[j]=std::max(upper[j],c[j].hi);
        corners[mask]=geometry(p);
    }
    for (double a:upper) if (a<1) { excluded++; return; }
    if (in_local_ball(corners)) { local++; return; }
    if (separated(geometry(mid),corners)) { exterior++; return; }
    if (mid[split]<=b.low[split] || mid[split]>=b.high[split])
        throw std::runtime_error("no representable subdivision");
    Box left=b,right=b;
    left.high[split]=right.low[split]=mid[split];
    certify(left,depth+1);
    certify(right,depth+1);
}
Bounds kernel_bounds(double x) {
    if (!(x>=0 && x<4096)) throw std::runtime_error("kernel range");
    // The proved relative error is <3e-13 and the absolute error <1e-18.
    const I lo=I(x)*(I(1)-I(5e-13))-I(2e-18);
    const I hi=I(x)*(I(1)+I(5e-13))+I(2e-18);
    return {std::max<Int>(0,Int(std::floor(unit*lo.lo))),Int(std::ceil(unit*hi.hi))};
}
// A reference coefficient is an outward-rounded rational with denominator 10^18.
// Its conversion to the fixed-point majorant is exact integer arithmetic.
Int read_reference(std::istream& in) {
    std::string token;
    if (!(in >> token) || token.size()!=20 || token.substr(0,2)!="0.")
        throw std::runtime_error("bad reference decimal");
    Wide numerator=0;
    for (std::size_t j=2;j<token.size();j++) {
        char digit=token[j];
        if (digit<'0' || digit>'9') throw std::runtime_error("bad reference digit");
        numerator=10*numerator+(digit-'0');
    }
    constexpr Int denominator=1000000000000000000LL;
    if (!numerator) throw std::runtime_error("nonpositive reference");
    return Int((numerator*unit+denominator-1)/denominator);
}

int main(int argc,char** argv) {
    if (argc<4 || argc>5 || (argc==5 && std::string(argv[4])!="reverse")) {
        std::cerr<<"usage: cover kernels.bin reference.txt frames.txt [reverse]\n";
        return 2;
    }
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8
                  && std::numeric_limits<double>::digits==53 && FLT_EVAL_METHOD==0);
    if (std::fegetround()!=FE_TONEAREST) throw std::runtime_error("unsupported rounding mode");
    volatile double tiny=std::numeric_limits<double>::denorm_min();
    volatile double doubled=tiny+tiny;
    if (!(doubled>tiny && tiny>0)) throw std::runtime_error("gradual underflow required");
    const std::uint16_t endian_test=1;
    if (*reinterpret_cast<const unsigned char*>(&endian_test)!=1)
        throw std::runtime_error("expected little endian kernel input");
    reverse_ties=argc==5;
    std::ifstream input(argv[1],std::ios::binary);
    table.resize(last+1);
    for (auto& row:table) {
        double raw[2][degree+1][2];
        input.read(reinterpret_cast<char*>(raw),sizeof(raw));
        if (!input) throw std::runtime_error("incomplete kernel table");
        for (int side=0;side<2;side++) for (int i=0;i<=degree;i++) {
            Bounds v=kernel_bounds(raw[side][i][0]), s=kernel_bounds(raw[side][i][1]);
            row[side][i]={v.lo,s.lo,s.hi};
        }
    }
    if (input.peek()!=EOF) throw std::runtime_error("extra table bytes");
    std::ifstream ref_in(argv[2]),frames_in(argv[3]);
    for (auto& v:reference) v=read_reference(ref_in);
    std::string extra;
    if (ref_in>>extra) throw std::runtime_error("unexpected reference entry");
    for (int n=0;n<2;n++) {
        Pair<I> p;
        for (auto& side:p) for (auto& value:side) {
            double x;
            if (!(frames_in>>x) || !(std::abs(x)<8)) throw std::runtime_error("bad frame");
            value=I(x)+I(-6e-14,6e-14);
        }
        frames.push_back(p);
    }
    if (frames_in>>extra) throw std::runtime_error("unexpected frame entry");
    prepare_vectors();
    if (vectors.size()!=364) throw std::runtime_error("unexpected pair count");
    certify({{0.75,0.5,0,0,0},{1.125,1.125,0.5,1,0.5}},0);
    std::cout<<"nodes "<<nodes<<", reduction/cusp leaves "<<excluded
             <<", exterior leaves "<<exterior<<", local leaves "<<local
             <<", maximum depth "<<max_depth<<"\n";
    if (exterior) std::cout<<"minimum exterior slack "<<decimal(exterior_slack)<<" / 2^84\n";
    return nodes==2*(excluded+exterior+local)-1 ? 0:1;
}
