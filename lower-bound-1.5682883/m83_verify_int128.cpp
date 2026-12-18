// Two-stage continuum enclosure. The dyadic geometry (rect, cut, charts)
// is adapted from Als2026 fast.cpp, archived alongside this source.
// Use signed overflow traps, e.g. g++ -O3 -std=c++17 -pthread -ftrapv check.cpp -o check
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <numeric>
#include <limits>
#include <thread>
#include <atomic>
#include <charconv>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <unistd.h>
using namespace std;
using I=long long;
using W=__int128_t;
using U=unsigned long long;
constexpr int K=96;
constexpr I scale=100000, unit=1000000, R=8;
using Triple=array<I,3>;
void require(bool q, const char* why = "check failed") {
    if (!q) { cerr << why << '\n'; exit(2); }
}
string decimal(W value) {
    require(value >= 0, "negative result");
    string out;
    do { out += char('0' + value % 10); value /= 10; } while (value);
    reverse(out.begin(), out.end());
    return out;
}
struct Ratio { W num = 0, den = 1; };
ostream& operator<<(ostream& out, Ratio r) {
    return out << decimal(r.num) << '/' << decimal(r.den);
}
// Compare nonnegative rationals by continued fractions, without cross products.
bool less_ratio(Ratio a, Ratio b) {
    bool reverse_order = false;
    for (;;) {
        W q = a.num / a.den, r = b.num / b.den;
        if (q != r) return reverse_order ? q > r : q < r;
        W x = a.num % a.den, y = b.num % b.den;
        if (!x || !y) return reverse_order ? x > y : x < y;
        a = {a.den, x};
        b = {b.den, y};
        reverse_order = !reverse_order;
    }
}
template<class T>T ceildiv(T a,T b){return a/b+(a%b>0);}
struct Vertex{int x,y,t;};
struct Pivot{
    Triple x,y,t;
    int d;
};
struct Cell{
    int low,high,x0,r1;
    Vertex v[4];
};
struct Field{
    int p = 1, a0 = 0, b0 = 0, seeds = 0;
    int x0[K][K]{}, r1[K][K]{}, t[K+1][K+1]{};
    I mass = 0, limit = 0;
    Cell a[2][K][K];
    void load(const string& name) {
        ifstream in(name);
        string header, extra;
        require(bool(getline(in, header)), "missing input header");
        istringstream h(header);
        int size;
        require(bool(h >> size) && size == K, "grid size must be 96");
        bool legacy = (h >> ws).eof();
        if (!legacy) {
            I input_scale, clock_scale;
            require(bool(h >> p >> a0 >> b0 >> seeds >> input_scale >> clock_scale)
                    && !(h >> extra), "header must have seven integers");
            require(input_scale == scale && clock_scale == unit, "unexpected scales");
        }
        require(seeds == 0 ? p == 1 : p >= 2 && seeds >= 1 && seeds < p
                && gcd(I(a0), I(b0)) == 1 && a0 % p && b0 % p, "invalid coset");
        auto read_density = [&](auto& field) {
            for (auto& row : field) for (int& value : row) {
                require(bool(in >> value) && value >= 0 && value <= 12 * scale,
                        "invalid density");
            }
        };
        if (!legacy) read_density(x0);
        read_density(r1);
        for (auto& row : t) for (int& value : row)
            require(bool(in >> value) && abs(I(value)) <= 3000000, "invalid clock");
        require(!(in >> extra), "trailing table data");
        I peak = 0, sum0 = 0;
        for (int i=0; i<K; ++i) for (int j=0; j<K; ++j) {
            require(x0[i][j] == x0[j][i] && r1[i][j] == r1[j][i], "density symmetry");
            I v = I(x0[i][j]) + r1[i][j];
            peak = max(peak, v);
            sum0 += x0[i][j];
            mass += v;
        }
        require(seeds ? sum0 > 0 : sum0 == 0, "invalid Stage 0 mass");
        limit = ceildiv(peak, scale) * unit;
        require(limit >= unit && limit <= 12 * unit, "invalid peak density");
        for (int i=0; i<=K; ++i) for (int j=0; j<=K; ++j)
            require(t[i][j] == t[j][i], "clock symmetry");
        for(int f=0;f<=1;f++)for(int i=0;i<K;i++)for(int j=0;j<K;j++){
            auto &c=a[f][i][f?K-1-j:j];
            c.x0=x0[i][j]; c.r1=r1[i][j];
            c.high=-3000001;c.low=3000001;
            for(int r=0;r<4;r++){
                int x=i+(r==1||r==2),y=j+(r>=2);
                c.v[r]={x,f?K-y:y,t[x][y]};
                c.high=max(c.high,t[x][y]);c.low=min(c.low,t[x][y]);
            }
            for(int r:{0,2})require(c.v[r].t!=c.v[r+1].t||c.v[r].t!=c.v[(r+2)%4].t,"flat triangle");
        }
    }
    Pivot get(int i,int j,int u,int d)const{
        Pivot p;p.d=d;
        for(int s=0;s<3;s++){
            int x=i+(u==0?s>0:s==0),y=j+(u==0?s==2:s<2);
            int a=min(x/d,K-1),b=min(y/d,K-1);
            I l=x-a*d,r=y-b*d;
            p.x[s]=x;p.y[s]=y;
            p.t[s]=(d-max(l,r))*t[a][b]+min(l,r)*t[a+1][b+1]+(l>=r?(l-r)*t[a+1][b]:(r-l)*t[a][b+1]);
        }
        return p;
    }
};
Field F;
struct Add {I a[3]={},b[3]={};};
struct Bound{
    I a,b;Triple u; // a*D*dx + b*D*dy <= u
};
struct Arc {I a,b; Triple u;};
using Bin = array<Triple,2>;
using Corners = array<array<I,K+1>,K+1>;
using Scores = array<Triple,3>; // Stage 0, Stage 1 balanced and Stage 1 monochromatic

void add_corners(Corners& corners, int x, int y, I rho) {
    corners[x+1][y]+=rho; corners[x+1][y+1]-=rho;
    corners[x][y]-=rho;   corners[x][y+1]+=rho;
}
struct CornerEntry { int x,y; I c; };
struct ClockCorner {
    int x,y;
    array<int,4> threshold{}, value{};
    int size=0;
    I at(I clock) const {
        int j=size-1;
        while (j>=0 && clock<threshold[j]) --j;
        return j>=0 ? value[j] : 0;
    }
};
struct CutCell { int x,y; const Cell* cell; };
struct ChartData {
    vector<CornerEntry> full0;
    array<vector<ClockCorner>,2> early;
    vector<CutCell> cuts;
    vector<int> max_high;

    void build_cut_tree(size_t node, size_t lo, size_t hi) {
        if (hi-lo==1) { max_high[node]=cuts[lo].cell->high; return; }
        size_t mid=(lo+hi)/2;
        build_cut_tree(2*node,lo,mid);
        build_cut_tree(2*node+1,mid,hi);
        max_high[node]=max(max_high[2*node],max_high[2*node+1]);
    }

    template<class Emit>
    void straddlers(size_t node, size_t lo, size_t hi, I low, I high, const Emit& emit) const {
        if (lo==hi || cuts[lo].cell->low>high || max_high[node]<=low) return;
        if (hi-lo==1) { emit(cuts[lo]); return; }
        size_t mid=(lo+hi)/2;
        straddlers(2*node,lo,mid,low,high,emit);
        straddlers(2*node+1,mid,hi,low,high,emit);
    }
};
array<ChartData,2> charts;

I floor_div(I a,I b) {
    return a/b-(a%b<0);
}
// Exact unsigned division by a known denominator. The reciprocal product
// overestimates floor division by at most one. Only the precomputation divides.
struct CeilReciprocal {
    U divisor=1, reciprocal=0;
    explicit CeilReciprocal(U d=1):divisor(d),reciprocal(d>1 ? numeric_limits<U>::max()/d+1 : 0) {}
    I operator()(I value) const {
        if (!value || divisor==1) return value;
        U x=U(value)-1;
        U q=U((__uint128_t(x)*reciprocal)>>64);
        return I(q+1-(q*divisor>x));
    }
};
struct Solver{
    int n, d;
    vector<Add> inc;
    vector<Bin> mov0, mov1, mov_full0;
    vector<CeilReciprocal> bin_div, quadratic_div;
    explicit Solver(int n):n(n),d(0),inc(n+2),mov0(n),mov1(n),mov_full0(n),
        bin_div(n+1),quadratic_div(n) {
        for (int j=1; j<n; ++j) quadratic_div[j]=CeilReciprocal(3*U(j));
    }
    // Add slope/intercept terms for the positive hinges at vertices, or a common tangent of a negative hinge on a bin.
    template<class CornersList, class Weight>
    void rect(const Pivot &p, const CornersList& corners, const Weight& weight, vector<Bin>& mov){
        fill(inc.begin(),inc.end(),Add{});
        for (const auto& corner : corners) {
            int x=corner.x, y=corner.y;
            I c=weight(corner);
            if(!c)continue;
            I a[3],b[3];
            for(int i=0;i<3;i++){a[i]=I(x)*d-p.x[i];b[i]=(p.y[i]-I(y)*d)*n;}
            if(c>0){
                for(int i=0;i<3;i++){
                    int l=1,r=n+1;
                    if (a[i]>0) {
                        if (b[i]<=-a[i]*n) continue;
                        if (b[i]<0) l=int(1-b[i]/a[i]);
                    } else {
                        if (b[i]<=0) continue;
                        if (a[i]<0 && b[i]<-a[i]*n) r=int(ceildiv<I>(b[i],-a[i]));
                    }
                    if(l>=r)continue;
                    inc[l].a[i]+=a[i]*c;inc[l].b[i]+=b[i]*c;
                    inc[r].a[i]-=a[i]*c;inc[r].b[i]-=b[i]*c;
                }
            }else{
                I A=a[0]+a[1]+a[2],B=b[0]+b[1]+b[2];
                // Same tangent on both ends of each bin. Use a separate array of bin changes.
                int l=1,r=n;
                if (A>0) {
                    if (2*B+(2*n-1)*A<0) continue;
                    if (2*B+3*A<0) l=int(ceildiv<I>(-2*B-A,2*A));
                } else if (A<0) {
                    if (2*B+3*A<=0) continue;
                    if (2*B+(2*n-1)*A<=0) r=int(ceildiv<I>(2*B+A,-2*A));
                } else if (B<=0) continue;
                if(l>=r)continue;
                for(int i=0;i<3;i++){
                    inc[l].a[i]+=a[i]*c;inc[l].b[i]+=b[i]*c;
                    inc[r].a[i]-=a[i]*c;inc[r].b[i]-=b[i]*c;
                    // inc represents endpoint indices [l,r). Right values need the tangent of the bin to their left.
                    if(l>1)mov[l-1][1][i]-=(l*a[i]+b[i])*c*R;
                    mov[r-1][1][i]+=(r*a[i]+b[i])*c*R;
                }
            }
        }
        Add z;
        for(int j=1;j<=n;j++)for(int i=0;i<3;i++){
            z.a[i]+=inc[j].a[i];z.b[i]+=inc[j].b[i];
            I val=(z.a[i]*j+z.b[i])*R;
            if(j<n)mov[j][0][i]+=val;
            if(j>1)mov[j-1][1][i]+=val;
        }
    }
    // Always round an upper bound upward. Denominators have fixed sign.
    inline I narrow(W z){
        require(z>-(W(1)<<56)&&z<(W(1)<<56),"ratio overflow");
        return I(z);
    }

    // The three geometric faces have coefficients in {-1,0,1}.
    // Compute all six endpoint bounds for an arc together.
    template<bool Init> inline void apply(const Arc &v,I j,I (&tmp)[2][3]){
        I A=v.a*n,B=v.b;
        auto set=[&](int e,int i,I x){
            if constexpr(Init) tmp[e][i]=x;
            else tmp[e][i]+=x;
        };
        if(B==0 || A==0){
            for(int i=0;i<3;i++){
                I u=v.u[i]*R;
                if(v.a==1&&B==0){set(0,i,u*j);set(1,i,u*(j+1));}
                else if(A==0){
                    I val=B==1?u*n:ceildiv<I>(u*n,B);
                    set(0,i,val);set(1,i,val);
                }else{
                    set(0,i,ceildiv<I>(u*j,v.a));
                    set(1,i,ceildiv<I>(u*(j+1),v.a));
                }
            }
            return;
        }
        I z=2*j+1,h=2*A+B*z;
        for(int e=0;e<2;e++){
            I t=j+e,den=A+B*t;
            if(abs(v.a)==1 && abs(B)==1){
                I numer=I(n)*R*(4*A*t+B*z*z),denom=h*h;
                for(int i=0;i<3;i++){
                    I u=v.u[i];
                    if(!u)set(e,i,0);
                    else if((A>0)==(B>0)?u>0:u<0){
                        if(abs(u)<=12000)set(e,i,ceildiv<I>(u*numer,denom));
                        else set(e,i,narrow(ceildiv<W>(W(u)*numer,denom)));
                    }else set(e,i,ceildiv<I>(u*t*n*R,den));
                }
            }else{
                W numer=W(n)*R*(W(4)*A*t+W(B)*z*z),denom=W(h)*h;
                for(int i=0;i<3;i++){
                    I u=v.u[i];
                    if(!u)set(e,i,0);
                    else if((A>0)==(B>0)?u>0:u<0)set(e,i,narrow(ceildiv<W>(u*numer,denom)));
                    else set(e,i,narrow(ceildiv<W>(W(u)*t*n*R,W(den))));
                }
            }
        }
    }
    void cut(const Pivot &p,const Cell& c,int s,int flip,int lo,int hi,I early0,I early1){
        const Vertex *v[3]={&c.v[s],&c.v[s+1],&c.v[(s+2)%4]};
        auto &q=*v[0];auto &r=*v[1];auto &w=*v[2];
        if(min({q.t,r.t,w.t})*I(d)>=max({p.t[0],p.t[1],p.t[2]}))return;
        Bound edge[4];
        for(int l=0;l<3;l++){
            auto &m=*v[l];auto &b=*v[(l+1)%3];
            I a1=b.y-m.y,a2=m.x-b.x;
            if(flip){a1=-a1;a2=-a2;}
            edge[l].a=a1;edge[l].b=a2;
            for(int i=0;i<3;i++)edge[l].u[i]=a1*(I(m.x)*d-p.x[i])+a2*(I(m.y)*d-p.y[i]);
        }
        I A=I(r.t-q.t)*(r.x-q.x),B=I(w.t-r.t)*(w.y-r.y);
        edge[3].a=A;edge[3].b=B;
        for(int i=0;i<3;i++)edge[3].u[i]=p.t[i]-q.t*I(d)+A*(I(q.x)*d-p.x[i])+B*(I(q.y)*d-p.y[i]);
        I total[4];
        for(int l=0;l<4;l++)total[l]=edge[l].u[0]+edge[l].u[1]+edge[l].u[2];
        I intercept[4];
        for (int l=0; l<4; ++l) {
            intercept[l]=edge[l].a*n;
        }
        struct Choice { int top=-1,bot=-1,signs=0; };
        auto choose=[&](int j) {
            Choice c;
            I upper=0,lower=0;
            for (int l=0; l<4; ++l) {
                I e0=intercept[l]+edge[l].b*j,e1=e0+edge[l].b;
                if (e0>0 && e1>0) {
                    c.signs |= 1<<(2*l);
                    I mid=e0+e1;
                    if (c.top<0 || total[l]*upper<total[c.top]*mid) {
                        upper=mid;
                        c.top=l;
                    }
                } else if (e0<0 && e1<0) {
                    c.signs |= 2<<(2*l);
                    I mid=-e0-e1;
                    if (c.bot<0 || total[l]*lower<total[c.bot]*mid) {
                        lower=mid;
                        c.bot=l;
                    }
                }
            }
            return c;
        };
        auto empty=[&](int top,int bot,int j) {
            const Bound& a=edge[top];
            const Bound& b=edge[bot];
            I va=intercept[top]+a.b*j,vb=-intercept[bot]-b.b*j;
            for (int i=0; i<3; ++i) {
                // At most one of the two sides is a clock plane.
                I g=a.u[i]*vb+b.u[i]*va;
                if (g>0 || g-a.u[i]*b.b+b.u[i]*a.b>0) return false;
            }
            return true;
        };
        for (int j=lo; j<hi;) {
            auto [top,bot,signs]=choose(j);
            int end=j+1;
            // With fixed signs, a face wins by affine comparisons in j.
            // Each sign class and each tie-broken comparison holds on an
            // interval, so the current choice has a contiguous run of bins.
            if (hi-j>5) {
                auto same=[&](int q) {
                    auto far=choose(q);
                    return far.top==top && far.bot==bot && far.signs==signs;
                };
                if (same(hi-1)) end=hi;
                else {
                    int left=j, right=hi-1;
                    while (left+1<right) {
                        int mid=(left+right)/2;
                        if (same(mid)) left=mid; else right=mid;
                    }
                    end=right;
                }
            }
            if (top<0 || bot<0) {
                // If an edge is parallel at a bin endpoint use the bounding square instead.
                for (;j<end;++j) for (int e=0;e<2;e++) for (int i=0;i<3;i++) {
                    I len=I(d)*(j+e)*R;
                    if (early0) mov0[j][e][i]+=len*early0;
                    if (early1) mov1[j][e][i]+=len*early1;
                }
                continue;
            }
            // Cross-multiplied emptiness is affine in slope at each pivot vertex.
            if (end>j+1 && empty(top,bot,j) && empty(top,bot,end-1)) {
                j=end;
                continue;
            }
            Arc a={edge[top].a,edge[top].b,edge[top].u};
            Arc b={-edge[bot].a,-edge[bot].b,edge[bot].u};
            for (; j<end; ++j) {
                if (empty(top,bot,j)) continue;
                I tmp[2][3]; I sum=0;
                apply<true>(a,j,tmp);apply<false>(b,j,tmp);
                for(int e=0;e<2;e++)for(int i=0;i<3;i++){
                    tmp[e][i]=max<I>(0,tmp[e][i]);sum+=tmp[e][i];
                }
                bool use_square = sum > I(3)*d*(2*j+1)*R;
                for(int e=0;e<2;e++)for(int i=0;i<3;i++) {
                    I len = use_square ? I(d)*(j+e)*R : tmp[e][i];
                    if (early0) mov0[j][e][i] += len*early0;
                    if (early1) mov1[j][e][i] += len*early1;
                }
            }
        }
    }

    void integrate(const vector<Bin>& causal, const vector<Bin>* full, I zero,
                   Triple& result) const {
        I small = ceildiv(zero*unit, K*scale);
        for (I& value : result) value += small*small;
        I cap = F.limit * F.limit;
        for (int j=1; j<n; ++j) {
            Triple add{};
            I total = 0;
            for (int i=0; i<3; ++i) {
                I v[2];
                for (int e=0; e<2; ++e) {
                    I z = causal[j][e][i] + (full ? (*full)[j][e][i] : 0);
                    require(z >= 0, "negative upper envelope");
                    v[e] = z <= 800000000000000000LL ? bin_div[j+e](z*10) : 3*F.limit;
                }
                I a = v[0], b = v[1];
                if (max(a,b) > 2*F.limit) { total = 4*cap; break; }
                add[i] = ceildiv(a*a+a*b+b*b, I(3))
                       + quadratic_div[j](max<I>(0,b-a)*b);
                total += add[i];
            }
            // Choose the same bound at all vertices to preserve convexity.
            if (total > 3*cap) add.fill(cap);
            for (int i=0; i<3; ++i) result[i] += add[i];
        }
    }

    void chart(Pivot p, int flip, int mask, Scores& result) {
        if (flip) for (I& y : p.y) y = K*d-y;
        I low = *min_element(p.t.begin(),p.t.end());
        I high = *max_element(p.t.begin(),p.t.end());
        I xl = *min_element(p.x.begin(),p.x.end());
        I yl = *min_element(p.y.begin(),p.y.end());
        const bool stage0 = mask & 1, stage1 = mask & 2;
        if (stage0) fill(mov0.begin(),mov0.end(),Bin{});
        if (stage1) {
            fill(mov1.begin(),mov1.end(),Bin{});
            if (F.seeds) fill(mov_full0.begin(),mov_full0.end(),Bin{});
        }

        Triple zero{};
        I low_tick=floor_div(low,d), high_tick=floor_div(high-1,d);
        I dn=I(d)*n;
        int row_lo=int(max<I>(0,ceildiv(yl*n-K*d,dn)-1));
        int row_hi=int(min<I>(K-1,floor_div((yl+1)*n+K*d,dn)));
        for (int x=0; x<K; ++x) {
            Triple mx{};
            for (int y=row_lo; y<=row_hi; ++y) {
                const Cell& c=F.a[flip][x][y];
                bool early=c.low<=high_tick;
                if (stage0 && early) mx[0]=max<I>(mx[0],c.x0);
                if (stage1) {
                    I early1=early ? c.r1 : 0;
                    mx[1]=max(mx[1],c.x0+early1);
                    mx[2]=max(mx[2],early1);
                }
            }
            for (int i=0; i<3; ++i) zero[i]+=mx[i];
        }

        const ChartData& data=charts[flip];
        data.straddlers(1,0,data.cuts.size(),low_tick,high_tick,[&](const CutCell& item) {
                auto [x,y,cell]=item;
                const Cell& c=*cell;
                I early0=stage0 ? c.x0 : 0, early1=stage1 ? c.r1 : 0;
                if (!(early0 || early1)) return;
                I a=I(x)*d-xl-1, b=I(x+1)*d-xl, f=I(y)*d-yl-1, g=I(y+1)*d-yl;
                int j0=1,j1=n;
                if (b<=0) { swap(a,b); a=-a; b=-b; swap(f,g); f=-f; g=-g; }
                // The projected cell and pivot rectangles must meet at some slope in the bin.
                if (b>0) j0=max(1,int(clamp<I>(f*n/b,0,n)));
                if (b==0 && f>0) return;
                if (a>0) j1=min(n,int(clamp<I>(g*n/a,-1,n))+1);
                if (a<0) j0=max(j0,int(clamp<I>(g*n/a,0,n)));
                if (a==0 && g<0) return;
                if (j0>=j1) return;
                cut(p,c,0,flip,j0,j1,early0,early1);
                cut(p,c,2,flip,j0,j1,early0,early1);
        });
        auto weight=[&](const ClockCorner& c) { return c.at(low_tick); };
        if (stage0) {
            rect(p,data.early[0],weight,mov0);
            integrate(mov0,nullptr,zero[0],result[0]);
        }
        if (stage1) {
            rect(p,data.early[1],weight,mov1);
            if (F.seeds) {
                rect(p,data.full0,[](const CornerEntry& c) { return c.c; },mov_full0);
                integrate(mov1,&mov_full0,zero[1],result[1]);
                integrate(mov1,nullptr,zero[2],result[2]);
            } else {
                integrate(mov1,nullptr,zero[1],result[1]);
            }
        }
    }

    Scores eval(Pivot p, int mask) {
        if (d!=p.d) {
            d=p.d;
            for (int j=1; j<=n; ++j) bin_div[j]=CeilReciprocal(U(j)*d*K*R);
        }
        Scores res{};
        for (int transpose=0; transpose<2; ++transpose) {
            chart(p,0,mask,res);
            chart(p,1,mask,res);
            swap(p.x,p.y);
        }
        return res;
    }
};

struct Node { int x,y,u,mask; };
using Clock = chrono::steady_clock;

W maximum(const Triple& a) { return *max_element(a.begin(),a.end()); }

array<Ratio,2> blocking_bounds(const Scores& res, int n, int mask) {
    W factor = W(n)*unit*unit*unit;
    if (!F.seeds) return {{{}, {303964 * maximum(res[1]), factor}}};
    W p = F.p, k = F.seeds, other = p-k;
    W value = 0;
    if (mask & 2)
        for (int i=0; i<3; ++i)
            value = max(value,p*other*other*res[1][i]+p*p*res[2][i]);
    return {{{303964*p*(p+k*k)*maximum(res[0]), k*k*(p+1)*factor},
             {303964*value, (p+1)*other*other*factor}}};
}

struct Direction { int a,b; };
using Loads = array<I,3>; // x0, r1, x0+r1
struct Line { Direction dir{}; int q = 0; Ratio parameter{}; };

bool mono(Direction d) {
    return F.seeds && (I(F.a0)*d.a + I(F.b0)*d.b) % F.p == 0;
}
vector<Direction> directions(int height) {
    vector<Direction> result{{1,0},{0,1}};
    for (int a=1; a<=height; ++a)
        for (int b=-height; b<=height; ++b)
            if (b && gcd(a,b)==1) result.push_back({a,b});
    return result;
}

array<Corners,2> line0, line1;
void prepare_corners() {
    for (int flip=0; flip<2; ++flip) {
        ChartData& data=charts[flip];
        for (int x=0; x<K; ++x) for (int y=0; y<K; ++y) {
            const Cell& c=F.a[flip][x][y];
            if (c.x0 || c.r1) data.cuts.push_back({x,y,&c});
            add_corners(line0[flip],x,y,c.x0);
            add_corners(line1[flip],x,y,c.r1);
        }
        stable_sort(data.cuts.begin(),data.cuts.end(),[](CutCell a,CutCell b) {
            return a.cell->low<b.cell->low;
        });
        data.max_high.resize(4*data.cuts.size());
        if (!data.cuts.empty()) data.build_cut_tree(1,0,data.cuts.size());

        // A whole cell contributes to a corner exactly when its highest clock
        // is no later than the earliest clock of the pivot triangle.
        for (int x=0; x<=K; ++x) for (int y=0; y<=K; ++y) {
            if (I c=line0[flip][x][y]) data.full0.push_back({x,y,c});
            struct Event { int t, delta[2]; };
            array<Event,4> events{};
            int count=0;
            for (int i=max(0,x-1); i<min(K,x+1); ++i)
                for (int j=max(0,y-1); j<min(K,y+1); ++j) {
                    const Cell& cell=F.a[flip][i][j];
                    if (!(cell.x0 || cell.r1)) continue;
                    int sign=(x-i==y-j) ? -1 : 1;
                    Event event{cell.high,{sign*cell.x0,sign*cell.r1}};
                    int k=count++;
                    while (k>0 && event.t<events[k-1].t) {
                        events[k]=events[k-1];
                        --k;
                    }
                    events[k]=event;
                }
            for (int f=0; f<2; ++f) {
                ClockCorner corner{};
                corner.x=x;
                corner.y=y;
                int sum=0;
                for (int i=0; i<count;) {
                    int t=events[i].t, delta=0;
                    do { delta+=events[i++].delta[f]; } while (i<count && events[i].t==t);
                    if (!delta) continue;
                    corner.threshold[corner.size]=t;
                    sum+=delta;
                    corner.value[corner.size++]=sum;
                }
                if (corner.size) data.early[f].push_back(corner);
            }
        }
    }
}

// Emit all offsets at which a line crosses a grid vertex. The parameter is
// Euclidean arclength divided by the primitive direction's Euclidean norm.
// For nonaxial lines the knot loads are sums of four hinges per cell:
// (+,-,-,+) at its offset rectangle's differences a*y - |b|*x.
template<class Emit>
void line_cells(Direction d, const Emit& emit) {
    auto [a,b] = d;
    if (a==0 || b==0) {
        for (int q=0; q<K; ++q) {
            I sum0=0, sum1=0;
            for (int j=0; j<K; ++j) {
                int x=a==0 ? q : j, y=a==0 ? j : q;
                sum0 += F.x0[x][y]; sum1 += F.r1[x][y];
            }
            emit(q, Loads{sum0,sum1,sum0+sum1}, I(K)*scale);
        }
        return;
    }
    int abs_b=abs(b), flip=b<0, first=-abs_b*K, last=a*K;
    vector<array<I,2>> events(last-first+1);
    for (int x=0; x<=K; ++x) for (int y=0; y<=K; ++y) {
        auto& event=events[a*y-abs_b*x-first];
        event[0] += line0[flip][x][y];
        event[1] += line1[flip][x][y];
    }
    I slope0=0, slope1=0, sum0=0, sum1=0, den=I(K)*scale*a*abs_b;
    for (int q=first; q<=last; ++q) {
        require(sum0>=0 && sum1>=0,"negative line load");
        emit(flip ? a*K-q : q, Loads{sum0,sum1,sum0+sum1}, den);
        const auto& event=events[q-first];
        slope0 += event[0]; slope1 += event[1];
        sum0 += slope0; sum1 += slope1;
    }
}

Ratio line_value(Line line, int field) {
    Ratio r=line.parameter;
    if (field<2) { r.num*=F.p; r.den*=field==0 ? F.seeds : F.p-F.seeds; }
    return r;
}

void update_line(Line& current, Line next) {
    if ((!current.dir.a && !current.dir.b) || less_ratio(current.parameter,next.parameter))
        current=next;
}

void print_line(const char* label, int field, Line line) {
    cout << label << ' ' << field << ' ' << line.dir.a << ' ' << line.dir.b
         << ' ' << line.q << ' ' << line_value(line,field) << '\n';
}

bool verify_lines(bool heads_only) {
    array<Line,3> best{};
    const int h_bal=8, h_mon=40;
    auto collect = [&](Direction d, int first_field, int end_field) {
        array<Line,3> heads{};
        line_cells(d,[&](int q, const Loads& sum, I den) {
            for (int f=first_field; f<end_field; ++f)
                if ((!heads[f].dir.a && !heads[f].dir.b) || sum[f]>heads[f].parameter.num)
                    heads[f]={d,q,{sum[f],den}};
        });
        for (int f=first_field; f<end_field; ++f)
            update_line(best[f],heads[f]);
    };
    for (Direction d : directions(F.seeds ? h_mon : h_bal)) {
        if (mono(d)) collect(d,0,2);
        else if (max(d.a,abs(d.b))<=h_bal) collect(d,2,3);
    }
    Ratio upper{}, cap{2,1};
    bool ok=true;
    for (int f=0; f<3; ++f) if (best[f].dir.a || best[f].dir.b) {
        print_line("line_head",f,best[f]);
        Ratio r=line_value(best[f],f);
        if (less_ratio(upper,r)) upper=r;
        ok &= less_ratio(r,cap);
    }
    if (heads_only) return ok;
    if (!ok) {
        cout << "LINE_FAIL measured_" << "load " << upper << '\n';
        return false;
    }
    Loads sums{};
    for (int x=0; x<K; ++x) {
        Loads mx{};
        for (int y=0; y<K; ++y) {
            I a=F.x0[x][y], b=F.r1[x][y];
            mx[0]=max(mx[0],a); mx[1]=max(mx[1],b); mx[2]=max(mx[2],a+b);
        }
        for (int f=0; f<3; ++f) sums[f]+=mx[f];
    }
    for (int f=F.seeds ? 0 : 2; f<3; ++f) {
        I den=I(K)*scale*((f==2 ? h_bal : h_mon)+1);
        Ratio tail=line_value({{1,0},0,{sums[f],den}},f);
        cout << "line_tail " << f << ' ' << tail << '\n';
        if (less_ratio(upper,tail)) upper=tail;
    }
    if (!less_ratio(upper,cap)) {
        cout << "LINE_INCOMPLETE upper_load " << upper << '\n';
        return false;
    }
    cout << "line_ub " << upper << '\n';
    return true;
}

int parse_int(const string& text) {
    int value;
    auto end=text.data()+text.size();
    auto parsed=from_chars(text.data(),end,value);
    require(parsed.ec==errc{} && parsed.ptr==end,"invalid integer argument");
    return value;
}
void show_elapsed(Clock::time_point start) {
    cout << "elapsed_ns " << chrono::duration_cast<chrono::nanoseconds>(Clock::now()-start).count()
         << '\n';
}

struct Refinement {
    int d, n, last_done=0;
    I total=0, leaves=0;
    array<Ratio,2> worst{}, unaccepted{};
    vector<Node> jobs, next;
    size_t offset=0;
    array<I,2> unresolved{};
    U digest=0, stage_digest=0;
    I level_ns=0;
    bool complete=false;

    Refinement(int d,int n):d(d),n(n) {}
};

struct RefinementOptions {
    vector<int> schedule;
    string input, output;
    int budget_ms=0, batch=0;
    bool pilot=false;
};

int next_n(int d,int n,int start_d,const vector<int>& schedule) {
    size_t level=1;
    for (int x=start_d; x<d; x*=2) ++level;
    return level<schedule.size() ? schedule[level] : min(16384,2*n);
}

Ratio read_ratio(istream& in) {
    string token;
    require(bool(in>>token),"missing checkpoint ratio");
    size_t slash=token.find('/');
    require(slash>0 && slash+1<token.size() && slash!=string::npos,"invalid checkpoint ratio");
    auto parse=[&](size_t begin,size_t end) {
        W value=0;
        for (size_t i=begin; i<end; ++i) {
            require(token[i]>='0' && token[i]<='9',"invalid checkpoint integer");
            value=value*10+(token[i]-'0');
        }
        return value;
    };
    Ratio ratio{parse(0,slash),parse(slash+1,token.size())};
    require(ratio.den>0,"zero checkpoint denominator");
    return ratio;
}

// A checkpoint is a local cache of previously executed proof steps. Bind it to
// the complete numeric table, exact schedule and verifier checkpoint version.
template<class Part>
void checkpoint_input(Part&& part) {
    part(F.p); part(F.a0); part(F.b0); part(F.seeds);
    for (const auto& row:F.x0) for (int v:row) part(v);
    for (const auto& row:F.r1) for (int v:row) part(v);
    for (const auto& row:F.t) for (int v:row) part(v);
}

void save_checkpoint(const RefinementOptions& options,const Refinement& state,int start_d,int start_n) {
    if (options.output.empty()) return;
    string temporary=options.output+".tmp."+to_string(getpid());
    ofstream out(temporary);
    require(bool(out),"cannot create checkpoint");
    out << "M83-checkpoint-2 " << start_d << ' ' << start_n << ' ' << options.schedule.size() << '\n';
    for (int n:options.schedule) out << n << ' ';
    out << '\n';
    checkpoint_input([&](int value){ out << value << ' '; });
    out << '\n' << state.d << ' ' << state.n << ' ' << state.last_done << ' ' << state.total
        << ' ' << state.leaves << ' ' << state.offset << ' ' << state.digest << ' ' << state.stage_digest
        << ' ' << state.unresolved[0] << ' ' << state.unresolved[1] << ' ' << state.level_ns
        << ' ' << state.complete << '\n';
    out << state.worst[0] << ' ' << state.worst[1] << ' ' << state.unaccepted[0]
        << ' ' << state.unaccepted[1] << '\n';
    auto nodes=[&](const vector<Node>& jobs) {
        out << jobs.size() << '\n';
        for (auto [x,y,u,mask]:jobs) out << x << ' ' << y << ' ' << u << ' ' << mask << '\n';
    };
    nodes(state.jobs);
    nodes(state.next);
    out << "END\n";
    out.close();
    require(bool(out),"cannot write checkpoint");
    require(rename(temporary.c_str(),options.output.c_str())==0,"cannot commit checkpoint");
}

Refinement load_checkpoint(const RefinementOptions& options,int start_d,int start_n) {
    ifstream in(options.input);
    string label;
    int d,n;
    size_t count;
    require(bool(in>>label>>d>>n>>count) && label=="M83-checkpoint-2"
            && d==start_d && n==start_n && count==options.schedule.size(),"checkpoint schedule mismatch");
    for (int value:options.schedule) {
        int read;
        require(bool(in>>read) && read==value,"checkpoint schedule mismatch");
    }
    checkpoint_input([&](int value){
        int read;
        require(bool(in>>read) && read==value,"checkpoint input table mismatch");
    });
    Refinement state(0,0);
    require(bool(in>>state.d>>state.n>>state.last_done>>state.total>>state.leaves>>state.offset
                 >>state.digest>>state.stage_digest>>state.unresolved[0]>>state.unresolved[1]
                 >>state.level_ns>>state.complete),"invalid checkpoint state");
    int expected_d=start_d, expected_n=start_n;
    while (expected_d<state.d && expected_d<=8192) {
        expected_n=next_n(expected_d,expected_n,start_d,options.schedule);
        expected_d*=2;
    }
    require(state.d==expected_d && state.d<=16384 && state.n==expected_n
            && state.total>=0 && state.leaves>=0 && state.leaves<=state.total
            && state.level_ns>=0 && state.unresolved[0]>=0 && state.unresolved[1]>=0,
            "invalid checkpoint level");
    require(state.last_done==(state.complete ? state.d : state.d==start_d ? 0 : state.d/2),
            "invalid checkpoint depth");
    for (auto& r:state.worst) {
        r=read_ratio(in);
        require(r.num<r.den,"invalid accepted checkpoint bound");
    }
    for (auto& r:state.unaccepted) r=read_ratio(in);
    int mask=F.seeds ? 3 : 2;
    auto nodes=[&](vector<Node>& jobs,int depth) {
        I size;
        require(bool(in>>size) && size>=0 && size<1000000000,"invalid checkpoint job count");
        jobs.reserve(size);
        for (I i=0; i<size; ++i) {
            Node node;
            require(bool(in>>node.x>>node.y>>node.u>>node.mask) && node.x>=0 && node.x<K*depth
                    && node.y>=node.x && node.y<K*depth && (node.u==1 || (node.u==0 && node.y>node.x))
                    && node.mask>0 && (node.mask&mask)==node.mask,"invalid checkpoint triangle");
            jobs.push_back(node);
        }
    };
    nodes(state.jobs,state.d);
    nodes(state.next,2*state.d);
    require(bool(in>>label) && label=="END" && !(in>>label),"truncated checkpoint");
    require(state.offset<=state.jobs.size() && state.next.size()%4==0
            && state.next.size()/4<=state.offset && state.total>=I(state.offset)
            && (state.complete==state.jobs.empty()),"inconsistent checkpoint progress");
    I roots=I(K)*start_d*K*start_d;
    I pending=I(state.jobs.size()-state.offset)+I(state.next.size());
    // Each processed node is a leaf or introduces exactly four children.
    require(roots + 4*(state.total-state.leaves)==state.total+pending,
            "inconsistent checkpoint tree counts");
    return state;
}

string fixed_milli(I thousandths) {
    string digits=to_string(thousandths%1000);
    return to_string(thousandths/1000)+"."+string(3-digits.size(),'0')+digits;
}

volatile sig_atomic_t interrupted=0;
void mark_interrupted(int) { interrupted=1; }

int causal(int nt,int d,int n,int last,int sample_count,const RefinementOptions& options) {
    const int start_d=d, start_n=n;
    Refinement state(d,n);
    if (!options.input.empty()) {
        state=load_checkpoint(options,start_d,start_n);
        cout << "resumed D " << state.d << " processed " << state.offset
             << '/' << state.jobs.size() << " total " << state.total << endl;
    } else {
        int mask=F.seeds ? 3 : 2;
        I total_roots=I(K)*d*K*d;
        require(sample_count<=total_roots,"too many sample triangles");
        state.jobs.reserve(sample_count ? sample_count : total_roots);
        I index=0, sample_index=0;
        for (int x=0; x<K*d; ++x) for (int y=x; y<K*d; ++y)
            for (int u=(x==y); u<2; ++u) {
                if (!sample_count || index==sample_index*total_roots/sample_count) {
                    state.jobs.push_back({x,y,u,mask});
                    if (sample_count) ++sample_index;
                }
                ++index;
            }
    }

    auto start=Clock::now();
    auto expired=[&] {
        return interrupted || (options.budget_ms &&
               Clock::now()-start>=chrono::milliseconds(options.budget_ms));
    };
    auto summary=[&](I remaining) {
        cout << "triangles " << state.total << " leaves " << state.leaves << " max_D "
             << state.last_done << " remaining " << remaining << " K0_accepted_ub " << state.worst[0]
             << " K1_accepted_ub " << state.worst[1] << '\n';
        show_elapsed(start);
    };
    while (!state.complete && state.d<=last) {
        auto& jobs=state.jobs;
        require(jobs.size()<1000000000ULL,"too many triangles");
        cout << "D " << state.d << " N " << state.n << " count " << jobs.size() << endl;
        // Use one team for a level. Batch only when a wall budget requires safe
        // points inside the level, or when explicitly requested for testing.
        const size_t batch=options.batch ? options.batch :
            options.budget_ms ? size_t(64*nt) : min<size_t>(4096,jobs.size());
        struct Result { array<Ratio,2> bounds; U legacy, all; };
        while (state.offset<jobs.size()) {
            if (expired()) {
                save_checkpoint(options,state,start_d,start_n);
                cout << "PAUSED D " << state.d << " processed " << state.offset << '/'
                     << jobs.size() << " total " << state.total << endl;
                return 3;
            }
            auto batch_start=Clock::now();
            size_t first=state.offset, end=min(first+batch,jobs.size());
            atomic<size_t> next_job{first};
            vector<Result> score(end-first);
            auto task=[&] {
                Solver solver(state.n);
                for (;;) {
                    size_t i=next_job.fetch_add(1,memory_order_relaxed);
                    if (i>=end) break;
                    auto [x,y,u,active]=jobs[i];
                    Scores res=solver.eval(F.get(x,y,u,state.d),active);
                    U all=0;
                    for (const auto& field:res) for (I v:field) all=all*1000003+U(v);
                    score[i-first]={blocking_bounds(res,state.n,active),U(maximum(res[1])),all};
                }
            };
            vector<thread> threads;
            for (int j=1; j<nt; ++j) threads.emplace_back(task);
            task();
            for (auto& th:threads) th.join();
            for (size_t i=first; i<end; ++i) {
                auto [x,y,u,active]=jobs[i];
                const Result& res=score[i-first];
                state.digest=state.digest*1000003+res.legacy;
                state.stage_digest=state.stage_digest*1000003+res.all;
                for (int f=0; f<2; ++f) if (active & (1<<f)) {
                    Ratio r=res.bounds[f];
                    bool pass=r.num<r.den;
                    Ratio& bound=pass ? state.worst[f] : state.unaccepted[f];
                    if (less_ratio(bound,r)) bound=r;
                    if (pass) active &= ~(1<<f);
                    else ++state.unresolved[f];
                }
                if (!active) { ++state.leaves; continue; }
                state.next.push_back({2*x,2*y,u,active});
                state.next.push_back({2*x+1,2*y+1,u,active});
                for (int a:{0,1}) state.next.push_back({2*x+1-u,2*y+u,a,active});
            }
            state.total+=end-first;
            state.offset=end;
            state.level_ns+=chrono::duration_cast<chrono::nanoseconds>(Clock::now()-batch_start).count();
        }
        I remaining=state.next.size()/4;
        state.last_done=state.d;
        cout << "accepted " << jobs.size()-remaining << " digest " << state.digest
             << " remaining " << remaining << " stage0 " << state.unresolved[0]
             << " stage1 " << state.unresolved[1] << " stage_digest " << state.stage_digest
             << " elapsed_ns " << state.level_ns << " elapsed_s " << fixed_milli(state.level_ns/1000000)
             << " ms/tri " << fixed_milli(state.level_ns/(1000*I(jobs.size())))
             << " worst_unaccepted_K0 " << state.unaccepted[0]
             << " worst_unaccepted_K1 " << state.unaccepted[1] << endl;
        if (sample_count && (!options.pilot || state.d>=last || !remaining)) {
            summary(remaining);
            cout << "SAMPLE " << sample_count << '\n';
            return remaining ? 1 : 0;
        }
        if (options.pilot && state.next.size()>size_t(sample_count)) {
            vector<Node> subset;
            subset.reserve(sample_count);
            for (int j=0; j<sample_count; ++j)
                subset.push_back(state.next[size_t(j)*state.next.size()/sample_count]);
            state.next=move(subset);
        }
        if (remaining==0) {
            state.complete=true;
            state.jobs.clear();
            state.offset=0;
        } else {
            state.n=next_n(state.d,state.n,start_d,options.schedule);
            state.d*=2;
            state.jobs=move(state.next);
            state.next.clear();
            state.offset=0;
            state.digest=state.stage_digest=0;
            state.unresolved={};
            state.unaccepted={};
            state.level_ns=0;
        }
        save_checkpoint(options,state,start_d,start_n);
    }
    summary(state.complete ? 0 : state.jobs.size()/4);
    return state.complete ? 0 : 1;
}

int main(int argc,char** argv) {
    require(argc>=2,"usage: verifier table.dat [threads startD startN maxD] [--lattice-lines|--causal-only|--lines-only|--heads|--triangle D N x y u|--line a b q|--sample count|--pilot count] [--schedule N,N,...] [--checkpoint-in FILE] [--checkpoint-out FILE] [--time-ms MS]");
    auto start=Clock::now();
    F.load(argv[1]);
    prepare_corners();
    cout << "mass " << Ratio{F.mass,I(K)*K*scale} << '\n';
    int nt=4,d=8,n=320,last=8192,samples=0,pos=0;
    RefinementOptions options;
    bool causal_only=false,lines_only=false,heads_only=false;
    for (int i=2; i<argc; ++i) {
        string arg=argv[i];
        if (arg=="--lattice-lines") continue;
        else if (arg=="--lines-only") lines_only=true;
        else if (arg=="--causal-only") causal_only=true;
        else if (arg=="--heads") heads_only=true;
        else if (arg=="--checkpoint-in" || arg=="--checkpoint-out") {
            require(i+1<argc,"checkpoint path required");
            (arg=="--checkpoint-in" ? options.input : options.output)=argv[++i];
        } else if (arg=="--time-ms" || arg=="--batch") {
            require(i+1<argc,"positive integer required");
            int value=parse_int(argv[++i]);
            require(value>0,"positive integer required");
            (arg=="--time-ms" ? options.budget_ms : options.batch)=value;
        } else if (arg=="--schedule") {
            require(i+1<argc && options.schedule.empty(),"schedule bins required");
            istringstream entries(argv[++i]);
            string entry;
            while (getline(entries,entry,',')) {
                int value=parse_int(entry);
                require(value>=16 && value<=16384,"invalid schedule bins");
                options.schedule.push_back(value);
            }
            require(!options.schedule.empty(),"empty schedule");
        } else if (arg=="--sample" || arg=="--pilot") {
            options.pilot=arg=="--pilot";
            require(i+1<argc,"sample count required");
            samples=parse_int(argv[++i]);
            require(samples>0,"sample count must be positive");
        } else if (arg=="--line") {
            require(i+3==argc-1,"expected a b q");
            Direction dir{parse_int(argv[i+1]),parse_int(argv[i+2])};
            int q=parse_int(argv[i+3]);
            require(dir.a>=0 && dir.a<=K && dir.b>=-K && dir.b<=K
                    && gcd(dir.a,dir.b)==1 && (dir.a || dir.b==1),"invalid line direction");
            bool found=false;
            line_cells(dir,[&](int offset,const Loads& sum,I den) {
                if (offset==q) {
                    found=true;
                    for (int f=0; f<3; ++f) cout << "parameter " << f << ' ' << Ratio{sum[f],den} << '\n';
                }
            });
            require(found,"line offset outside grid");
            return 0;
        } else if (arg=="--triangle") {
            require(i+5==argc-1,"expected D N x y u");
            int td=parse_int(argv[i+1]), tn=parse_int(argv[i+2]), x=parse_int(argv[i+3]);
            int y=parse_int(argv[i+4]), u=parse_int(argv[i+5]);
            require(td>=1 && td<=8192 && tn>=16 && tn<=16384
                    && x>=0 && x<K*td && y>=0 && y<K*td && (u==0 || u==1),"invalid triangle");
            int mask=F.seeds ? 3 : 2;
            Solver solver(tn);
            Scores res=solver.eval(F.get(x,y,u,td),mask);
            for (int f=0; f<3; ++f) {
                cout << "score " << f;
                for (I v : res[f]) cout << ' ' << v;
                cout << '\n';
            }
            auto bounds=blocking_bounds(res,tn,mask);
            cout << "triangle K0 " << bounds[0] << " K1 " << bounds[1] << '\n';
            bool ok=bounds[0].num<bounds[0].den && bounds[1].num<bounds[1].den;
            cout << "remaining " << !ok << '\n';
            return ok ? 0 : 1;
        } else {
            require(pos<4,"too many arguments");
            int* args[]={&nt,&d,&n,&last};
            *args[pos++]=parse_int(arg);
        }
    }
    if (!options.schedule.empty()) {
        if (pos>=3) require(n==options.schedule.front(),"startN must match the schedule");
        n=options.schedule.front();
    }
    require(!samples || (options.input.empty() && options.output.empty()),
            "samples cannot read or write proof checkpoints");
    require(!options.budget_ms || !options.output.empty(),"a time budget requires a checkpoint path");
    if (!options.output.empty()) {
        signal(SIGINT,mark_interrupted);
        signal(SIGTERM,mark_interrupted);
        signal(SIGALRM,mark_interrupted);
    }
    require(nt>=1 && nt<=4 && d>=1 && d<=64 && n>=16 && n<=4096 && last>=d && last<=8192,
            "invalid thread or refinement budget");
    if (!causal_only && !verify_lines(heads_only)) {
        show_elapsed(start);
        return 1;
    }
    if (lines_only || heads_only) { show_elapsed(start); return 0; }
    if (!causal_only && F.seeds && !less_ratio({156825329,100000000},{F.mass,I(K)*K*scale})) {
        cout << "MASS_FAIL\n";
        return 1;
    }
    int status=causal(nt,d,n,last,samples,options);
    if (status) cout << "INCOMPLETE causal\n";
    else if (!samples) cout << (causal_only ? "PASS causal" : "PASS lattice") << '\n';
    show_elapsed(start);
    return status;
}
