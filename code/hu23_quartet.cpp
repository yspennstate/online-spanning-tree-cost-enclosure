// A derivative interval certificate for a polynomial in the component size ratio.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using std::array;
// Every interval endpoint is an integer in units of 2^-40.
#include <cstdint>
#include <limits>
using Wide = __int128_t;
using End = std::int64_t;
constexpr End unit = End(1) << 40;
End narrow(Wide value) {
    assert(value >= std::numeric_limits<End>::min() && value <= std::numeric_limits<End>::max());
    return static_cast<End>(value);
}
struct I {
    End lo,hi;
    I(int x=0):lo(narrow(Wide(x)*unit)),hi(lo){}
    static I raw(Wide l,Wide h){ I a; a.lo=narrow(l);a.hi=narrow(h);assert(l<=h);return a; }
};
I operator+(I a,I b){return I::raw(Wide(a.lo)+b.lo,Wide(a.hi)+b.hi);}
I operator-(I a,I b){return I::raw(Wide(a.lo)-b.hi,Wide(a.hi)-b.lo);}
Wide floor_unit(Wide a){return a>=0 ? a/unit : -((-a+unit-1)/unit);}
I operator*(I a,I b){
    Wide p=Wide(a.lo)*b.lo,q=Wide(a.hi)*b.hi,r=Wide(a.lo)*b.hi,s=Wide(a.hi)*b.lo;
    Wide low=std::min(std::min(p,q),std::min(r,s)), high=std::max(std::max(p,q),std::max(r,s));
    return I::raw(floor_unit(low),-floor_unit(-high));
}
I inv(I a){
    assert(a.lo>0);constexpr Wide square=Wide(unit)*unit;
    return I::raw(square/a.hi,(square+a.lo-1)/a.lo);
}
template<int N> struct A {
    I f;
    array<I,N> d{};
    A(int x=0):f(x){}
    A(I x):f(x){}
};
template<int N>A<N> operator+(A<N>a,A<N>b){A<N>c(a.f+b.f);for(int l=0;l<N;l++)c.d[l]=a.d[l]+b.d[l];return c;}
template<int N>A<N> operator-(A<N>a,A<N>b){A<N>c(a.f-b.f);for(int l=0;l<N;l++)c.d[l]=a.d[l]-b.d[l];return c;}
template<int N>A<N> operator*(A<N>a,A<N>b){A<N>c(a.f*b.f);for(int l=0;l<N;l++)c.d[l]=a.f*b.d[l]+a.d[l]*b.f;return c;}
template<int N>A<N> inv(A<N>a){A<N>c(inv(a.f));I k=I(0)-c.f*c.f;for(int l=0;l<N;l++)c.d[l]=k*a.d[l];return c;}
using Box=array<I,3>;
int degree=2;
array<I,4> coeff;
bool cubic=false, covariance=false;
I variance_weight;
array<I,2> triple_coeff;
template<class T> T triple_shape(T s){return T(triple_coeff[0])+T(triple_coeff[1])*s;}
template<class T> T shape(T s){
    T h(coeff[degree]);
    for(int m=degree-1;m>=0;m--)h=h*s+T(coeff[m]);
    return h;
}
template<class T> T divided_shape(T s,T t){
    T total(coeff[0]),h(1),tp(1);
    for(int m=1;m<=degree;m++){
        tp=tp*t;h=h*s+tp;total=total+T(coeff[m])*h;
    }
    return total;
}
template<int N>A<N> slack(Box box) {
    using T=A<N>;
    array<T,3> axis;
    for(int i=0;i<3;i++){
        axis[i]=T(box[i]);
        if constexpr(N>0)axis[i].d[i]=I(1);
    }
    T ratio[4][4],inverse[4][4],share[4][4],sig[4][4];
    for(int a=0;a<4;a++){
        ratio[a][a]=T(1);
        for(int b=a+1;b<4;b++)ratio[a][b]=ratio[a][b-1]*axis[b-1];
    }
    for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
        T den=inv(T(1)+ratio[a][b]);
        share[a][b]=ratio[a][b]*den;share[b][a]=den;
        inverse[a][b]=inverse[b][a]=ratio[1][b]*den;
        sig[a][b]=sig[b][a]=T(4)*share[a][b]*den;
    }
    // A triple is identified by the single position omitted from it.
    T triple_share[4][4], triple_sigma[4], triple_inverse[4], triple_price[4], full_share[4];
    if(cubic){
        T total;
        for(int a=0;a<4;a++)total=total+ratio[a][3];
        T inv_total=inv(total);
        for(int a=0;a<4;a++)full_share[a]=ratio[a][3]*inv_total;
        for(int omit=0;omit<4;omit++){
            int top=(omit==3 ? 2 : 3);
            T sum_ratios;
            for(int a=0;a<4;a++)if(a!=omit)sum_ratios=sum_ratios+ratio[a][top];
            T den=inv(sum_ratios);
            T sigma(27);
            for(int a=0;a<4;a++)if(a!=omit){
                triple_share[omit][a]=ratio[a][top]*den;
                sigma=sigma*triple_share[omit][a];
            }
            triple_sigma[omit]=sigma;
            triple_inverse[omit]=ratio[1][top]*den;
            triple_price[omit]=triple_shape(sigma)*triple_inverse[omit]*triple_inverse[omit];
        }
    }
    T sum;
    for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
        T r=ratio[a][b],factor=T(1)+r*share[a][b];
        array<T,2> qs,qs_scaled;
        int pos=0;
        for(int k=0;k<4;k++)if(k!=a && k!=b){
            int top=std::max(b,k);
            T an=ratio[a][top],bn=ratio[b][top],kn=ratio[k][top];
            T den=inv(an+bn+kn);
            T st=(an+bn)*den,bt=bn*den,kt=kn*den;
            T product=(bt*st-kt*kt)*divided_shape(T(4)*st*kt,sig[b][k]);
            T first=shape(sig[a][k])*inverse[a][k];
            T second=product*inverse[b][k];
            qs_scaled[pos]=first*inverse[a][k]+second*inverse[b][k];
            qs[pos]=first*share[a][k]+second*r*share[b][k];
            pos++;
        }
        T linear=qs_scaled[0]+qs_scaled[1], quadratic=qs[0]*qs[1], extra;
        if(cubic){
            int others[2],j=0;
            for(int k=0;k<4;k++)if(k!=a && k!=b)others[j++]=k;
            int k=others[0],l=others[1];
            T h=full_share[a]+full_share[b], rest=full_share[k]+full_share[l];
            T gamma=full_share[b]*h-rest*rest, eta=full_share[b]+rest;
            T sig_h=T(27)*h*full_share[k]*full_share[l];
            T xi=triple_share[a][b]*(T(1)+eta+eta*eta)-eta*eta;
            T divided=gamma*triple_shape(triple_sigma[a])+sig_h*xi*T(triple_coeff[1]);
            T first=triple_shape(triple_sigma[b])*triple_inverse[b];
            T second=divided*triple_inverse[a];
            T third_scaled=first*triple_inverse[b]+second*triple_inverse[a];
            T third=first*triple_share[b][a]+second*r*triple_share[a][b];
            linear=linear+T(3)*third_scaled;
            T twice_q=qs[0]+qs[1]+T(3)*third;
            quadratic=twice_q*twice_q*T(I::raw(unit/4,unit/4));
            extra=(triple_price[k]+triple_price[l])*T(I::raw(unit/2,unit/2));
            if(covariance){
                T difference=qs[0]-qs[1];
                quadratic=quadratic-difference*difference*T(variance_weight);
            }
        }
        sum=sum+factor*linear-quadratic-extra
                 -(T(1)+shape(sig[a][b]))*inverse[a][b]*inverse[a][b];
    }
    return sum;
}
long long nodes=0,leaves=0,faces=0;
int deepest=0;

void prove(Box b,int depth) {
    nodes++;deepest=std::max(deepest,depth);
    auto hull=slack<3>(b);
    if(hull.f.lo>=0){leaves++;return;}
    Box mid=b;
    for(I& a:mid)a=I::raw((a.hi+a.lo)/2,(a.hi+a.lo)/2);
    I centre=slack<0>(mid).f;
    if(centre.hi<0){
        std::fprintf(stderr,"negative midpoint %.13g %.13g %.13g slack %.13g\n",double(mid[0].lo)/unit,double(mid[1].lo)/unit,double(mid[2].lo)/unit,double(centre.hi)/unit);
        std::exit(1);
    }
    I range=centre;bool monotone=false;
    int split=-1;Wide largest=-1;
    for(int j=0;j<3;j++)if(b[j].hi>b[j].lo) {
        range=range+hull.d[j]*(b[j]-mid[j]);
        Wide size=Wide(b[j].hi-b[j].lo)*std::max(std::abs(hull.d[j].lo),std::abs(hull.d[j].hi));
        if(size>largest){largest=size;split=j;}
        if(hull.d[j].lo>=0){b[j].hi=b[j].lo;monotone=true;}
        else if(hull.d[j].hi<=0){b[j].lo=b[j].hi;monotone=true;}
    }
    if(range.lo>=0){leaves++;return;}
    if(monotone){faces++;prove(b,depth+1);return;}
    assert(depth<85 && split>=0);
    assert(mid[split].lo>b[split].lo && mid[split].hi<b[split].hi);
    Box right=b;b[split].hi=right[split].lo=mid[split].lo;
    prove(b,depth+1);prove(right,depth+1);
}
int main(int argc,char**argv){
    int sep=argc;
    for(int j=2;j<argc;j++){
        if(std::strcmp(argv[j],"plus")==0 || std::strcmp(argv[j],"cov")==0){
            sep=j;
            covariance=std::strcmp(argv[j],"cov")==0;
        }
    }
    cubic=(sep!=argc);
    assert(sep>=3 && sep<=6 && (!cubic || sep+3+int(covariance)==argc));
    degree=sep-3;
    auto rational=[&](int idx){
        End num=std::atoi(argv[idx]),den=std::atoi(argv[1]);
        assert(den>0); Wide val=Wide(num)*unit;
        Wide q=val/den,r=val%den;
        return I::raw(q-(r<0),q+(r>0));
    };
    for(int m=0;m<=degree;m++)coeff[m]=rational(m+2);
    if(cubic)for(int m=0;m<2;m++)triple_coeff[m]=rational(sep+1+m);
    if(covariance){
        assert(degree==0);
        I alpha=rational(argc-1);
        I factor=I(1)-I(3)*alpha;
        assert(alpha.lo>=0 && factor.lo>=0);
        variance_weight=factor*factor*I::raw(unit/4,unit/4);
    }
    prove({I::raw(0,unit),I::raw(0,unit),I::raw(0,unit)},0);
    std::printf("nodes %lld leaves %lld face reductions %lld maximum depth %d\n",nodes,leaves,faces,deepest);
}
