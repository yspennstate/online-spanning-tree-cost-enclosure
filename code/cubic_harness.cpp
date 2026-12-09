// Compares the interval enclosure slack<0> of hu23_quartet.cpp with independent exact values.
// Input lines: x y z (integers in units of 2^-40) and the exact value from cubic_independent.py.
#define main quartet_main
#include "hu23_quartet.cpp"
#undef main
int main(int argc,char**argv){
    // same coefficients as the certificate run: 100000 33575 cov 14765 5170 2000
    auto q=[](long long num){Wide val=Wide(num)*unit;Wide d=100000;Wide qq=val/d,r=val%d;return I::raw(qq-(r<0),qq+(r>0));};
    degree=0;coeff[0]=q(33575);cubic=true;covariance=true;
    triple_coeff[0]=q(14765);triple_coeff[1]=q(5170);
    I alpha=q(2000);I factor=I(1)-I(3)*alpha;variance_weight=factor*factor*I::raw(unit/4,unit/4);
    long long x,y,z;double v;int n=0,inside=0;double worst=0;
    FILE*f=std::fopen(argv[1],"r");
    while(std::fscanf(f,"%lld %lld %lld %lf",&x,&y,&z,&v)==4){
        Box b={I::raw(x,x),I::raw(y,y),I::raw(z,z)};
        I s=slack<0>(b).f;double lo=double(s.lo)/unit,hi=double(s.hi)/unit;
        n++; double tol=1e-12*(1+std::fabs(v));
        if(lo-tol<=v && v<=hi+tol)inside++;
        worst=std::max(worst,hi-lo);
    }
    std::printf("points %d, exact value inside C++ enclosure (to 1e-12 rel.) %d, widest enclosure %.3g\n",n,inside,worst);
}
