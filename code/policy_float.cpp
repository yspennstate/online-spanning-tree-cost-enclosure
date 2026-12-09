// Independent floating-point evaluation of the affine-flux policy cost (written from the
// formulas of the paper, not from hu23_policy*.cpp).  Fluxes are not floored, segment
// integrals of 1/h are computed by 6-point Gauss-Legendre (and also by the trapezoid rule),
// and the large-component reciprocal estimate uses exp(-D) (and also 1/(1+D)).
// Usage: policy_float table.tsv T steps
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
int main(int argc,char**argv){
    std::ifstream in(argv[1]); double T=atof(argv[2]); int steps=atoi(argv[3]);
    std::vector<std::vector<double>> rows; std::string line;
    while(std::getline(in,line)){std::istringstream s(line);std::vector<double> r(1,0);double v;while(s>>v)r.push_back(v*1e-7);rows.push_back(r);}
    int K=rows[0].size()-1; int R=rows.size();
    std::vector<double> c(K+1,0.0); c[1]=1.0;
    double gx[6]={0.0337652428984240,0.1693953067668677,0.3806904069584015,0.6193095930415985,0.8306046932331323,0.9662347571015760};
    double gw[6]={0.0856622461895852,0.1803807865240693,0.2339569672863455,0.2339569672863455,0.1803807865240693,0.0856622461895852};
    double Lgauss=0,Ltrap=0,mexp=0,mrat=0;
    double largeMass=0; // vertex mass in components of size >= K, accumulated directly
    auto mass=[&](const std::vector<double>&cc){std::vector<double> p(K+1);for(int i=1;i<K;i++){p[i]=i*cc[i];}p[K]=largeMass;return p;};
    for(auto&pos:rows){
      for(int st=0;st<steps;st++){
        auto p0=mass(c); std::vector<double> dc(K+1,0.0);
        struct Mv{int i,j,h;double f,diag;}; std::vector<Mv> mv;
        double births=0,Dsum=0,dLarge=0;
        for(int i=1;i<K;i++)for(int j=i;j<=K;j++){
          int h=std::min(i+j,K); double th=pos[i]+pos[j]-pos[h]; if(th<=0)continue;
          double diag=(i==j)?2:1; double f=p0[i]*p0[j]/diag*T*th/(R*steps); if(f<=0)continue;
          dc[i]-=f;dc[j]-=f;dc[h]+=f; mv.push_back({i,j,h,f,diag});
          if(j==K){Dsum+=f*i*K/double(K+i);dLarge+=i*f;} else if(h==K){births+=f/(i+j);dLarge+=(i+j)*f;}
        }
        std::vector<double> c1(K+1); for(int i=1;i<=K;i++)c1[i]=c[i]+dc[i];
        double keep=largeMass; largeMass+=dLarge; auto p1=mass(c1); (void)keep;
        double Eg=0,Et=0;
        for(auto&m:mv){
          // f^2/h(v) = f * a_ij * (p_i(0)p_j(0))/(p_i(v)p_j(v)), a_ij = f/h(0): avoids underflow
          double a=m.f/(p0[m.i]*p0[m.j]/m.diag);
          auto ratio=[&](double v){double x=(1-v)*p0[m.i]+v*p1[m.i],y=(1-v)*p0[m.j]+v*p1[m.j];return (p0[m.i]/x)*(p0[m.j]/y);};
          double I=0;for(int q=0;q<6;q++)I+=gw[q]*ratio(gx[q]);
          Eg+=0.5*m.f*a*I; Et+=0.25*m.f*a*(1+ratio(1));
        }
        Lgauss+=std::sqrt(Eg); Ltrap+=std::sqrt(Et);
        double D=(Dsum>0)?Dsum/p1[K]:0.0;
        mexp=mexp*std::exp(-D)+births; mrat=mrat/(1+D)+births;
        c=c1;
      }
    }
    double x=0,msmall=0; for(int i=1;i<=K;i++)x+=c[i]; for(int i=1;i<K;i++)msmall+=c[i]/i;
    auto comp=[&](double mL){double mb=msmall+std::min(mL,c[K]/K);int N=20000;double s=0;
       for(int q=0;q<=N;q++){double u=double(q)/N;double w=(q==0||q==N)?1:(q%2?4:2);s+=w*std::sqrt(2*mb-x*x+3*x*x*u*u);}return s/(3*N);};
    double Ce=comp(mexp),Cr=comp(mrat);
    std::printf("K=%d rows=%d steps=%d T=%g\n",K,R,steps,T);
    std::printf("prefix length: Gauss %.12f  trapezoid %.12f\n",Lgauss,Ltrap);
    std::printf("terminal: x=%.12f  small reciprocal=%.12f  m_L(exp)=%.12g m_L(1/(1+D))=%.12g  c_K/K=%.12g\n",x,msmall,mexp,mrat,c[K]/K);
    std::printf("completion length: %.12f (exp)  %.12f (1/(1+D))\n",Ce,Cr);
    std::printf("cost: Gauss+exp %.10f   trapezoid+1/(1+D) %.10f\n",std::pow(Lgauss+Ce,2),std::pow(Ltrap+Cr,2));
}
