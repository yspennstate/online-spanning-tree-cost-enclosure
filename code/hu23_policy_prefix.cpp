// Integer implementation of the affine-flux prefix certificate in hu23_policy.py.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>


using Int=std::uint64_t;
using Wide=__uint128_t;

using Row=std::vector<Int>;
constexpr Int mass=1000000000000000ULL, score=10000000;
constexpr Wide energy=Wide(1000000000000ULL)*1000000000000ULL;
Wide ceil_div(Wide x,Wide y){assert(y);return x/y+(x%y!=0);}
Wide term(Int q,int diag,Wide supply){
    assert(supply);
    Wide square=Wide(q)*q*diag;
    if(square<=~Wide(0)/energy)return ceil_div(square*energy,supply);
    // Long division by supply, appending three base-10^8 zero digits.
    constexpr Int radix=100000000;
    Wide quotient=square/supply, remainder=square%supply;
    for(int digit=0;digit<3;digit++){
        assert(remainder<=~Wide(0)/radix);
        remainder*=radix;
        Wide next=remainder/supply;
        assert(quotient<=(~Wide(0)-next)/radix);
        quotient=quotient*radix+next;
        remainder%=supply;
    }
    assert(quotient<~Wide(0));
    return quotient+(remainder!=0);
}
Int root_up(Wide value){
    Int x=std::sqrt(static_cast<long double>(value));
    while(Wide(x)*x>value)--x;
    while(Wide(x+1)*(x+1)<=value)++x;
    return x+1;
}
std::vector<Row> read_rows(const char* path){
    std::ifstream in(path);assert(in);
    std::vector<Row> rows;std::string line;
    while(std::getline(in,line)){
        std::istringstream input(line);Row row(1);std::int64_t v;
        while(input>>v){assert(v>=0);row.push_back(v);}
        assert(input.eof() && row.size()>1);
        assert(rows.empty() || rows.front().size()==row.size());
        rows.push_back(row);
    }
    assert(!rows.empty());return rows;
}
Row masses(const Row& cs){
    int k=cs.size()-1;Row p(k+1);Wide sum=0;
    for(int i=1;i<k;i++){Wide x=Wide(i)*cs[i];assert(x<=mass);p[i]=x;sum+=x;}
    assert(sum<=mass);p[k]=mass-sum;return p;
}
struct Move {int i,j,h,diag;Int weight;};
int main(int argc,char**argv){
    assert(argc==4);
    auto rows=read_rows(argv[1]);
    int k=rows.front().size()-1, time=std::atoi(argv[2]),steps=std::atoi(argv[3]);
    assert(k>=2 && time>0 && steps>0);
    Row cs(k+1);cs[1]=mass;
    Int length=0,large=0;
    for(const auto& pos:rows){
        std::vector<Move> moves;
        for(int i=1;i<k;i++)for(int j=i;j<=k;j++){
            int h=std::min(i+j,k);
            if(pos[i]+pos[j]>pos[h])moves.push_back({i,j,h,1+(i==j),time*(pos[i]+pos[j]-pos[h])});
        }
        Row flux(moves.size());
        Wide denom=Wide(mass)*score*rows.size()*steps;
        for(int s=0;s<steps;s++){
            auto left=masses(cs);
            std::vector<std::int64_t> delta(k+1);
            Int absorption=0,births=0;Wide e=0, all_flux=0;
            for(std::size_t z=0;z<moves.size();z++){
                auto [i,j,h,diag,w]=moves[z];
                Wide supply=Wide(left[i])*left[j];
                assert(!supply || w<=~Wide(0)/supply);
                Wide flow=supply*w/(diag*denom);assert(flow<=mass);
                Int q=flux[z]=flow;
                if(!q)continue;
                all_flux+=q;assert(all_flux<=mass);
                auto signed_q=static_cast<std::int64_t>(q);
                delta[i]-=signed_q;delta[j]-=signed_q;delta[h]+=signed_q;
                if(j==k)absorption+=Wide(q)*i*k/(i+k);
                else if(h==k)births+=ceil_div(q,i+j);
                Wide price=term(q,diag,supply);assert(price<=~Wide(0)-e);e+=price;
            }
            for(int i=1;i<=k;i++){
                __int128_t v=__int128_t(cs[i])+delta[i];
                assert(v>=0 && v<=mass);cs[i]=v;
            }
            auto right=masses(cs);
            if(absorption)large=ceil_div(Wide(large)*right[k],right[k]+absorption);
            large+=births;
            for(std::size_t z=0;z<moves.size();z++)if(flux[z]){
                auto [i,j,h,diag,w]=moves[z];
                Wide price=term(flux[z],diag,Wide(right[i])*right[j]);assert(price<=~Wide(0)-e);e+=price;
            }
            length+=root_up(e/4);
        }
    }
    std::printf("%llu %llu %llu\n",(unsigned long long)mass,(unsigned long long)length,(unsigned long long)large);
    for(Int x:cs)std::printf("%llu ",(unsigned long long)x);
    std::puts("");
}
