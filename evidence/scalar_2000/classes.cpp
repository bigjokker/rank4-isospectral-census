// Exhaustive integral rank-four class and ordinary theta comparison at a single determinant.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>
using Z=std::int64_t;
using V=std::array<Z,4>;
using G=std::array<V,4>;
using Key=std::array<Z,10>;
using Poly=std::vector<int>;
using std::vector;
using Wide=__int128_t;
constexpr int I[6]={0,0,0,1,1,2}, J[6]={1,2,3,2,3,3};

void require(bool x){if(!x)throw std::runtime_error("integer certificate invariant");}
Z down(Z n,Z d){return n>=0?n/d:-((-n+d-1)/d);}
Z isqrt(Z n){
    require(n>=0);
    Z r=(Z)std::sqrt((long double)n);
    while((r+1)*(r+1)<=n)++r;
    while(r*r>n)--r;
    return r;
}
Z d3(Z a,Z b,Z c,Z d,Z e,Z f,Z g,Z h,Z i){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);}
Z minor(const G& g,int i,int j){
    Z m[9];int n=0;
    for(int x=0;x<4;++x)if(x!=i)for(int y=0;y<4;++y)if(y!=j)m[n++]=g[x][y];
    return d3(m[0],m[1],m[2],m[3],m[4],m[5],m[6],m[7],m[8]);
}
Wide det(const G& g){
    Wide n=0;
    for(int i=0;i<4;++i)n+=(i%2?-1:1)*(Wide)g[0][i]*minor(g,0,i);
    return n;
}
Z dot(const V& a,const V& b){
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}
V times(const G& g,const V& v){V w{};for(int i=0;i<4;++i)w[i]=dot(g[i],v);return w;}
void print_g(const G& g){
    std::cout<<"[";
    for(int i=0;i<4;++i){if(i)std::cout<<",";std::cout<<"[";for(int j=0;j<4;++j){if(j)std::cout<<",";std::cout<<g[i][j];}std::cout<<"]";}
    std::cout<<"]";
}

struct Ellipsoid {
    std::array<G,4> stages{};
    V scale{1,0,0,0};
    explicit Ellipsoid(const G& g){
        stages[0]=g;
        for(int t=0;t<3;++t){
            const auto& m=stages[t];scale[t+1]=m[t][t];
            for(int i=t+1;i<4;++i)for(int j=t+1;j<4;++j){
                Z v=m[t][t]*m[i][j]-m[t][i]*m[t][j];require(v%scale[t]==0);
                stages[t+1][i][j]=v/scale[t];
            }
        }
    }
    template<class F> void at(int t,V& x,Z limit,bool tail_zero,F& fn)const{
        const G& m=stages[t];Z a=m[t][t],b=0,c=0;
        for(int i=t+1;i<4;++i){
            b+=m[t][i]*x[i];
            for(int j=t+1;j<4;++j)c+=x[i]*m[i][j]*x[j];
        }
        Z disc=b*b+a*(limit*scale[t]-c);
        if(disc<0)return;
        Z r=isqrt(disc),low=-down(r+b,a),hi=down(r-b,a);
        if(tail_zero)low=std::max(low,(Z)(t==0?1:0));
        for(Z u=low;u<=hi;++u){
            x[t]=u;
            if(t)at(t-1,x,limit,tail_zero&&u==0,fn);
            else fn(x,(a*u+2*b)*u+c);
        }
    }
    template<class F> void visit(Z limit,F fn)const{V x{};at(3,x,limit,true,fn);}
    Poly theta(int limit)const{
        Poly result(limit+1);result[0]=1;
        visit(limit,[&](const V&,Z n){require(n>0&&n<=limit);result[n]+=2;});
        return result;
    }
};

// Solve the three remaining inner products and det=+/-1 for the last column.
bool final_image(const G& src,const G& dst,const G& cols,const G& dual){
    G a=dual;V side{src[0][3],src[1][3],src[2][3],0};
    for(int j=0;j<4;++j)a[3][j]=((3+j)%2?-1:1)*minor(cols,3,j);
    Wide denominator=det(a);require(denominator!=0);
    for(Z sign:{1,-1}){
        V x{};side[3]=sign;bool ok=true;
        for(int i=0;i<4 && ok;++i){
            G t=a;for(int j=0;j<4;++j)t[j][i]=side[j];
            Wide n=det(t);if(n%denominator)ok=false;else x[i]=(Z)(n/denominator);
        }
        if(ok){
            G image=cols;image[3]=x;
            require(det(image)==sign && dot(x,times(dst,x))==src[3][3]);
            for(int i=0;i<3;++i)require(dot(dual[i],x)==src[i][3]);
            return true;
        }
    }
    return false;
}
bool isometric(const G& src,const G& dst){
    vector<V> cand[3];
    Ellipsoid(dst).visit(src[2][2],[&](V x,Z n){
        V y=x;for(auto& k:y)k=-k;
        for(int i=0;i<3;++i)if(n==src[i][i]){cand[i].push_back(x);if(i)cand[i].push_back(y);}
    });
    G cols{},dual{};
    for(auto x:cand[0]){
        cols[0]=x;dual[0]=times(dst,x);
        for(auto y:cand[1])if(dot(dual[0],y)==src[0][1]){
            cols[1]=y;dual[1]=times(dst,y);
            for(auto z:cand[2])if(dot(dual[0],z)==src[0][2] && dot(dual[1],z)==src[1][2]){
                cols[2]=z;dual[2]=times(dst,z);
                if(final_image(src,dst,cols,dual))return true;
            }
        }
    }return false;
}
Key canonical(const G& g){
    Key best{g[0][0],g[1][1],g[2][2],g[3][3],g[0][1],g[0][2],g[0][3],g[1][2],g[1][3],g[2][3]};
    std::array<int,4> p{0,1,2,3};
    do{
        bool valid=true;for(int i=0;i<4;++i)if(best[i]!=g[p[i]][p[i]])valid=false;
        if(!valid)continue;
        for(int mask=0;mask<8;++mask){
            int signs=2*mask;Key key=best;
            for(int n=0;n<6;++n){
                int i=I[n],j=J[n];int s=(((signs>>i)^(signs>>j))&1)?-1:1;
                key[4+n]=s*g[p[i]][p[j]];
            }
            if(key<best)best=key;
        }
    }while(std::next_permutation(p.begin(),p.end()));return best;
}
G unpack(const Key& k){
    G g{};for(int i=0;i<4;++i)g[i][i]=k[i];
    for(int n=0;n<6;++n)g[I[n]][J[n]]=g[J[n]][I[n]]=k[4+n];
    return g;
}
struct CandidateSet{std::set<Key> keys;Z raw=0;};
CandidateSet generate(Z D){
    CandidateSet out;Z cap=4096*D/729;
    for(Z a=1;a*a*a*a<=cap;++a)for(Z b=a;a*b*b*b<=cap;++b)for(Z c=b;a*b*c*c<=cap;++c)
    for(Z u=0;2*u<=a;++u)for(Z v=0;2*v<=a;++v)for(Z w=-(b/2);w<=b/2;++w){
        Z A=b*c-w*w,B=a*c-v*v,C=a*b-u*u,U=v*w-c*u,Vv=u*w-b*v,W=u*v-a*w;
        Z m=a*A+u*U+v*Vv;if(m<=0)continue;
        bool ok=true;
        for(Z x=-1;x<=1;++x)for(Z y=-1;y<=1;++y)
            if(a*x*x+b*y*y+2*(u*x*y+v*x+w*y)<0)ok=false;
        if(!ok)continue;
        for(Z p=0;2*p<=a;++p)for(Z q=-(b/2);q<=b/2;++q)for(Z r=-(c/2);r<=c/2;++r){
            Z n=D+A*p*p+B*q*q+C*r*r+2*(U*p*q+Vv*p*r+W*q*r);
            if(n%m)continue;
            Z last=n/m;if(last<c||a*b*c*last>cap)continue;
            bool minimal=true;
            for(Z x=-1;x<=1 && minimal;++x)for(Z y=-1;y<=1 && minimal;++y)for(Z z=-1;z<=1;++z)
                if(a*x*x+b*y*y+c*z*z+2*(u*x*y+v*x*z+w*y*z+p*x+q*y+r*z)<0){minimal=false;break;}
            if(!minimal)continue;
            G g{{{a,u,v,p},{u,b,w,q},{v,w,c,r},{p,q,r,last}}};
            require(det(g)==D);++out.raw;out.keys.insert(canonical(g));
        }
    }return out;
}
int main(int argc,char** argv){
    require(argc==2);int D=std::stoi(argv[1]);require(1<=D&&D<=2000);
    CandidateSet c=generate(D);
    std::map<Poly,vector<G>> buckets;
    int counts[2]={};Z comparisons=0;int worst=0;bool first=true;
    for(const Key& k:c.keys){
        G g=unpack(k);int parity=(k[0]|k[1]|k[2]|k[3])&1;
        auto key=Ellipsoid(g).theta(128);key[0]=parity;
        auto& leaders=buckets[key];bool match=false;
        for(const G& h:leaders)if(isometric(g,h)){match=true;break;}
        if(!match){leaders.push_back(g);++counts[parity];}
    }
    std::cout<<"{\"d\":"<<D<<",\"raw\":"<<c.raw<<",\"signed_permutation_classes\":"<<c.keys.size()
             <<",\"even\":"<<counts[0]<<",\"odd\":"<<counts[1]<<",\"prefix_groups\":"<<buckets.size()<<",\"ties\":[";
    for(const auto& item:buckets){
        const auto& fam=item.second;if(fam.size()<2)continue;
        vector<Poly> deep;for(const G& g:fam)deep.push_back(Ellipsoid(g).theta(1024));
        for(size_t j=1;j<fam.size();++j)for(size_t i=0;i<j;++i){
            ++comparisons;int n=129;while(n<=1024&&deep[i][n]==deep[j][n])++n;
            if(!first)std::cout<<",";
            first=false;std::cout<<"{\"a\":";print_g(fam[i]);std::cout<<",\"b\":";print_g(fam[j]);
            if(n<=1024){std::cout<<",\"first\":"<<n<<",\"counts\":["<<deep[i][n]<<","<<deep[j][n]<<"]";worst=std::max(worst,n);}
            else std::cout<<",\"common_through\":1024";
            std::cout<<"}";
        }
    }
    std::cout<<"],\"comparisons_after_128\":"<<comparisons<<",\"last_difference\":"<<worst<<"}\n";
}
