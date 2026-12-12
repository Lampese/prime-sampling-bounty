// Stand-alone lower/upper recursion on the weighted rough count. Compile with C++17.
#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using I=long long;
using L=__int128;
constexpr I U=10000000000000000LL;

struct Range {I l,h;};
using Series=vector<Range>;
struct Level {Series box;vector<I> cost;};
using Pair=array<Level,2>;
int main(){
    int r,mesh,n,input,m;
    cin>>r>>mesh>>n>>input>>m;
    assert(r>=34&&r<=180&&mesh>0&&n>0&&input>0&&input<n&&m>0);
    vector<I> ar(n),ch(n);
    for(int i=0;i<n;++i){cin>>ar[i]>>ch[i];assert(ar[i]>=1&&ar[i]<=U&&ch[i]>=1&&ch[i]<=64*U);}
    vector<int> v(r+1),move(r+1);
    vector<I> upper(r+1);
    vector<Pair> tab(r+1);
    for(int j=0;j<=r;++j){
        I lower;
        cin>>v[j]>>move[j]>>lower>>upper[j];
        assert(16*lower>U&&upper[j]<=U&&lower<=upper[j]);
        for(int k:{0,1}){
            Level &T=tab[j][k];
            for(int i=0;i<n;++i){
                int col=i+j*mesh;
                I e=0;
                if(j+k)e=(col<n)?ch[col]:64*U;
                if(j&&!k&&e<64*U)e-=(ch[i]-1);
                I d=(L(ar[i]+e)*upper[j]+U-1)/U;
                T.cost.push_back(d);
                if(i<(k?input:n))
                    T.box.push_back({max(0LL,lower-d),min(upper[j]+d,tab[0][k].box.size()>size_t(i)?tab[0][k].box[i].h:2*U)});
            }
        }
    }
    auto minus_event=[&](int j,int from,int a,int b,int q,int sh,bool both){
        Series &dest=tab[j][a].box;
        const Series &parent=tab[from][a].box;
        const Level &child=tab[from][b];
        assert(sh>0&&q>=2&&parent.size()==dest.size());
        for(int i=0;i<(int)dest.size();++i){
            Range ref=parent[i];
            I top=0,bot=0;
            if(i+sh<(int)child.box.size()){
                Range t=child.box[i+sh];
                top=(t.h+q-1)/q;
                bot=t.l/q;
            }else{
                top=min((upper[from]+q-1)/q+child.cost[i],(U+q-1)/q+tab[0][b].cost[i]);
            }
            Range bnd={max(0LL,ref.l-top),ref.h-bot};
            if(both){
                bnd.l=max(bnd.l,dest[i].l);
                bnd.h=min(bnd.h,dest[i].h);
            }
            assert(0<=bnd.l&&bnd.l<=bnd.h&&bnd.h<=2*U);
            dest[i]=bnd;
        }
    };
    auto match=[&](int j){
        for(int k:{0,1})minus_event(j,j-1,k,1,v[j],move[j],true);
    };
    for(int j=1;j<=r;++j)match(j);
    for(int step=0;step<m;++step){
        int q,sh;cin>>q>>sh;assert(cin&&q>=11);
        if(q<=256){
            for(int j=0;j<=r;++j){
                for(int k:{0,1})minus_event(j,j,k,k,q,sh,false);
                if(j)match(j);
            }
        }else{
            for(int j:{0,r})minus_event(j,j,0,0,q,sh,false);
        }
    }
    cout<<tab[0][0].box[0].h<<" "<<tab[r][0].box[0].l<<"\n";
}
