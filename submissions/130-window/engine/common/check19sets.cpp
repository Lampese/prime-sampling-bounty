// Additional check, independent of the segmented array of totients.
// Enumerate strictly increasing prime products. Inputs are positive pairs T,K.
#include <algorithm>
#include <iostream>
#include <vector>
#include <cstdint>
#include <stdexcept>

using i64 = std::int64_t;
using i128 = __int128_t;
std::vector<int> ts, primes;
std::vector<i64> counts, sums;
std::vector<i128> invs;
int cutoff, cap;

void walk(int index, int n, int h){
    int slot=int(std::upper_bound(ts.begin(),ts.end(),h)-ts.begin());
    counts.at(slot)++;
    sums.at(slot)+=h;
    invs.at(slot)+=1000000000000LL/h;
    int last=std::min(cap/n,1+(cutoff-1)/h);
    for(int i=index;i<int(primes.size()) && primes[i]<=last;++i) {
        int q=primes[i];
        walk(i+1,n*q,h*(q-1));
    }
}
int main(){
    int k=0,t=0;
    while(std::cin>>t>>k){
        if(ts.size()>=1000 || t<2 || t>50000000 || k<1 || k>200000000 ||
          (!ts.empty() && (k!=cap || t<=ts.back())))return 1;
        ts.push_back(t);
        cap=k;
    }
    if(ts.empty()) return 2;
    cutoff=ts.back();
    // If q|n and phi(n)<cutoff, then q-1 <= phi(n) and q<=cutoff.
    std::vector<bool> composite(cutoff+1,false);
    for(int q=2;q<=cutoff;++q) if(!composite[q]){
        primes.push_back(q);
        if(q<=cutoff/q) for(int j=q*q;j<=cutoff;j+=q)composite[j]=true;
    }
    counts.resize(ts.size());
    sums.resize(ts.size());
    invs.resize(ts.size());
    walk(0,1,1);
    i64 c=0,s=0;
    i128 v=0;
    for(int i=0;i<int(ts.size());++i){
        c+=counts[i];s+=sums[i];v+=invs[i];
        if(v>INT64_MAX || s>i64(cap)*cap || c>cap)return 3;
        std::cout<<ts[i]<<" "<<cap<<" "<<c<<" "<<s<<" "<<i64(v)<<"\n";
    }
}
