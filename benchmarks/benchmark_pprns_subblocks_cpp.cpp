// C++17/O3 microbenchmark of four independent algorithms returning q_k.
// Input is already a canonical PPRNS residue vector. Shadow method also
// receives a valid residue of the SAME integer modulo p_{k+1}.
#include <bits/stdc++.h>
using namespace std;
volatile uint64_t sink_ = 0;
using u64=uint64_t;using ll=long long;
int mod(int a,int p){a%=p;return a<0?a+p:a;}
int inv(int a,int p){a=mod(a,p);for(int q=1;q<p;q++)if((ll)a*q%p==1)return q;abort();}
vector<int> primes(int count){vector<int> p;for(int x=2;(int)p.size()<count;x++){bool prime=true;for(int z:p){if(z*z>x)break;if(x%z==0){prime=false;break;}}if(prime)p.push_back(x);}return p;}
struct Base{
 int k,r; vector<int> p; vector<u64>L,B,Mi;
 vector<int> start; vector<vector<int>> invpair, pack;
 vector<vector<u64>> term,shterm;
 int invM,invL;
 Base(int lev):k(lev){
  auto pp=primes(k+1);p.assign(pp.begin(),pp.begin()+k);r=pp[k];
  L.push_back(1);for(int z:p)L.push_back(L.back()*z);
  B={0,0};for(int i=2;i<=k;i++)B.push_back(B.back()+L[i-1]);
  for(int z:p)start.push_back(B[k]%z);
  for(int i=0;i<k;i++){Mi.push_back(L[k]/p[i]);int z=inv(Mi[i]%p[i],p[i]);
   vector<u64> t,st;for(int j=0;j<p[i];j++){int a=((ll)mod(j-start[i],p[i])*z)%p[i];t.push_back((u64)a*Mi[i]);st.push_back((u64)a*(Mi[i]%r));}
   term.push_back(t);shterm.push_back(st);
  }
  invM=inv(L[k]%r,r);invL=inv(L[k-1]%p.back(),p.back());
  invpair.assign(k,vector<int>(k,0));
  for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)invpair[i][j]=inv(p[i],p[j]);
  for(int i=0;i<k-1;i++){vector<int>v;for(int j=0;j<p[i];j++)v.push_back(j*L[i]);pack.push_back(v);}
 }
};
struct Sample{array<uint16_t,12> rr;int shadow,truth;};
vector<uint8_t> buildLUT(const Base &b){
 vector<uint8_t>tb(b.L[b.k-1],255);for(u64 t=0;t<b.L[b.k-1];t++){
  u64 idx=0;for(int i=0;i<b.k-1;i++)idx+=b.pack[i][(b.B[b.k]+t)%b.p[i]];
  if(tb[idx]!=255){cerr<<"duplicate!";abort();}
  tb[idx]=t%b.p.back();
 }for(auto c:tb)if(c==255)abort();return tb;
}
int garner(const Sample &s,const Base &b){
 int a[12];for(int i=0;i<b.k;i++)a[i]=mod(s.rr[i]-b.start[i],b.p[i]);
 for(int i=0;i<b.k-1;i++){int qi=a[i];for(int j=i+1;j<b.k;j++)a[j]=((ll)mod(a[j]-qi,b.p[j])*b.invpair[i][j])%b.p[j];}
 return a[b.k-1];
}
int lookup(const Sample &s,const Base &b,const vector<uint8_t>&tb){
 u64 idx=0;for(int i=0;i<b.k-1;i++)idx+=b.pack[i][s.rr[i]];
 int numer=mod((int)s.rr[b.k-1]-b.start[b.k-1]-tb[idx],b.p.back());
 return ((ll)numer*b.invL)%b.p.back();
}
int direct(const Sample &s,const Base &b){
 u64 C=0;for(int i=0;i<b.k;i++)C+=b.term[i][s.rr[i]];
 return (C/b.L[b.k-1])%b.p.back();
}
int shadow(const Sample &s,const Base &b){
 u64 C=0,z=0;for(int i=0;i<b.k;i++){C+=b.term[i][s.rr[i]];z+=b.shterm[i][s.rr[i]];}
 int dr=mod(s.shadow-b.B[b.k]%b.r,b.r);
 int rho=((ll)mod(z%b.r-dr,b.r)*b.invM)%b.r;
 ll q=(ll)(C/b.L[b.k-1])-(ll)rho*b.p.back();
 if(q<0||q>=b.p.back()){cerr<<"bad q";abort();}
 return q;
}
template<class F> double timing(F f,const vector<Sample>& v,int reps=7){
 vector<double> timings;
 for(int z=0;z<reps;z++){
  uint64_t acc=0;auto st=chrono::steady_clock::now();
  for(const auto &item:v)acc+=f(item);
  auto end=chrono::steady_clock::now();sink_=sink_+acc;
  timings.push_back(chrono::duration<double,nano>(end-st).count()/v.size());
 }
 sort(timings.begin(),timings.end());return timings[reps/2];
}
int main(){
 cout<<"k,method,median_ns_per_query,lut_build_ms,lut_bytes,n_queries,reps\n";
 mt19937_64 mt(744);
 for(int k:{5,6,7,8,9}){
  Base b(k);
  auto beg=chrono::steady_clock::now();auto tb=buildLUT(b);
  auto fin=chrono::steady_clock::now();double build=chrono::duration<double,milli>(fin-beg).count();
  const int N=300000;vector<Sample> v;v.reserve(N);
  for(int z=0;z<N;z++){
   u64 d=mt()%b.L[k],x=b.B[k]+d;Sample sm{};sm.shadow=x%b.r;sm.truth=d/b.L[k-1];
   for(int i=0;i<k;i++){sm.rr[i]=x%b.p[i];}v.push_back(sm);
  }
  for(const auto &sm:v){if(garner(sm,b)!=sm.truth||lookup(sm,b,tb)!=sm.truth||direct(sm,b)!=sm.truth||shadow(sm,b)!=sm.truth){cerr<<"mismatch";return 1;}}
  vector<pair<string,function<int(const Sample&)>>>methods={
   {"Garner",[&](auto &s){return garner(s,b);}},
   {"Lookup",[&](auto &s){return lookup(s,b,tb);}},
   {"Direct CRT",[&](auto &s){return direct(s,b);}},
   {"Shadow rank",[&](auto &s){return shadow(s,b);}},
  };
  for(auto &pr:methods){double ns=timing(pr.second,v);cout<<k<<","<<pr.first<<","<<fixed<<setprecision(3)<<ns<<","<<build<<","<<tb.size()<<","<<N<<",7\n";}
 }
 cerr<<"checksum: "<<sink_<<endl;
}
