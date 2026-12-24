#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <unordered_map>
#include <cstdint>
using namespace std;
struct Hit {int n=0,ci=-1,p=0,o=0;};
template<class F>void scan(const string&s,F f){
 uint64_t a=0,b=0,mask=(1ULL<<62)-1;int n=0;
 for(int j=0;j<int(s.size());j++){
  int v;
  switch(s[j]){case 'A':v=0;break;case 'C':v=1;break;case 'G':v=2;break;case 'T':v=3;break;default:n=0;a=b=0;continue;}
  a=((a<<2)|v)&mask;b=(b>>2)|(uint64_t(3-v)<<60);
  if(++n>=31)f(j-30,min(a,b),a<b?1:-1);
 }
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);
 if(argc!=3)return 1;
 ifstream q(argv[1]),fa(argv[2]);if(!q||!fa)return 2;
 string label,s;vector<pair<string,string>> query;unordered_map<uint64_t,Hit> db;
 while(q>>label>>s){query.emplace_back(label,s);scan(s,[&](int p,uint64_t k,int o){if(p%7==0)db.try_emplace(k);});}
 string line;vector<string>names;int ci=-1;s.clear();
 auto run=[&](){scan(s,[&](int p,uint64_t k,int o){auto it=db.find(k);if(it==db.end())return;
    auto &h=it->second;h.n++;h.ci=ci;h.p=p;h.o=o;});s.clear();};
 while(getline(fa,line)){
  if(line.empty())continue;
  if(line[0]=='>'){run();names.push_back(line.substr(1,line.find_first_of(" \t\r")-1));ci++;}
  else for(char c:line)if(c!='\r')s+=toupper(c);
 }
 run();if(ci<0)return 3;
 for(auto &v:query)scan(v.second,[&](int p,uint64_t k,int o){if(p%7)return;
 auto &h=db.at(k);
 if(h.n==1)cout<<v.first<<'\t'<<p<<'\t'<<names[h.ci]<<'\t'<<h.p<<'\t'<<h.o*o<<'\t'<<k<<'\n';});
}
