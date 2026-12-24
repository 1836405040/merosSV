// Long maximal exact matches between a child contig and oriented parent contigs.
#include <iostream>
#include <unordered_map>
#include <vector>
#include <cstring>
#include <string>
#include <cstdint>
using namespace std;
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 string s,t; if(!(cin>>s))return 1;
 int n=s.size(); unordered_multimap<uint64_t,int> index;
 auto code=[](char c){return (c>>1)&3;};
 for(int i=0;i+512<=n;i+=2048){
   uint64_t key=0;
   for(int j=0;j<32;j++)key=key*4+code(s[i+j]);
   index.emplace(key,i);
 }
 int id=-1;
 while(cin>>t){
   ++id;int m=t.size();uint64_t key=0;unordered_map<int,int> seen;
   for(int k=0;k<m;k++){
     key=key*4+code(t[k]);int j=k-31;if(j<0||j+512>m)continue;
     auto bounds=index.equal_range(key);
     for(auto p=bounds.first;p!=bounds.second;++p){
       int i=p->second,d=j-i;
       if(memcmp(s.data()+i,t.data()+j,512))continue;
       if(seen[d]>=i+512)continue;
       int a=i,b=i+512;
       while(a>0&&a+d>0&&s[a-1]==t[a+d-1])--a;
       while(b<n&&b+d<m&&s[b]==t[b+d])++b;
       seen[d]=b;
       if(b-a>=8000&&s.substr(a,b-a).find_first_not_of("ACGT")==string::npos)
         cout<<id<<' '<<a<<' '<<b<<' '<<d<<'\n';
     }
   }
 }
}
