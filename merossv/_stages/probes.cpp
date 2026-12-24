// Emit molecules with both probes. Sequence and ID retained only in pipe.
#include <zlib.h>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <cstring>
using namespace std;
struct hit{int id,side;string motif;};
int main(int argc,char**argv){
 if(argc!=2)return 1;
 ios::sync_with_stdio(false);cin.tie(nullptr);
 string probe;int id,side;
 unordered_multimap<uint64_t,hit> db;
 auto code=[](char c){return (c>>1)&3;};
 while(cin>>id>>side>>probe){
   uint64_t key=0;
   for(int j=0;j<32;j++)key=key*4+code(probe[j]);
   db.emplace(key,hit{id,side,probe});
 }
 gzFile f=gzopen(argv[1],"rb");if(!f)return 2;
 static char buf[2000000];
 while(gzgets(f,buf,sizeof buf)){
   if(buf[0]!='@')return 3;
   string name(buf+1);name.resize(name.find_first_of(" \t\r\n"));
   if(!gzgets(f,buf,sizeof buf))return 4;
   int n=strcspn(buf,"\r\n");uint64_t key=0;
   unordered_map<int,int> mask;
   for(int j=0;j<n;j++){
     key=key*4+code(buf[j]);if(j<31)continue;
     auto q=db.equal_range(key);
     for(auto i=q.first;i!=q.second;++i){
       const auto &h=i->second;
       if(j-31+int(h.motif.size())<=n&&!memcmp(buf+j-31,h.motif.data(),h.motif.size()))mask[h.id]|=h.side;
     }
   }
   bool any=false;
   for(auto [k,m]:mask)if(m==3){cout<<k<<' ';any=true;}
   if(any){buf[n]=0;cout<<'\t'<<name<<'\t'<<buf<<'\n';}
   if(!gzgets(f,buf,sizeof buf)||buf[0]!='+'||!gzgets(f,buf,sizeof buf)||int(strcspn(buf,"\r\n"))!=n)return 5;
 }
 return gzclose(f)==Z_OK?0:6;
}
