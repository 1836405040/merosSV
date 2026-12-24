#include <zlib.h>
#include <cstdint>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <unordered_map>
#include <cstring>
using namespace std;
struct Probe { int id,dir,side,offset; string z; };
using Key=uint64_t;
static inline unsigned code(char c){return (c>>1)&3;}
int main(int argc,char** argv){
 if(argc!=2)return 1;
 ios::sync_with_stdio(false);cin.tie(nullptr);
 unordered_map<Key,vector<Probe>> db;
 vector<unsigned char> flag(1<<23);constexpr unsigned mask=(1<<23)-1;
 int i,d,h,l;string z;
 while(cin>>i>>d>>h>>l>>z){
  Key key=0;for(int j=0;j<32;j++)key=key*4+code(z[j]);
  db[key].push_back({i,d,h,l,z});flag[key&mask]=1;
 }
 if(db.empty())return 0;
 gzFile f=gzopen(argv[1],"rb");if(!f)return 2;
 static char buf[2000000];
 while(gzgets(f,buf,sizeof buf)){
  if(buf[0]!='@')return 3;
  string name(buf+1); name.resize(name.find_first_of(" \t\r\n"));
  if(!gzgets(f,buf,sizeof buf))return 4;
  int n=strcspn(buf,"\r\n");Key key=0;
  unordered_map<int,vector<pair<int,int>>> v;
  for(int j=0;j<n;j++){
   key=key*4+code(buf[j]);if(j<31||!flag[key&mask])continue;
   auto it=db.find(key);if(it==db.end())continue;
   for(auto &p:it->second){
    int u=j-31,m=p.z.size();if(u+m>n||memcmp(buf+u,p.z.data(),m))continue;
    int a=p.dir==1?u:n-u-m;
    v[p.id*p.dir].push_back({p.side,a-p.offset});
   }
  }
  for(auto &r:v){
   int best=0;
   for(auto &x:r.second)if(x.first==2){
    int k=2;
    for(auto &y:r.second)if(abs(y.second-x.second)<=max(20,n/400))k|=y.first;
    best|=k;
   }
   if(best)cout<<abs(r.first)<<"\t"<<name<<"\t"<<best<<"\n";
  }
  if(!gzgets(f,buf,sizeof buf)||buf[0]!='+'||!gzgets(f,buf,sizeof buf)||int(strcspn(buf,"\r\n"))!=n)return 5;
 }
 return gzclose(f)==Z_OK?0:6;
}
