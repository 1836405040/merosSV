// Verify previously discovered paths in archived assemblies, without new variant discovery.
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <unordered_map>
#include <cstdint>
using namespace std;
struct motif{string name,seq;int offset;};
int main(int argc,char**argv){
 if(argc<3)return 2;
 ifstream manifest(argv[1]);string id,z;
 unordered_multimap<uint64_t,motif> db;
 vector<unsigned char> possible(1<<23);constexpr int mask=(1<<23)-1;
 constexpr uint64_t base=131;
 uint64_t factor=1;for(int k=0;k<512;k++)factor*=base;
 while(manifest>>id>>z){
   int p=(z.size()-512)/2;
   uint64_t v=0;for(int i=0;i<512;i++)v=v*base+z[p+i];
   possible[v&mask]=1;db.emplace(v,motif{id,z,p});
 }
 if(!db.size())return 3;
 auto scan=[&](string name,string &seq){
   uint64_t hash=0;
   for(int i=0;i<int(seq.size());i++){
     hash=hash*base+seq[i];if(i>=512)hash-=factor*seq[i-512];
     if(i<511||!possible[hash&mask])continue;
     auto a=db.equal_range(hash);
     for(auto j=a.first;j!=a.second;++j){
       auto &q=j->second;int p=i-511-q.offset;
       if(p>=0&&seq.compare(p,q.seq.size(),q.seq)==0)cout<<q.name<<"\t"<<name<<"\t"<<p<<"\n";
     }
   }
 };
 for(int i=2;i<argc;i++){
   ifstream in(argv[i]);if(!in)return 4;
   string row,name,s;
   while(getline(in,row)){
     if(row.empty())continue;
     if(row[0]=='>'){scan(name,s);s.clear();name=row.substr(1,row.find_first_of(" \t")-1);}
     else {for(char x:row)if(x!='\r')s+=toupper(x);}
   }
   scan(name,s);
 }
}
