// Candidate retrieval only. No allele calls from k-mer presence.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <string>
#include <vector>
#include <unordered_map>
#include <zlib.h>
using namespace std;
struct Site {string k,c; int a,b;};
struct Marker{string k,c; int x,n; uint64_t forward;};
constexpr int K=21;
constexpr uint64_t mask=(1ULL<<(K*2))-1;
constexpr uint64_t sizeTab=1<<20;
bool pre[sizeTab];
int lut[256];
unordered_map<uint64_t,Marker> words;
template<class Action> void scan(const string& s,Action action) {
    uint64_t f=0,b=0;
    int pos=0,n=0;
    for (unsigned char c:s){
        int x=lut[c]; ++pos;
        if (x<0){f=b=n=0;continue;}
        f=((f<<2)|x)&mask;
        b=(b>>2)|(uint64_t(3-x)<<(K*2-2));
        if (++n>=K && action(min(f,b),f,pos-K))break;
    }
}
uint64_t hashkey(uint64_t a){return (a*11400714819323198485ULL)>>(64-20);}
template<class F> void genome(const string& path,F fn){
    ifstream file(path);
    string l,c,s;
    while(getline(file,l)){
        if(l.empty())continue;
        if(l[0]=='>'){
            if(!c.empty())fn(c,s);
            c=l.substr(1,l.find(' ')-1);s.clear();
        }else s+=l;
    }
    if(!c.empty())fn(c,s);
    if(!file.eof())throw runtime_error("fasta");
}
int main(int argc,char**argv){
    if(argc!=5)return 1;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    fill(lut,lut+256,-1);int j=0;
    for(char x:string("ACGT")){lut[int(x)]=lut[tolower(x)]=j++;}
    string d=argv[2],line;
    ifstream sites(d+"/targets.tsv");getline(sites,line);
    vector<Site> targets;
    Site t;
    while(sites>>t.k>>t.c>>t.a>>t.b)targets.push_back(t);
    if(targets.size()!=7)return 2;
    genome(argv[1],[&](const string& c,const string&s){
        for(const auto& a:targets)if(a.c==c){
            for(int x:{a.a-240,a.b})scan(s.substr(x,240),[&](uint64_t k,uint64_t f,int i){
                pre[hashkey(k)]=true;
                words[k]={a.k,c,x+i,0,f};
                return false;});
        }
    });
    genome(argv[1],[&](const string&,const string&s){
        scan(s,[&](uint64_t k,uint64_t,int){
            if(pre[hashkey(k)]){
                auto w=words.find(k);
                if(w!=words.end())w->second.n++;
            }
            return false;
        });
    });
    fill(pre,pre+sizeTab,false);
    ofstream marks(d+"/markers.tsv");
    marks<<"id\tpos\tcopies\n";
    map<pair<string,int>,int> ordered;
    for(auto &w:words){
        if(w.second.n==1)pre[hashkey(w.first)]=true;
        ordered[{w.second.k,w.second.x}]=w.second.n;
    }
    for(auto& w:ordered)marks<<w.first.first<<'\t'<<w.first.second<<'\t'<<w.second<<'\n';
    marks.close();
    gzFile out=gzopen(argv[4],"wb");
    if(!out)return 3;
    long row=0,hits=0;
    string r;
    while(getline(cin,r)){
        ++row;
        if(r.size()!=302)return 4;
        bool found=false;
        scan(r,[&](uint64_t k,uint64_t,int pos){
            if((pos>130 && pos<151) || !pre[hashkey(k)])return false;
            auto w=words.find(k);
            if(w!=words.end() && w->second.n==1)found=true;
            return found;
        });
        if(found){
            if(gzprintf(out,"%ld\t%s\n",row,r.c_str())<0)return 5;
            ++hits;
        }
    }
    if(!cin.eof()||row!=stol(argv[3]) || gzclose(out)!=Z_OK)return 6;
    ofstream counts(d+"/counts.tsv");
    counts<<"run\tspots\tbases\tselected\nSRR12340897\t"<<row<<'\t'<<row*302<<'\t'<<hits<<'\n';
    cerr<<row<<" pairs, "<<hits<<" selected\n";
}
