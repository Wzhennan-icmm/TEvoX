// Whole-genome exact 14-mer lookup. Two arms are scored independently.
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

namespace {
constexpr int K=14, W=1500;
constexpr unsigned MASK=(1u<<(2*K))-1;
struct Region {
    string name, dna;
    int origin;
};
vector<Region> load(const string& path) {
    ifstream f(path);
    if(!f) throw runtime_error(path);
    vector<Region> data;
    string l;
    while(getline(f,l)) {
        if(l.empty()) continue;
        if(l[0]=='>') {
            long long origin=data.empty()?1:static_cast<long long>(data.back().origin)+data.back().dna.size()+W+1;
            if(origin>2000000000LL) throw runtime_error("target too large");
            data.push_back({l.substr(1,l.find_first_of(" \t\r")-1),"",int(origin)});
        } else {
            if(data.empty()) throw runtime_error("header required");
            for(char c:l) if(!isspace(static_cast<unsigned char>(c))) data.back().dna+=char(toupper(static_cast<unsigned char>(c)));
        }
    }
    if(data.empty() || data.back().dna.size()+data.back().origin>2000000000u) throw runtime_error(path);
    return data;
}
inline int code(char c) {
    return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:4;
}
template<typename Callback>
void walk(const string& s,int begin,int end,Callback consume) {
    unsigned word=0,rc=0;
    int run=0;
    for(int i=begin;i<end;i++) {
        unsigned x=code(s[i]);
        if(x>3) {run=0; word=rc=0;continue;}
        word=((word<<2)|x)&MASK;
        rc=(rc>>2)|((3u-x)<<(2*(K-1)));
        if(++run>=K && word!=rc) consume(i-K+1,min(word,rc),word<rc?1:-1);
    }
}
struct Seed {int pos,arm;};
struct Arm {int p=0,n=0,rival=0,near=W,far=0;};
Arm find_arm(const string& s,int boundary,bool left,const vector<int>& index) {
    vector<Seed> hits;
    walk(s,left?max(0,boundary-W):boundary,left?boundary:min(int(s.size()),boundary+W),
         [&](int q,unsigned word,int dir) {
            int p=index[word];
            if(p==0 || p==INT32_MIN) return;
            p*=dir;
            // Reverse strand represented as minus the right endpoint on the forward axis.
            if(p<0) p-=K;
            hits.push_back({p+boundary-q,left?boundary-q-K:q-boundary});
         });
    if(hits.size()<4) return {};
    sort(hits.begin(),hits.end(),[](Seed a,Seed b){return a.pos<b.pos;});
    Arm best;
    for(size_t i=0,j;i<hits.size();i=j) {
        uint64_t bins=0;
        int near=W,far=0;
        vector<int> local;
        for(j=i;j<hits.size() && hits[j].pos-hits[i].pos<=120;j++) {
            int d=hits[j].arm;
            bins|=uint64_t(1)<<(d/32);
            near=min(near,d);
            far=max(far,d);
            if(d<=280) local.push_back(hits[j].pos);
        }
        int count=__builtin_popcountll(bins);
        if(count<3) continue;
        int p=local.empty()?hits[(i+j)/2].pos:local[local.size()/2];
        if(count>best.n) best={p,count,best.n,near,far};
        else best.rival=max(best.rival,count);
    }
    return best;
}
}

int main(int argc,char** argv) {
    try {
        if(argc<3) throw runtime_error("target.fa [prefix:query.fa ...] < loci.tsv");
        auto data=load(argv[1]);
        vector<int> index(MASK+1);
        map<int,int> chrom;
        for(size_t k=0;k<data.size();k++) {
            auto& r=data[k];
            chrom[r.origin]=int(k);
            walk(r.dna,0,int(r.dna.size()),[&](int i,unsigned w,int dir) {
                index[w]=index[w]?INT32_MIN:dir*(r.origin+i);
            });
        }
        map<string,string> sources;
        for(int i=2;i<argc;i++) {
            string arg=argv[i];
            auto j=arg.find(':');
            if(j==string::npos) throw runtime_error("missing prefix");
            for(auto& r:load(arg.substr(j+1))) {
                if(!sources.emplace(arg.substr(0,j)+":"+r.name,move(r.dna)).second)
                    throw runtime_error("duplicate query");
            }
        }
        string name,c;
        int a,b;
        while(cin>>name>>c>>a>>b) {
            const string& s=sources.at(c);
            if(a<0 || a>b || b>int(s.size())) throw runtime_error("bad boundaries "+name);
            Arm x=find_arm(s,a,true,index);
            if(x.n<4 || x.near>280 || x.rival*2>x.n) continue;
            Arm y=find_arm(s,b,false,index);
            if(y.n<4 || y.near>280 || y.rival*2>y.n || (x.p>0)!=(y.p>0)) continue;
            int d=y.p-x.p;
            if(d< -500 || d>max(1000,2*(b-a))) continue;
            auto u=chrom.upper_bound(abs(x.p)),v=chrom.upper_bound(abs(y.p));
            if(u!=v || u==chrom.begin()) continue;
            const Region& r=data[prev(u)->second];
            int left=abs(x.p)-r.origin,right=abs(y.p)-r.origin;
            if(max(left,right)>int(r.dna.size())) continue;
            cout<<name<<'\t'<<r.name<<'\t'<<left<<'\t'<<right<<'\t'<<(x.p>0?'+':'-')
                <<'\t'<<d<<'\t'<<x.n<<'\t'<<y.n<<'\t'<<x.rival<<'\t'<<y.rival
                <<'\t'<<x.near<<'\t'<<y.near<<'\t'<<x.far<<'\t'<<y.far<<'\n';
        }
        if(!cin.eof()) throw runtime_error("malformed input");
    } catch(const exception& e) {
        cerr<<e.what()<<"\n";
        return 2;
    }
}
