// Generate reference-free paired repeat probes on a primary EQX alignment.
// Arguments: source FASTA, source->partner PAF. Output coordinates are half-open.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
struct Island { int a, b, support; };
struct Segment { int a, b, offset; };
using Panel = map<string,vector<Island>>;

template<class F>
void words(const string& seq, F apply) {
    unsigned u=0, v=0;
    int n=0;
    for (int i=0; i<int(seq.size()); ++i) {
        unsigned x;
        switch(seq[i]) {
            case 'a': case 'A': x=0; break;
            case 'c': case 'C': x=1; break;
            case 'g': case 'G': x=2; break;
            case 't': case 'T': x=3; break;
            default: n=0; u=v=0; continue;
        }
        u=((u<<2)|x)&((1u<<30)-1);
        v=(v>>2)|((3u-x)<<28);
        if (++n>=15) apply(i-14,min(u,v));
    }
}

Panel discover(const map<string,string>& genome) {
    vector<uint8_t> count(1u<<30);
    for (const auto& [c,dna]:genome) {
        words(dna,[&](int, unsigned k){ if (count[k]<255) ++count[k]; });
    }
    Panel calls;
    size_t total=0;
    for (const auto& [c,dna]:genome) {
        int n=dna.size();
        vector<int> bp(n+1);
        words(dna,[&](int i,unsigned k){bp[i+1]=count[k]>=4 && count[k]<=250;});
        for(int i=1;i<=n;++i) bp[i]+=bp[i-1];
        vector<pair<int,int>> runs;
        for(int i=0;i+64<=n;++i) {
            if(bp[i+64]-bp[i]<32) continue;
            if(runs.empty() || runs.back().second+48<i) runs.emplace_back(i,i+64);
            else runs.back().second=i+64;
        }
        for(auto [a,b]:runs) {
            while(bp[a]==bp[a+1]) ++a;
            while(bp[b]==bp[b-1]) --b;
            b+=14;
            if(b-a<75 || b-a>1500 || a<400 || b+400>n) continue;
            if(max(bp[a]-bp[a-200],bp[b+200]-bp[b])>40) continue;
            calls[c].push_back({a,b,bp[b-14]-bp[a]});
            ++total;
        }
    }
    cerr<<"dense islands "<<total<<"\n";
    return calls;
}

int main(int argc,char** argv) {
    if(argc!=3) return 2;
    ifstream fasta(argv[1]), paf(argv[2]);
    bool all=string(argv[2])=="--all";
    if(!fasta || (!all && !paf)) return 2;
    map<string,string> dna;
    string name,line;
    while(getline(fasta,line)) {
        if(line.empty()) continue;
        if(line.front()=='>') {
            istringstream(line.substr(1))>>name;
            if(name.empty() || dna.count(name)) return 2;
            dna[name]="";
        } else dna.at(name)+=line;
    }
    if(dna.empty()) return 2;
    auto panel=discover(dna);
    if(all) {
        cout<<"contig\tstart\tend\tsupport\n";
        for (const auto& [chrom,list]:panel) {
            for(auto r:list) {
                cout<<chrom<<'\t'<<r.a<<'\t'<<r.b<<'\t'<<r.support<<'\n';
            }
        }
        return 0;
    }
    cout<<"contig\tstart\tend\tother\tx\ty\tsense\tsupport\n";
    while(getline(paf,line)) {
        string q,t,strand;
        int n,a,b,m,u,v,pairs,cols,mq;
        istringstream row(line);
        if(!(row>>q>>n>>a>>b>>strand>>t>>m>>u>>v>>pairs>>cols>>mq)) return 2;
        if(mq<40 || mq>=255 || line.find("\ttp:A:P")==string::npos) continue;
        if(int(dna.at(q).size())!=n || (strand!="+" && strand!="-")) return 2;
        auto it=panel.find(q);
        if(it==panel.end()) continue;
        bool reverse=strand=="-";
        int begin=reverse?n-b:a, end=reverse?n-a:b;
        size_t p=line.find("\tcg:Z:");
        if(p==string::npos) return 2;
        int i=begin,j=u,k=0;
        vector<Segment> matches;
        for(p+=6;p<line.size() && line[p]!='\t';++p) {
            char op=line[p];
            if(op>='0' && op<='9') { k=10*k+op-'0'; continue; }
            if(!k || string("=XID").find(op)==string::npos) return 2;
            if(op=='=') matches.push_back({i,i+k,j-i});
            if(op!='D') i+=k;
            if(op!='I') j+=k;
            k=0;
        }
        if(i!=end || j!=v || k) return 2;
        for(auto r:it->second) {
            int lo=reverse?n-r.b:r.a, hi=reverse?n-r.a:r.b;
            if(lo<begin+400 || hi>end-400) continue;
            auto start=lower_bound(matches.begin(),matches.end(),lo-200,
                                   [](const Segment& s,int p){return s.b<=p;});
            int left=0,right=0,body=0,x=-1,y=-1;
            for(auto s=start;s!=matches.end() && s->a<hi+200;++s) {
                auto span=[&](int l,int h){ return max(0,min(h,s->b)-max(l,s->a)); };
                left+=span(lo-200,lo); right+=span(hi,hi+200); body+=span(lo,hi);
                if(span(lo,lo+10)>0 && x<0) x=lo+s->offset;
                if(span(hi-10,hi)>0) y=hi+s->offset;
            }
            if(min(left,right)<120 || x<u+400 || y>v-400 || y<=x) continue;
            if(5*abs(y-x-(hi-lo))>hi-lo || 20*body<13*max(hi-lo,y-x)) continue;
            cout<<q<<'\t'<<r.a<<'\t'<<r.b<<'\t'<<t<<'\t'<<x<<'\t'<<y<<'\t'
                <<strand<<'\t'<<r.support<<'\n';
        }
    }
}
