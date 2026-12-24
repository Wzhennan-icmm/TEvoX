// Whole-assembly search for longer intervals in one genome, without a TE library.
// Coordinates in output are on each FASTA's forward strand and half-open.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <set>
#include <string>
#include <vector>

namespace {
using std::string;
using std::vector;
constexpr int K=14, W=28, MASK=(1<<(2*K))-1;
struct Sequence {string name, bases; int offset;};
struct Anchor {int q,t;};
struct Pair {Anchor a,b;};
constexpr auto alphabet="ACGT";
int code(char c) {
    switch(c) {case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return 4;}
}
template<class F> void fasta(const string& file,F emit) {
    std::ifstream f(file);
    if(!f) throw std::runtime_error("cannot open "+file);
    Sequence s; string line; std::set<string> names;
    int length=0;
    auto flush=[&] {
        if(!s.name.empty()) {
            if(s.bases.empty()) throw std::runtime_error("empty record");
            s.offset=length;
            if(s.bases.size()>static_cast<size_t>(2000000000-length-1))
                throw std::runtime_error("genome exceeds index limit");
            length+=static_cast<int>(s.bases.size())+1;
            emit(std::move(s)); s=Sequence();
        }
    };
    while(std::getline(f,line)) {
        if(!line.empty() && line[0]=='>') {
            flush(); s.name=line.substr(1,line.find_first_of(" \t\r")-1);
            if(s.name.empty() || !names.insert(s.name).second) throw std::runtime_error("empty or repeated FASTA name");
        } else for(unsigned char c:line) if(!std::isspace(c)) {
            if(s.name.empty()) throw std::runtime_error("missing FASTA name");
            s.bases.push_back(static_cast<char>(std::toupper(c)));
        }
    }
    flush();
    if(!f.eof() || !length) throw std::runtime_error("invalid FASTA");
}
template<class F> void words(const string& seq,F emit) {
    int fw=0,rc=0,n=0;
    for(int i=0;i<static_cast<int>(seq.size());++i) {
        int x=code(seq[i]);
        if(x>3) {fw=rc=n=0;continue;}
        fw=((fw<<2)|x)&MASK; rc=(rc>>2)|((3-x)<<(2*K-2));
        if(++n>=K && fw!=rc) emit(i+1-K,std::min(fw,rc),fw<rc?1:-1);
    }
}
struct Best {int score,used;};
// Global outer anchor, free choice of target cut on the internal side.
vector<Best> extend(const string& a,const string& b) {
    int n=static_cast<int>(a.size()),m=static_cast<int>(b.size());
    vector<int> old(n+W+2,-100000),row=old;
    vector<Best> best(n+1);
    for(int i=0;i<=n;++i) {
        int lo=std::max(0,i-W), hi=std::min(m,i+W);
        best[i]={-100000,0};
        if(lo) row[lo-1]=-100000;
        for(int j=lo;j<=hi;++j) {
            if(!i || !j) row[j]=-3*(i+j);
            else row[j]=std::max({row[j-1]-3,old[j]-3,old[j-1]+(a[i-1]==b[j-1]?2:-2)});
            if(row[j]>best[i].score) best[i]={row[j],j};
        }
        row[hi+1]=-100000; row.swap(old);
    }
    return best;
}
class Index {
    vector<int32_t> index;
    vector<Sequence> db;
public:
    explicit Index(const string& path):index(MASK+1) {
        fasta(path,[&](Sequence&& s) {
            words(s.bases,[&](int i,int k,int sign) {
                auto& entry=index[k]; entry=entry?std::numeric_limits<int32_t>::min():sign*(s.offset+i+1);
            });
            db.push_back(std::move(s));
        });
    }
    void test(const Sequence& query,Pair left,Pair right) const {
        int q=left.b.q+K,n=right.a.q-q;
        int t=left.b.t+K,m=right.a.t-t;
        if(n<=-K || n>460 || m-n<28 || m-n>12024) return;
        // Both exact anchors can include a duplicated target site. Shift
        // the left cut to the start of that overlap, recording all ties.
        int shared=std::max(0,-n);
        n+=shared; m+=shared; q-=shared; t-=shared;
        bool forward=t>0;
        int u=(forward?t:-right.a.t)-1;
        auto it=std::upper_bound(db.begin(),db.end(),u,[](int pos,const Sequence& s){return pos<s.offset;});
        if(it==db.begin()) return;
        const auto& target=*--it;
        int lo=target.offset+1,hi=lo+static_cast<int>(target.bases.size());
        if((forward && (left.a.t<lo || right.b.t+K>hi)) ||
           (!forward && (-right.b.t-K<lo || -left.a.t>hi))) return;
        u-=target.offset;
        string a=query.bases.substr(q,n),b=target.bases.substr(u,m);
        if(a.find_first_not_of(alphabet)!=string::npos || b.find_first_not_of(alphabet)!=string::npos) return;
        if(!forward) {
            std::reverse(b.begin(),b.end());
            for(char& c:b) c=alphabet[3-code(c)];
        }
        auto l=extend(a,b);
        std::reverse(a.begin(),a.end()); std::reverse(b.begin(),b.end());
        auto r=extend(a,b);
        int best=-100000,first=0,last=0;
        for(int i=0;i<=n;++i) {
            int v=l[i].score+r[n-i].score;
            if(v>best) {best=v;first=last=i;}
            if(v==best) last=i;
        }
        int x=l[first].used,y=m-r[n-first].used;
        if(y-x<28 || y-x>12000 || best<0) return;
        int start=u+(forward?x:m-y),end=start+y-x;
        std::cout<<query.name<<'\t'<<q+first<<'\t'<<q+last+shared<<'\t'<<target.name<<'\t'
                 <<start<<'\t'<<end<<'\t'<<(forward?'+':'-')<<'\t'<<n<<'\t'<<best<<'\n';
    }
    void scan(const Sequence& q) const {
        std::array<Anchor,256> recent{};
        int count=0;
        Pair prev{}; bool seen=false;
        words(q.bases,[&](int i,int k,int sign) {
            int pos=index[k];
            if(pos==0 || pos==std::numeric_limits<int32_t>::min()) return;
            // The oriented coordinate increases along the query on either strand.
            int j=pos*sign;
            if(j<0) j-=K;
            int chosen=-1;
            for(int z=count-1;z>=0 && z>=count-256;--z) {
                auto p=recent[z&255];
                int gap=i-p.q;
                if(gap>125) break;
                if(gap<K || (j>0)!=(p.t>0)) continue;
                int dt=j-p.t;
                if(dt>=K && std::abs(gap-dt)<=6) {chosen=z;break;}
            }
            if(chosen>=0) {
                Pair cur{recent[chosen&255],{i,j}};
                if(seen && (cur.a.t>0)==(prev.b.t>0)) {
                    int d=cur.a.q-prev.b.q;
                    if(d>0 && cur.a.t-prev.b.t-d>=28) test(q,prev,cur);
                }
                prev=cur;seen=true;
            }
            recent[count++&255]={i,j};
        });
    }
};
} // namespace

int main(int argc,char** argv) {
    if(argc<3) {std::cerr<<"usage: tevox-discover-scan carrier.fa control.fa ...\n";return 2;}
    try {
        std::ios::sync_with_stdio(false);
        Index db(argv[1]);
        for(int i=2;i<argc;++i) {
            std::cout<<"#control\t"<<i-2<<'\n';
            fasta(argv[i],[&](const Sequence& q){db.scan(q);});
            std::cout.flush();
        }
        return std::cout?0:2;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
