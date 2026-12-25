// Select a spot by independent left and right host words. Never index the body.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
using namespace std;
constexpr int K=15;
struct Word { uint32_t key=0; int side=0; };
constexpr uint32_t SIZE=1u<<22;
vector<Word> indexWords(SIZE);
Word& entry(uint32_t k) {
    uint32_t z=(k*2654435761u)>>(32-22);
    while(indexWords[z].side && indexWords[z].key!=k) z=(z+1)&(SIZE-1);
    return indexWords[z];
}
template<class F> void scan(string_view s,F f) {
    static const auto lut=[]{
        array<int,256> a{};a.fill(-1); int i=0;
        for(auto b:string("ACGT"))a[b]=i++;
        return a;
    }();
    uint32_t x=0,y=0;int n=0,i=0;
    for(unsigned char b:s) {
        int c=lut[b];++i;
        if(c<0){x=y=n=0;continue;}
        x=((x<<2)|c)&((1u<<(2*K))-1);
        y=(y>>2)|(uint32_t(3-c)<<(2*K-2));
        if(++n>=K && f(entry(min(x,y)),min(x,y),i))break;
    }
}
int main(int argc,char** argv) {
    if(argc!=3)return 2;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    ifstream in(argv[1]);
    string k,l,r,line;
    vector<string> names;
    int sides=0;
    while(in>>k>>l>>r){
        names.push_back(k);
        if(names.size()>200 || l.size()>1100 || r.size()>1100)return 3;
        for(const auto& wing:{l,r}) {
            ++sides;
            scan(wing,[&](Word& w,uint32_t key,int){
                w.side=w.side?-1:sides; w.key=key;return false;
            });
        }
    }
    if(!sides)return 4;
    vector<int> hits(sides+1),prev(sides+1);
    long long row=0,selected=0,all=0,usable=0,eligible=0;
    bool rs=string(argv[2])=="rs";
    while(getline(cin,line)){
        ++row;
        string_view s(line);
        auto col=[&](){
            auto t=s.find('\t');
            if(t==s.npos)throw invalid_argument("missing column");
            auto field=s.substr(0,t);
            s.remove_prefix(t+1);return stoi(string(field));
        };
        int id=col();
        int a=0,b=0;
        if(rs){a=col();b=col();}
        all+=s.size();
        if(rs){
            if(a<0 || b<0 || b>int(s.size()))throw runtime_error("bad HQ clip");
            if(b<=a)continue;
            s=s.substr(a,b-a);
        }
        usable+=s.size();
        if(s.size()<800)continue;
        ++eligible;
        fill(hits.begin(),hits.end(),0);
        fill(prev.begin(),prev.end(),0);
        int found=-1;
        scan(s,[&](Word& w,uint32_t,int p){
            int j=w.side;
            if(j>0 && p-prev[j]>=K) {
                prev[j]=p;
                if(++hits[j]>=2 && hits[j%2?j+1:j-1]>=2){
                    found=(j-1)/2;return true;
                }
            }
            return false;
        });
        if(found>=0) {
            cout<<'>'<<row<<'_'<<id<<'_'<<a<<'_'<<names[found]<<'\n'<<s<<'\n';
            ++selected;
        }
    }
    cerr<<row<<'\t'<<all<<'\t'<<usable<<'\t'<<eligible<<'\t'<<selected<<'\n';
    if(!cin.eof() || !cout)return 5;
}
