// Directed host localization. All strings are already on the comparison strand.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;

namespace {
constexpr int LOW=-1000000, W=72, CORE=8;
using Profile=vector<int>;
using Donors=vector<string>;
using Matrix=vector<array<Profile,2>>;

// Target prefix free, last eight columns gapless to retain the cut.
// Affine gap cost 5+n. Select a score at every target endpoint.
Profile arm(const string& q,const string& t) {
    int n=int(t.size());
    Profile prev(n+1),cur(n+1),v(n+1,LOW);
    for(int i=1;i<=int(q.size());++i){
        cur[0]=i>int(q.size())-CORE ? LOW : -5-i;
        int h=LOW;
        for(int j=1;j<=n;++j){
            v[j]=max(prev[j]-6,v[j]-1);
            h=max(cur[j-1]-6,h-1);
            int a=prev[j-1]+(t[j-1]==q[i-1]?2:-2);
            cur[j]=i>int(q.size())-CORE ? a : max({a,v[j],h});
        }
        swap(cur,prev);
    }
    return prev;
}

struct Rank {
    int first=LOW,second=LOW;
    void observe(int s){
        if(s>=first){second=first;first=s;}
        else second=max(second,s);
    }
};

struct Fit {
    int cut=0,score=LOW,runner=LOW,lo=0,hi=0,left=0,right=0;
    int left_score=0,right_score=0,gain=0,support=0,arm_support=0;
};

Fit locate(const string& t,const Donors& donors,int mid,int w,bool detail) {
    int n=int(t.size());
    Matrix m;
    string reverse_t(t.rbegin(),t.rend());
    for(const auto& d:donors){
        string right=d.substr(mid,w);
        reverse(right.begin(),right.end());
        m.push_back({arm(d.substr(mid-w,w),t),arm(right,reverse_t)});
    }
    Fit best;
    Profile joint(n+1),left(n+1),right(n+1);
    int start=W-12;
    best.left=best.right=start;
    for(int j=start;j<=n-start;++j){
        Rank a,b,combined;
        for(const auto& p:m){
            int l=p[0][j],r=p[1][n-j];
            combined.observe(l+r+min(l,r));
            a.observe(l);
            b.observe(r);
        }
        joint[j]=combined.second;
        left[j]=a.second;right[j]=b.second;
        if(joint[j]>best.score){best.cut=j;best.score=joint[j];}
        if(left[j]>left[best.left])best.left=j;
        if(right[j]>right[best.right])best.right=j;
    }
    if(!detail)return best;
    const int c=best.cut;
    best.lo=best.hi=c;
    for(int j=start;j<=n-start;++j){
        if(abs(c-j)>6)best.runner=max(best.runner,joint[j]);
        if(joint[j]>=best.score-4){best.lo=min(best.lo,j);best.hi=max(best.hi,j);}
    }
    best.left_score=left[c];best.right_score=right[c];
    best.gain=left[best.left]-left[c]+right[best.right]-right[c];
    for(size_t i=0;i<m.size();++i){
        if(min(m[i][0][c],m[i][1][n-c])<18)continue;
        ++best.arm_support;
        int a=0,b=0;
        for(int k=0;k<12;++k){
            a+=donors[i][mid-1-k]==t[c-1-k];
            b+=donors[i][mid+k]==t[c+k];
        }
        if(min(a,b)>=6 && a+b>=14)++best.support;
    }
    return best;
}

using Word=uint64_t;
using Probe=array<Word,2>;
static inline int matches(Word x,Word y){
    Word z=x^y;
    z=(z|(z>>1))&UINT64_C(0x5555555555555555);
    z=(z&UINT64_C(0x3333333333333333))+((z>>2)&UINT64_C(0x3333333333333333));
    z=(z+(z>>4))&UINT64_C(0x0f0f0f0f0f0f0f0f);
    return 32-int((z*UINT64_C(0x0101010101010101))>>56);
}
static inline Word code(char c) {
    return c=='A'?0:c=='C'?1:c=='G'?2:3;
}
Probe packed(const string& s,int j) {
    Word a=0,b=0;
    for(int k=0;k<32;++k){
        a=(a<<2)|code(s[j-32+k]);b=(b<<2)|code(s[j+k]);
    }
    return {a,b};
}

int threshold(const vector<Probe>& q,Probe t) {
    Rank r;
    for(auto p:q)r.observe(matches(p[0],t[0])+matches(p[1],t[1]));
    return r.second;
}

bool exceeds(const vector<Probe>& q,const string& s,int observed) {
    auto cur=packed(s,32);
    int last=int(s.size())-32;
    for(int j=32;;++j){
        if(threshold(q,cur)>=observed)return true;
        if(j==last)return false;
        cur[0]=(cur[0]<<2)|(cur[1]>>62);
        cur[1]=(cur[1]<<2)|code(s[j+32]);
    }
}

void measure(const string& key,const Donors& donors,const string& t,int mid,int draws,unsigned seed) {
    Fit f=locate(t,donors,mid,W,true);
    int before=locate(t,donors,mid-12,W,false).cut;
    int after=locate(t,donors,mid+12,W,false).cut;
    int context=min(216,mid);
    int outer=context==W ? f.cut : locate(t,donors,mid,context,false).cut;
    vector<Probe> q;
    for(const auto& d:donors)q.push_back(packed(d,mid));
    int observed=threshold(q,packed(t,f.cut)),ge=0;
    mt19937 rng(seed);
    for(int i=0;i<draws;++i){
        string s=t;
        for(uint32_t k=uint32_t(s.size()/6);k>1;--k){
            uint32_t x;
            do{x=uint32_t(rng());}while(x<(0u-k)%k);
            for(int j=0;j<6;++j)swap(s[(k-1)*6+j],s[(x%k)*6+j]);
        }
        ge+=exceeds(q,s,observed);
    }
    cout<<key<<' '<<f.cut<<' '<<f.lo<<' '<<f.hi<<' '<<f.score<<' '<<f.runner<<' '
        <<f.left_score<<' '<<f.right_score<<' '<<f.left<<' '<<f.right<<' '<<f.gain<<' '
        <<f.arm_support<<' '<<f.support<<' '<<before<<' '<<after<<' '<<outer<<' '
        <<observed<<' '<<ge<<'\n';
}
}

int main() {
    string id,t;
    unsigned seed;
    int n,w,draws;
    while(cin>>id){
        if(!(cin>>n>>w>>draws>>seed>>t)||w<84 ||w>216||n<2||n>32||draws<99||draws>9999||
                t.size()<168 || t.size()>20000 || t.find_first_not_of("ACGT")!=string::npos)return 2;
        Donors d(n);
        for(auto& s:d)
            if(!(cin>>s)||int(s.size())!=2*w||s.find_first_not_of("ACGT")!=string::npos)return 2;
        measure(id,d,t,w,draws,seed);
    }
    return cin.eof() && cout?0:2;
}
