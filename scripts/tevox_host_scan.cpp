// Internal helper. Input target sequences are oriented by independent outer anchors.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

namespace {
constexpr int NEG=-1000000;
using Scores=vector<int>;
using Pair=array<string,2>;
using Matrix=array<Scores,2>;
constexpr int W=36;

// Align all query bases to a target suffix ending in an aligned column.
// Prefixes of t are free. A gap of length k costs 5+k.
Scores arm(const string& q,const string& t) {
    int n=int(t.size());
    Scores prev(n+1),v(n+1,NEG),cur(n+1);
    for (int i=1;i<=W;++i) {
        int h=NEG;
        cur[0]=-5-i;
        for (int j=1;j<=n;++j) {
            v[j]=max(prev[j]-6,v[j]-1);
            h=max(cur[j-1]-6,h-1);
            int x=prev[j-1]+(q[i-1]==t[j-1]?2:-2);
            cur[j]=i==W ? x : max({h,v[j],x});
        }
        swap(cur,prev);
    }
    prev[0]=NEG;
    return prev;
}

struct Summary {
    int cut=0,score=NEG,runner=NEG,lo=0,hi=0,left=0,right=0,at_left=0,at_right=0;
    int supported=0;
};

int second(const vector<Matrix>& m,int j,int col) {
    int a=NEG,b=NEG;
    for(const Matrix& r:m) {
        int x=r[0][j], y=r[1][j];
        int v=col==2 ? x+y+2*min(x,y) : r[col][j];
        if(v>=a){b=a;a=v;}else b=max(b,v);
    }
    return b;
}

Summary calculate(const vector<Pair>& q,const string& seq,bool detail) {
    const int n=int(seq.size());
    string rev(seq.rbegin(),seq.rend());
    vector<Matrix> m;
    for(const auto& p:q) {
        m.push_back({arm(p[0],seq),arm(p[1],rev)});
        reverse(m.back()[1].begin(),m.back()[1].end());
    }
    Summary s;
    Scores joint(n+1,NEG);
    for(int j=W;j<=n-W;++j) {
        int v=second(m,j,2);
        joint[j]=v;
        if(v>s.score){s.score=v;s.cut=j;}
    }
    if(!detail)return s;
    int l=NEG,r=NEG;
    s.lo=s.hi=s.cut;
    for(int j=W;j<=n-W;++j) {
        if(abs(j-s.cut)>6)s.runner=max(s.runner,joint[j]);
        if(joint[j]>=s.score-4){s.lo=min(s.lo,j);s.hi=max(s.hi,j);}
        int x=second(m,j,0), y=second(m,j,1);
        if(x>l){s.left=j;l=x;}
        if(y>r){s.right=j;r=y;}
    }
    s.at_left=second(m,s.cut,0);
    s.at_right=second(m,s.cut,1);
    for(const auto& row:m)
        if(min(row[0][s.cut],row[1][s.cut])>=18)++s.supported;
    return s;
}

int main_loop(){
    string id,seq;
    int reps,n;
    uint32_t seed;
    while(cin>>id>>reps>>seed>>seq>>n) {
        if(n<2||n>32||reps<0||reps>9999||seq.size()<100||seq.size()>20000||
           seq.find_first_not_of("ACGT")!=string::npos) return 2;
        vector<Pair> q(n);
        for(auto& pair:q) {
            for(auto& s:pair)
                if(!(cin>>s)||s.size()!=W||s.find_first_not_of("ACGT")!=string::npos)return 2;
            reverse(pair[1].begin(),pair[1].end());
        }
        auto z=calculate(q,seq,true);
        mt19937 rng(seed);
        int ge=0;
        const uint32_t blocks=uint32_t(seq.size()/6);
        for(int i=0;i<reps;++i) {
            // Keep complete local six-base units, including order inside each unit.
            string t=seq;
            for(uint32_t k=blocks;k>1;--k){
                uint32_t x;
                do{x=uint32_t(rng());}while(x<(0u-k)%k);
                for(int j=0;j<6;++j)swap(t[(k-1)*6+j],t[(x%k)*6+j]);
            }
            if(calculate(q,t,false).score>=z.score)++ge;
        }
        cout<<id<<' '<<z.cut<<' '<<z.score<<' '<<z.runner<<' '<<z.lo<<' '<<z.hi<<' '
            <<z.left<<' '<<z.right<<' '<<z.at_left<<' '<<z.at_right<<' '<<z.supported<<' '<<ge<<'\n';
    }
    return cin.eof() && cout?0:2;
}
}
int main(){return main_loop();}
