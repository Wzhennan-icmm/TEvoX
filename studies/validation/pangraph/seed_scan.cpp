// Genome-wide inverted-end screen. Input is uncompressed FASTA on stdin.
// Output contains only coordinates and matched lengths.
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

static long long total, duplicated, filtered;
static int base(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}
static bool simple(const string &s,int x,int y) {
    for(int lag=1; lag<=12; ++lag) {
        int eq=0, limit=3*(y-x-lag);
        for(int i=x+lag;i<y;++i) {
            eq+=s[i]==s[i-lag];
            if(eq*4>=limit) return true;
            if((eq+y-i-1)*4<limit) break;
        }
    }
    return false;
}
static void scan(const string &c,const string &s) {
    if (s.size()<54) return;
    static vector<int> heads(1<<20,-1000);
    vector<int> touched;
    vector<int> next(512);
    int fw=0,rv=0,run=0,n=int(s.size());
    for(int i=0;i<n;++i) {
        int v=base(s[i]);
        if (v<0) {fw=rv=run=0;continue;}
        fw=((fw<<2)+v)&((1<<20)-1);
        rv=(rv>>2)+((3-v)<<18);
        if (++run<10) continue;
        int start=i-9, y=i+1;
        for(int x=heads[rv];x>=max({2,y-500,y-run});x=next[x%512]) {
            if (y-x<50 || y+2>n) continue;
            ++total;
            int best=0;
            for(int k=min({10,x,n-y});k>=2;--k) {
                if (s[x-k]!=s[y] || s[x-1]!=s[y+k-1]) continue;
                if (s.compare(x-k,k,s,y,k)==0) {
                    bool clean=true;
                    for (int j=0;j<k;j++) if(base(s[y+j])<0) clean=false;
                    if (clean) {best=k;break;}
                }
            }
            if (!best) continue;
            ++duplicated;
            if (simple(s,x,y)) continue;
            ++filtered;
            cout<<c<<'\t'<<x<<'\t'<<y<<'\t'<<best<<'\n';
        }
        if(heads[fw]==-1000) touched.push_back(fw);
        next[start%512]=heads[fw];
        heads[fw]=start;
    }
    for(int k:touched) heads[k]=-1000;
}
int main(){
    ios::sync_with_stdio(false);
    string line,c,seq;
    while(getline(cin,line)) {
        if(line.empty())continue;
        if(line[0]=='>'){
            scan(c,seq);
            c=line.substr(1,line.find_first_of(" \t\r")-1);
            seq.clear();
            if(c.empty()) return 2;
        } else {
            if(c.empty()) return 2;
            for(unsigned char ch:line) if(!isspace(ch))seq+=char(toupper(ch));
        }
    }
    scan(c,seq);
    cerr<<total<<"\t"<<duplicated<<"\t"<<filtered<<'\n';
    return !c.empty() && cin.eof() && cout ? 0 : 2;
}
