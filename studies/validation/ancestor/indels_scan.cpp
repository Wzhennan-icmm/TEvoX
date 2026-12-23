// Call long target alleles in EQX PAFs. Revisit their coordinates in a separate alignment.
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

using namespace std;
struct Step { int i, j, n; char op; };
struct Span { string key; int a,b; };
struct Flank { int inner=0, outer=0; };
using Calls = map<string, vector<Span>>;

Flank flank(const vector<Step>& steps, int start, int dir) {
    int col=0;
    Flank f;
    for (int j=start+dir; j>=0 && j<int(steps.size()) && col<500; j+=dir) {
        auto s=steps[j];
        if (s.op=='=') {
            f.inner+=max(0,min(col+s.n,100)-col);
            f.outer+=max(0,min(col+s.n,500)-max(200,col));
        }
        col+=s.n;
    }
    return col>=500 ? f : Flank{};
}

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    bool verify=string(argv[1])=="check";
    Calls requested;
    if (verify) {
        ifstream file(argv[2]);
        string q,key;
        int a,b;
        if (!file) return 2;
        while (file>>key>>q>>a>>b) requested[q].push_back({key,a,b});
    }
    string line;
    while (getline(cin,line)) {
        stringstream stream(line);
        string q,t,orient;
        int nq,lo,hi,nt,x,y,mat,cols,mq;
        if (!(stream>>q>>nq>>lo>>hi>>orient>>t>>nt>>x>>y>>mat>>cols>>mq)) return 2;
        if (mq<40 || mq>=255 || line.find("\ttp:A:P")==string::npos) continue;
        if (hi-lo<1000 || y-x<1000) continue;
        bool rev=orient=="-";
        if (rev) {swap(lo,hi);lo=nq-lo;hi=nq-hi;}
        vector<Step> v;
        int i=lo,j=x,k=0;
        auto pos=line.find("\tcg:Z:");
        if (pos==string::npos) return 2;
        for (auto p=pos+6; p<line.size() && line[p]!='\t'; p++) {
            char c=line[p];
            if (isdigit(c)) {k=k*10+c-'0';continue;}
            if (k<=0 || string("=XID").find(c)==string::npos) return 2;
            v.push_back({i,j,k,c});
            if (c!='I') j+=k;
            if (c!='D') i+=k;
            k=0;
        }
        if (i!=hi || j!=y || k!=0) return 2;
        if (verify) {
            auto it=requested.find(q);
            if (it==requested.end()) continue;
            for (auto& r:it->second) {
                int a=rev?nq-r.b:r.a,b=rev?nq-r.a:r.b;
                if (a<lo+500 || b>hi-500) continue;
                auto first=lower_bound(v.begin(),v.end(),a-500,
                    [](const Step& s,int u){return s.i+(s.op=='D'?0:s.n)<=u;});
                int start=-1,end=-1,body=0,lf=0,ln=0,rf=0,rn=0;
                for (auto m=first;m!=v.end() && m->i<b+500;m++) {
                    if (m->op=='D') continue;
                    int z=m->i+m->n;
                    if (m->i<=a && a<z) start=m->j+(m->op=='I'?0:a-m->i);
                    if (m->i<b && b<=z) end=m->j+(m->op=='I'?0:b-m->i);
                    if (m->op!='=') continue;
                    auto span=[&](int u,int w){return max(0,min(z,w)-max(m->i,u));};
                    lf+=span(a-500,a-200);ln+=span(a-100,a);
                    body+=span(a,b);rn+=span(b,b+100);rf+=span(b+200,b+500);
                }
                if (start<0 || end<start) continue;
                cout<<r.key<<'\t'<<t<<'\t'<<start<<'\t'<<end<<'\t'<<orient<<'\t'<<body
                    <<'\t'<<ln<<'\t'<<rn<<'\t'<<lf<<'\t'<<rf<<'\t'<<mq<<'\n';
            }
        } else {
            for (int a=0;a<int(v.size());a++) {
                auto l=v[a];
                if (l.op!='D' || l.n<12) continue;
                int b=a;
                for (int z=a+1; z<int(v.size()) && v[z].i-l.i<=15;z++)
                    if (v[z].op=='D' && v[z].n>=6) b=z;
                int residual=v[b].i-l.i, len=v[b].j+v[b].n-l.j;
                if (len-residual<45 || len>12000) continue;
                auto left=flank(v,a,-1),right=flank(v,b,1);
                if (min(left.inner,right.inner)<55 || min(left.outer,right.outer)<130) continue;
                int e=rev?nq-v[b].i:l.i;
                cout<<argv[1]<<'\t'<<q<<'\t'<<e<<'\t'<<e+residual<<'\t'<<argv[2]<<'\t'<<t<<'\t'
                    <<l.j<<'\t'<<l.j+len<<'\t'<<orient<<'\t'<<mq<<'\t'<<left.inner<<'\t'<<right.inner
                    <<'\t'<<left.outer<<'\t'<<right.outer<<'\n';
                a=b;
            }
        }
    }
}
