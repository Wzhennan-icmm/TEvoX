// Reconcile split primary chains by an anchored alignment on each flank of one unpenalized gap.
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
using namespace std;
using Genome=map<string,string>;
Genome read(const string& path) {
    ifstream file(path);
    string line,key;
    Genome g;
    while(getline(file,line)) {
        if(line.empty()) continue;
        if(line[0]=='>') {
            stringstream f(line.substr(1));f>>key;
        } else {
            for(char c:line) if(!isspace(c)) g[key].push_back(toupper(c));
        }
    }
    if(g.empty()) throw runtime_error("unreadable genome");
    return g;
}
string rc(string q) {
    reverse(q.begin(),q.end());
    for(char& c:q) c=c=='T'?'A':c=='A'?'T':c=='G'?'C':c=='C'?'G':'N';
    return q;
}
struct Score {int value=-100000, pos=-1, inner=0, outer=0;};
vector<Score> side(const string& q,const string& t) {
    int n=q.size(), m=t.size(),stride=131;
    vector<Score> out(n+1);
    vector<int> a(m+1,-100000),b(m+1,-100000);
    vector<char> trace((n+1)*stride);
    for(int j=0;j<=64 && j<=m;j++) a[j]=-3*j;
    for(int i=1;i<=n;i++) {
        int lo=max(i-64,1),hi=min(m,i+64);
        b[lo-1]=lo==1?-3*i:-100000;
        for(int j=lo;j<=hi;++j) {
            int z=i*stride+j-i+65;
            int value=a[j-1]+(q[i-1]==t[j-1]?2:-2);
            trace[z]='M';
            if(a[j]-3>value) {value=a[j]-3;trace[z]='I';}
            if(b[j-1]-3>value) {value=b[j-1]-3;trace[z]='D';}
            b[j]=value;
            if(value>out[i].value) {out[i].value=value;out[i].pos=j;}
        }
        if(hi<m) b[hi+1]=-100000;
        swap(a,b);
    }
    for(int p=500;p<=n-500;p++) {
        int i=p,j=out[p].pos;
        while(i>p-500 && j>0) {
            char op=trace[i*stride+j-i+65];
            if(op=='M' && q[i-1]==t[j-1]) {
                if(p-i<100) out[p].inner++;
                if(p-i>=200) out[p].outer++;
            }
            if(op!='D') i--;
            if(op!='I') j--;
        }
    }
    return out;
}
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    string ref,carrier,q,t,s,g,h;
    int b,p,x,y,mq;
    Genome first,second;
    while(cin>>ref>>q>>b>>p>>carrier>>t>>x>>y>>s>>mq) {
        if(g!=ref) {g=ref;first=read(string(argv[1])+"/"+g+".fa");}
        if(h!=carrier) {h=carrier;second=read(string(argv[1])+"/"+h+".fa");}
        const string& u=first.at(q);
        const string& v=second.at(t);
        int l=min(b,p)-500,r=max(b,p)+500;
        int a=x-(b-l),d=y+(r-p);
        if(l<0 || a<0 || r>int(u.size()) || d>int(v.size())) continue;
        string query=s=="+"?u.substr(l,r-l):rc(u.substr(int(u.size())-r,r-l));
        string target=v.substr(a,d-a);
        if(query.find('N')!=string::npos || target.find('N')!=string::npos) continue;
        int n=query.size();
        auto left=side(query,target);
        reverse(query.begin(),query.end()); reverse(target.begin(),target.end());
        auto right=side(query,target);
        int cut=-1,best=-100000;
        for(int i=500;i<=n-500;i++) {
            int score=left[i].value+right[n-i].value;
            if(score>best) {best=score;cut=i;}
        }
        if(cut<0) continue;
        const auto& L=left[cut]; const auto& R=right[n-cut];
        int start=a+L.pos,end=d-R.pos;
        if(end-start<200 || end-start>12000 || min(L.inner,R.inner)<55 || min(L.outer,R.outer)<130) continue;
        int point=s=="+"?l+cut:int(u.size())-l-cut;
        cout<<ref<<'\t'<<q<<'\t'<<point<<'\t'<<point<<'\t'<<carrier<<'\t'<<t<<'\t'<<start
            <<'\t'<<end<<'\t'<<s<<'\t'<<mq<<'\t'<<L.inner<<'\t'<<R.inner<<'\t'<<L.outer<<'\t'<<R.outer<<'\n';
    }
}
