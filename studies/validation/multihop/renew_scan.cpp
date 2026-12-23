// Consume minimap2 --eqx alignments. Offsets always progress in alignment
// order, irrespective of which chromosome supplies the annotated repeat.
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
using namespace std;
struct Repeat { int a,b; string name; };
struct Match { int a,b,d; };
using Index = map<string, vector<Repeat>>;
void scan(const Index& index, const vector<Match>& matches, const string& name,
          const string& other, int size, int lo, int hi, bool reverse, bool otherReverse,
          int otherSize, const string& species) {
    auto it=index.find(name);
    if(it==index.end() || matches.empty()) return;
    for(const auto& r:it->second) {
        int a=reverse?size-r.b:r.a, b=reverse?size-r.a:r.b;
        if(a<lo+1000 || b>hi-1000) continue;
        auto first=lower_bound(matches.begin(),matches.end(),a-1000,
            [](const Match& m,int v){return m.b<=v;});
        int left=0,right=0,lFar=0,rFar=0,body=0;
        vector<int> L,R;
        for(auto m=first;m!=matches.end() && m->a<b+1000;++m) {
            auto span=[&](int u,int v){return max(0,min(m->b,v)-max(m->a,u));};
            left+=span(a-100,a);right+=span(b,b+100);
            lFar+=span(a-1000,a-500);rFar+=span(b+500,b+1000);
            body+=span(a,b);
            L.insert(L.end(),span(a-30,a),m->d);
            R.insert(R.end(),span(b,b+30),m->d);
        }
        if(min(left,right)<60 || min(lFar,rFar)<240 || body*5<3*(b-a)) continue;
        auto boundary=[](vector<int>& v,int x) {
            if(v.size()<15) return -1;
            sort(v.begin(),v.end());
            int d=v[(v.size()-1)/2], n=0;
            for(auto i:v) n+=(abs(d-i)<=3);
            return n*4>=3*(int)v.size()?x+d:-1;
        };
        int x=boundary(L,a), y=boundary(R,b);
        if(x<0 || y<=x || y>otherSize || 5*abs((y-x)-(b-a))>b-a || 5*body<3*(y-x)) continue;
        if(otherReverse) { swap(x,y); x=otherSize-x; y=otherSize-y; }
        cout<<species<<'\t'<<name<<'\t'<<r.a<<'\t'<<r.b<<'\t'<<r.name<<'\t'
            <<other<<'\t'<<x<<'\t'<<y<<'\t'<<(reverse||otherReverse?"-":"+")<<'\t'
            <<lFar<<'\t'<<left<<'\t'<<body<<'\t'<<right<<'\t'<<rFar<<'\n';
    }
}
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    ifstream bed(argv[1]);
    string id,c,s;
    int a,b;
    map<string,Index> repeats;
    while(bed>>s>>c>>a>>b>>id) if(b-a>=60 && b-a<=12000) repeats[s][c].push_back({a,b,id});
    if(repeats.size()!=2) return 2;
    cout<<"species\tcontig\tstart\tend\tlabel\tother\tx\ty\tsense\tleft_far\tleft\tbody\tright\tright_far\n";
    string line;
    while(getline(cin,line)) {
        istringstream stream(line);
        int n,u,v,m,start,end,same,cols,mq;
        string q,t,strand;
        if(!(stream>>q>>n>>u>>v>>strand>>t>>m>>start>>end>>same>>cols>>mq)) return 2;
        if(mq<40 || mq>=255 || v-u<2060 || end-start<2060 || line.find("\ttp:A:P")==string::npos) continue;
        auto pos=line.find("\tcg:Z:");
        if(pos==string::npos) return 2;
        bool rev=strand=="-";
        int l=rev?n-v:u,h=rev?n-u:v, i=l,j=start,k=0;
        vector<Match> Y,E;
        for(size_t p=pos+6;p<line.size() && line[p]!='\t';++p) {
            char op=line[p];
            if(op>='0' && op<='9'){ k=10*k+(op-'0');continue; }
            if(k<=0 || string("=XID").find(op)==string::npos) return 2;
            if(op=='=') {Y.push_back({i,i+k,j-i});E.push_back({j,j+k,i-j});}
            if(op!='I') j+=k;
            if(op!='D') i+=k;
            k=0;
        }
        if(i!=h || j!=end || k!=0) return 2;
        scan(repeats.at("yakuba"),Y,q,t,n,l,h,rev,false,m,"yakuba");
        scan(repeats.at("erecta"),E,t,q,m,start,end,false,rev,n,"erecta");
    }
}
