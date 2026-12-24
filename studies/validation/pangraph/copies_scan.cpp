// Ungapped whole-query search on both strands of an assembly.
// Input query lines: lookup key, original sequence. Output coordinates are
// zero-based half-open. A final X record per query gives saturation counts.
#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
namespace {
constexpr int K=12, mask=(1<<(2*K))-1;
struct Node {int q, pos, next;};
struct Query {string key, body; char strand;};
vector<unsigned char> found;
struct Hit {int start,end,match; string contig; char strand;};
struct Order {
    bool operator()(const Hit& a,const Hit& b)const{
        int n=a.end-a.start,m=b.end-b.start;
        if(a.match*m!=b.match*n)return a.match*m>b.match*n;
        if(a.match!=b.match)return a.match>b.match;
        return tie(a.contig,a.start,a.strand)<tie(b.contig,b.start,b.strand);
    }
};
vector<int> index12(1<<(2*K),-1);
vector<Node> nodes;
vector<Query> queries;
map<string,multiset<Hit,Order>> chosen;
map<string,int> counts;
array<int,256> bases;
bool exact, first;
int limit;
void add(const string& key,const string& seq,char z){
    int id=static_cast<int>(queries.size());
    if(first && id%2==0)found.push_back(0);
    queries.push_back(Query{key,seq,z});
    counts[key]=0;
    for(int a=0;a+K<=int(seq.size());a++){
        int word=0; array<int,4> letters={};
        for(int i=a;i<a+K;i++){
            int c=bases[static_cast<unsigned char>(seq[i])];
            if(c==4){word=-1;break;}
            word=(4*word+c);letters[c]++;
        }
        if(word<0 || *max_element(letters.begin(),letters.end())>9 ||
           count(letters.begin(),letters.end(),0)>1)continue;
        int t=int(nodes.size()); nodes.push_back({id,a,index12[word]});index12[word]=t;
        if(exact) break;
    }
}
void save(const string& key,const Hit& h){
    counts[key]++;
    auto& pool=chosen[key];
    pool.insert(h);
    if(int(pool.size())>limit)pool.erase(prev(pool.end()));
}
void scan(const string& name,const string& seq){
    int n=int(seq.size()), word=0, run=0;
    vector<int> last(queries.size(),-1);
    map<string,Hit> pending;
    for(int t=0;t<n;t++){
        int c=bases[static_cast<unsigned char>(seq[t])];
        if(c==4){run=word=0;continue;}
        ++run;word=(4*word+c)&mask;
        if(run<K)continue;
        for(int j=index12[word];j>=0;j=nodes[j].next){
            auto node=nodes[j];
            if(first && found[node.q/2])continue;
            auto& q=queries[node.q];
            int a=t+1-K-node.pos,m=int(q.body.size()),b=a+m;
            int edge=(exact || limit==1)?0:120;
            if(a<edge || b>n-edge || last[node.q]==a)continue;
            last[node.q]=a;
            int bad=0,allow=exact?0:m/5;
            if(first){
                // DNA-only probes. Target ambiguity counts as mismatch.
                for(int i=0;i<m;i+=64){
                    int sub=0;
                    for(int x=i;x<min(i+64,m);x++)sub+=q.body[x]!=seq[a+x];
                    bad+=sub;
                    if(bad>allow)break;
                }
            }else for(int i=0;i<m;i++){
                if(q.body[i]!=seq[a+i] || bases[static_cast<unsigned char>(seq[a+i])]==4){
                    if(++bad>allow)break;
                }
            }
            if(bad>allow)continue;
            Hit h{a,b,m-bad,name,q.strand};
            if(first){found[node.q/2]=1;save(q.key,h);continue;}
            if(exact){save(q.key,h);continue;}
            auto& p=pending[q.key];
            if(p.end && (a>=p.end || b<=p.start)){save(q.key,p);p.end=0;}
            if(!p.end || Order{}(h,p))p=h;
        }
    }
    for(auto& kv:pending)save(kv.first,kv.second);
}
} // namespace
int main(int argc,char** argv){
    if(argc!=4)return 2;
    bases.fill(4); string alphabet="ACGT";
    for(int i=0;i<4;i++)bases[int(alphabet[i])]=i;
    exact=string(argv[3])=="exact";
    first=string(argv[3])=="first";
    limit=exact?4:(string(argv[3])=="library"||first?1:32);
    ifstream q(argv[1]), f(argv[2]);
    if(!q||!f)return 3;
    string k,s,name,line,seq;
    while(q>>k>>s){
        add(k,s,'+');reverse(s.begin(),s.end());
        for(auto& b:s){int c=bases[static_cast<unsigned char>(b)];b=c<4?alphabet[3-c]:'N';}
        add(k,s,'-');
    }
    while(getline(f,line)){
        if(line.empty())continue;
        if(line[0]=='>'){
            if(!name.empty())scan(name,seq);
            istringstream iss(line.substr(1));iss>>name;seq.clear();
        }else for(unsigned char b:line)if(!isspace(b))seq+=static_cast<char>(toupper(b));
    }
    if(name.empty()||queries.empty())return 4;
    scan(name,seq);
    for(const auto& kv:counts){
        cout<<"X\t"<<kv.first<<'\t'<<kv.second<<'\n';
        for(const auto& h:chosen[kv.first])
            cout<<"H\t"<<kv.first<<'\t'<<h.contig<<'\t'<<h.start<<'\t'<<h.end<<'\t'<<h.strand<<'\t'<<h.match<<'\n';
    }
}
