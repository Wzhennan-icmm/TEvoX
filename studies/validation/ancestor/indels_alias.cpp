// Detect an exact, whole-contig, strand-aware representation on an assembled chromosome.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <sstream>
#include <unordered_map>
#include <vector>
using namespace std;
struct Probe { string key; char strand; size_t offset; };
constexpr int K=26;
constexpr uint64_t MASK=(1ULL<<(2*K))-1;
string rc(string dna){
    reverse(dna.begin(),dna.end());
    const string from="ACGTRYMKSWBDHVN",to="TGCAYRKMSWVHDBN";
    for (char& x:dna) x=to.at(from.find(x));
    return dna;
}
uint64_t hashbase(uint64_t hash,char c) {
    return ((hash<<2) | (c=='A'?0:c=='T'?1:c=='G'?2:3)) & MASK;
}
int main(int argc,char**argv){
    bool masked=argc==2 && string(argv[1])=="--mask-ambiguity";
    if(argc>1 && !masked) return 2;
    map<string,string> chromosomes,other,minus;
    string line,*seq=nullptr;
    while(getline(cin,line)){
        if(line.empty()) continue;
        if(line[0]=='>'){
            stringstream s(line.substr(1));string k;s>>k;
            seq=line.find(" chromosome ")!=string::npos? &chromosomes[k] : &other[k];
        } else {
            if(!seq) return 2;
            for(char c:line) if(!isspace(c)) {
                char b=toupper(c);
                seq->push_back(masked && b!='A' && b!='C' && b!='G' && b!='T'?'N':b);
            }
        }
    }
    unordered_multimap<uint64_t,Probe> seeds;
    for(auto& p:other){
        if(p.second.size()<10000 || p.second.find_first_not_of("ACGTRYMKSWBDHVN")!=string::npos) continue;
        if(masked && 20*size_t(count(p.second.begin(),p.second.end(),'N'))>p.second.size()) continue;
        minus[p.first]=rc(p.second);
        for(char dir:string("+-")){
            const string& s=dir=='+'?p.second:minus.at(p.first);
            size_t offset=(s.size()-K)/2;
            while(offset+K<=s.size() && s.substr(offset,K).find_first_not_of("ACGT")!=string::npos) ++offset;
            if(offset+K>s.size()) continue;
            uint64_t hash=0;
            for(int i=0;i<K;i++) hash=hashbase(hash,s[offset+i]);
            seeds.emplace(hash,Probe{p.first,dir,offset});
        }
    }
    cout<<"contig\tlength\tchromosome\tstart\tend\tstrand\n";
    for(auto& p:chromosomes){
        uint64_t hash=0;
        for(size_t i=0;i<p.second.size();i++){
            hash=hashbase(hash,p.second[i]);
            auto hits=seeds.equal_range(hash);
            for(auto it=hits.first;it!=hits.second;++it){
                const Probe& h=it->second;
                if(i+1<h.offset+K) continue;
                size_t pos=i+1-h.offset-K;
                const string& s=h.strand=='+'?other.at(h.key):minus.at(h.key);
                if(p.second.compare(pos,s.size(),s)==0)
                    cout<<h.key<<'\t'<<s.size()<<'\t'<<p.first<<'\t'<<pos<<'\t'<<pos+s.size()<<'\t'<<h.strand<<'\n';
            }
        }
    }
}
