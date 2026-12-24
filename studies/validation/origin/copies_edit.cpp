// Exact semi-global Levenshtein distances, one query per 64-bit word.
// Myers recurrence with free text prefix. N hard-resets both profiles.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Word = uint64_t;
struct Profile {
    Word mask[4]={}, top, plus, minus;
    int score, length;
    explicit Profile(const string& s) {
        length=int(s.size());
        if (length<19 || length>63) throw runtime_error("query length outside 19..63");
        top=Word(1)<<(length-1);
        for (int i=0; i<length; ++i) {
            auto d=string("ACGT").find(s[i]);
            if (d==string::npos) throw runtime_error("invalid query");
            mask[d] |= Word(1)<<i;
        }
        reset();
    }
    void reset() { plus=~Word(0); minus=0; score=length; }
    int step(unsigned b) {
        Word m=mask[b], v=m|minus;
        Word h=(((m&plus)+plus)^plus)|m;
        Word ph=minus|~(h|plus), mh=plus&h;
        score+=int(bool(ph&top))-int(bool(mh&top));
        ph<<=1; // do not insert 1; free prefix of the target
        mh<<=1;
        plus=mh|~(v|ph);
        minus=ph&v;
        return score;
    }
};
void scan(const string& name,const string& seq,const string& id,Profile y,Profile e,char strand) {
    for (size_t i=0; i<seq.size(); ++i) {
        unsigned d=static_cast<unsigned char>(seq[i]);
        if (d>3) {
            y.reset();
            e.reset();
            continue;
        }
        int a=y.step(d),b=e.step(d);
        if (max(a,b)<=18)
            cout<<id<<'\t'<<name<<'\t'<<i+1<<'\t'<<strand<<'\t'<<a<<'\t'<<b<<'\n';
    }
}
struct Pair { string id, y, e; };
string reverse_complement(const string& q) {
    string s;
    for (auto i=q.rbegin(); i!=q.rend(); ++i)
        s+="TGCA"[string("ACGT").find(*i)];
    return s;
}
int main(int argc,char** argv) try {
    if (argc!=2) throw runtime_error("copies_edit pairs.tsv < target.fa");
    ifstream f(argv[1]);
    Pair p;
    vector<Pair> pairs;
    while (f>>p.id>>p.y>>p.e) {
        if (p.y.size()!=p.e.size()) throw runtime_error("length mismatch");
        pairs.push_back(p);
    }
    if (pairs.empty() || !f.eof()) throw runtime_error("bad query file");
    string line,name,seq;
    auto finish=[&](){
        for (const auto& q:pairs) {
            scan(name,seq,q.id,Profile(q.y),Profile(q.e),'+');
            scan(name,seq,q.id,Profile(reverse_complement(q.y)),Profile(reverse_complement(q.e)),'-');
        }
    };
    unsigned char lookup[256];
    fill_n(lookup,256,4);
    for (int i=0; i<4; ++i) {
        lookup[static_cast<int>("ACGT"[i])]=i;
        lookup[static_cast<int>("acgt"[i])]=i;
    }
    while (getline(cin,line)) {
        if (line.empty()) continue;
        if (line[0]=='>') {
            if (!name.empty()) finish();
            name=line.substr(1,line.find_first_of(" \t\r")-1);
            seq.clear();
        } else for (unsigned char c: line) if (c!='\r') seq+=char(lookup[c]);
    }
    if (cin.bad() || name.empty()) throw runtime_error("bad FASTA");
    finish();
    if (!cout) throw runtime_error("write failure");
    return 0;
} catch (const exception& ex) {
    cerr<<ex.what()<<'\n';
    return 1;
}
