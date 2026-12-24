// Ungapped two-probe dispersed-copy screen. Input is query ID, Y, E.
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace std;
namespace {
constexpr unsigned K = 10, MASK = (1u << (2*K)) - 1;
constexpr size_t MAX_HITS = 16384, MAX_PAIRS = 4096;

int digit(char c) {
    switch(c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
    }
}
string reverse_complement(const string& q) {
    string out;
    for (auto i = q.rbegin(); i != q.rend(); ++i) {
        int d = digit(*i);
        if (d < 0) throw runtime_error("Invalid query");
        out += "TGCA"[d];
    }
    return out;
}

struct Seed { int query, offset, next; };
struct Hit {
    int start, end, score, qstart; // qstart on oriented version of probe
    bool operator<(const Hit& b) const {
        return tie(start,end,score,qstart) < tie(b.start,b.end,b.score,b.qstart);
    }
};

pair<int,int> extend(const string& q, int qi, const string& g, int gi, int step) {
    int best = 0, score = 0, n = 0, span = 0;
    while (qi >= 0 && qi < int(q.size()) && gi >= 0 && gi < int(g.size())) {
        if (digit(g[gi]) < 0) break;
        score += q[qi] == g[gi] ? 2 : -3;
        ++span;
        if (score >= best) {
            best = score;
            n = span;
        }
        if (score < best - 12) break;
        qi += step;
        gi += step;
    }
    return {best,n};
}

struct Search {
    vector<string> labels, probes;
    vector<Seed> seeds;
    vector<int> head = vector<int>(MASK+1, -1);
    vector<int> total;
    vector<vector<Hit>> hits;

    void add_probe(const string& q) {
        if (q.size() < K || q.size() > 4096) throw runtime_error("Invalid length");
        unsigned word = 0;
        for (int i = 0; i < int(q.size()); ++i) {
            if (digit(q[i]) < 0) throw runtime_error("Invalid base");
            word = ((word << 2) | digit(q[i])) & MASK;
            if (i < int(K)-1) continue;
            uint64_t trimers = 0;
            for (unsigned j=0; j<K-2; ++j)
                trimers |= uint64_t(1) << ((word >> (2*j)) & 63);
            if (__builtin_popcountll(trimers) < 5) continue;
            seeds.push_back({int(probes.size()), i-int(K)+1, head[word]});
            head[word] = int(seeds.size())-1;
        }
        probes.push_back(q);
        hits.emplace_back();
    }

    void load(const string& path) {
        ifstream input(path);
        string id,y,e;
        set<string> seen;
        while (input >> id >> y >> e) {
            if (!seen.insert(id).second) throw runtime_error("Duplicate probe");
            labels.push_back(id);
            total.push_back(0);
            add_probe(y);
            add_probe(e);
            add_probe(reverse_complement(y));
            add_probe(reverse_complement(e));
        }
        if (!input.eof() || labels.empty()) throw runtime_error("No readable probes");
    }

    void scan(const string& name, const string& dna) {
        unsigned word = 0, valid = 0;
        vector<int> used;
        for (int i = 0; i < int(dna.size()); ++i) {
            int d = digit(dna[i]);
            if (d < 0) {
                valid = word = 0;
                continue;
            }
            word = ((word << 2) | d) & MASK;
            if (++valid < K) continue;
            for (int j=head[word]; j>=0; j=seeds[j].next) {
                auto [p,x,next] = seeds[j];
                if (total[p/4] < 0) continue;
                const string& q=probes[p];
                int a=i-int(K)+1;
                auto [lscore,l] = extend(q,x-1,dna,a-1,-1);
                auto [rscore,r] = extend(q,x+K,dna,i+1,1);
                int score = lscore+rscore+2*K;
                if (score<38 || int(K)+l+r<20) continue;
                auto& h=hits[p];
                if (h.empty()) used.push_back(p);
                if (h.size() >= MAX_HITS) {
                    total[p/4] = -1;
                    continue;
                }
                if (!h.empty() && h.back().start==a-l && h.back().end==i+1+r &&
                    h.back().qstart==x-l) continue;
                h.push_back({a-l,i+1+r,score,x-l});
            }
        }
        for (int p: used) {
            auto& h=hits[p];
            sort(h.begin(),h.end());
            h.erase(unique(h.begin(),h.end(),[](const Hit& a,const Hit& b){
                return !(a<b) && !(b<a);
            }),h.end());
        }
        for (int p: used) {
            if (p%2) continue;
            int k = p/4;
            auto& right = hits[p+1];
            size_t j = 0;
            for (const Hit& h: hits[p]) {
                if (total[k] < 0) break;
                while (j<right.size() && right[j].end<=h.start) ++j;
                for (size_t i=j; i<right.size() && right[i].start<h.end; ++i) {
                    const Hit& b=right[i];
                    int overlap = min(h.end,b.end)-max(h.start,b.start);
                    if (10*overlap < 7*max(h.end-h.start,b.end-b.start)) continue;
                    if (++total[k] > int(MAX_PAIRS)) {
                        total[k]=-1;
                        break;
                    }
                    cout<<labels[k]<<'\t'<<name<<'\t'<<(p%4?'-':'+');
                    for (auto v: {h,b})
                        cout<<'\t'<<v.start<<'\t'<<v.end<<'\t'<<v.score<<'\t'<<v.qstart;
                    cout<<'\n';
                }
            }
        }
        for (int p: used) hits[p].clear();
    }
};
}

int main(int argc,char** argv) try {
    if (argc!=2) throw runtime_error("copies_scan queries.tsv < genome.fa");
    Search engine;
    engine.load(argv[1]);
    string line,name,dna;
    set<string> contigs;
    while (getline(cin,line)) {
        if (line.empty()) continue;
        if (line[0]=='>') {
            if (!name.empty()) engine.scan(name,dna);
            name=line.substr(1,line.find_first_of(" \t\r")-1);
            if (name.empty() || !contigs.insert(name).second)
                throw runtime_error("Invalid or duplicate sequence name");
            dna.clear();
        } else {
            if (name.empty()) throw runtime_error("Missing sequence name");
            for (char c: line) if (c!='\r') dna+=toupper(static_cast<unsigned char>(c));
        }
    }
    if (name.empty() || cin.bad()) throw runtime_error("Invalid input");
    engine.scan(name,dna);
    for (size_t i=0; i<engine.labels.size(); ++i)
        cout<<"#\t"<<engine.labels[i]<<'\t'<<engine.total[i]<<'\n';
    if (!cout) throw runtime_error("Could not write hits");
    return 0;
} catch (const exception& ex) {
    cerr<<ex.what()<<'\n';
    return 1;
}
