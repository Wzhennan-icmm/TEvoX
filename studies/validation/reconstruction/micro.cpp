// Exhaustive >=16 bp ungapped ACGT runs with at most one substitution.
// Read "query_id report_hits sequence" on stdin. Output maxima for both libraries.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using namespace std;

struct Query {
    string name, dna;
    bool report;
    int best[2] = {0, 0};
};

struct Seed { int id, offset, half; };
vector<Seed> index8[65536];
vector<Query> queries;
int code[256];

int encode8(const string& s, int i) {
    int w = 0;
    for (int k = i; k < i+8; ++k) w = w*4+code[(unsigned char)s[k]];
    return w;
}

void scan(const string& name, const string& s, char strand, bool excluded, ostream& hits) {
    int n = int(s.size()), word = 0, run = 0;
    for (int i=0; i<n; ++i) {
        int c = code[(unsigned char)s[i]];
        if (c < 0) { run = word = 0; continue; }
        word = ((word<<2) | c)&65535;
        if (++run < 8) continue;
        for (const auto& seed: index8[word]) {
            int pos = i-7-seed.half;
            if (pos < 0 || pos+16 > n) continue;
            Query& q = queries[seed.id];
            int len = min(n-pos, int(q.dna.size())-seed.offset);
            int bad = 0;
            for (int j = 0; j<len; ++j) {
                if (j == 8 && seed.half && !bad) break;  // both seeds exact
                if (code[(unsigned char)s[pos+j]] < 0) break;
                if (s[pos+j] != q.dna[seed.offset+j] && ++bad > 1) break;
                if (j < 15) continue;
                int score = j+1 - 2*bad;
                q.best[excluded] = max(q.best[excluded], score);
                if (q.report) {
                    int a = strand == '+' ? pos : n-pos-j-1;
                    hits << q.name << '\t' << name << '\t' << strand << '\t' << excluded
                         << '\t' << seed.offset << '\t' << a << '\t' << a+j+1
                         << '\t' << bad << '\t' << score << '\n';
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    ifstream lib(argv[1]), veto(argv[2]);
    ofstream hits(argv[3]);
    if (!lib || !veto || !hits) return 2;
    fill(code,code+256,-1);
    string dna="ACGT";
    for (int i=0; i<4; ++i) code[(unsigned char)dna[i]]=i;
    Query q;
    while (cin >> q.name >> q.report >> q.dna) {
        if (q.dna.find_first_not_of(dna) != string::npos) return 2;
        int id = int(queries.size());
        queries.push_back(q);
        for (int i=0; i+16<=int(q.dna.size()); ++i)
            for (int half: {0,8}) index8[encode8(q.dna,i+half)].push_back({id,i,half});
    }
    if (queries.empty() || !cin.eof()) return 2;
    string line,ref,seq;
    set<string> excluded,seen;
    while (veto >> line) excluded.insert(line);
    hits << "query\treference\tstrand\texcluded\tquery_start\tstart\tend\tmismatch\tscore\n";
    auto flush_record = [&]() {
        if (ref.empty() || seq.empty() || !seen.insert(ref).second) return false;
        bool drop = excluded.erase(ref) > 0;
        scan(ref,seq,'+',drop,hits);
        reverse(seq.begin(),seq.end());
        for (char& x: seq) {
            int c = code[(unsigned char)x];
            x = c<0 ? 'N' : dna[3-c];
        }
        scan(ref,seq,'-',drop,hits);
        seq.clear();
        return true;
    };
    while (getline(lib,line)) {
        if (line.empty()) continue;
        if (line[0]=='>') {
            if ((!ref.empty() || !seq.empty()) && !flush_record()) return 2;
            ref = line.substr(1);
        } else seq += line;
    }
    if (!flush_record() || !excluded.empty()) return 2;
    cout << "query\tbest\texcluded_best\n";
    for (const auto& r:queries) cout << r.name << '\t' << r.best[0] << '\t' << r.best[1] << '\n';
    return (hits && cout) ? 0 : 2;
}
