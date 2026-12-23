// Stream primary minimap2 EQX records for gap discovery and independent
// within-state colocation. Coordinates are BED half-open.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
struct Op { int len, q, t; char type; };
struct Test { string id, contig, strand; int start, end, left, right; };

vector<string> split(const string &line) {
    istringstream input(line);
    vector<string> row;
    string s;
    while (getline(input, s, '\t')) row.push_back(s);
    return row;
}

bool anchored(const vector<Op> &ops, int index, int step) {
    int columns = 0, matches = 0;
    for (int i = index+step; i >= 0 && i < int(ops.size()) && columns < 120; i += step) {
        auto &a = ops[i];
        if ((a.type == 'I' || a.type == 'D') && a.len > 12) return false;
        int n = min(a.len, 120-columns);
        columns += n;
        if (a.type == '=') matches += n;
    }
    return columns == 120 && matches >= 94;
}

// The cut has to project from each side, including across deletions.
int project(const vector<Op> &ops, int x, bool right) {
    auto it = upper_bound(ops.begin(), ops.end(), x-int(right),
                          [](int p, const Op &a){ return p < a.q; });
    if (it == ops.begin()) return -1;
    --it;
    if (it->type == 'I' || it->type == 'D') return -1;
    return it->t+x-it->q;
}

int main(int argc, char **argv) try {
    if (argc != 3 && argc != 4) throw runtime_error("usage: gaps directory minimum_bp [checks.tsv]");
    const int minimum = stoi(argv[2]);
    const string base = string(argv[1])+"/";
    ifstream list(base+"alignments.tsv");
    string line;
    if (!getline(list, line)) throw runtime_error("missing alignments.tsv");
    while (getline(list, line)) {
        auto row = split(line);
        if (row.at(2) != "paf") throw runtime_error("expected PAF");
        ifstream input(base+row.at(3));
        if (!input) throw runtime_error(row[3]);
        map<string, multimap<int, Test>> checks;
        if (argc == 4) {
            ifstream requests(argv[3]);
            if (!requests) throw runtime_error("missing test file");
            while (getline(requests, line)) {
                auto r = split(line);
                int i = r.at(1) == row[0] ? 1 : 5, j = 6-i;
                if (r[i] != row[0] || r.at(j) != row[1]) continue;
                Test a{r[0], r[j+1], r.at(9), stoi(r[i+2]), stoi(r[i+3]), stoi(r[j+2]), stoi(r[j+3])};
                checks[r[i+1]].emplace(a.start, a);
            }
            if (checks.empty()) continue;
        }
        while (getline(input, line)) {
            auto f = split(line);
            int mq = stoi(f.at(11));
            if (mq < 40 || mq == 255 || find(f.begin()+12, f.end(), "tp:A:P") == f.end()) continue;
            int q = stoi(f[2]), end = stoi(f[3]), t = stoi(f[7]), sum = q+end;
            bool rev = f[4] == "-";
            if (argc == 4 && !checks.count(f[0])) continue;
            auto cg = find_if(f.begin()+12, f.end(), [](const string &s){return s.rfind("cg:Z:",0)==0;});
            if (cg == f.end()) throw runtime_error("missing CIGAR");
            vector<Op> ops;
            int n = 0;
            for (size_t i = 5; i < cg->size(); ++i) {
                char c = (*cg)[i];
                if (c >= '0' && c <= '9') { n = n*10+c-'0'; continue; }
                if (!n || string("=XID").find(c) == string::npos) throw runtime_error("expected EQX");
                ops.push_back({n,q,t,c});
                if (c != 'D') q += n;
                if (c != 'I') t += n;
                n = 0;
            }
            if (n || q != end || t != stoi(f[8])) throw runtime_error("CIGAR length mismatch");
            if (argc == 4) {
                auto &hits = checks.at(f[0]);
                for (auto it = hits.lower_bound(stoi(f[2])+100); it != hits.end() && it->first <= end-100; ++it) {
                    auto &a = it->second;
                    if (a.contig != f[5] || a.strand != f[4] || a.end > end-100 ||
                        a.left < stoi(f[7])+100 || a.right > t-100) continue;
                    int l = project(ops, rev ? sum-a.end : a.start, false);
                    int r = project(ops, rev ? sum-a.start : a.end, true);
                    if (abs(l-a.left) <= 20 && abs(r-a.right) <= 20)
                        cout << a.id << '\t' << l-a.left << '\t' << r-a.right << '\t' << mq << '\n';
                }
                continue;
            }
            for (int i = 0; i < int(ops.size()); ++i) {
                auto &a = ops[i];
                if (a.len < minimum || (a.type != 'I' && a.type != 'D')) continue;
                if (!anchored(ops,i,1) || !anchored(ops,i,-1)) continue;
                bool ins = a.type == 'I';
                int x = rev ? sum-a.q-(ins ? a.len : 0) : a.q;
                int start = ins ? x : a.t;
                cout << row[!ins] << '\t' << f[ins ? 0 : 5] << '\t' << start << '\t' << start+a.len
                     << '\t' << row[ins] << '\t' << f[ins ? 5 : 0] << '\t' << (ins ? a.t : x)
                     << '\t' << f[4] << '\t' << mq << '\n';
            }
        }
    }
    return 0;
} catch (const exception &e) {
    cerr << e.what() << '\n';
    return 1;
}
