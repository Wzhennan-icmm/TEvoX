// Internal scanner for tevox_ancient.py. Sequence indices are zero-based.
// Enumerate spaced seeds on both strands and refine with local affine-gap DP.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

namespace {
using std::vector;
using std::string;
struct Site { int ref, pos; };
using Index = vector<vector<Site>>;

// A nonconsecutive seed can survive substitutions that erase every 7-mer.
int seed(const string &s, int i) {
    int word = 0;
    for (int j : {0, 1, 2, 4, 7, 9, 10}) {
        if (s[i+j] > 3) return -1;
        word = 4 * word + s[i+j];
    }
    return word;
}

string sequence() {
    string s;
    std::cin >> s;
    for (char &c : s)
        c = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
    return s;
}

// Rank references by a cluster of nearly collinear matches. Only build the
// full alignment inside the strongest window for each shortlisted reference.
vector<Site> candidates(const Index &index, int n, const string &q) {
    vector<vector<int>> diagonals(n);
    for (int i = 0; i + 11 <= int(q.size()); ++i) {
        int key = seed(q, i);
        // Bound memory for repetitive queries and libraries.
        if (key < 0 || index[key].size() > 8192) continue;
        for (auto hit : index[key])
            diagonals[hit.ref].push_back(hit.pos - i);
    }
    vector<std::tuple<int,int,int>> votes;
    for (int k = 0; k < n; ++k) {
        auto &d = diagonals[k];
        if (d.size() < 2) continue;
        std::sort(d.begin(), d.end());
        int count = 1, pos = 0;
        for (int i = 0, j = 0; i < int(d.size()); ++i) {
            while (d[i] - d[j] > 4) ++j;
            if (i-j+1 > count) {
                count = i-j+1;
                pos = d[(i+j)/2];
            }
        }
        if (count >= 2) votes.emplace_back(-count, k, pos);
    }
    std::sort(votes.begin(), votes.end());
    vector<Site> out;
    for (auto [score, ref, pos] : votes) {
        out.push_back({ref, pos});
        if (out.size() == 32) break;
    }
    return out;
}

// Log-odds of aligned emissions vs. a query-specific first-order Markov
// background. One pseudocount per transition stabilises short fragments.
using Profile = vector<std::array<double, 5>>;
Profile profile(const string &q) {
    int count[5][4] = {}, total[5] = {};
    int prev = 4;
    for (int x : q) {
        ++count[prev][x];
        ++total[prev];
        prev = x;
    }
    Profile p;
    prev = 4;
    for (int x : q) {
        double bg = (count[prev][x]+1.)/(total[prev]+4.);
        std::array<double, 5> row;
        for (int y = 0; y < 4; ++y)
            row[y] = std::log2((x == y ? .72 : .28/3)/bg);
        row[4] = -10000;  // ambiguous reference base gives no match
        p.push_back(row);
        prev = x;
    }
    return p;
}

struct Path {
    double bits = -10000;
    int qstart = 0, rstart = 0;
    Path step(double s) const { return {bits+s, qstart, rstart}; }
};

Path better(Path a, Path b) { return a.bits >= b.bits ? a : b; }

void align(int id, bool reverse, const Profile &p, const string &ref, Site seed_hit, bool full) {
    const int m = int(p.size());
    const int offset = full ? 0 : std::max(0, seed_hit.pos - 40);
    const int n = full ? int(ref.size()) : std::min(int(ref.size()), seed_hit.pos + m + 40) - offset;
    const double stay = std::log2(.97), open = std::log2(.015);
    const double extend = std::log2(.4), close = std::log2(.6);
    // Store the starts along with Viterbi scores instead of a traceback matrix.
    struct Cell { Path match, ins, del; };
    vector<Cell> last(n+1), row(n+1);
    Path best;
    int qend = 0, rend = 0;
    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            const auto &diag = last[j-1];
            auto &cur = row[j];
            Path start{0, i-1, offset+j-1};
            Path cont = better(diag.match.step(stay), better(diag.ins, diag.del).step(close));
            cur.match = better(start, cont).step(p[i-1][int(ref[offset+j-1])]);
            cur.ins = better(last[j].match.step(open), last[j].ins.step(extend));
            cur.del = better(row[j-1].match.step(open), row[j-1].del.step(extend));
            if (cur.match.bits > best.bits) {
                best = cur.match;
                qend = i;
                rend = offset+j;
            }
        }
        last.swap(row);
    }
    if (best.bits <= 0) return;
    std::cout << id << ' ' << seed_hit.ref << ' ' << (reverse ? '-' : '+') << ' '
              << (reverse ? m-qend : best.qstart) << ' '
              << (reverse ? m-best.qstart : qend) << ' '
              << best.rstart << ' ' << rend << ' ' << best.bits << '\n';
}
} // namespace

int main(int argc, char **argv) {
    const bool full = argc == 2 && string(argv[1]) == "--exhaustive";
    if (argc > 1 && !full) return 1;
    std::ios::sync_with_stdio(false);
    std::cout << std::setprecision(12);
    int n, queries;
    if (!(std::cin >> n >> queries) || n <= 0 || queries <= 0) return 1;
    vector<string> library;
    Index index(1 << 14);
    for (int k = 0; k < n; ++k) {
        auto ref = sequence();
        if (ref.empty()) return 1;
        for (int i = 0; !full && i + 11 <= int(ref.size()); ++i) {
            int key = seed(ref, i);
            if (key >= 0) index[key].push_back({k, i});
        }
        library.push_back(std::move(ref));
    }
    for (int i = 0; i < queries; ++i) {
        auto q = sequence();
        if (q.empty() || q.find(char(4)) != string::npos) return 1;
        for (bool reverse : {false, true}) {
            if (reverse) {
                std::reverse(q.begin(), q.end());
                for (char &c : q) c = 3-c;
            }
            const auto p = profile(q);
            if (full) {
                for (int k = 0; k < n; ++k)
                    align(i, reverse, p, library[k], {k, 0}, true);
            } else {
                for (auto site : candidates(index, n, q))
                    align(i, reverse, p, library[site.ref], site, false);
            }
        }
    }
}
