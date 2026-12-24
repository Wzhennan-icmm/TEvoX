// Longest exact tract per historical copy, seeded by dense, complex 14-mers.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;

constexpr unsigned mask = (1u << 28)-1;
int code(char ch) {
    switch (ch) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
    }
}
bool complex_seed(unsigned word) {
    int counts[64] = {};
    for (int i=0;i<12;i++,word>>=2) ++counts[word & 63];
    double entropy=0;
    for (int n:counts) if (n) entropy -= n/12.0 * log2(n/12.0);
    return entropy+1e-9>=3.0;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    unordered_map<unsigned,vector<pair<int,int>>> index;
    vector<string> probes;
    int n;
    if (!(cin>>n)) return 1;
    for (int t=0;t<n;t++) {
        string seq;
        if (!(cin>>seq)) return 1;
        for (int strand=0;strand<2;strand++) {
            unsigned word=0;
            for (int i=0,run=0;i<int(seq.size());i++) {
                int x=code(seq[i]);
                if (x<0) { run=0; continue; }
                word=((word<<2)|x)&mask;
                if (++run>=14 && complex_seed(word))
                    index[word].emplace_back(int(probes.size()),i-13);
            }
            probes.push_back(seq);
            reverse(seq.begin(),seq.end());
            for (char &x:seq) if (code(x)>=0) x="TGCA"[code(x)];
        }
    }
    string id,bases;
    while (cin>>id>>bases) {
        if (id.empty() || id[0]!='>') return 1;
        unsigned word=0;
        unordered_map<int,int> best;
        for (int i=0;i<int(bases.size());i++) {
            int x=code(bases[i]);
            if (x<0) return 1;
            word=((word<<2)|x)&mask;
            if (i<13) continue;
            auto found=index.find(word);
            if (found==index.end()) continue;
            for (auto [q,p]:found->second) {
                const string &seq=probes[q];
                int left=0,right=14,j=i-13;
                while (p>left && j>left && seq[p-left-1]==bases[j-left-1]) ++left;
                while (p+right<int(seq.size()) && j+right<int(bases.size()) &&
                       seq[p+right]==bases[j+right]) ++right;
                best[q/2]=max(best[q/2],left+right);
            }
        }
        for (auto [q,len]:best) cout<<q<<'\t'<<id.substr(1)<<'\t'<<len<<'\n';
    }
    return 0;
}
