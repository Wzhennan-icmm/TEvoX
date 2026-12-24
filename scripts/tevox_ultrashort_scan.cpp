// Internal scanner for tevox-ultrashort. No DNA is written to replay files.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

namespace {
constexpr int seed = 10;
constexpr int words = 1<<(2*seed);
const string alphabet = "ACGT";
struct Ref {string name, bases; bool excluded; int family, orientation;};
bool grouped=false;
struct Pos {int id, offset;};
vector<Ref> refs;
vector<vector<Pos>> index10(words);
struct Column {array<int,4> score; int best;};
using Profile = vector<Column>;

void add(const string& name, string seq, bool excluded, int family=-1, int orientation=0) {
    if (name.empty() || seq.empty() || seq.size()>100000000) throw runtime_error("bad reference");
    for (char& c : seq) {
        auto x = alphabet.find(char(toupper(static_cast<unsigned char>(c))));
        c = char(x==string::npos ? 4 : x);
    }
    for (int strand=0; strand<2; ++strand) {
        int word=0, run=0;
        int id=int(refs.size());
        refs.push_back({name,seq,excluded,family,orientation^strand});
        for (int i=0; i<int(seq.size()); ++i) {
            if (seq[i]==4) {word=run=0; continue;}
            word=(4*word+seq[i])&(words-1);
            if (++run>=seed) index10[word].push_back({id,i+1-seed});
        }
        reverse(seq.begin(),seq.end());
        for (char& c:seq) if (c!=4) c=char(3-c);
    }
}

struct Hit {
    int score=0, id=-1, a=0, b=0, start=0;
    bool same(Hit h) const {return id==h.id && start-a==h.start-h.a;}
};
struct Best {
    Hit top, alt, veto;
    void insert(Hit h) {
        if (refs[h.id].excluded) {
            if (h.score>veto.score) veto=h;
        } else if (h.score>top.score) {
            if (!h.same(top)) alt=top;
            top=h;
        } else if (!h.same(top) && h.score>alt.score) alt=h;
    }
};

// Grouping never pools scores. Compare each candidate with the actual
// winner, not a moving top hit. Overlapping hits are not transitive.
bool redundant(const Hit& top, const Hit& h) {
    if (top.same(h)) return true;
    const auto& f=refs[top.id];
    const auto& g=refs[h.id];
    if (top.id/2==h.id/2 || f.family!=g.family || f.orientation!=g.orientation)
        return false;
    int overlap=min(top.b,h.b)-max(top.a,h.a);
    return 5*overlap>=4*max(top.b-top.a,h.b-h.a);
}

Best search(const Profile& p, int stop=-1, const Hit* winner=nullptr) {
    Best best;
    int word=0, n=int(p.size());
    for (int i=0;i<n;++i) {
        word=(4*word+p[i].best)&(words-1);
        int a=i+1-seed;
        if (a<0) continue;
        int value=0;
        for (int x=a;x<=i;++x) value+=p[x].score[p[x].best];
        for (auto pos:index10[word]) {
            const Ref& f=refs[pos.id];
            if (stop>=0 && f.excluded) continue;
            int delta=pos.offset-a, m=int(f.bases.size());
            // Consecutive seeds use the same diagonal and nonnegative seed
            // columns. Only the first needs extension in both directions.
            if (a && pos.offset && f.bases[pos.offset-1]==p[a-1].best) continue;
            int lo=a, hi=i+1, left=0, right=0, sum=0;
            for (int x=a-1; x>=0 && x+delta>=0 && f.bases[x+delta]!=4; --x) {
                sum+=p[x].score[int(f.bases[x+delta])];
                if (sum>=left) {lo=x; left=sum;}
            }
            sum=0;
            for (int x=i+1; x<n && x+delta<m && f.bases[x+delta]!=4; ++x) {
                sum+=p[x].score[int(f.bases[x+delta])];
                if (sum>=right) {hi=x+1; right=sum;}
            }
            Hit h{value+left+right,pos.id,lo,hi,lo+delta};
            if (winner && redundant(*winner,h)) continue;
            best.insert(h);
            if (stop>=0 && best.top.score>=stop) return best;
        }
    }
    return best;
}

// Fisher-Yates with an explicit bounded draw for identical libc++/libstdc++ streams.
void mix(vector<int>& v,mt19937& rng) {
    for (uint32_t n=uint32_t(v.size());n>1;--n) {
        uint32_t x;
        do { x=uint32_t(rng()); } while (x<(0u-n)%n);
        swap(v[n-1],v[x%n]);
    }
}

struct Shuffle {
    array<vector<int>,4> edges, columns;
    explicit Shuffle(const Profile& p) {
        for (int i=0;i<int(p.size());++i) {
            int c=p[i].best;
            columns[c].push_back(i);
            if (i) edges[p[i-1].best].push_back(c);
        }
    }
    Profile sample(const Profile& p,mt19937& rng) {
        // Uniformly permute outgoing edges and condition on an Euler walk.
        // Every admissible string has the same number of labelled walks.
        // Given the walk, assign complete alignment columns within each base.
        Profile q(p.size());
        for (auto& v:columns) mix(v,rng);
        for (;;) {
            for (auto& v:edges) mix(v,rng);
            array<size_t,4> used{};
            int c=p.front().best;
            for (size_t i=0;i<q.size();++i) {
                q[i]=p[columns[c][used[c]]];
                if (i+1==q.size()) return q;
                if (used[c]==edges[c].size()) break;
                c=edges[c][used[c]++];
            }
        }
    }
};

void emit(const string& key, const Profile& p, uint32_t state, int cap) {
    mt19937 rng(state);
    Best best=search(p);
    Shuffle sh(p);
    int reps=0, ge=0;
    while (reps<cap && ge<8) {
        ++reps;
        if (search(sh.sample(p,rng),best.top.score).top.score>=best.top.score) ++ge;
    }
    Hit h=best.top;
    Hit raw=best.alt;
    if (grouped && h.id>=0 && raw.id>=0 && redundant(h,raw))
        best.alt=search(p,-1,&h).top;
    cout<<key<<' '<<h.score<<' '<<best.alt.score<<' '<<best.veto.score<<' '<<reps<<' '<<ge;
    if (h.id<0) cout<<" . . 0 0 0 .";
    else {
        const Ref& f=refs[h.id];
        int end=h.start+h.b-h.a;
        int start=(h.id%2) ? int(f.bases.size())-end : h.start;
        cout<<' '<<f.name<<' '<<((h.id%2)?'-':'+')<<' '<<h.a<<' '<<h.b<<' '<<start<<' ';
        for (int i=h.start;i<end;++i) cout<<alphabet[int(f.bases[i])];
    }
    cout<<' '<<(best.alt.id<0?".":refs[best.alt.id].name)
        <<' '<<(best.veto.id<0?".":refs[best.veto.id].name);
    if (grouped) cout<<' '<<raw.score<<' '<<(raw.id<0?".":refs[raw.id].name);
    cout<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    if (argc!=1) {cerr<<"internal scanner reads profiles on stdin\n"; return 2;}
    (void)argv;
    try {
        string op,key;
        while (cin>>op>>key) {
            if (op=="R" || op=="F") {
                string seq;
                int excluded;
                if (!(cin>>excluded>>seq)) return 2;
                if ((!refs.empty() && grouped!=(op=="F")) || (excluded!=0 && excluded!=1)) return 2;
                grouped=op=="F";
                int family=-1, orientation=0;
                if (grouped && (!(cin>>family>>orientation) || family<0 ||
                                (orientation!=0 && orientation!=1))) return 2;
                add(key,seq,excluded!=0,family,orientation);
            } else if (op=="Q" || op=="D") {
                uint32_t state;
                int n;
                if (refs.empty() || !(cin>>state>>n) || n<1 || n>8192) return 2;
                Profile p(n);
                for (auto& col:p) {
                    for (int& x:col.score)
                        if (!(cin>>x) || x < -300 || x>200) return 2;
                    col.best=int(max_element(col.score.begin(),col.score.end())-col.score.begin());
                    if (col.score[col.best]<0) return 2;
                }
                emit(key,p,state,op=="D" ? 65535 : 8191);
            } else return 2;
        }
        return cin.eof() && cout ? 0:2;
    } catch(const exception& e) {
        cerr<<e.what()<<'\n';
        return 2;
    }
}
