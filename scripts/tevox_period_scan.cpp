// Use the identical score, seed index, competition, and RNG as tevox-ultrashort.
// This helper is an internal implementation detail of tevox-period.
#define main ultrashort_main
#include "tevox_ultrashort_scan.cpp"
#undef main

static string label(Hit h) {
    return h.id<0 ? "." : refs[h.id].name;
}

// For each residue modulo period, draw an independent permutation. Reuse a
// whole column, never four independent scores or independent species.
static void resample(const Profile& p, Profile& q, vector<vector<int>>& slots, mt19937& rng) {
    int step=int(slots.size());
    for (int start=0; start<step; ++start) {
        mix(slots[start],rng);
        int pos=start;
        for (int src:slots[start]) {
            q[pos]=p[src];
            pos+=step;
        }
    }
}

static void run(const string& id) {
    int n, cap, cutoff, count;
    if (!(cin>>n>>cap>>cutoff>>count) || n<1 || n>8192 || cap<1 || cap>65535 ||
        cutoff<1 || count<0 || count>min(12,n/3)) throw runtime_error("bad query");
    Profile p(n),q(n);
    for (Column& c:p) {
        for (int& v:c.score)
            if (!(cin>>v) || v < -300 || v>200) throw runtime_error("bad weights");
        c.best=int(max_element(c.score.begin(),c.score.end())-c.score.begin());
        if (c.score[c.best]<0) throw runtime_error("bad column");
    }
    Best b=search(p);
    Hit h=b.top, raw=b.alt;
    if (h.id>=0 && raw.id>=0 && redundant(h,raw)) b.alt=search(p,-1,&h).top;
    int start=h.id<0 ? 0 : h.id%2 ? int(refs[h.id].bases.size())-(h.start+h.b-h.a) : h.start;
    cout<<"H "<<id<<' '<<h.score<<' '<<label(h)<<' '<<(h.id<0?".":h.id%2?"-":"+")
        <<' '<<h.a<<' '<<h.b<<' '<<start<<' '<<b.alt.score<<' '<<label(b.alt)
        <<' '<<raw.score<<' '<<label(raw)<<' '<<b.veto.score<<' '<<label(b.veto)<<'\n';
    bool stop=false;
    for (int i=0;i<count;++i) {
        int k;
        uint32_t state;
        if (!(cin>>k>>state) || k<1 || k>min(12,n/3)) throw runtime_error("bad period");
        if (stop) continue;
        mt19937 rng(state);
        vector<vector<int>> slots(k);
        for (int j=0;j<n;++j) slots[j%k].push_back(j);
        int t=0,ge=0;
        while (t<cap && !ge) {
            ++t;
            resample(p,q,slots,rng);
            ge=search(q,h.score).top.score>=h.score;
        }
        cout<<"P "<<id<<' '<<k<<' '<<t<<' '<<ge<<'\n';
        if (t+1-ge<cutoff) stop=true;
    }
}

int main() try {
    string op,name,seq;
    int veto,group,orientation;
    bool begun=false;
    while (cin>>op>>name) {
        if (op=="F") {
            if (begun || !(cin>>veto>>seq>>group>>orientation) || veto<0 || veto>1 ||
                group<0 || orientation<0 || orientation>1) return 2;
            add(name,seq,veto!=0,group,orientation);
        } else if (op=="Q" && !refs.empty()) {
            begun=true;
            run(name);
        } else return 2;
    }
    return cin.eof() && cout ? 0:2;
} catch (const exception& e) {
    cerr<<e.what()<<'\n';
    return 1;
}
