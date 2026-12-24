// Post-hoc diagnostic. Permute whole six-column blocks of the original profile.
#define main ultrashort_cli
#include "../../../scripts/tevox_ultrashort_scan.cpp"
#undef main

int main() {
    string mode,k;
    while (cin>>mode>>k) {
        if (mode=="R") {
            string seq;
            if (!(cin>>seq)) return 2;
            add(k,seq,false);
            continue;
        }
        int n=0;
        if (mode!="Q" || refs.empty() || !(cin>>n) || n<18 || n>=54) return 2;
        Profile p(n);
        for (Column& c:p) {
            for (int& x:c.score) if (!(cin>>x)) return 2;
            c.best=int(max_element(c.score.begin(),c.score.end())-c.score.begin());
        }
        Hit top=search(p).top;
        if (top.id<0) return 2;
        vector<int> order;
        for (int i=0;i+6<=n;i+=6) order.push_back(i);
        do {
            Profile trial=p;
            int j=0;
            for (int i:order) for (int t=i;t<i+6;++t) trial[j++]=p[t];
            Hit alt=search(trial).top;
            cout<<k<<'\t'<<refs[top.id].name<<'\t'<<top.score<<'\t'<<alt.score<<'\n';
        } while (next_permutation(order.begin(),order.end()));
    }
    return cin.eof() && cout ? 0:2;
}
