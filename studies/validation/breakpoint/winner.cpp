// Resample a whole profile, reselect the local winner, then measure its interruptions.
#define main unused_ultrashort
#include "../../../scripts/tevox_ultrashort_scan.cpp"
#undef main

int main() try {
    string op,key,seq;
    bool started=false;
    while(cin>>op>>key) {
        if(op=="F" && !started) {
            if(!(cin>>seq))return 2;
            add(key,seq,false);
            continue;
        }
        started=true;
        int k,draws;
        unsigned state;
        if(op!="Q" || !(cin>>k>>draws>>state>>seq) || k<1 || k>12 ||
           draws<1 || seq.size()>63 || seq.size()<size_t(3*k))return 2;
        int n=int(seq.size());
        Profile q(n),p(n);
        for(Column& c:q){
            for(int& v:c.score)if(!(cin>>v) || v>200 || v< -300)return 2;
            c.best=int(max_element(c.score.begin(),c.score.end())-c.score.begin());
        }
        vector<vector<int>> phases(k);
        for(int i=0;i<n;++i)phases[i%k].push_back(i);
        mt19937 rng(state);
        string carrier=seq;
        for(int it=0;it<=draws;++it) {
            for(int i=0;i<k;++i) {
                if(it)mix(phases[i],rng);
                int x=i;
                for(int j:phases[i]){
                    p[x]=q[j]; carrier[x]=seq[j]; x+=k;
                }
            }
            Hit h=search(p).top;
            cout<<key<<' '<<it<<' '<<h.score<<' ';
            if(h.id<0)cout<<". .\n";
            else {
                for(int i=h.a;i<h.b;++i)cout<<alphabet[int(refs[h.id].bases[h.start+i-h.a])];
                cout<<' '<<carrier.substr(h.a,h.b-h.a)<<'\n';
            }
        }
    }
    return started && cin.eof() && cout?0:2;
} catch(const exception& x) {cerr<<x.what()<<'\n';return 1;}
