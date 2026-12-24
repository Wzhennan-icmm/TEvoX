// Check conditional shuffle directly without exporting the scanner's internals.
#define main ultrashort_cli
#include "../scripts/tevox_ultrashort_scan.cpp"
#undef main

int main() {
    mt19937 rng(56017);
    for (int n:{1,2,15,20,21,40,60,220}) {
        for (int colors=1;colors<=4;++colors) {
            Profile p;
            for (int i=0;i<n;++i) {
                int x=int(rng()%colors);
                p.push_back({{i,0,0,0},x});
            }
            auto edges=[](const Profile& a){
                array<int,16> counts{};
                for (size_t i=1;i<a.size();++i) ++counts[a[i-1].best*4+a[i].best];
                return counts;
            };
            Shuffle sh(p);
            for (int draw=0;draw<100;++draw) {
                Profile q=sh.sample(p,rng);
                if (q.size()!=p.size() || q.front().best!=p.front().best ||
                        q.back().best!=p.back().best || edges(q)!=edges(p)) return 1;
                vector<int> used(n);
                for (auto& c:q) {
                    int id=c.score[0];
                    if (id<0 || id>=n || used[id]++ || c.best!=p[id].best) return 1;
                }
            }
        }
    }
    return 0;
}
