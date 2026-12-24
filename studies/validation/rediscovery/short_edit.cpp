// Reuse the tested Myers recurrence, with unequal profile lengths.
// Minimize the larger edit distance at a common end on the same reference.
#define main origin_edit_cli
#include "../origin/copies_edit.cpp"
#undef main

int main() {
    string tag,id,seq,other;
    vector<Pair> queries;
    while(cin>>tag>>id>>seq) {
        if (tag=="Q") {
            if (!(cin>>other)) return 2;
            queries.push_back({id,seq,other});
            continue;
        }
        if (tag!="R" || queries.empty()) return 2;
        for (char& c:seq) c=static_cast<char>(min(size_t(4),string("ACGT").find(c)));
        for (const auto& q:queries) {
            int best=1000,end=-1,x=-1,y=-1;
            char z='.';
            for (char strand:{'+','-'}) {
                Profile a(strand=='+'?q.y:reverse_complement(q.y));
                Profile b(strand=='+'?q.e:reverse_complement(q.e));
                for (int i=0;i<int(seq.size());++i) {
                    if (seq[i]==4) {a.reset(); b.reset(); continue;}
                    const int u=a.step(seq[i]),v=b.step(seq[i]);
                    if (max(u,v)<best) {
                        best=max(u,v); end=i+1; x=u; y=v; z=strand;
                    }
                }
            }
            if (end>0) cout<<q.id<<'\t'<<id<<'\t'<<end<<'\t'<<z<<'\t'<<x<<'\t'<<y<<'\n';
        }
    }
    return cin.eof() && cout ? 0:2;
}
