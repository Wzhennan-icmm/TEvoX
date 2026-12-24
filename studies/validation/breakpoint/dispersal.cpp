// Exhaustive common-end scan, independent of k-mer seeds or annotation labels.
#define main old_edit_main
#include "../origin/copies_edit.cpp"
#undef main
#include <tuple>
#include <array>

struct Record {
    int cost=10001, a=0,b=0,end=0;
    char strand='.';
};
static int longest(const string& word,const string& seq,int end,int wanted) {
    // A reverse global-prefix DP recovers the longest optimal suffix.
    int n=int(word.size()), last=0;
    vector<int> prev(n+1),cur(n+1);
    for (int i=0;i<=n;++i) prev[i]=i;
    for(int j=1;j<=min(end,n+wanted);++j) {
        int d=int(seq[end-j]);
        if(d==4)break;
        cur[0]=j;
        for(int i=1;i<=n;++i)
            cur[i]=min({cur[i-1]+1,prev[i]+1,prev[i-1]+(word[n-i]!="ACGT"[d])});
        if(cur[n]==wanted)last=j;
        swap(prev,cur);
    }
    if(!last)throw runtime_error("invalid traceback");
    return last;
}
static void evaluate(const string& chrom,const string& seq,const Pair& q) {
    const int n=int(q.y.size()),m=int(q.e.size());
    vector<Record> bins((seq.size()+49999)/50000);
    for (char s:{'+','-'}) {
        Profile y(s=='+'?q.y:reverse_complement(q.y)),e(s=='+'?q.e:reverse_complement(q.e));
        for(int i=0;i<int(seq.size());++i) {
            if(seq[i]==4){y.reset();e.reset();continue;}
            int a=y.step(seq[i]),b=e.step(seq[i]);
            if(3*a>n || 3*b>m) continue;
            int value=max(a*m,b*n);
            Record& r=bins[i/50000];
            if(make_tuple(value,a+b) < make_tuple(r.cost,r.a+r.b))r={value,a,b,i+1,s};
        }
    }
    for (auto r:bins) if(r.end) {
        int x=longest(r.strand=='+'?q.y:reverse_complement(q.y),seq,r.end,r.a);
        int y=longest(r.strand=='+'?q.e:reverse_complement(q.e),seq,r.end,r.b);
        cout<<q.id<<'\t'<<chrom<<'\t'<<r.end-max(x,y)<<'\t'<<r.end<<'\t'<<r.strand
            <<'\t'<<n<<'\t'<<m<<'\t'<<r.a<<'\t'<<r.b<<'\n';
    }
}
int main(int argc,char** argv) try {
    if(argc!=2)throw runtime_error("need pair table");
    ifstream f(argv[1]);
    Pair q;
    vector<Pair> panel;
    while(f>>q.id>>q.y>>q.e) {
        Profile a(q.y),b(q.e);
        panel.push_back(q);
    }
    if(!f.eof()||panel.empty())throw runtime_error("bad panel");
    string line,name,seq;
    auto finish=[&](){if(!name.empty())for(auto& k:panel)evaluate(name,seq,k);};
    cout<<"locus_id\tcontig\tstart\tend\tstrand\tyak_len\tere_len\tyak_edit\tere_edit\n";
    while(getline(cin,line)) {
        if(line.empty())continue;
        if(line[0]=='>') {
            finish(); name=line.substr(1,line.find_first_of(" \t\r")-1);seq.clear();
        } else for(unsigned char c:line) if(c!='\r')
            seq.push_back(char(min(string("ACGT").find(char(toupper(c))),size_t(4))));
    }
    finish();
    if(cin.bad()||name.empty()||!cout)throw runtime_error("bad FASTA or failed output");
    return 0;
} catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
