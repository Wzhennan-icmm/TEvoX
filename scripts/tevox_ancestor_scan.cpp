// Recover ancestral bases in pivot coordinates. Input rows grouped by locus:
// locus, leaf, clade (0 = original species), outward-facing left flank, right flank.
// The pivot fixes the coordinates, not the bases. Inserted columns absent in
// the pivot are not estimated. No state, breakpoint or target sequence is read.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace std;
constexpr int width = 1200, band = 64, span = band*2+3, inf = 100000000;
const string bases = "ACGT";
struct Leaf { string name, group, left, right; };
using Likelihood = array<double,4>;

// Global at the cut, free ends only at the distal edge. Trace diagonal,
// deletion, and insertion states separately for an affine gap penalty.
string project(const string& pivot, const string& donor) {
    if (pivot==donor) return pivot;
    array<int,span> prev, curr, del;
    vector<unsigned char> trace((width+1)*span);
    prev.fill(-inf);
    del.fill(-inf);
    for (int j=0;j<=band;j++) prev[band+1+j]=j ? -6-j : 0;
    int best=-inf, x=0, y=0;
    for(int i=1;i<=width;i++) {
        curr.fill(-inf);
        int ins=-inf;
        for(int j=max(0,i-band);j<=min(width,i+band);j++) {
            const int k=j-i+band+1;
            bool extendD=del[k+1]-1>prev[k+1]-7;
            bool extendI=ins-1>curr[k-1]-7;
            del[k]=extendD?del[k+1]-1:prev[k+1]-7;
            ins=extendI?ins-1:curr[k-1]-7;
            int diag=j ? prev[k]+(pivot[i-1]==donor[j-1] && donor[j-1]!='N'?2:-3) : -inf;
            int v=max({diag,del[k],ins});
            curr[k]=v;
            trace[i*span+k]=(v==diag?0:v==del[k]?1:2)+(extendD?4:0)+(extendI?8:0);
            if ((j==width || i==width) && v>best) {best=v; x=i; y=j;}
        }
        prev=curr;
    }
    int mode=0;
    string aligned(width,'N');
    while (x>0 && y>0) {
        int k=y-x+band+1;
        unsigned char t=trace.at(x*span+k);
        if (!mode) mode=t&3;
        if (mode==1) {--x; mode=(t&4)?1:0;}
        else if (mode==2) {--y; mode=(t&8)?2:0;}
        else {aligned[x-1]=donor[y-1]; --x; --y;}
    }
    // Unalignable sequences cannot turn gaps into positive observations.
    if (best<width/3) return string(width,'N');
    return aligned;
}

// JC69 transition matrix times a conditional likelihood vector.
Likelihood branch(const Likelihood& input, double length) {
    const double f=exp((-4.0/3)*length);
    double background=(1-f)*.25*(input[0]+input[1]+input[2]+input[3]);
    Likelihood result;
    for(int b=0;b<4;b++) result[b]=background+f*input[b];
    return result;
}
void multiply(Likelihood& p, const Likelihood& q) {
    for(int j=0;j<4;j++) p[j]*=q[j];
    double factor=*max_element(p.begin(),p.end());
    for(double& x:p) x/=factor;
}

void infer(const string& locus, const vector<Leaf>& leaves, bool outer) {
    map<string,vector<int>> clades;
    int pivot=-1;
    for(size_t i=0;i<leaves.size();i++) {
        const auto& r=leaves[i];
        if ((r.group!="0")==outer && (pivot==-1 || r.name<leaves[pivot].name)) pivot=int(i);
        if (outer || r.group=="0") clades[r.group].push_back(int(i));
    }
    if(pivot<0 || clades["0"].size()<2 || (outer && clades.size()<3)) return;
    string seq;
    double total=0;
    int called=0, changed=0;
    for(bool right:{false,true}) {
        auto flank=[&](int k) -> const string& {return right?leaves[k].right:leaves[k].left;};
        vector<string> aligned(leaves.size());
        for(const auto& group:clades)
            for(int i:group.second) aligned[i]=project(flank(pivot),flank(i));
        string side;
        for(int j=0;j<width;j++) {
            Likelihood root{1,1,1,1};
            int n=0, external=0;
            for(const auto& group:clades) {
                Likelihood node{1,1,1,1};
                bool seen=false;
                for(int i:group.second) {
                    auto k=bases.find(aligned[i][j]);
                    if(k==string::npos) continue;
                    Likelihood leaf{};
                    leaf[k]=1;
                    multiply(node,branch(leaf,.055));
                    seen=true;
                    if(group.first=="0") ++n;
                }
                if(seen && group.first!="0") ++external;
                multiply(root,outer?branch(node,group.first=="0"?.16:.10):node);
            }
            int b=int(max_element(root.begin(),root.end())-root.begin());
            double confidence=root[b]/(root[0]+root[1]+root[2]+root[3]);
            if(confidence<.60 || (outer?external<2:n<2)) side+='N';
            else {
                side+=bases[b];
                ++called;
                total+=confidence;
                if(bases[b]!=flank(pivot)[j]) ++changed;
            }
        }
        if(!right) reverse(side.begin(),side.end());
        seq+=side;
    }
    cout<<locus<<'\t'<<(outer?"outer":"root")<<'\t'<<leaves[pivot].name<<'\t'
        <<called<<'\t'<<changed<<'\t'<<(called?total/called:0)<<'\t'<<seq<<'\n';
}
}
int main() {
    string locus, current;
    Leaf row;
    vector<Leaf> leaves;
    set<string> names;
    auto finish=[&]() {
        if(!leaves.empty()) { infer(current,leaves,false); infer(current,leaves,true); }
        leaves.clear(); names.clear();
    };
    while(cin>>locus) {
        if(current!=locus) {finish(); current=locus;}
        if(!(cin>>row.name>>row.group>>row.left>>row.right) ||
           !names.insert(row.name).second || row.left.size()!=width || row.right.size()!=width ||
           row.left.find_first_not_of("ACGTN")!=string::npos ||
           row.right.find_first_not_of("ACGTN")!=string::npos) {
            cerr<<"invalid ancestry input at "<<locus<<'\n';
            return 2;
        }
        leaves.push_back(row);
    }
    finish();
    return cin.eof() && cout ? 0 : 2;
}
