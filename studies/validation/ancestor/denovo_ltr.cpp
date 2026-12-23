// Exploratory intact-LTR positive control. Deliberately favors recent copies.
#include <algorithm>
#include <cctype>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
void scan(string contig,string& dna,vector<int>& last,int offset) {
    int n=dna.size(), bad=-1;
    unsigned k=0;
    for (int p=0;p<n;++p) {
        char c=dna[p]=toupper(dna[p]);
        int x=c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:-1;
        if(x<0) { bad=p;continue; }
        k=((k<<2)|unsigned(x))&0xffffff;
        int j=p-13;
        if(j<=bad || dna[j]!='T' || dna[j+1]!='G') continue;
        int i=last[k]-offset;
        last[k]=j+offset;
        if(i<256 || i<=bad || j-i<1100 || j-i>12000) continue;
        int len=0, dup=0, same=0, hits=0;
        for(int l=1;l<=min({1000,j-i-1000,n-j-256});++l) {
            char y=dna[j+l-1];
            if(y!='A' && y!='C' && y!='G' && y!='T') break;
            hits+=dna[i+l-1]==y;
            if(l>=50 && hits*4<3*l) break;
            if(l<100 || hits*10<9*l || dna.compare(j+l-2,2,"CA") || dna.compare(i+l-2,2,"CA")) continue;
            for(int b=6;b>=4;--b) {
                if(dna.compare(i-b,b,dna,j+l,b)) continue;
                auto t=dna.substr(i-b,b);
                sort(t.begin(),t.end());
                if(unique(t.begin(),t.end())-t.begin()<3) continue;
                if(b>=dup){len=l;dup=b;same=hits;}
                break;
            }
        }
        if(len) cout<<contig<<'\t'<<i<<'\t'<<j+len<<'\t'<<len<<'\t'<<same<<'\t'<<dup<<'\n';
    }
}
int main() {
    vector<int> last(1<<24,-1);
    int offset=0;
    string line,c,dna;
    cout<<"contig\tstart\tend\tltr\tmatching\tdup\n";
    while(getline(cin,line)){
        if(line.empty()) continue;
        if(line[0]!='>'){ for(char x:line)dna+=toupper(x); continue; }
        if(!c.empty()) scan(c,dna,last,offset);
        offset+=int(dna.size())+1;
        c=line.substr(1,line.find_first_of(" \t")-1);
        dna.clear();
    }
    if(c.empty())return 2;
    scan(c,dna,last,offset);
}
