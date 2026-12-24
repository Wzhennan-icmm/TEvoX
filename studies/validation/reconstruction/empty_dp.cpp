// Local affine alignment with a fixed query end for oriented proximal arms.
// Body checks use the same substitution and gap scores without a fixed end.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using std::max;
using std::string;
using std::vector;

struct Alignment {
    int endpoint=0, score=0, margin=0, last20=0, last120=0, matches=0, columns=0;
};

bool same(char a,char b){
    return a==b && (a=='A'||a=='C'||a=='G'||a=='T');
}

Alignment align(const string& query,const string& subject,bool arm){
    int m=int(query.size()), n=int(subject.size());
    vector<int> last(n+1), up(n+1), cur(n+1);
    vector<unsigned char> path(size_t(m+1)*(n+1));
    int ei=0,ej=0,best=0;
    for(int i=1;i<=m;i++){
        int left=0;
        for(int j=1;j<=n;j++){
            const int diag=last[j-1]+(same(query[i-1],subject[j-1])?2:-2);
            const bool u=up[j]-1>last[j]-6;
            const bool l=left-1>cur[j-1]-6;
            up[j]=u?up[j]-1:last[j]-6;
            left=l?left-1:cur[j-1]-6;
            const int score=max(max(0,diag),max(up[j],left));
            cur[j]=score;
            int code=!score?0:score==diag?1:score==up[j]?2:3;
            path[i*(n+1)+j]=static_cast<unsigned char>(code | (u?4:0) | (l?8:0));
            if((!arm || i==m) && score>best){
                ei=i; ej=j; best=score;
            }
        }
        last.swap(cur);
    }
    Alignment z;
    z.score=best;
    z.endpoint=ej;
    int rival=0;
    if(arm) for(int j=1;j<=n;j++) if(std::abs(ej-j)>20) rival=max(rival,last[j]);
    z.margin=best-rival;
    int mode=0,i=ei,j=ej;
    while(i>0 && j>0){
        const int flags=path[i*(n+1)+j];
        const int code=mode?mode:(flags&3);
        if(!code) break;
        z.columns++;
        if(code==1){
            if(same(query[i-1],subject[j-1])){
                z.matches++;
                if(i>m-20) z.last20++;
                if(i>m-120) z.last120++;
            }
            i--; j--; mode=0;
        }else if(code==2){
            i--; mode=(flags&4)?2:0;
        }else{
            j--; mode=(flags&8)?3:0;
        }
    }
    return z;
}

void output(const Alignment& z){
    std::cout << '\t' << z.score << '\t' << z.margin << '\t' << z.last20
              << '\t' << z.last120 << '\t' << z.matches;
}

int main(){
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    string locus,donor,left,right,target,y,e;
    int lp=0,rp=0;
    // Oriented target is padded by 700 bp on each side of the outer estimates.
    while(std::cin>>locus>>donor>>left>>right>>target>>lp>>rp>>y>>e){
        if(left.size()!=250 || right.size()!=250 || lp<700 || rp<700 ||
           lp+700>int(target.size()) || rp+700>int(target.size()) ||
           target.size()>5000 || y.size()>1000 || e.size()>1000) return 2;
        string L=target.substr(lp-700,1150),R=target.substr(rp-450,1150);
        std::reverse(right.begin(),right.end());
        std::reverse(R.begin(),R.end());
        Alignment a=align(left,L,true),b=align(right,R,true);
        int lo=lp-700+a.endpoint, hi=rp+700-b.endpoint;
        bool known=lo>=20 && hi>=20 && max(lo,hi)+20<=int(target.size());
        if(known){
            for(int p=std::min(lo,hi)-20;p<max(lo,hi)+20;p++)
                if(!same(target[p],target[p])) known=false;
        }
        std::cout << locus << '\t' << donor << '\t' << lo << '\t' << hi << '\t' << known;
        output(a); output(b);
        for(const auto& ref:{y,e}){
            Alignment c;
            if(known && hi>lo && hi-lo<=600 && ref!=".")
                c=align(ref,target.substr(lo,hi-lo),false);
            std::cout << '\t' << c.matches << '\t' << c.columns;
        }
        std::cout << '\n';
    }
    return std::cin.eof()?0:1;
}
