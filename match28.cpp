// Match a dynamic ledger to the independently joined roots, including
// exact edges, absent chords, job counts, lengths and checksums of visits.
#include <algorithm>
#include <array>
#include <bitset>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
#include <cstdlib>
using namespace std;
const int N=46080;
using Row=array<int,12>;
using Key=array<int,7>;
using U=unsigned long long;
void verify(bool ok){if(!ok)abort();}
bitset<N> edge[N];
void graph(istream &f){
    int n,d;verify(bool(f>>n>>d)&&n==3840&&d==240);
    for(int i=0;i<11520;i++){
        Row a;
        for(int &q:a)verify(bool(f>>q)&&q>=0&&q<N);
        for(int x:a)for(int y:a)if(x!=y){verify(!edge[x][y]);edge[x].set(y);}
    }
}
Key normalize(Key p,int g){
    for(int i=0;i<g;i++)for(int j=0;j<i;j++){
        verify(p[i]!=p[j]);
        bool want=i-j==1||i-j==g-1;
        verify(edge[p[i]][p[j]]==want);
    }
    Key best{};best.fill(N);
    for(int j=0;j<g;j++){
        int k=p[j]/2880;
        if(p[j]%2880>best[0])continue;
        Key a{};
        for(int i=0;i<g;i++){
            int v=(p[i]+N-2880*k)%N,h=i;
            while(h>0&&a[h-1]>v){a[h]=a[h-1];h--;}
            a[h]=v;
        }
        if(a<best)best=a;
    }
    return best;
}
void literal(istream& f,string value){
    string t;verify(bool(f>>t)&&t==value);
}
int take(istream& f){
    int i;verify(bool(f>>i));return i;
}
int main(int argc,char**argv){
    if(argc!=4)return 1;
    ios::sync_with_stdio(false);
    ifstream f(argv[1]),joined(argv[2]),ledger(argv[3]);
    graph(f);
    for(auto t:{"p","3840","shift","240","stab","rank","11518"})literal(ledger,t);
    int counts[8];
    for(int g=4;g<=7;g++){
        literal(ledger,"polygons");verify(take(ledger)==g);
        counts[g]=take(ledger);verify(counts[g]>0);
    }
    U calls=0,hits=0;
    vector<pair<int,int>> origin;
    for(int g=4;g<=7;g++){
        vector<Key> keys(counts[g]);
        U sum=0,closed=0;
        for(int i=0;i<counts[g];i++){
            literal(ledger,"job");verify(take(ledger)==g&&take(ledger)==i);
            U a,b,c;verify(bool(ledger>>a>>b>>c)&&b<=a&&c<=a-b);
            sum+=a;closed+=c;
            for(U m=0;m<c;m++)origin.emplace_back(g,i);
            Key p{};for(int j=0;j<g;j++){p[j]=take(ledger);verify(0<=p[j]&&p[j]<N);}
            keys[i]=normalize(p,g);
        }
        sort(keys.begin(),keys.end());
        for(int i=0;i<counts[g];i++){
            verify(!i||keys[i-1]<keys[i]);
            verify(take(joined)==g);
            for(int j=0;j<g;j++)verify(take(joined)==keys[i][j]);
        }
        literal(ledger,"done");verify(take(ledger)==g);
        U a,b;verify(bool(ledger>>a>>b)&&a==sum&&b==closed);
        calls+=a;hits+=b;
        cout<<g<<" roots "<<keys.size()<<" visits "<<a<<" closures "<<b<<endl;
    }
    int largest=0;
    for(auto [g,i]:origin){
        literal(ledger,"hit");verify(take(ledger)==g&&take(ledger)==i);
        int s=take(ledger),prev=-1;verify(s>=g&&s<=28&&s%2==0);
        largest=max(largest,s);
        while(s--){int q=take(ledger);verify(q>prev&&q<N);prev=q;}
    }
    literal(ledger,"through");int w=take(ledger);verify((w==28)&&largest<=w);
    literal(ledger,"cuts");verify(take(ledger)==4);
    literal(ledger,"calls");U a,b;verify(bool(ledger>>a)&&a==calls);
    literal(ledger,"hits");verify(bool(ledger>>b)&&b==hits);
    string rest;verify(!(ledger>>rest)&&ledger.eof()&&!(joined>>rest)&&joined.eof());
    cout<<"through "<<w<<": exact root match; visits "<<calls<<"; closures "<<hits<<endl;
}
