// Bounded search of a 3-by-12 affine lift. Input: partition rows then stabilizers.
#include <algorithm>
#include <atomic>
#include <array>
#include <bit>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <cstdint>
#include <omp.h>
using namespace std;
using U=unsigned long long;
constexpr int N=23040,R=5760,K=32;
int n,m,W,period;
struct Trio{int a[3];};
Trio checks[N],stabs[N];
int nb[R][12],stab[R][12];
struct Word{U d[360]{};};
Word span[N];
int reduce(Word& v,bool ins=false){
 for(int b=0;b<360;b++)while(v.d[b]){
    int q=64*b+countr_zero(v.d[b]);
    if(!span[q].d[b]){
       if(ins)span[q]=v;
       return 1;
    }
    for(int i=b;i<360;i++)v.d[i]^=span[q].d[i];
 }
 return 0;
}
void table(int (*h)[12],Trio* col){
 int count[N]{};
 for(int r=0;r<m;r++){
  bool seen[12]{};
  for(int j=0;j<12;j++){
    int v;
    if(scanf("%d",&v)!=1||v<0||v>=n||count[v]!=r/(m/3)||seen[v%12])abort();
    col[v].a[count[v]++]=r;seen[v%12]=true;
    h[r][v%12]=v;
  }
 }
 for(int i=0;i<n;i++)if(count[i]!=3)abort();
}
void init(){
 int p;
 if(scanf("%d%d",&p,&period)!=2||p>1920||p<4)abort();
 n=p*12;m=p*3;
 table(nb,checks);table(stab,stabs);
 int rk=0;
 for(int i=0;i<m;i++){
    Word v;
    for(int q:stab[i])v.d[q/64]|=1ULL<<(q%64);
    rk+=reduce(v,true);
 }
 printf("p %d shift %d stab rank %d\n",p,period,rk);
}

using I=unsigned;
struct Seed{
   int size=0,v[9]{};
};
vector<Seed> seeds[9];
int lo,hi;
bool near(int x,int y){
 const auto& a=checks[x].a;const auto& b=checks[y].a;
 return a[0]==b[0]||a[1]==b[1]||a[2]==b[2];
}
bool standard(Seed a){
 for(int i=0;i<a.size;i++)if(a.v[i]%(12*period)==a.v[0]){
    for(int j:{1,-1}){
       for(int k=1;k<a.size;k++){
          int v=(a.v[(i+j*k+a.size)%a.size]-a.v[i]+a.v[0]+n)%n;
          if(v<a.v[k])return false;
          if(v>a.v[k])break;
       }
    }
 }
 return true;
}
int dist0[N];
void paths(Seed &p,int prev){
 int l=p.size;
 if(l>=3&&near(p.v[0],p.v[l-1])){
    if(l>=lo&&l<=hi&&standard(p))seeds[l].push_back(p);
    return;
 }
 if(l>=hi||dist0[p.v[l-1]]>hi+1-l)return;
 for(int r:checks[p.v[l-1]].a)if(r!=prev)for(int w:nb[r]){
    if(w%(12*period)<p.v[0]||w==p.v[l-1]||w==p.v[0])continue;
    if(l>=2&&near(w,p.v[0])){
       if(l==2&&lo>=4){
          // Distinct previous row + no Tanner 4/6-cycles makes this impossible here.
          continue;
       }
       bool chord=false;
       for(int j=1;j<l-1;j++)chord|=near(w,p.v[j]);
       if(chord)continue;
    }else{
       if(dist0[w]>hi-l)continue;
       bool chord=false;
       for(int j=1;j<l-1;j++)chord|=near(w,p.v[j]);
       if(chord)continue;
    }
    p.v[p.size++]=w;
    paths(p,r);
    --p.size;
 }
}
void generate(){
 for(int s=0;s<12*period;s++){
    if(lo==1){Seed a{};a.size=1;a.v[0]=s;seeds[1].push_back(a);continue;}
    fill_n(dist0,n,100);dist0[s]=0;
    vector<int> q={s};
    for(size_t i=0;i<q.size();i++){
        int x=q[i];
        for(int r:checks[x].a)for(int v:nb[r])if(dist0[v]==100){
            dist0[v]=dist0[x]+1;q.push_back(v);
        }
    }
    Seed a{};a.size=1;a.v[0]=s;paths(a,-1);
 }
 for(int g=lo;g<=hi;g++)printf("polygons %d %zu\n",g,seeds[g].size());
}

struct Hit {int g,id; vector<int> a;};
vector<Hit> hits;
int mode;
struct Counts{
 U entered=0,cut=0,closed=0;
};
struct Work{
 int girth,id;
 bool pairs;
 I members[R]{},adj[32]{};
 unsigned char blocked[N]{},occup[R]{}; unsigned short alloc[R]{};
 int odd[R],pos[R],len=0;
 int path[32],depth=0;
 Counts cnt;
 void toggle(int r){
    if(popcount(members[r])&1){
       odd[pos[r]]=odd[--len];pos[odd[len]]=pos[r];
    }else{
       pos[r]=len;odd[len++]=r;
    }
 }
 void set(int v,bool include){
    int i=include?depth++:--depth;
    I bit=1u<<i;
    if(include){
       path[i]=v;
       adj[i]=0;
       for(int r:checks[v].a)adj[i]|=members[r];
    }
    for(I z=adj[i];z;z&=z-1)adj[countr_zero(z)]^=bit;
    for(int r:checks[v].a){toggle(r);members[r]^=bit;}
    for(int r:stabs[v].a)occup[r]+=(include?1:-1);
    blocked[v]^=1;
 }
 bool dominated(int v)const{
    int cap=6;
    auto& s=stabs[v].a;
    return occup[s[0]]>=cap||occup[s[1]]>=cap||occup[s[2]]>=cap;
 }
 I spread(I z)const{
    I ans=z;
    while(z){ans|=adj[countr_zero(z)];z&=z-1;}
    return ans;
 }
 bool inadmissible(int v)const{
   if(blocked[v]||dominated(v))return true;
   if(girth<=4)return false;
   I parts[3];int k=0;
   for(int r:checks[v].a)if(I mask=members[r]){
      if(pairs&&(mask&(mask-1)))return true;
      parts[k++]=mask;
   }
   for(int a=0;a+1<k;a++){
      I x=parts[a];
      for(int b=a+1;b<k;b++){
         I u=spread(x),t=spread(parts[b]);
         if(girth>=6)u=spread(u);
         if(girth>=7)t=spread(t);
         if(u&t)return true;
      }
   }
   return false;
 }

 unsigned short filtered[R]{};
 unsigned ver[R]{},clock=0;
 unsigned live(int r){
   if(ver[r]!=clock){
       unsigned f=0;
       for(int v:nb[r])if(!inadmissible(v))f|=1u<<(v%12);
       filtered[r]=f;ver[r]=clock;
   }
   return filtered[r];
 }
 void reserve(int r){
    for(I mask=live(r)&~alloc[r];mask;mask&=mask-1){
       int j=countr_zero(mask),v=nb[r][j];
       for(int t:checks[v].a)alloc[t]|=1u<<j;
    }
 }
 bool even(int r){return !(popcount(members[r])&1);}
 int patch[100],size;
 bool build(int r,int use,int left){
    if(size>=98)return false;
    patch[size++]=r;
    for(I z=alloc[r]&~use;z;z&=z-1){
       int col=countr_zero(z),q=nb[r][col];
       I bit=1u<<col;
       int child=-1;
       for(int a:checks[q].a)if(a!=r&&even(a)&&(alloc[a]&~bit)==0){
          child=a;break;
       }
       if(child>=0){
          if(size>=98)return false;
          patch[size++]=child;continue;
       }
       if(left<2)return false;
       int p=size;
       bool ok=false;
       for(int a:checks[q].a)if(a!=r&&even(a)){
           size=p;
           if(build(a,bit,left-1)){ok=true;break;}
       }
       if(!ok)return false;
    }
    return true;
 }
 int expand(int pivot,int used,int left,int *out){
   int num=0;
   for(I x=live(pivot);x;x&=x-1){
      int j=countr_zero(x),v=nb[pivot][j];
      I mask=1u<<j;
      int extra=0;bool in=false;
      for(int t:checks[v].a){
         if(alloc[t]&mask)in=true;
         if(even(t)&&!(alloc[t]&~mask))extra++;
      }
      // In the two smaller quotients, rows may intersect at two sites.
      if(lo==1&&extra>1)extra=1;
      if(used+extra-int(in)<left)out[num++]=v;
   }
   return num;
 }
 int branch(int *out){
    int b=W-depth;
    if(len>3*b||!b)return 0;
    if(!++clock)abort();
    fill_n(alloc,m,0);
    int lb=0,score=1000,choose=-1;
    for(int i=0;i<len;i++){
       int r=odd[i];
       I mask=live(r);if(!mask)return 0;
       int value=popcount(mask)*12;
       if(value<score){
          for(I z=mask;z;z&=z-1){
             int q=nb[r][countr_zero(z)];
             for(int t:checks[q].a)if(r!=t&&!even(t))value++;
          }
          if(value<score){score=value;choose=r;}
       }
       if(!alloc[r]){
         if(++lb>b)return 0;
         reserve(r);
       }
    }
    for(int d=1;d<=mode;d++)for(int i=0;i<len;i++){
       size=0;
       if(build(odd[i],0,d)){
           if(++lb>b)return 0;
           for(int j=0;j<size;j++)reserve(patch[j]);
       }
    }
    return expand(choose,lb,b,out);
 }

 void dfs(){
    cnt.entered++;
    if(!len){
       cnt.closed++;
       Hit item{girth,id,vector<int>(path,path+depth)};
       sort(item.a.begin(),item.a.end());
       #pragma omp critical
       {
          hits.push_back(item);
          fprintf(stderr,"candidate %d %d %d",girth,id,depth);
          for(int q:item.a)fprintf(stderr," %d",q);
          fputc(10,stderr);
       }
       return;
    }
    int out[12];
    int k=branch(out);
    if(!k){cnt.cut++;return;}
    for(int i=0;i<k;i++){
       int v=out[i];set(v,true);
       dfs();
       set(v,false);blocked[v]=1;
    }
    for(int i=0;i<k;i++)blocked[out[i]]=0;
 }
 void search(Seed p){
    girth=p.size;pairs=(girth==6&&W<28)||(girth==7&&W<39);
    for(int i=0;i<girth;i++){
       if(dominated(p.v[i]))return;
       set(p.v[i],true);
    }
    dfs();
 }
};

int main(int argc,char**argv){
 if(argc!=2)return 1;
 mode=atoi(argv[1]);
 if(mode<0||mode>5)return 1;
 init();
 if(n==23040&&period==120){W=22;lo=3;hi=6;}
 else if(n==15360&&period==80){W=14;lo=hi=1;}
 else if(n==9216&&period==48){W=8;lo=hi=1;}
 else abort();
 generate();fflush(stdout);
 U total=0;
 for(int g=lo;g<=hi;g++){
    double start=omp_get_wtime();
    int limit=int(seeds[g].size());
    vector<Counts> records(limit);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<limit;i++){
        Work w{};w.id=i;
        w.search(seeds[g][i]);
        records[i]=w.cnt;
    }
    U sum=0,closed=0;
    for(int i=0;i<limit;i++){
        const auto &v=records[i];
        printf("job %d %d %llu %llu %llu",g,i,v.entered,v.cut,v.closed);
        for(int j=0;j<g;j++)printf(" %d",seeds[g][i].v[j]);
        puts("");
        sum+=v.entered;closed+=v.closed;
    }
    total+=sum;
    printf("done %d %llu %llu\n",g,sum,closed);fflush(stdout);
    fprintf(stderr,"g %d elapsed %.3f\n",g,omp_get_wtime()-start);
 }
 sort(hits.begin(),hits.end(),[](const Hit& x,const Hit& y){
     if(x.g!=y.g)return x.g<y.g;
     if(x.id!=y.id)return x.id<y.id;
     return x.a<y.a;
 });
 for(const auto& x:hits){
   printf("hit %d %d %zu",x.g,x.id,x.a.size());
   for(int v:x.a)printf(" %d",v);
   puts("");
 }
 printf("through %d cuts %d calls %llu hits %zu\n",W,mode,total,hits.size());
}
