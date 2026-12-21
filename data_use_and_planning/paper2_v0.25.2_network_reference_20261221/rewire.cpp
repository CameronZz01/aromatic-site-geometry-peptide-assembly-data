// Rewire labelled simple graphs; no coordinates, no dynamics.
#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>
#include <array>
#include <thread>
#include <random>
#include <mutex>
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <filesystem>
using namespace std;
void check(bool b){if(!b)throw runtime_error("network invariant failed");}
struct E{int u,v,a,b;void flip(){swap(u,v);swap(a,b);}};
struct D{
 vector<int> p;
 D(int n):p(n,-1){}
 int get(int u){while(p[u]>=0){if(p[p[u]]>=0)p[u]=p[p[u]];u=p[u];}return u;}
 void link(int x,int y){x=get(x);y=get(y);if(x==y)return;if(p[x]>p[y])swap(x,y);p[x]+=p[y];p[y]=x;}
 array<int,7> sizes(){array<int,7> s{};for(int d:p)if(d<0){int k=-d;s[2]++;s[k==1?3:k<8?4:k<60?5:6]+=k;
 if(k>s[0]){s[1]=s[0];s[0]=k;}else if(k>s[1])s[1]=k;}return s;}
};
struct Graph{
 int n;vector<E> es;vector<unsigned char> adj;
 vector<array<int,4>> score(bool roles,bool init){
  vector<array<int,4>> z(n);vector<unsigned char> seen(n*n);
  for(auto e:es){
   check(e.u>=0&&e.u<n&&e.v>=0&&e.v<n&&e.u!=e.v);
   int k=e.u*n+e.v,l=e.v*n+e.u;
   check(!seen[k]);seen[k]=seen[l]=1;
   z[e.u][3]++;z[e.v][3]++;
   if(roles){check((e.a==0)==(e.b==0)&&min(e.a,e.b)>=0&&max(e.a,e.b)<3);z[e.u][e.a]++;z[e.v][e.b]++;}
  }
  if(init)adj=move(seen);else check(seen==adj);return z;
 }
 array<int,7> sizes(){D d(n);for(auto e:es)d.link(e.u,e.v);return d.sizes();}
 void set(int i,int j,int b){adj[i*n+j]=adj[j*n+i]=b;}
 void shuffle(const Graph& base, uint64_t seed, int role,int scale,ostringstream& o){
  mt19937_64 rng(seed);int m=es.size();auto target=score(role,true);
  long good=0,prev=0; double sum=0;
  uniform_int_distribution<int> pick(0,m-1);
  for(int at:{10,13,16}){
   long tries=(long)at*m*scale;
   for(long step=prev;step<tries;step++){
    int i=pick(rng),j=pick(rng);if(i==j)continue;
    auto& x=es[i]; auto& y=es[j];
    if(role&&(x.a==0)!=(y.a==0))continue;
    auto coin=rng();if(coin&1)x.flip();if(coin&2)y.flip();
    if(x.u==y.u||x.v==y.v||x.u==y.v||x.v==y.u)continue;
    if(adj[x.u*n+y.v]||adj[y.u*n+x.v])continue;
    set(x.u,x.v,0);set(y.u,y.v,0);swap(x.v,y.v);swap(x.b,y.b);
    set(x.u,x.v,1);set(y.u,y.v,1);good++;
   }
   prev=tries;check(score(role,false)==target);
   int orig=0;for(auto e:es)orig+=base.adj[e.u*n+e.v];auto s=sizes();
   o<<'\t'<<s[0]<<'\t'<<s[1]<<'\t'<<s[2]<<'\t'<<double(orig)/m;
   sum+=s[0];
  }o<<'\t'<<double(good)/prev<<'\t'<<sum/(3*n);
 }
};
string sample(string line,int role,int scale,int test){
 istringstream is(line);string model,seq,arm;int t,s,m;
 Graph g;check(bool(is>>model>>seq>>s>>arm>>t>>g.n>>m));
 if(role&&seq!="WFD")return "";
 if(test==1&&t!=50&&t!=200&&t!=349)return "";
 if(scale==3&&(t-50)%25)return "";
 check(g.n>0&&m>1);
 for(int i=0;i<m;i++){E e;check(bool(is>>e.u>>e.v>>e.a>>e.b));g.es.push_back(e);}
 string extra;check(!(is>>extra));g.score(role,true);
 auto v=g.sizes();check(v[3]+v[4]+v[5]+v[6]==g.n);
 ostringstream o;o<<setprecision(11)<<model<<'\t'<<seq<<'\t'<<s<<'\t'<<arm<<'\t'<<t<<'\t'<<g.n<<'\t'<<m;
 for(auto k:v)o<<'\t'<<k;
 uint64_t key=2026122100000000ULL+role*10000000+scale*1000000+(seq=="FFK"?3:seq=="KFF"?2:model=="native"?1:0)*100000+s*10000+(arm=="H"?5000:0)+2*t;
 for(int r:{0,1}){Graph h=g;h.shuffle(g,key+r,role,scale,o);}
 return o.str()+"\n";
}
int main(int argc,char**argv){
 if(argc==1){
  string a="test WFD 1 A 50 9 8 0 1 1 1 1 2 0 0 2 3 2 1 3 0 1 1 4 5 2 2 5 6 1 2 6 7 0 0 7 4 0 0";
  for(int r:{0,1})cout<<sample(a,r,1,0);
  return 0;
 }
 check(argc==6);int mode=stoi(argv[3]),scale=stoi(argv[4]),pilot=stoi(argv[5]);
 ifstream f(argv[1]);check(f.good()&&!filesystem::exists(argv[2]));
 ofstream out(argv[2]);check(out.good());out<<"model\tseq\tstart\tarm\tt\tN\tm\tfirst\tsecond\tcomponents\tisolates\tn2to7\tn8to59\tn60plus";
 for(int i:{0,1}){for(int j:{10,13,16})for(auto name:{"g","second","components","retained"})out<<"\t"<<name<<i<<"_"<<j*scale;
 out<<"\taccepted"<<i<<"\tavg"<<i;}out<<"\n";
 mutex lock;vector<thread> pool;
 for(int i=0;i<5;i++)pool.emplace_back([&]{
  for(;;){string line;{lock_guard<mutex> guard(lock);if(!getline(f,line))break;}
  string y=sample(line,mode,scale,pilot);if(y.size()){lock_guard<mutex> guard(lock);out<<y;}}
 });
 for(auto& t:pool)t.join();out.close();check(!out.fail());
}
