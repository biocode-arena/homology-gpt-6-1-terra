#include <algorithm>
#include <emmintrin.h>
#include <chrono>
#include <unordered_set>
#include <unordered_map>
#include <sys/stat.h>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <string>
#include <thread>
#include <vector>
using namespace std;

static const char *AA="ARNDCQEGHILKMFPSTWYV";
static const int MAT[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
static int sub[21][21]; static double profile_odds[21][21]; static int enc[256]; static uint8_t grp[21];
struct Seq {string id; vector<uint8_t> a;};
static void init(){fill(enc,enc+256,20); for(int i=0;i<20;i++){enc[(unsigned char)AA[i]]=i; enc[(unsigned char)(AA[i]+32)]=i;} for(int i=0;i<21;i++)for(int j=0;j<21;j++){sub[i][j]=(i<20&&j<20)?MAT[i][j]:-4;profile_odds[i][j]=exp(0.2*sub[i][j]);}
// A, G, C, DE, FYW, HNQ, ILMV, KR, P, ST
const char* groups[]={"A","G","C","DE","FYW","HNQ","ILMV","KR","P","ST"}; for(int i=0;i<10;i++)for(auto p=groups[i];*p;p++)grp[enc[(unsigned char)*p]]=i;grp[20]=10;}
struct Reader {ifstream f; string pending; Reader(const char *p):f(p){if(!f){cerr<<"Cannot open "<<p<<"\n"; exit(1);}} bool next(Seq &s){string line; s.id.clear();s.a.clear(); if(!pending.empty()){line=move(pending);pending.clear();}else {while(getline(f,line)&& (line.empty()||line[0]!='>')){} if(!f && (line.empty()||line[0]!='>'))return false;} size_t end=line.find_first_of(" \t\r",1); s.id=line.substr(1,end==string::npos?string::npos:end-1); while(getline(f,line)){if(!line.empty()&&line[0]=='>'){pending=move(line);break;}for(unsigned char c:line)if((c>='A'&&c<='Z')||(c>='a'&&c<='z')||c=='*')s.a.push_back(enc[c]);}return !s.id.empty();}};
static constexpr int NK=100000; // ten-group five-residue words
static const int pat[2][6]={{0,1,2,3,4,0},{0,2,4,5,7,0}};
static inline int key(const vector<uint8_t>&a,int p,int k){int x=0;for(int i=0;i<5;i++){int g=grp[a[p+pat[k][i]]];if(g>=10)return -1;x=x*10+g;}return x;}
struct Post {uint32_t q,pos;};
struct Index {vector<uint32_t> off;vector<Post> v;};
static Index make_index(const vector<Seq>&q,int k){Index ix;ix.off.assign(NK+1,0);for(auto &s:q)for(int i=0;i+8<=(int)s.a.size();i++){int x=key(s.a,i,k);if(x>=0)ix.off[x+1]++;}for(int i=1;i<=NK;i++)ix.off[i]+=ix.off[i-1];ix.v.resize(ix.off[NK]);vector<uint32_t> cur=ix.off;for(int j=0;j<(int)q.size();j++)for(int i=0;i+8<=(int)q[j].a.size();i++){int x=key(q[j].a,i,k);if(x>=0)ix.v[cur[x]++]={(uint32_t)j,(uint32_t)i};}return ix;}
static int ungapped(const vector<uint8_t>&q,const vector<uint8_t>&t,int a,int b){int s=0;for(int i=0;i<8;i++)s+=sub[q[a+i]][t[b+i]];if(s<10)return 0;int best=0,x=0;for(int i=1;i<=80&&a>=i&&b>=i;i++){x+=sub[q[a-i]][t[b-i]];best=max(best,x);if(x<best-12)break;}s+=best;best=0;x=0;for(int i=8;i<88&&a+i<(int)q.size()&&b+i<(int)t.size();i++){x+=sub[q[a+i]][t[b+i]];best=max(best,x);if(x<best-12)break;}return s+best;}
// SIMD-striped local affine alignment; the profile interleaves query positions.
struct Profile {int seg; vector<__m128i> v;};
static Profile make_profile(const vector<uint8_t>& q){Profile p; p.seg=(q.size()+7)/8; p.v.resize((size_t)p.seg*21);for(int a=0;a<21;a++)for(int i=0;i<p.seg;i++){alignas(16) int16_t v[8];for(int k=0;k<8;k++){int j=i+k*p.seg;v[k]=j<(int)q.size()?sub[q[j]][a]:-100;}p.v[a*p.seg+i]=_mm_load_si128((__m128i*)v);}return p;}
static int full_align(const Profile& p,const vector<uint8_t>&t,vector<__m128i>&h0,vector<__m128i>&h1,vector<__m128i>&es){int n=p.seg;if(!n)return 0;h0.assign(n,_mm_setzero_si128());h1.resize(n);es.assign(n,_mm_setzero_si128());auto zero=_mm_setzero_si128(),open=_mm_set1_epi16(11),ext=_mm_set1_epi16(1),vmax=zero;
for(uint8_t a:t){auto f=zero;auto diag=_mm_slli_si128(h0[n-1],2);for(int i=0;i<n;i++){auto h=_mm_adds_epi16(diag,p.v[a*n+i]);h=_mm_max_epi16(h,zero);h=_mm_max_epi16(h,es[i]);h=_mm_max_epi16(h,f);vmax=_mm_max_epi16(vmax,h);auto ho=_mm_subs_epi16(h,open);es[i]=_mm_max_epi16(_mm_subs_epi16(es[i],ext),ho);f=_mm_max_epi16(_mm_subs_epi16(f,ext),ho);diag=h0[i];h1[i]=h;}
for(int k=0;k<8;k++){f=_mm_slli_si128(f,2);bool active=false;for(int i=0;i<n;i++){auto h=h1[i];h=_mm_max_epi16(h,f);h1[i]=h;vmax=_mm_max_epi16(vmax,h);f=_mm_subs_epi16(f,ext);auto ho=_mm_subs_epi16(h,open);if(!_mm_movemask_epi8(_mm_cmpgt_epi16(f,ho)))break;active=true;}if(!active)break;}h0.swap(h1);}
alignas(16) int16_t a[8];_mm_store_si128((__m128i*)a,vmax);return *max_element(a,a+8);}

static int full_align4(const Profile& p,const vector<uint8_t>&t,vector<__m128i>&h0,vector<__m128i>&h1,vector<__m128i>&es){int n=p.seg;if(!n)return 0;h0.assign(n,_mm_setzero_si128());h1.resize(n);es.assign(n,_mm_setzero_si128());auto zero=_mm_setzero_si128(),open=_mm_set1_epi16(44),ext=_mm_set1_epi16(4),vmax=zero;
for(uint8_t a:t){auto f=zero;auto diag=_mm_slli_si128(h0[n-1],2);for(int i=0;i<n;i++){auto h=_mm_adds_epi16(diag,p.v[a*n+i]);h=_mm_max_epi16(h,zero);h=_mm_max_epi16(h,es[i]);h=_mm_max_epi16(h,f);vmax=_mm_max_epi16(vmax,h);auto ho=_mm_subs_epi16(h,open);es[i]=_mm_max_epi16(_mm_subs_epi16(es[i],ext),ho);f=_mm_max_epi16(_mm_subs_epi16(f,ext),ho);diag=h0[i];h1[i]=h;}
for(int k=0;k<8;k++){f=_mm_slli_si128(f,2);bool active=false;for(int i=0;i<n;i++){auto h=h1[i];h=_mm_max_epi16(h,f);h1[i]=h;vmax=_mm_max_epi16(vmax,h);f=_mm_subs_epi16(f,ext);auto ho=_mm_subs_epi16(h,open);if(!_mm_movemask_epi8(_mm_cmpgt_epi16(f,ho)))break;active=true;}if(!active)break;}h0.swap(h1);}
alignas(16) int16_t a[8];_mm_store_si128((__m128i*)a,vmax);return *max_element(a,a+8);}

struct Hit {uint32_t target; float score;};
static bool hit_greater(const Hit&a,const Hit&b){return a.score!=b.score?a.score>b.score:a.target<b.target;}
static bool traceback(const vector<uint8_t>&q,const vector<uint8_t>&t,vector<pair<int,int>>&pairs){
 int n=q.size(),m=t.size();if(!n||!m||(uint64_t)n*m>10000000)return false;
 int w=m+1;vector<int> h((n+1)*w),e((n+1)*w,-99999),f((n+1)*w,-99999);int best=0,bi=0,bj=0;
 for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){int x=i*w+j;e[x]=max(h[x-w]-11,e[x-w]-1);f[x]=max(h[x-1]-11,f[x-1]-1);h[x]=max({0,h[x-w-1]+sub[q[i-1]][t[j-1]],e[x],f[x]});if(h[x]>best){best=h[x];bi=i;bj=j;}}
 int i=bi,j=bj,mode=0,identity=0;while(i>0&&j>0){int x=i*w+j;if(mode==0){if(h[x]<=0)break;if(h[x]==h[x-w-1]+sub[q[i-1]][t[j-1]]){pairs.emplace_back(i-1,j-1);identity+=q[i-1]==t[j-1];--i;--j;}else if(h[x]==e[x])mode=1;else mode=2;}else if(mode==1){bool op=e[x]==h[x-w]-11;--i;if(op)mode=0;}else {bool op=f[x]==h[x-1]-11;--j;if(op)mode=0;}}
 return pairs.size()>=min(q.size(),t.size())*0.4 && identity>=pairs.size()*0.2;
}
static bool train_profile(const vector<uint8_t>&q,const vector<Seq>&db,const vector<uint32_t>&order,Profile &p){
 int n=q.size();vector<array<double,21>> scores(n);vector<double> weights(n,2);for(int i=0;i<n;i++)for(int a=0;a<21;a++)scores[i][a]=2*profile_odds[q[i]][a];int used=0;
 for(uint32_t j:order){vector<pair<int,int>> pairs;if(!traceback(q,db[j].a,pairs))continue;used++;for(auto [i,k]:pairs){weights[i]++;for(int a=0;a<21;a++)scores[i][a]+=profile_odds[db[j].a[k]][a];}if(used>=20)break;}
 if(!used)return false;
 p.seg=(n+7)/8;p.v.resize(p.seg*21);for(int a=0;a<21;a++)for(int i=0;i<p.seg;i++){alignas(16) int16_t v[8];for(int k=0;k<8;k++){int z=i+k*p.seg;v[k]=z<n?lround(20*log(scores[z][a]/weights[z])):-400;}p.v[a*p.seg+i]=_mm_load_si128((__m128i*)v);}return true;
}
static pair<double,double> quantiles(const vector<int>&x){if(x.empty())return {0,1};vector<int> tmp=x;size_t a=tmp.size()/2,b=tmp.size()*95/100;nth_element(tmp.begin(),tmp.begin()+a,tmp.end());double lo=tmp[a];nth_element(tmp.begin()+a,tmp.begin()+b,tmp.end());return {lo,tmp[b]};}
static void output_record(FILE*out,const string&q,const string&t,double score,uint64_t residues,size_t qlen){double normalized=score-log(max<size_t>(1,qlen)/150.0)/0.267;double bits=(0.267*normalized-log(0.041))/log(2.0);double ev=0.041*150.0*(double)residues*exp(-0.267*normalized);fprintf(out,"%s\t%s\t%.5g\t%.4f\n",q.c_str(),t.c_str(),ev,bits);}
static void small_search(const vector<Seq>&q,Reader &reader,const char*outpath,int nt){
 vector<Seq> db;Seq seq;uint64_t residues=0;while(reader.next(seq)){residues+=seq.a.size();db.push_back(move(seq));}if(db.empty()){cerr<<"Empty database\n";exit(1);}fprintf(stderr,"Small search: %zu queries, %zu targets\n",q.size(),db.size());
 vector<vector<Hit>> results(q.size());atomic<size_t> next{0};vector<thread> workers;for(int th=0;th<nt;th++)workers.emplace_back([&](){vector<__m128i> h0,h1,es;while(true){size_t qi=next.fetch_add(1);if(qi>=q.size())break;auto &query=q[qi];Profile basic=make_profile(query.a);vector<int> raw(db.size()),ps(db.size());vector<uint32_t> order;for(size_t j=0;j<db.size();j++){raw[j]=full_align(basic,db[j].a,h0,h1,es);if(raw[j]>=60&&db[j].id!=query.id)order.push_back(j);}sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return raw[a]>raw[b];});if(order.size()>80)order.resize(80);Profile profile;bool trained=train_profile(query.a,db,order,profile);double r0=0,p0=0,coefficient=1;if(trained){for(size_t j=0;j<db.size();j++)ps[j]=full_align4(profile,db[j].a,h0,h1,es);auto r=quantiles(raw),p=quantiles(ps);r0=r.first;p0=p.first/4.0;coefficient=(r.second-r.first)/max(1.0,(p.second-p.first)/4.0);}
 vector<Hit> v;v.reserve(1000);Hit fallback{0,-1e9f};for(size_t j=0;j<db.size();j++){double score=raw[j];if(trained){double p= (ps[j]/4.0-p0)*coefficient+r0;score+=min(20.0,max(0.0,p-score));}if(!query.a.empty()&&!db[j].a.empty())score-=6*abs(log((double)db[j].a.size()/query.a.size()));Hit h{(uint32_t)j,(float)score};if(h.score>fallback.score)fallback=h;if(score>=55)v.push_back(h);}if(v.empty())v.push_back(fallback);if(v.size()>4000){nth_element(v.begin(),v.begin()+4000,v.end(),hit_greater);v.resize(4000);}sort(v.begin(),v.end(),hit_greater);results[qi]=move(v);}});for(auto&t:workers)t.join();
 // For genuine all-against-all input, combine independently trained profiles
 // from the two directions, while retaining most of each directional score.
 if(q.size()==db.size()){
  unordered_map<string,uint32_t> db_ids;db_ids.reserve(db.size()*2);for(uint32_t j=0;j<db.size();j++)db_ids.emplace(db[j].id,j);
  vector<uint32_t> q_to_db(q.size()),db_to_q(db.size(),UINT32_MAX);bool same=db_ids.size()==db.size();
  for(uint32_t i=0;i<q.size()&&same;i++){auto it=db_ids.find(q[i].id);if(it==db_ids.end())same=false;else{q_to_db[i]=it->second;db_to_q[it->second]=i;}}
  if(same){
   for(auto &v:results)sort(v.begin(),v.end(),[](const Hit&a,const Hit&b){return a.target<b.target;});
   vector<vector<Hit>> combined(q.size());
   for(uint32_t i=0;i<q.size();i++)for(auto h:results[i]){uint32_t j=db_to_q[h.target];if(j==i){combined[i].push_back(h);continue;}auto &reverse=results[j];auto it=lower_bound(reverse.begin(),reverse.end(),q_to_db[i],[](const Hit&x,uint32_t id){return x.target<id;});
    bool has_reverse=it!=reverse.end()&&it->target==q_to_db[i];if(!has_reverse&&h.score<55){combined[i].push_back(h);continue;}float other=has_reverse?it->score:(h.score+35.0f)/2.0f;
    combined[i].push_back({h.target,0.75f*h.score+0.25f*other});
    if(!has_reverse)combined[j].push_back({q_to_db[i],0.75f*other+0.25f*h.score});
   }
   for(auto &v:combined){if(v.size()>4000){nth_element(v.begin(),v.begin()+4000,v.end(),hit_greater);v.resize(4000);}sort(v.begin(),v.end(),hit_greater);}results.swap(combined);
  }
 }
 FILE*out=fopen(outpath,"w");if(!out){perror("output");exit(1);}for(size_t i=0;i<q.size();i++){unordered_set<string> seen;for(auto &h:results[i])if(seen.insert(db[h.target].id).second)output_record(out,q[i].id,db[h.target].id,h.score,residues,q[i].a.size());}fclose(out);
}
struct StoredHit {float score;string id;};struct Worse {bool operator()(const StoredHit&a,const StoredHit&b)const{return a.score>b.score;}};
struct Res {uint32_t q;float score;string id;};
static void large_search(const vector<Seq>&queries,Reader &db,const char*outpath,int nt,uint64_t filebytes){
 auto start=chrono::steady_clock::now();vector<Profile> profiles;for(auto&q:queries)profiles.push_back(make_profile(q.a));Index idx[2]={make_index(queries,0),make_index(queries,1)};fprintf(stderr,"Large search: indexed %zu queries (%zu seed positions per pattern)\n",queries.size(),idx[0].v.size());
 vector<priority_queue<StoredHit,vector<StoredHit>,Worse>> hits(queries.size());uint64_t total=0,residues=0;vector<Seq> batch;batch.reserve(8192);int threshold=28,patterns=1,stride=2;bool classified=false;double time_budget=6000,last_elapsed=0;uint64_t last_pos=0;int rounds=0;Seq s, fallback;
 while(true){batch.clear();while(batch.size()<8192&&db.next(s))batch.push_back(move(s));if(batch.empty())break;if(total==0)fallback=batch[0];
  streampos position=db.f.tellg();uint64_t pos=position>=0?(uint64_t)position:filebytes;if(!classified&&pos>0){double estimate=(double)filebytes*batch.size()/pos;if(estimate>12000000){patterns=2;threshold=26;time_budget=72000;}classified=true;fprintf(stderr,"Estimated %.0f targets; seed patterns %d, threshold %d\n",estimate,patterns,threshold);}
  atomic<size_t> next{0};vector<vector<Res>> res(nt);vector<thread> threads;for(int th=0;th<nt;th++)threads.emplace_back([&,th](){vector<int> best(queries.size());vector<uint32_t> touched;vector<__m128i> h0,h1,es;while(true){size_t z=next.fetch_add(1,memory_order_relaxed);if(z>=batch.size())break;auto &t=batch[z];vector<uint8_t> reverse_target;touched.clear();for(int k=0;k<patterns;k++)for(int p=0;p+8<=(int)t.a.size();p+=stride){int x=key(t.a,p,k);if(x<0)continue;auto &ix=idx[k];uint32_t begin=ix.off[x],end=ix.off[x+1];if(end-begin>1000)continue;for(uint32_t h=begin;h<end;h++){auto v=ix.v[h];if(best[v.q])continue;int score=ungapped(queries[v.q].a,t.a,v.pos,p);if(score>=threshold&&score>best[v.q]){if(best[v.q]==0)touched.push_back(v.q);best[v.q]=score;}}}for(uint32_t qi:touched){int raw=full_align(profiles[qi],t.a,h0,h1,es);double score=raw;if(!queries[qi].a.empty()&&!t.a.empty())score-=4*max(0.0,log((double)t.a.size()/queries[qi].a.size()));if(score>=60){if(reverse_target.empty())reverse_target.assign(t.a.rbegin(),t.a.rend());int reverse_score=full_align(profiles[qi],reverse_target,h0,h1,es);score-=max(0,reverse_score-raw-10);if(score>=60)res[th].push_back({qi,(float)score,t.id});}best[qi]=0;}}});for(auto &t:threads)t.join();
  for(auto &v:res)for(auto &h:v){auto &heap=hits[h.q];if(heap.size()<4000)heap.push({h.score,move(h.id)});else if(h.score>heap.top().score){heap.pop();heap.push({h.score,move(h.id)});}}total+=batch.size();for(auto &t:batch)residues+=t.a.size();rounds++;
  if(rounds%16==0&&pos>0&&pos<filebytes){double elapsed=chrono::duration<double>(chrono::steady_clock::now()-start).count();double projected=elapsed+(double)(filebytes-pos)*(elapsed-last_elapsed)/max<uint64_t>(1,pos-last_pos);last_elapsed=elapsed;last_pos=pos;if(projected>time_budget){if(threshold<34)threshold+=2;else if(patterns>1)patterns=1;else if(stride<64)stride*=2;else if(threshold<60)threshold+=2;}else if(projected<time_budget*0.55){if(stride>2)stride/=2;else if(time_budget>6000&&patterns<2)patterns=2;else if(threshold>22)threshold-=2;}fprintf(stderr,"Processed %llu targets; projected %.0fs; seed patterns %d, threshold %d, stride %d\n",(unsigned long long)total,projected,patterns,threshold,stride);}
 }
 FILE*out=fopen(outpath,"w");if(!out){perror("output");exit(1);}for(size_t qi=0;qi<queries.size();qi++){vector<StoredHit> v;while(!hits[qi].empty()){v.push_back(hits[qi].top());hits[qi].pop();}sort(v.begin(),v.end(),[](const StoredHit&a,const StoredHit&b){return a.score!=b.score?a.score>b.score:a.id<b.id;});unordered_set<string> seen;for(auto &h:v)if(seen.insert(h.id).second)output_record(out,queries[qi].id,h.id,h.score,residues,queries[qi].a.size());if(v.empty()&&!fallback.id.empty()){vector<__m128i>a,b,c;int score=full_align(profiles[qi],fallback.a,a,b,c);output_record(out,queries[qi].id,fallback.id,score,residues,queries[qi].a.size());}}fclose(out);fprintf(stderr,"Processed %llu targets\n",(unsigned long long)total);
}
int main(int argc,char**argv){if(argc!=5){cerr<<"usage: search_bin queries db out threads\n";return 2;}init();int nt=max(1,atoi(argv[4]));Reader qr(argv[1]);vector<Seq> queries;Seq s;unordered_set<string> query_ids;while(qr.next(s))if(query_ids.insert(s.id).second)queries.push_back(move(s));if(queries.empty()){cerr<<"No queries\n";return 1;}struct stat st;if(stat(argv[2],&st)){perror("stat database");return 1;}Reader db(argv[2]);if(st.st_size<64LL*1024*1024)small_search(queries,db,argv[3],nt);else large_search(queries,db,argv[3],nt,(uint64_t)st.st_size);}
