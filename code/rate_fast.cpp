// Optimal growth rate of the restricted lookahead class (floating point), written independently of lookahead.cpp.
// State: 27 chars = 3 depth-1 nodes x 3 depth-2 nodes x 3 depth-3 nodes. depth-3 status:
// F fresh, 0/1 determined, a (one child seen 0), b (one child seen 1), d (children 0 and 1 seen).
// Moves: evaluate an undetermined node at depth 1,2,3 (cost U_{h-j}(type)), or inspect a fresh child
// (depth 4) of an undetermined depth-3 node (cost U_{h-4}(FULL)).
// mode 0: cluster (partial depth-3 nodes confined to one depth-2 sibling group)
// mode 1: single  (at most one partial depth-3 node)   mode 2: no depth-4 inspections
// U_h(type) = Bellman value of the expanded state. Base heights <= 4: read every free leaf.
#include <bits/stdc++.h>
using namespace std;
typedef array<char,27> St; typedef array<char,9> Ty;
struct HS{ size_t operator()(const St&s)const{ size_t h=1469598103934665603ULL; for(char c:s){ h^=(unsigned char)c; h*=1099511628211ULL;} return h; } };
struct HT{ size_t operator()(const Ty&s)const{ size_t h=1469598103934665603ULL; for(char c:s){ h^=(unsigned char)c; h*=1099511628211ULL;} return h; } };
int MODE;
double pD(char c){ switch(c){case 'F':return .5;case '0':return 0;case '1':return 1;case 'a':return .25;case 'b':return .75;case 'd':return .5;} abort(); }
double maj(double a,double b,double c){ return a*b+a*c+b*c-2*a*b*c; }
// collapse + canonical sort; returns -1 undetermined, 0/1 if root determined
int canon(St& s){
  for(int B=0;B<9;B++){ int z=0,o=0; for(int k=0;k<3;k++){ char c=s[3*B+k]; z+=c=='0'; o+=c=='1'; }
    if(z>=2) for(int k=0;k<3;k++) s[3*B+k]='0'; else if(o>=2) for(int k=0;k<3;k++) s[3*B+k]='1'; }
  int rz=0,ro=0;
  for(int A=0;A<3;A++){ int z=0,o=0; for(int B=0;B<3;B++){ int b=3*A+B; bool d0=true,d1=true; for(int k=0;k<3;k++){ d0&=s[3*b+k]=='0'; d1&=s[3*b+k]=='1'; } z+=d0; o+=d1; }
    if(z>=2) for(int k=0;k<9;k++) s[9*A+k]='0'; else if(o>=2) for(int k=0;k<9;k++) s[9*A+k]='1';
    rz+= (z>=2); ro+=(o>=2); }
  if(rz>=2) return 0; if(ro>=2) return 1;
  for(int B=0;B<9;B++){ char*p=&s[3*B]; if(p[0]>p[1]) swap(p[0],p[1]); if(p[1]>p[2]) swap(p[1],p[2]); if(p[0]>p[1]) swap(p[0],p[1]); }
  auto sort3=[&](char* base,int w){ // sort three consecutive blocks of width w lexicographically
    auto gt=[&](int i,int j){ return memcmp(base+i*w,base+j*w,w)>0; };
    auto sw=[&](int i,int j){ char t[9]; memcpy(t,base+i*w,w); memcpy(base+i*w,base+j*w,w); memcpy(base+j*w,t,w); };
    if(gt(0,1)) sw(0,1); if(gt(1,2)) sw(1,2); if(gt(0,1)) sw(0,1); };
  for(int A=0;A<3;A++) sort3(&s[9*A],3);
  sort3(&s[0],9);
  return -1;
}
Ty canonT(Ty t){ // 9-char type block: collapse grandchild triples, sort
  St s; for(int i=0;i<27;i++) s[i]='0'; // place block as A0, make A1='0..', A2='1..' so root undetermined
  for(int i=0;i<9;i++) s[i]=t[i]; for(int i=9;i<18;i++) s[i]='0'; for(int i=18;i<27;i++) s[i]='1';
  // canonicalize only first block manually
  for(int B=0;B<3;B++){ int z=0,o=0; for(int k=0;k<3;k++){ char c=t[3*B+k]; z+=c=='0'; o+=c=='1'; } if(z>=2) for(int k=0;k<3;k++) t[3*B+k]='0'; else if(o>=2) for(int k=0;k<3;k++) t[3*B+k]='1'; }
  for(int B=0;B<3;B++) sort(t.begin()+3*B,t.begin()+3*B+3);
  array<string,3> bs; for(int B=0;B<3;B++) bs[B]=string(t.begin()+3*B,t.begin()+3*B+3); sort(bs.begin(),bs.end()); for(int B=0;B<3;B++) for(int k=0;k<3;k++) t[3*B+k]=bs[B][k];
  return t;
}
const char* exp3(char c){ switch(c){case 'F':return "FFF";case '0':return "000";case '1':return "111";case 'a':return "0FF";case 'b':return "1FF";case 'd':return "01F";} abort(); }
Ty FULL;
// type values by height
unordered_map<Ty,int,HT> tid; vector<Ty> types; vector<vector<double>> U; // U[type][h]
int typeId(const Ty& t){ auto it=tid.find(t); if(it!=tid.end()) return it->second; int id=types.size(); tid[t]=id; types.push_back(t); U.push_back({}); return id; }
double naive(const Ty& t,int h){ double s=0; for(char c:t){ if(c=='F') s+=pow(3.0,h-2); else if(c=='a'||c=='b') s+=2*pow(3.0,h-3); else if(c=='d') s+=pow(3.0,h-3); } return s; }
double getU(int id,int h){ if(h<=4){ if(types[id]==FULL) return pow(3.0,h); return naive(types[id],h);} return U[id][h]; }
int H; unordered_map<St,double,HS> memo; bool discover;
double V(const St& s);
double tryState(St s){ int r=canon(s); if(r>=0) return 0.0; return V(s); }
double V(const St& s){
  auto it=memo.find(s); if(it!=memo.end()) return it->second;
  double best=1e300;
  // node probabilities
  double pB[9], pA[3];
  for(int B=0;B<9;B++) pB[B]=maj(pD(s[3*B]),pD(s[3*B+1]),pD(s[3*B+2]));
  for(int A=0;A<3;A++) pA[A]=maj(pB[3*A],pB[3*A+1],pB[3*A+2]);
  auto detB=[&](int B){ return (s[3*B]==s[3*B+1]&&s[3*B]==s[3*B+2]&&(s[3*B]=='0'||s[3*B]=='1')); };
  auto detA=[&](int A){ for(int k=0;k<9;k++) if(s[9*A+k]!=s[9*A]) return false; return s[9*A]=='0'||s[9*A]=='1'; };
  auto move=[&](int tyid,int hh,double p,St s0,St s1){ double c = discover?1.0:getU(tyid,hh); double v=c+(1-p)*tryState(s0)+p*tryState(s1); if(v<best) best=v; };
  // depth 1
  for(int A=0;A<3;A++){ if(detA(A)) continue; Ty t; for(int k=0;k<9;k++) t[k]=s[9*A+k]; int id=typeId(canonT(t));
    St s0=s,s1=s; for(int k=0;k<9;k++){ s0[9*A+k]='0'; s1[9*A+k]='1'; } move(id,H-1,pA[A],s0,s1); }
  // depth 2
  for(int B=0;B<9;B++){ if(detB(B)) continue; Ty t; for(int k=0;k<3;k++){ const char* e=exp3(s[3*B+k]); for(int q=0;q<3;q++) t[3*k+q]=e[q]; } int id=typeId(canonT(t));
    St s0=s,s1=s; for(int k=0;k<3;k++){ s0[3*B+k]='0'; s1[3*B+k]='1'; } move(id,H-2,pB[B],s0,s1); }
  // depth 3 and depth-4 inspections
  for(int B=0;B<9;B++){ if(detB(B)) continue; for(int k=0;k<3;k++){ char c=s[3*B+k]; if(c=='0'||c=='1') continue;
      Ty t; const char* e=exp3(c); for(int q=0;q<3;q++){ const char* ee=exp3(e[q]); for(int r=0;r<3;r++) t[3*q+r]=ee[r]; }
      int id=typeId(canonT(t)); St s0=s,s1=s; s0[3*B+k]='0'; s1[3*B+k]='1'; move(id,H-3,pD(c),s0,s1);
      if(MODE==2) continue;
      // inspect one fresh child of this depth-3 node
      char n0,n1; if(c=='F'){n0='a';n1='b';} else if(c=='a'){n0='0';n1='d';} else if(c=='b'){n0='d';n1='1';} else {n0='0';n1='1';}
      St s0b=s,s1b=s; s0b[3*B+k]=n0; s1b[3*B+k]=n1;
      // group constraint checked on both successors (partials only in one depth-2 group / at most one partial)
      auto ok=[&](const St& x){ int groups=0,cnt=0; for(int BB=0;BB<9;BB++){ bool has=false; for(int kk=0;kk<3;kk++){ char cc=x[3*BB+kk]; if(cc=='a'||cc=='b'||cc=='d'){ has=true; cnt++; } } groups+=has; }
        return MODE==0 ? groups<=1 : cnt<=1; };
      if(!ok(s0b)||!ok(s1b)) continue;
      move(typeId(FULL),H-4,0.5,s0b,s1b);
  } }
  memo[s]=best; return best;
}
St expand(const Ty& t){ St s; for(int i=0;i<9;i++){ const char* e=exp3(t[i]); for(int q=0;q<3;q++) s[3*i+q]=e[q]; } return s; }
int main(int argc,char**argv){
  MODE=atoi(argv[1]); int HMAX=atoi(argv[2]); for(int i=0;i<9;i++) FULL[i]='F'; typeId(FULL);
  // discovery
  discover=true; H=100; size_t done=0;
  while(done<types.size()){ Ty t=types[done++]; St s=expand(t); int r=canon(s); if(r<0) V(s); }
  fprintf(stderr,"mode %d: types %zu, states %zu\n",MODE,types.size(),memo.size());
  size_t nstates=memo.size();
  discover=false;
  for(auto& u:U) u.assign(HMAX+1,0.0);
  double prev=0;
  for(H=5;H<=HMAX;H++){
    memo.clear();
    for(size_t id=0;id<types.size();id++){ St s=expand(types[id]); int r=canon(s); U[id][H]= (r>=0)?0.0:V(s); }
    double cur=U[0][H]; if(H>5) printf("%d\t%.10f\t%.6e\t%zu\n",H,cur/prev,cur,nstates); fflush(stdout); prev=cur;
  }
}
