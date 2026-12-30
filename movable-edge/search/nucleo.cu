// Geracao + K em GPU. Q: ordem do avo; pai: ordem Q+1; filho: ordem Q+2. NIVEL: minimo de adjacencia + vizinhos comuns no filho (1: diametro <= 2; 3: resistente).
typedef unsigned u32; typedef unsigned short u16; typedef unsigned char u8; typedef unsigned long long u64; typedef long long i64;
#define D __device__ __forceinline__
#define KER extern "C" __global__ void
#define TID u64 id=blockIdx.x*(u64)blockDim.x+threadIdx.x; if(id>=(u64)n) return;
#define P 562949953421231ULL
#define M49 ((1ULL<<49)-1)
#define UR _Pragma("unroll")
#define KP (Q+1)
#define N (Q+2)
// ---------- aritmetica mod P = 2^49-81 ----------
D u64 red(u64 h,u64 l){ u64 r=(l&M49)+81*((h<<15)|(l>>49)); r=(r&M49)+81*(r>>49); return r>=P? r-P : r; }   // h:l < 2^106
D u64 mul(u64 a,u64 b){ return red(__umul64hi(a,b),a*b); }
D u64 sub(u64 a,u64 b){ return a>=b? a-b : a+P-b; }
D u64 som(u64 a,u64 b){ u64 r=a+b; return r>=P? r-P : r; }
struct Ac{ u64 h,l; D Ac(u64 x=0):h(0),l(x){} D void ma(u64 a,u64 b){ u64 t=a*b; l+=t; h+=__umul64hi(a,b)+(l<t); } D u64 r()const{ return red(h,l); } };   // soma de produtos, uma reducao
D u64 qn(u64 a,int n){ while(n--) a=mul(a,a); return a; }
D u64 inv(u64 a){ u64 a2=mul(qn(a,1),a), a4=mul(qn(a2,2),a2), a5=mul(qn(a4,1),a), a10=mul(qn(a5,5),a5), a20=mul(qn(a10,10),a10), a21=mul(qn(a20,1),a), r=mul(qn(a21,21),a21);
  r=mul(qn(r,2),a); r=mul(qn(r,2),a); r=mul(qn(r,1),a); return mul(qn(r,2),a); }          // a^(P-2); P-2 = (2^42-1)*2^7 + 0101101b
D i64 mix(i64 x){ x=(i64)((u64)(x^(x>>31))*0x3C79AC492BA7B653ULL); x=(i64)((u64)(x^(x>>29))*0x1C69B3F74AC4AE35ULL); return x^(x>>32); }   // deslocamento aritmetico, como na CPU
// ---------- grafos ----------
D void linhas(u64 x,u32*a){ for(int i=0;i<Q;i++) a[i]=0; for(int i=1;i<Q;i++){ u32 r=(u32)(x>>(i*(i-1)/2))&((1u<<i)-1); a[i]|=r; for(int j=0;j<i;j++) a[j]|=((r>>j)&1)<<i; } }
template<int k> D void poe(const u32*a,u32 S,u32*b){ for(int i=0;i<k;i++) b[i]=a[i]|(((S>>i)&1)<<k); b[k]=S; }
template<int k> D int exigidos(const u32*a,int t){ int R=0; for(int i=0;i<k;i++) for(int j=0;j<i;j++){ int c=__popc(a[i]&a[j])+((a[i]>>j)&1); if(c<t-1) return -1; if(c==t-1) R|=(1<<i)|(1<<j); } return R; }
D u32 mx(u32 x){ x=(x^(x>>15))*0x2C1B3C6Du; x=(x^(x>>12))*0x297A2D39u; return x^(x>>15); }                   // so precisa ser invariante; colisao custa uma repeticao, nunca uma omissao
template<int k> D void rodada(const u32*a,u32*c){ u32 t[k]; UR for(int i=0;i<k;i++){ u32 s=c[i]*3, x=a[i]; UR for(int j=0;j<k;j++) s+=c[j]&(u32)(((int)(x<<(31-j)))>>31); t[i]=mx(s); } UR for(int i=0;i<k;i++) c[i]=t[i]; }
template<int k> D void cores(const u32*a,u32*c){ UR for(int i=0;i<k;i++) c[i]=mx(__popc(a[i])+977); _Pragma("unroll 1") for(int r=0;r<3;r++) rodada<k>(a,c); }
template<int k> D u32 raiz(const u32*a,const u32*c0,int v){ u32 c[k]; UR for(int i=0;i<k;i++) c[i]= i==v? c0[i]*0x9E3779B1u+5381 : c0[i]; _Pragma("unroll 1") for(int r=0;r<3;r++) rodada<k>(a,c);      // parte das cores ja estaveis
  u32 s=0,w=0; UR for(int i=0;i<k;i++){ s+=mx(c[i]+7); if(i==v) w=c[i]; } return mx(s+11*w); }
template<int k> D bool discreto(const u32*c){ for(int i=0;i<k;i++) for(int j=0;j<i;j++) if(c[i]==c[j]) return false; return true; }
template<int k> __device__ __noinline__ int automorfismos(const u32*a,const u32*c,u8*G){          // mesma ordem e mesmo limite (48) da CPU
  int n=0,v=0; signed char img[k]; u32 usado=0; img[0]=-1;
  while(v>=0){ if(img[v]>=0) usado&=~(1u<<img[v]); int w=img[v]+1; bool ok=false;
    for(;w<k;w++) if(!((usado>>w)&1)&&c[w]==c[v]){ ok=true; for(int u=0;u<v;u++) if(((a[v]>>u)^(a[w]>>img[u]))&1){ ok=false; break; } if(ok) break; }
    if(!ok){ img[v]=-1; v--; continue; }
    img[v]=w; usado|=1u<<w;
    if(v==k-1){ bool tr=true; for(int u=0;u<k;u++) if(img[u]!=u){ tr=false; break; } if(!tr){ for(int u=0;u<k;u++) G[n*k+u]=img[u]; if(++n==48) return n; } }
    else img[++v]=-1; }
  return n; }
template<int k> D bool minimo(u32 S,const u8*G,int ng){ for(int g=0;g<ng;g++){ u32 z=0; for(u32 y=S;y;y&=y-1) z|=1u<<G[g*k+__ffs(y)-1]; if(z<S) return false; } return true; }
template<int k> D bool lento(const u32*a,u32 S,u32 Qm){                                              // cores e raiz do filho
  u32 e[k+1],c[k+1]; poe<k>(a,S,e); cores<k+1>(e,c); u32 M=0; UR for(int i=0;i<k;i++){ if(((Qm>>i)&1)&&c[i]>c[k]) return false; M|=(u32)(c[i]==c[k])<<i; }
  Qm&=M; if(!Qm) return true; u32 h=raiz<k+1>(e,c,k); for(;Qm;Qm&=Qm-1) if(raiz<k+1>(e,c,__ffs(Qm)-1)>h) return false; return true; }
D u32 pdep(u32 c,const u8*pos){ u32 r=0; for(;c;c&=c-1) r|=1u<<pos[__ffs(c)-1]; return r; }
D u32 gosper(u32 c){ u32 b=c&-c, r=c+b; return r|(((r^c)>>2)/b); }
// Extensoes de um grafo de k vertices com |S|=sz e nivel>=t, antes de desempate lento e automorfismos. S = T menos U, U nos livres.
// Tudo em funcao de U, que e pequeno: cobertura, f = soma dos quadrados dos vizinhos do novo, h_i = idem para os empatados em grau.
template<int k,class F> D void extensoes(const u32*a,const int*d,int t,u32 R,int sz,F emite){
  u32 E0=0,E1=0; for(int i=0;i<k;i++){ if(d[i]>sz) return; if(d[i]==sz) E0|=1u<<i; else if(d[i]==sz-1) E1|=1u<<i; }
  if((R&E0)||__popc(R)>sz) return; u32 T=((1u<<k)-1)&~E0, L=T&~R; int r=__popc(T)-sz, nl=__popc(L); if(r<0||r>nl) return;
  u8 pos[k]; { int p=0; for(u32 y=L;y;y&=y-1) pos[p++]=__ffs(y)-1; }
  u32 cb[k]; u8 lim[k]; int nc=0; for(int i=0;i<k;i++){ u32 x=(a[i]|(1u<<i))&T; int q=__popc(x)-t; if(q<0) return; if(q<r&&__popc(x&L)>q){ cb[nc]=x&L; lim[nc++]=q; } }      // so estes podem falhar: |U e x| <= q
  // Para cada candidato a empate q (grau sz no filho): D_q = h_q - f, que precisa ser <= 0. Cada vertice posto em U soma um vetor fixo a D, sempre >= 0, salvo o proprio q, que deixa de ser candidato (-8192).
  // 4 campos de 16 bits por palavra, guardando 0x7FFF+D: bit 15 aceso = D>0 (rejeita), 0x7FFF = empate.
  int f0=0,nt=0; u8 vt[12]; for(int i=0;i<k;i++) if((T>>i)&1) f0+=(d[i]+1)*(d[i]+1);
  u64 P0[3]={0x7FFF7FFF7FFF7FFFULL-0x2000200020002000ULL,0x5FFF5FFF5FFF5FFFULL,0x5FFF5FFF5FFF5FFFULL}, fx[3]={0,0,0}; const u64 SG=0x8000800080008000ULL;
  for(u32 y=E0|E1;y;y&=y-1){ int i=__ffs(y)-1,h=((E1>>i)&1)?sz*sz:0; for(u32 x=a[i];x;x&=x-1){ int j=__ffs(x)-1,q=d[j]+((T>>j)&1); h+=q*q; } h-=f0; if(h>0&&!((L>>i)&1)) return;      // so piora: nenhum filho
    P0[nt>>2]+=(u64)(i64)(h+0x2000)<<(16*(nt&3)); if(!((L>>i)&1)) fx[nt>>2]|=0x8000ULL<<(16*(nt&3)); vt[nt++]=i; }
  auto fim=[&](u32 U,u64 p0,u64 p1,u64 p2){ if(t==1){ for(int i=0;i<nc;i++) if(!(cb[i]&~U)) return; } else for(int i=0;i<nc;i++) if(__popc(cb[i]&U)>lim[i]) return;
    u32 Qm=0; if(((p0&0x7FFF7FFF7FFF7FFFULL)+0x0001000100010001ULL|(p1+0x0001000100010001ULL)|(p2+0x0001000100010001ULL))&SG) for(int q=0;q<nt;q++) if((((q<4?p0:q<8?p1:p2)>>(16*(q&3)))&0xFFFF)==0x7FFF) Qm|=1u<<vt[q]; emite(T&~U,Qm); };
  if(!r){ if(!((P0[0]|P0[1]|P0[2])&SG)) fim(0,P0[0],P0[1],P0[2]); return; }
  u64 w0[k],w1[k],w2[k]; for(int g=0;g<nl;g++){ int j=pos[g],q2=(d[j]+1)*(d[j]+1),q1=2*d[j]+1; u64 w[3]={0,0,0}; for(int q=0;q<nt;q++){ int i=vt[q]; int v=q2-(((a[i]>>j)&1)?q1:0)-(i==j?8192:0); w[q>>2]+=(u64)(i64)v<<(16*(q&3)); } w0[g]=w[0]; w1[g]=w[1]; w2[g]=w[2]; }
  u64 s0[k+1],s1[k+1],s2[k+1]; int id[k+1]; u32 Us[k+1]; s0[0]=P0[0]; s1[0]=P0[1]; s2[0]=P0[2]; Us[0]=0; int l=0; id[0]=0;
  while(l>=0){
    if(l==r-1){ u64 a0=s0[l],a1=s1[l],a2=s2[l]; for(int g=id[l];g<nl;g++){ u64 p0=a0+w0[g],p1=a1+w1[g],p2=a2+w2[g]; if(!((p0|p1|p2)&SG)) fim(Us[l]|(1u<<pos[g]),p0,p1,p2); } l--; continue; }
    int g=id[l]; if(g>nl-(r-l)){ l--; continue; } id[l]=g+1; u64 p0=s0[l]+w0[g],p1=s1[l]+w1[g],p2=s2[l]+w2[g]; if((p0&fx[0])|(p1&fx[1])|(p2&fx[2])) continue;
    l++; s0[l]=p0; s1[l]=p1; s2[l]=p2; Us[l]=Us[l-1]|(1u<<pos[g]); id[l]=g+1; } }
// ---------- filas ---------- cnt: 0 pais, 1 familias, 2 filhos, 3 empates lentos, 4 familias com automorfismo
KER k_pais(const u64*xs,i64 n,i64 m1,i64 m,u64*pais,i64 cap,u32*cnt){ TID
  u32 a[Q]; int d[Q]; linhas(xs[id],a); int R=exigidos<Q>(a,NIVEL-1); if(R<0) return; int dm=NIVEL-1; for(int i=0;i<Q;i++){ d[i]=__popc(a[i]); if(d[i]>dm) dm=d[i]; }
  int ng=-1; u8 G[48*Q];
  for(int s1=dm;s1<=Q;s1++){ int s2=(int)(m-m1)-s1; if(s2<s1||s2>KP) continue;
    extensoes<Q>(a,d,NIVEL-1,R,s1,[&](u32 S,u32 Qm){
      if(ng<0){ u32 c[Q]; cores<Q>(a,c); ng=discreto<Q>(c)?0:automorfismos<Q>(a,c,G); }
      if(!minimo<Q>(S,G,ng)) return; if(Qm&&!lento<Q>(a,S,Qm)) return;
      u32 p=atomicAdd(cnt,1u); if(p<cap) pais[p]=(id<<16)|S; }); } }
D int pai(const u64*xs,u64 w,i64 m1,i64 m,u32*b,int*d){ u32 a[Q]; linhas(xs[w>>16],a); u32 S=w&65535; poe<Q>(a,S,b); for(int i=0;i<KP;i++) d[i]=__popc(b[i]); return (int)(m-m1)-__popc(S); }
KER k_filhos(const u64*xs,const u64*pais,i64 n,i64 m1,i64 m,u64*fam,i64 cfam,u32*ch,i64 cch,u64*fe,i64 cfe,u32*fa,u32*cnt){ TID
  u32 b[KP]; int d[KP]; int sz=pai(xs,pais[id],m1,m,b,d); int R=exigidos<KP>(b,NIVEL); if(R<0) return;
  u32 L[924]; int z=0,ne=0; extensoes<KP>(b,d,NIVEL,R,sz,[&](u32 S,u32 Qm){ L[z++]=S|(Qm<<12); ne+=Qm!=0; }); if(!z) return;
  u32 h=atomicAdd(cnt+1,1u), p=atomicAdd(cnt+2,(u32)z), q=ne? atomicAdd(cnt+3,(u32)ne) : 0;
  int r=-sz; for(int i=0;i<KP;i++) r+=d[i]<sz; if(h<cfam){ fam[2*h]=id; fam[2*h+1]=((u64)r<<48)|((u64)p<<16)|z; }
  if(p+(u64)z<=cch) for(int i=0;i<z;i++) ch[p+i]=L[i];
  if(ne&&q+(u64)ne<=cfe) for(int i=0;i<z;i++) if(L[i]>>12) fe[q++]=((u64)h<<32)|(p+i);
  u32 c[KP]; cores<KP>(b,c); if(!discreto<KP>(c)){ u32 g=atomicAdd(cnt+4,1u); if(g<cfam) fa[g]=h; } }
#define MORTO 0x80000000u
KER k_lento(const u64*xs,const u64*pais,const u64*fam,u32*ch,const u64*fe,i64 n,i64 m1,i64 m){ TID
  u64 w=fe[id]; u32 i=(u32)w, b[KP]; int d[KP]; pai(xs,pais[fam[2*(w>>32)]],m1,m,b,d); u32 v=ch[i]&~MORTO; if(!lento<KP>(b,v&4095,v>>12)) atomicOr(ch+i,MORTO); }
KER k_autom(const u64*xs,const u64*pais,const u64*fam,u32*ch,const u32*fa,i64 n,i64 m1,i64 m){ TID
  u64 h=fa[id]; u32 b[KP]; int d[KP]; pai(xs,pais[fam[2*h]],m1,m,b,d); u32 c[KP]; u8 G[48*KP]; cores<KP>(b,c); int ng=automorfismos<KP>(b,c,G); if(!ng) return;
  u32 p=(u32)(fam[2*h+1]>>16), z=fam[2*h+1]&65535; for(u32 i=p;i<p+z;i++) if(!minimo<KP>(ch[i]&4095,G,ng)) atomicOr(ch+i,MORTO); }
// NIVEL=0: qualquer diametro. Mata os filhos desconexos. Base singular = componente do pai sem nenhum vertice de T = todos os filhos desconexos, entao quem sobra tem sempre base e determinante nao nulos
KER k_conexo(const u64*xs,const u64*pais,const u64*fam,u32*ch,i64 n,i64 m1,i64 m){ TID
  u32 b[KP]; int d[KP]; pai(xs,pais[fam[2*id]],m1,m,b,d); u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535,cp[KP]; int nc=0;
  for(u32 r=(1u<<KP)-1;r;){ u32 c=r&-r; for(;;){ u32 y=c; for(u32 w=c;w;w&=w-1) y|=b[__ffs(w)-1]; if(y==c) break; c=y; } cp[nc++]=c; r&=~c; }
  for(u32 i=p;i<p+z;i++){ u32 v=ch[i]; if(v&MORTO) continue; bool ok=true; for(int j=0;j<nc;j++) if(!(v&cp[j])) ok=false; if(!ok) ch[i]=v|MORTO; } }
// ---------- K ----------
template<int k> D void inversa(u64 X[k][k]){            // varredura simetrica; sai a inversa completa
  u64 u[k];
  for(int q=0;q<k;q++){ u64 v=inv(X[q][q]); for(int i=0;i<k;i++) u[i]= i<q? X[i][q] : X[q][i];
    for(int i=0;i<k;i++){ if(i==q) continue; u64 f=mul(u[i],v), g=P-f; for(int j=i;j<k;j++) if(j!=q){ Ac s(X[i][j]); s.ma(g,u[j]); X[i][j]=s.r(); } if(i<q) X[i][q]=f; else X[q][i]=f; }
    X[q][q]=P-v; }
  for(int i=0;i<k;i++) for(int j=i;j<k;j++){ u64 x=X[i][j]; x= x? P-x : 0; X[i][j]=x; X[j][i]=x; } }
KER k_K(const u64*xs,const u64*pais,const u64*fam,const u32*ch,i64 n,i64 m1,i64 m,i64 iV,i64*Ks){ TID
  u32 a[KP]; int d[KP]; int sz=pai(xs,pais[fam[2*id]],m1,m,a,d); u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535;
  u32 T=0,F=0; int nv=0; for(int i=0;i<KP;i++) if(d[i]<sz) T|=1u<<i;
  for(u32 i=p;i<p+z;i++) if(!(ch[i]&MORTO)){ F|=T&~ch[i]; nv++; } else Ks[i]=-1; if(!nv) return;
  u64 X[KP][KP],Z[KP][KP],y[KP]; int b[KP];
  for(int i=0;i<KP;i++){ b[i]=d[i]+((T>>i)&1); for(int j=0;j<KP;j++) X[i][j]=((a[i]>>j)&1)?P-1:0; X[i][i]=b[i]; }
  inversa<KP>(X); Ac t0,g0; for(int i=0;i<KP;i++){ Ac s; for(int j=0;j<KP;j++) s.ma(X[i][j],b[j]); y[i]=s.r(); t0.ma(X[i][i],b[i]); g0.ma(y[i],b[i]); }
  int r=__popc(T)-sz; u64 base=sub(som(t0.r(),r),mul(sub(g0.r(),r),iV));
  if(!r){ for(u32 i=p;i<p+z;i++) if(!(ch[i]&MORTO)) Ks[i]=base; return; }
  for(int u=0;u<KP;u++) if((F>>u)&1){ u64 wu=P-mul(sub(y[u],1),iV); for(int v=u;v<KP;v++) if((F>>v)&1){ Ac s(u==v?P-1:0); s.ma(wu,sub(y[v],1)); for(int i=0;i<KP;i++) s.ma(X[i][u]*b[i],X[i][v]); Z[u][v]=Z[v][u]=s.r(); } }
  u64 num[64],pr[65],den[64]; u32 ix[64];                                                       // inversao em lote de ate 64 filhos
  for(u32 i=p;i<p+z;){ int c=0; pr[0]=1;
    for(;i<p+z&&c<64;i++){ if(ch[i]&MORTO) continue; u32 U=T&~ch[i]; int e[KP]; int q=0; for(u32 w=U;w;w&=w-1) e[q++]=__ffs(w)-1;
      u64 nu,de;
      if(r==1){ nu=Z[e[0]][e[0]]; de=sub(1,X[e[0]][e[0]]); }
      else if(r==2){ u64 a1=sub(1,X[e[0]][e[0]]),a2=sub(1,X[e[1]][e[1]]),x=X[e[0]][e[1]]; Ac s,w; s.ma(a1,a2); s.ma(P-x,x); de=s.r(); w.ma(a2,Z[e[0]][e[0]]); w.ma(a1,Z[e[1]][e[1]]); w.ma(2*x,Z[e[0]][e[1]]); nu=w.r(); }
      else if(r==3){ u64 A=sub(1,X[e[0]][e[0]]),B=sub(1,X[e[1]][e[1]]),C=sub(1,X[e[2]][e[2]]),x=X[e[0]][e[1]],y=X[e[0]][e[2]],w=X[e[1]][e[2]];   // [[A,-x,-y],[-x,B,-w],[-y,-w,C]]
        Ac c0,c1,c2,c3,c4,c5,s,v; c0.ma(B,C); c0.ma(P-w,w); c1.ma(A,C); c1.ma(P-y,y); c2.ma(A,B); c2.ma(P-x,x); c3.ma(x,C); c3.ma(y,w); c4.ma(x,w); c4.ma(y,B); c5.ma(A,w); c5.ma(x,y);
        u64 k0=c0.r(),k3=c3.r(),k4=c4.r(); s.ma(A,k0); s.ma(P-x,k3); s.ma(P-y,k4); de=s.r();
        v.ma(k0,Z[e[0]][e[0]]); v.ma(c1.r(),Z[e[1]][e[1]]); v.ma(c2.r(),Z[e[2]][e[2]]); v.ma(2*k3,Z[e[0]][e[1]]); v.ma(2*k4,Z[e[0]][e[2]]); v.ma(2*c5.r(),Z[e[1]][e[2]]); nu=v.r(); }
      else { u64 A[KP][KP],B[KP][KP]; nu=0; de=1;                                                // posto >= 4: eliminacao com numeros duais A + eps Z
        for(int f=0;f<r;f++) for(int g=f;g<r;g++){ A[f][g]=sub(f==g,X[e[f]][e[g]]); B[f][g]=Z[e[f]][e[g]]; }
        for(int f=0;f<r;f++){ u64 af=A[f][f],bf=B[f][f]; Ac s; s.ma(nu,af); s.ma(mul(f+2>=r? f+2-r : P+f+2-r,bf),de); nu=s.r(); de=mul(de,af);        // sem divisao: o passo f multiplica o resto por af, e d log det desconta isso (peso f+2-r)
          for(int g=f+1;g<r;g++){ u64 q0=P-A[f][g],q1=P-B[f][g]; for(int j=g;j<r;j++){ Ac s0,s1; s1.ma(af,B[g][j]); s1.ma(bf,A[g][j]); s1.ma(q0,B[f][j]); s1.ma(q1,A[f][j]); s0.ma(af,A[g][j]); s0.ma(q0,A[f][j]); B[g][j]=s1.r(); A[g][j]=s0.r(); } } } }
      num[c]=nu; den[c]=de; ix[c]=i; pr[c+1]=mul(pr[c],de); c++; }
    if(!c) break; u64 v=inv(pr[c]); while(c--){ Ac s(base); s.ma(num[c],mul(v,pr[c])); Ks[ix[c]]=s.r(); v=mul(v,den[c]); } } }
// aritmetica em dois limbos de 25 bits: valor = l + h*2^25; 4 mad.wide por produto e nenhum transporte
#ifdef PQB                                                                       // corpo pequeno, PQ=2^PQB-PQC: so para escolher a fatia de K. Preguicoso: valores < 2PQ, somas de ate 13 produtos cabem em 64 bits
#define PQ ((1u<<PQB)-PQC)
struct F{ u32 l; };
D u32 rq(u64 v){
#if PQB==26
  v=(v&0x3FFFFFF)+PQC*(v>>26); return ((u32)v&0x3FFFFFF)+PQC*(u32)(v>>26);
#else
  return (u32)(v%PQ);
#endif
}
D F fv(u64 v){ return F{rq(v)}; }
D F neg(F a){ return F{2*PQ-a.l}; }
D F mais(F a,F b){ return F{a.l+b.l}; }
D F vz(F a,u32 b){ return F{a.l*b}; }
struct Sm{ u64 L; D Sm():L(0){} D void ma(F a,F b){ L+=(u64)a.l*b.l; } D void mp(F a,u32 b){ L+=(u64)a.l*b; } D void so(F a){ L+=a.l; } D F r()const{ return F{rq(L)}; } };
D F fm(F a,F b){ return F{rq((u64)a.l*b.l)}; }
D u32 canon(F a){ return a.l%PQ; }
__device__ __noinline__ F finv(F a){ F r{1}; for(u32 e=PQ-2;e;e>>=1){ if(e&1) r=fm(r,a); a=fm(a,a); } return r; }
#define UM F{1}
#define MARCA F{0xFFFFFFFFu}
typedef u32 KT;
#define KMORTO 0xFFFFFFFFu
#else
struct F{ u32 l,h; };
D F fv(u64 v){ return F{(u32)v&0x1FFFFFF,(u32)(v>>25)}; }
D F neg(F a){ return F{0x3FFFF5Eu-a.l,0x1FFFFFEu-a.h}; }                         // 2P-a, a normalizado
D F mais(F a,F b){ return F{a.l+b.l,a.h+b.h}; }
struct Sm{ u64 L,M,H; D Sm():L(0),M(0),H(0){} D void ma(F a,F b){ L+=(u64)a.l*b.l; M+=(u64)a.l*b.h; M+=(u64)a.h*b.l; H+=(u64)a.h*b.h; } D void mp(F a,u32 b){ L+=(u64)a.l*b; M+=(u64)a.h*b; }
  D void so(F a){ L+=a.l; M+=a.h; } D F r()const{ u64 v=L+162*H+81*(M>>24)+((M&0xFFFFFF)<<25); return fv((v&M49)+81*(v>>49)); } };
D F fm(F a,F b){ Sm s; s.ma(a,b); return s.r(); }
D i64 canon(F a){ u64 v=a.l+((u64)a.h<<25); v=(v&M49)+81*(v>>49); return v>=P? v-P : v; }
D F fq(F a,int n){ while(n--) a=fm(a,a); return a; }
__device__ __noinline__ F finv(F a){ F a2=fm(fq(a,1),a),a4=fm(fq(a2,2),a2),a5=fm(fq(a4,1),a),a10=fm(fq(a5,5),a5),a20=fm(fq(a10,10),a10),a21=fm(fq(a20,1),a),r=fm(fq(a21,21),a21); r=fm(fq(r,2),a); r=fm(fq(r,2),a); r=fm(fq(r,1),a); return fm(fq(r,2),a); }
D F vz(F a,u32 b){ return F{a.l*b,a.h*b}; }
#define UM F{1,0}
#define MARCA F{0xFFFFFFFFu,0}
typedef i64 KT;
#define KMORTO (-1)
#endif
D constexpr int ix2(int i,int j){ return i*(2*KP-i-1)/2+j; }                      // i<=j
#ifndef LOTEK
#define LOTEK 16
#endif
KER k_ordem(const u64*fam,i64 n,u32*H,u32*pm){ TID u64 w=fam[2*id+1]; u32 k=((u32)(w>>48)<<10)|(u32)(w&1023); u32 q=atomicAdd(H+k,1u); if(pm) pm[q]=(u32)id; }      // chave (posto, filhos): conta, depois espalha
#define NP (KP*(KP+1)/2)
#ifndef SHM
#define SHM 21
#endif
#define FAMT (2*NP+4)                                                              // por familia: A e Z empacotadas, base e De
// Inversa exata por Bareiss-Jordan em inteiros: todo valor e um menor da laplaciana (<= 13^11 < 2^41), entao basta aritmetica mod 2^64 e divisao exata 2-adica.
// Divisao por D = 2^s*o: q = (i64)(num*o^-1) >> s, valida se |q| < 2^(63-s). Se s > 21 (grafos muito simetricos), a familia e refeita em adjl.
__device__ __noinline__ void adjl(const u32*a,const u32*b,u64*J,i64 n){                                             // a mesma conta com numerador de 128 bits: vale para qualquer s
  i64 X[KP][KP],u[KP],De=1; for(int i=0;i<KP;i++){ for(int j=0;j<KP;j++) X[i][j]=-(i64)((a[i]>>j)&1); X[i][i]=b[i]; }
  for(int q=0;q<KP;q++){ for(int j=0;j<KP;j++) u[j]=X[0][j]; int sh=__ffsll(De)-1; u64 o=(u64)De>>sh,v=o*3^2; for(int k=0;k<4;k++) v*=2-o*v;
    for(int i=1;i<KP;i++){ for(int j=i;j<KP;j++){ u64 l1=(u64)u[0]*(u64)X[i][j], l2=(u64)u[i]*(u64)u[j], lo=l1-l2, hi=(u64)__mul64hi(u[0],X[i][j])-(u64)__mul64hi(u[i],u[j])-(l1<l2); X[i-1][j-1]=X[j-1][i-1]=(i64)((sh? (lo>>sh)|(hi<<(64-sh)) : lo)*v); } X[i-1][KP-1]=X[KP-1][i-1]=u[i]; } X[KP-1][KP-1]=-De; De=u[0]; }
  for(int i=0;i<KP;i++) for(int j=i;j<KP;j++) J[ix2(i,j)*n]=(u64)-X[i][j]; J[NP*n]=De; }
KER k_adj(const u64*xs,const u64*pais,const u64*fam,const u32*pm,i64 n,i64 m1,i64 m,u64*J){ TID
  u64 f=pm[id]; u32 a[KP]; int d[KP]; int sz=pai(xs,pais[fam[2*f]],m1,m,a,d); J+=id; u32 T=0; UR for(int i=0;i<KP;i++) if(d[i]<sz) T|=1u<<i;
  i64 X[NP]; u32 b[KP]; u64 oi=1; int sh=0; bool ruim=false; i64 De=1;
  UR for(int i=0;i<KP;i++){ b[i]=d[i]+((T>>i)&1); X[ix2(i,i)]=b[i]; UR for(int j=i+1;j<KP;j++) X[ix2(i,j)]=-(i64)((a[i]>>j)&1); }
  _Pragma("unroll 1") for(int q=0;q<KP;q++){ i64 u[KP]; UR for(int j=0;j<KP;j++) u[j]=X[ix2(0,j)];      // o pivo e sempre a linha 0 e a matriz gira
    u64 pl=(u64)u[0]*oi; UR for(int i=1;i<KP;i++){ u64 g=(u64)u[i]*oi; UR for(int j=i;j<KP;j++) X[ix2(i-1,j-1)]=(i64)(pl*(u64)X[ix2(i,j)]-g*(u64)u[j])>>sh; X[ix2(i-1,KP-1)]=u[i]; }
    X[ix2(KP-1,KP-1)]=-De; De=u[0]; sh=__ffsll(De)-1; ruim|=sh>SHM; u64 o=(u64)De>>sh,v=o*3^2; v*=2-o*v; v*=2-o*v; v*=2-o*v; v*=2-o*v; oi=v; }      // X = -adjunta, De = determinante
  UR for(int k=0;k<NP;k++) J[k*n]=(u64)-X[k]; J[NP*n]=De; J[(NP+1)*n]=T; J[(NP+2)*n]=0; UR for(int i=0;i<KP;i++) J[(NP+2)*n]|=(u64)b[i]<<(4*i); if(ruim) adjl(a,b,J,n); }       // intercalado: as threads de um grupo leem linhas vizinhas
KER k_fam(const u64*fam,const u32*ch,const u32*pm,i64 n,i64 iV_,const u64*J,F*G){ TID
  u64 f=pm[id]; u32 p=(u32)(fam[2*f+1]>>16), z=fam[2*f+1]&65535; int R=(int)(fam[2*f+1]>>48); G+=id*FAMT; J+=id; u32 T=(u32)J[(NP+1)*n],U=0; for(u32 i=p;i<p+z;i++) if(!(ch[i]&MORTO)) U|=T&~ch[i]; if(!U&&R) return;
  u32 b[KP]; { u64 w=J[(NP+2)*n]; UR for(int i=0;i<KP;i++) b[i]=(u32)(w>>(4*i))&15; } F Y[NP]; UR for(int k=0;k<NP;k++) Y[k]=fv(J[k*n]); u64 De=J[NP*n];      // a inversa de uma M-matriz nao tem elemento negativo
  const F iV=fv(iV_), Dt=fv(De), nD=neg(Dt); F y[KP]; Sm t,g; UR for(int i=0;i<KP;i++){ Sm s; UR for(int j=0;j<KP;j++) s.mp(Y[i<j?ix2(i,j):ix2(j,i)],b[j]); y[i]=s.r(); t.mp(Y[ix2(i,i)],b[i]); g.mp(y[i],b[i]); }
  { Sm bs,q; bs.so(t.r()); bs.mp(Dt,R); q.so(g.r()); q.mp(nD,R); bs.ma(neg(iV),q.r()); G[2*NP]=bs.r(); G[2*NP+1]=Dt; *(u32*)(G+2*NP+2)=T; }
  const F nD2=neg(fm(Dt,Dt));
  _Pragma("unroll 1") for(;U;U&=U-1){ int u=__ffs(U)-1; F xb[KP],yu; { Sm s; UR for(int i=0;i<KP;i++){ F x=fv(J[(i<u?ix2(i,u):ix2(u,i))*n]); xb[i]=vz(x,b[i]); s.so(xb[i]); } yu=mais(s.r(),nD); } Sm wq; wq.ma(iV,yu); F wu=neg(wq.r());      // a linha u volta da memoria: indice dinamico sem derramar Y
    UR for(int v=0;v<KP;v++) if(((U>>v)&1)&&(R>1||u==v)){ Sm s; UR for(int i=0;i<KP;i++) s.ma(xb[i],Y[i<v?ix2(i,v):ix2(v,i)]); s.ma(wu,mais(y[v],nD)); F c=neg(Y[ix2(v,v)]); if(u==v){ s.so(nD2); c=mais(c,Dt); } else c=neg(fv(J[ix2(u,v)*n])); Sm r; r.so(c); int k=ix2(u,v); G[2*k+1]=s.r(); G[2*k]=r.r(); } } }
#define RM (R>0?R:KP)
#if 1
template<int R> D void filhosK(const u64*fam,const u32*ch,const F*G,u64 f,u32 T,int r_,F*nd,u32*nz,u64*lz,i64 cz){                     // R=0: posto r_ qualquer, sem desenrolar. nd[2i]/nd[2i+1] = K
  const int r=R>0?R:r_; u32 p=(u32)(fam[2*f+1]>>16), z=fam[2*f+1]&65535; const F base=G[2*NP],De=G[2*NP+1];
    for(u32 i=p;i<p+z;i++){ if(ch[i]&MORTO){ nd[2*i]=MARCA; nd[2*i+1]=UM; continue; } u32 w=T&~ch[i]; int e[RM]; F A[RM][RM],B[RM][RM],nu,de;
      if constexpr(R>0){ UR for(int q=0;q<R;q++){ e[q]=__ffs(w)-1; w&=w-1; } UR for(int f=0;f<R;f++) UR for(int g=f;g<R;g++){ int k=ix2(e[f],e[g]); A[f][g]=G[2*k]; B[f][g]=G[2*k+1]; } }
      else { for(int q=0;q<r;q++){ e[q]=__ffs(w)-1; w&=w-1; } for(int f=0;f<r;f++) for(int g=f;g<r;g++){ int k=ix2(e[f],e[g]); A[f][g]=G[2*k]; B[f][g]=G[2*k+1]; } }
      if constexpr(R==1){ nu=B[0][0]; de=A[0][0]; }
      else if constexpr(R==2){ Sm s,v; F n1=neg(A[0][1]); s.ma(A[0][0],A[1][1]); s.ma(n1,A[0][1]); de=s.r(); v.ma(A[1][1],B[0][0]); v.ma(A[0][0],B[1][1]); v.ma(vz(n1,2),B[0][1]); nu=v.r(); }
      else if constexpr(R==3){ F x=A[0][1],y1=A[0][2],w1=A[1][2]; F nx=neg(x),ny=neg(y1),nw=neg(w1); Sm c0,c1,c2,c3,c4,c5,s,v;       // cofatores
        c0.ma(A[1][1],A[2][2]); c0.ma(nw,w1); c1.ma(A[0][0],A[2][2]); c1.ma(ny,y1); c2.ma(A[0][0],A[1][1]); c2.ma(nx,x); c3.ma(y1,w1); c3.ma(nx,A[2][2]); c4.ma(x,w1); c4.ma(ny,A[1][1]); c5.ma(x,y1); c5.ma(nw,A[0][0]);
        F k0=c0.r(),k3=c3.r(),k4=c4.r(),k5=c5.r(); s.ma(A[0][0],k0); s.ma(x,k3); s.ma(y1,k4); de=s.r();
        v.ma(k0,B[0][0]); v.ma(c1.r(),B[1][1]); v.ma(c2.r(),B[2][2]); v.ma(vz(k3,2),B[0][1]); v.ma(vz(k4,2),B[0][2]); v.ma(vz(k5,2),B[1][2]); nu=v.r(); }
      else { nu=fv(0); de=UM;                                                 // numeros duais A + eps B, sem divisao: d log det com peso f+2-r
#define PASSO(UU) UU for(int f=0;f<r;f++){ F af=A[f][f],bf=B[f][f]; { Sm s; s.ma(nu,af); int k=f+2-r; F q=fm(bf,de); s.mp(k<0?neg(q):q,(u32)(k<0?-k:k)); nu=s.r(); } de=fm(de,af); \
          UU for(int g=f+1;g<r;g++){ F q0=neg(A[f][g]),q1=neg(B[f][g]); UU for(int j=g;j<r;j++){ Sm s0,s1; s1.ma(af,B[g][j]); s1.ma(bf,A[g][j]); s1.ma(q0,B[f][j]); s1.ma(q1,A[f][j]); s0.ma(af,A[g][j]); s0.ma(q0,A[f][j]); B[g][j]=s1.r(); A[g][j]=s0.r(); } } }
        if constexpr(R>0){ PASSO(UR) } else { PASSO(_Pragma("unroll 1")) } }
      Sm q; q.ma(base,de); q.so(nu); F D2=fm(De,de);
#ifdef PQB
      if(!canon(D2)){ u32 y=atomicAdd(nz,1u); if(y<cz) lz[y]=((u64)f<<32)|i; nd[2*i]=fv(0); nd[2*i+1]=UM; continue; }      // denominador multiplo de PQ: K exato em k_indef
#endif
      nd[2*i]=q.r(); nd[2*i+1]=D2; } }
KER k_inv(const F*nd,i64 n,i64 tot,F*pr,KT*Ks){ TID                                 // n threads; cada uma inverte os denominadores id, id+n, id+2n...
  F v=UM; u64 i=id; for(;i<(u64)tot;i+=n){ pr[i]=v; v=fm(v,nd[2*i+1]); } v=finv(v); while(i>=(u64)n+id){ i-=n; F a=nd[2*i],de=nd[2*i+1]; Ks[i]= a.l==0xFFFFFFFFu? KMORTO : canon(fm(a,fm(v,pr[i]))); v=fm(v,de); } }
#define KK(R) KER k_K##R(const u64*fam,const u32*ch,const u32*pm,i64 n,const F*G,F*nd,u32*nz,u64*lz,i64 cz){ TID G+=id*FAMT; filhosK<R>(fam,ch,G,pm[id],*(const u32*)(G+2*NP+2),(int)(fam[2*pm[id]+1]>>48),nd,nz,lz,cz); }
KK(0) KK(1) KK(2) KK(3) KK(4) KK(5) KK(6)
#ifdef PQB
// Por familia, tudo mod PQ em registradores: varredura sem divisao, X = -De*inversa. Pivo nulo zera De e manda a familia inteira para k_indef.
KER k_famq(const u64*xs,const u64*pais,const u64*fam,const u32*ch,const u32*pm,i64 n,i64 m1,i64 m,i64 iV_,F*G){ TID
  u64 f=pm[id]; u32 a[KP]; int d[KP]; int sz=pai(xs,pais[fam[2*f]],m1,m,a,d); u32 p=(u32)(fam[2*f+1]>>16), z=fam[2*f+1]&65535; int R=(int)(fam[2*f+1]>>48); G+=id*FAMT;
  u32 T=0,U=0; UR for(int i=0;i<KP;i++) if(d[i]<sz) T|=1u<<i; for(u32 i=p;i<p+z;i++) if(!(ch[i]&MORTO)) U|=T&~ch[i]; if(!U&&R) return;
  F X[NP],De=UM; u32 b[KP]; UR for(int i=0;i<KP;i++){ b[i]=d[i]+((T>>i)&1); X[ix2(i,i)]=F{b[i]}; UR for(int j=i+1;j<KP;j++) X[ix2(i,j)]=F{(PQ-1)&-((a[i]>>j)&1)}; }
  _Pragma("unroll 1") for(int q=0;q<KP;q++){ F u[KP]; UR for(int j=0;j<KP;j++) u[j]=X[ix2(0,j)];
    UR for(int i=1;i<KP;i++){ F g=neg(u[i]); UR for(int j=i;j<KP;j++) X[ix2(i-1,j-1)]=F{rq((u64)u[0].l*X[ix2(i,j)].l+(u64)g.l*u[j].l)}; X[ix2(i-1,KP-1)]=fm(u[i],De); }
    X[ix2(KP-1,KP-1)]=neg(fm(De,De)); X[ix2(KP-1,KP-1)].l=rq(X[ix2(KP-1,KP-1)].l); De=fm(De,u[0]); }
  const F iV=fv(iV_), nD=neg(De); F y[KP]; Sm t,g; UR for(int i=0;i<KP;i++){ Sm s; UR for(int j=0;j<KP;j++) s.mp(X[i<j?ix2(i,j):ix2(j,i)],b[j]); y[i]=neg(s.r()); t.mp(X[ix2(i,i)],b[i]); g.mp(y[i],b[i]); }      // y = De*inversa*b
  { Sm bs,q; bs.so(neg(t.r())); bs.mp(De,R); q.so(g.r()); q.mp(nD,R); bs.ma(neg(iV),q.r()); G[2*NP]=bs.r(); G[2*NP+1]=De; *(u32*)(G+2*NP+2)=T; }
  const F nD2=neg(fm(De,De));
  UR for(int u=0;u<KP;u++) if((U>>u)&1){ F xb[KP]; UR for(int i=0;i<KP;i++) xb[i]=vz(X[i<u?ix2(i,u):ix2(u,i)],b[i]); Sm wq; wq.ma(iV,mais(y[u],nD)); F wu=neg(wq.r());
    UR for(int v=u;v<KP;v++) if(((U>>v)&1)&&(R>1||u==v)){ Sm s; UR for(int i=0;i<KP;i++) s.ma(xb[i],X[i<v?ix2(i,v):ix2(v,i)]); s.ma(wu,mais(y[v],nD)); F c=X[ix2(u,v)]; if(u==v){ s.so(nD2); c.l=rq(c.l+De.l); } int k=ix2(u,v); G[2*k+1]=s.r(); G[2*k]=c; } } }
// K = (2m*tau*t - tau*g)/(2m*tau) com numerador e tau inteiros: tau < P sai exato mod P; o numerador sai mod P e o multiplo de P que falta, de dupla precisao. A fatia vira funcao do racional K (PQ = infinito).
D u32 pot(u64 a,u32 e){ u64 r=1; a%=PQ; for(;e;e>>=1){ if(e&1) r=r*a%PQ; a=a*a%PQ; } return (u32)r; }
KER k_indef(const u64*xs,const u64*pais,const u64*fam,const u32*ch,const u64*lz,i64 n,i64 m1,i64 m,u32*Kq,u32*mau){ TID
  u64 w=lz[id]; u32 b[KP],e[N]; int d[KP]; pai(xs,pais[fam[2*(w>>32)]],m1,m,b,d); poe<KP>(b,ch[(u32)w]&4095,e); u64 X[KP][KP]; double Y[KP][KP]; for(int i=0;i<KP;i++) for(int j=0;j<KP;j++){ int v=i==j? __popc(e[i]) : -(int)((e[i]>>j)&1); X[i][j]=v<0? P-1 : v; Y[i][j]=v; }
  u64 tau=1; for(int q=0;q<KP;q++){ tau=mul(tau,X[q][q]); u64 v=inv(X[q][q]); double y=1/Y[q][q]; X[q][q]=1; Y[q][q]=1; for(int j=0;j<KP;j++){ X[q][j]=mul(X[q][j],v); Y[q][j]*=y; }      // Gauss-Jordan; os menores principais sao < P e nao nulos
    for(int i=0;i<KP;i++) if(i!=q){ u64 f=P-X[i][q]; double z=Y[i][q]; X[i][q]=0; Y[i][q]=0; for(int j=0;j<KP;j++){ Ac s(X[i][j]); s.ma(f,X[q][j]); X[i][j]=s.r(); Y[i][j]-=z*Y[q][j]; } } }
  Ac tt,g; double td=0,gd=0; for(int i=0;i<KP;i++){ u32 bi=__popc(e[i]); tt.ma(X[i][i],bi); td+=Y[i][i]*bi; for(int j=0;j<KP;j++){ g.ma(X[i][j],bi*__popc(e[j])); gd+=Y[i][j]*(double)(bi*__popc(e[j])); } }
  u64 nm=mul(tau,sub(mul(2*m,tt.r()),g.r())); double x=(double)tau*(2.0*m*td-gd), k=(x-(double)nm)/(double)P; i64 kk=(i64)floor(k+.5); if(fabs(k-(double)kk)>.01||kk<0||kk>1000) atomicAdd(mau,1u); u64 num=nm+(u64)kk*P, den=tau;
  while(den%PQ==0&&num%PQ==0){ den/=PQ; num/=PQ; } Kq[(u32)w]= den%PQ==0? PQ : (u32)((num%PQ)*pot((den%PQ)*(u64)(2*m)%PQ,PQ-2)%PQ); }
#endif
// Fatia: reune em fam2/ch2 so os filhos cuja fatia e pas. cnt: 0 familias, 1 filhos
D u64 emb(u64 x); D bool parte(u64 e,i64 np,i64 p);
KER k_sel(const u64*fam,const u32*ch,const u32*Kq,i64 n,i64 np,i64 pas,u64*fam2,u32*ch2,i64 c2,u32*cnt,u64*tot){ TID
  u64 h=fam[2*id],w=fam[2*id+1]; u32 p=(u32)(w>>16),z=w&65535,c=0,v=0; u64 s=0; for(u32 i=p;i<p+z;i++) if(Kq[i]!=0xFFFFFFFFu){ u64 e=emb(Kq[i]); v++; s+=e; c+=parte(e,np,pas); } if(!v) return; atomicAdd(tot,(u64)v); atomicAdd(tot+1,s); if(!c) return;
  u32 g=atomicAdd(cnt,1u),q=atomicAdd(cnt+1,c); if(q+(u64)c>c2) return; fam2[2*g]=h; fam2[2*g+1]=(w>>48<<48)|((u64)q<<16)|c; for(u32 i=p;i<p+z;i++) if(Kq[i]!=0xFFFFFFFFu&&parte(emb(Kq[i]),np,pas)) ch2[q++]=ch[i]; }
#endif
// ---------- saida: registros de 8 bytes separados por balde, ou lista (K, avo, S1, S) ----------
KER k_hist(const u64*fam,const i64*Ks,i64 n,i64 npas,i64 pas,u32*H,u64*vivos){ TID
  u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535,c=0; for(u32 i=p;i<p+z;i++){ i64 K=Ks[i]; if(K<0) continue; c++; if(((K>>12)&(npas-1))==pas) atomicAdd(H+(K&4095),1u); } if(c) atomicAdd(vivos,(u64)c); }
KER k_separa(const u64*pais,const u64*fam,const i64*Ks,i64 n,i64 npas,i64 pas,i64 avo0,u32*pos,u64*rec){ TID
  u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535; u64 av=avo0+(pais[fam[2*id]]>>16); for(u32 i=p;i<p+z;i++){ i64 K=Ks[i]; if(K<0||((K>>12)&(npas-1))!=pas) continue; rec[atomicAdd(pos+(K&4095),1u)]=((u64)(K>>12)<<27)|av; } }
D bool contem(const u64*A,i64 n,u64 k){ i64 a=0,b=n; while(a<b){ i64 c=(a+b)>>1; if(A[c]<k) a=c+1; else b=c; } return a<n&&A[a]==k; }
KER k_lista(const u64*pais,const u64*fam,const u32*ch,const i64*Ks,i64 n,const u64*alvo,i64 na,u64*oK,u64*oR,i64 cap,u32*cnt){ TID       // na<0: todos
  u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535; u64 w=pais[fam[2*id]]; for(u32 i=p;i<p+z;i++){ i64 K=Ks[i]; if(K<0||(na>=0&&!contem(alvo,na,K))) continue; u32 q=atomicAdd(cnt,1u); if(q<cap){ oK[q]=K; oR[q]=((w>>16)<<24)|((w&4095)<<12)|(ch[i]&4095); } } }
// ---------- filtro em VRAM: A = celula vista, B = celula vista duas vezes. K iguais caem na mesma celula: nunca ha falso negativo ----------
D u64 emb(u64 x){ x^=x>>30; x*=0xBF58476D1CE4E5B9ULL; x^=x>>27; x*=0x94D049BB133111EBULL; return x^(x>>31); }
D bool parte(u64 e,i64 np,i64 p){ return (((e>>32)*(u64)np)>>32)==(u64)p; }
D bool bit(const u32*B,u64 c){ return (B[c>>5]>>(c&31))&1; }
D u64 cel(u64 e,int i,u64 C){ return __umul64hi(emb(e+i),C); }
#define HF1 2                                                                      // posicoes por grafo em cada filtro (busca_gpu.py repete)
#define HF2 3
D bool visto(const u32*B,u64 e,int f,u64 C){ for(int h=0;h<(f?HF2:HF1);h++) if(!bit(B,cel(e,1+8*f+h,C))) return false; return true; }      // todas as posicoes do filtro f vistas duas vezes
struct Soma{ u64 n,s,p; };
D void soma(u64*tot,Soma t){ if(t.n){ atomicAdd(tot,t.n); atomicAdd(tot+1,t.s); if(t.p) atomicAdd(tot+2,t.p); } }
// Por filho, sem passar pela familia: a thread id cuida de id, id+n, id+2n...  nf: filtros ja prontos (0 ou 1)
KER k_filtro(const i64*Ks,i64 n,i64 nc,i64 np,i64 pas,i64 nf,const u32*F1,i64 C1,u32*A,u32*B,i64 C,u64*tot){ TID
  Soma t={0,0,0}; for(u64 i=id;i<(u64)nc;i+=n){ i64 K=Ks[i]; if(K<0) continue; u64 e=emb(K); t.n++; t.s+=e; if(!parte(e,np,pas)) continue; if(nf&&!visto(F1,e,0,C1)) continue; t.p++;
    for(int h=0;h<(nf?HF2:HF1);h++){ u64 c=cel(e,1+8*(int)nf+h,C); u32 v=1u<<(c&31); if(atomicOr(A+(c>>5),v)&v) atomicOr(B+(c>>5),v); } } soma(tot,t); }
KER k_peneira(i64*Ks,i64 n,i64 nc,i64 np,i64 pas,i64 nf,const u32*F1,i64 C1,const u32*F2,i64 C2,u64*tot){ TID         // apaga (K=-1) quem nao e da fatia ou nao passa nos filtros; k_guarda recolhe o resto
  Soma t={0,0,0}; for(u64 i=id;i<(u64)nc;i+=n){ i64 K=Ks[i]; if(K<0) continue; u64 e=emb(K); t.n++; t.s+=e; if(parte(e,np,pas)&&(nf<1||visto(F1,e,0,C1))&&(nf<2||visto(F2,e,1,C2))) t.p++; else Ks[i]=-1; } soma(tot,t); }
KER k_guarda(const u64*xs,const u64*pais,const u64*fam,const u32*ch,const i64*Ks,i64 n,u64*ox,u32*os,i64 cap,u32*cnt){ TID   // os: 9 bits baixos de K | S1 | S
  u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535; u64 w=pais[fam[2*id]]; for(u32 i=p;i<p+z;i++){ i64 K=Ks[i]; if(K<0) continue;
    u32 q=atomicAdd(cnt,1u); if(q<cap){ ox[q]=xs[w>>16]; os[q]=((u32)(K&511)<<23)|((u32)(w&2047)<<12)|(ch[i]&4095); } } }
// ---------- D1: retirar uma aresta e atualizacao de posto 1 da inversa ----------
D void neto(u64 x,u32 s,u32*e){ u32 a[Q],b[KP]; linhas(x,a); poe<Q>(a,(s>>12)&2047,b); poe<KP>(b,s&4095,e); }
KER k_D1(const u64*ox,const u32*os,i64*ok,i64 n,i64 iV,i64 iV2,i64*oh,u32*cnt){ TID       // iV=1/(2m), iV2=1/(2m-2). h = D1 ^ K*c, como na CPU
  u32 e[N]; neto(ox[id],os[id],e); u64 X[KP][KP],y[KP]; int b[KP]; for(int i=0;i<KP;i++){ b[i]=__popc(e[i]); for(int j=0;j<KP;j++) X[i][j]=((e[i]>>j)&1)?P-1:0; X[i][i]=b[i]; }
  inversa<KP>(X); Ac t0,g0; for(int i=0;i<KP;i++){ Ac s; for(int j=0;j<KP;j++) s.ma(X[i][j],b[j]); y[i]=s.r(); t0.ma(X[i][i],b[i]); g0.ma(y[i],b[i]); }
  u64 t=t0.r(), g=g0.r(); u64 K=sub(t,mul(g,iV)); ok[id]=K; if((K&511)!=(os[id]>>23)) atomicAdd(cnt,1u);     // K por outro caminho: confere os 9 bits guardados
  u64 cons[78],num[78],den[78],pr[79]; int c=0; pr[0]=1; u64 menos=P-iV2;
  for(int u=0;u<KP;u++) for(u32 w=e[u]>>(u+1);w;w&=w-1){ int v=u+__ffs(w); bool z=v==KP; Ac q; u64 xuu=X[u][u],xvv=z?0:X[v][v],xuv=z?0:X[u][v];
    for(int i=0;i<KP;i++){ u64 f=z? X[i][u] : sub(X[i][u],X[i][v]); q.ma(f*b[i],f); }
    u64 pu=sub(xuu,xuv), pv=sub(xuv,xvv), s=z? y[u] : sub(y[u],y[v]), xs=som(xuu,xvv), ys=z? y[u] : som(y[u],y[v]), f=sub(s,som(pu,pv));
    Ac a(som(sub(t,xs),0)); a.ma(menos,som(sub(g,som(ys,ys)),som(xs,som(xuv,xuv)))); cons[c]=a.r();
    q.ma(P-pu,pu); q.ma(P-pv,pv); q.ma(menos,mul(f,f)); num[c]=q.r(); den[c]=sub(1,sub(pu,pv)); if(!den[c]){ den[c]=1; num[c]=0; cons[c]=P+1; atomicAdd(cnt+1,1u); }      // ponte: K infinito, marcado com P+1
    pr[c+1]=mul(pr[c],den[c]); c++; }
  u64 v=inv(pr[c]),h=0; while(c--){ u64 k1=P+1; if(cons[c]<P){ Ac s(cons[c]); s.ma(num[c],mul(v,pr[c])); k1=s.r(); } h+=(u64)mix((i64)(k1+0x1234567)); v=mul(v,den[c]); }
  oh[id]=(i64)(h^(K*0x2545F4914F6CDD1DULL)); }
// ---------- grupos de chave igual: baldes pequenos e comparacao direta ----------
KER k_conta(const u64*h,i64 n,i64 nb,u32*H){ TID atomicAdd(H+__umul64hi(emb(h[id]),nb),1u); }
KER k_espalha(const u64*h,i64 n,i64 nb,u32*pos,u64*hh,u32*ix){ TID u32 q=atomicAdd(pos+__umul64hi(emb(h[id]),nb),1u); hh[q]=h[id]; ix[q]=(u32)id; }
KER k_grupo(const u32*fim,i64 n,const u64*hh,const u32*ix,u64*par,i64 cap,u32*cnt){ TID         // fim[b]: fim do balde b. cnt: 0 pares (elemento, primeiro igual), 1 elementos em grupos
  u32 a=id? fim[id-1]:0, b=fim[id], c=0; for(u32 i=a;i<b;i++){ u32 j=a; while(hh[j]!=hh[i]) j++; if(j<i){ u32 q=atomicAdd(cnt,1u); if(par&&q<cap) par[q]=((u64)ix[i]<<32)|ix[j]; c++; } else for(u32 l=i+1;l<b;l++) if(hh[l]==hh[i]){ c++; break; } } if(c) atomicAdd(cnt+1,c); }
KER k_iso(const u64*ox,const u32*os,const u64*par,i64 n,u64*ruim,i64 cap,u32*cnt){ TID           // teste exato por retrocesso; falhas vao para a CPU
  u32 a[N],b[N]; u32 ca[N],cb[N],c0[N]; u64 w=par[id]; neto(ox[w>>32],os[w>>32],a); neto(ox[(u32)w],os[(u32)w],b); cores<N>(a,c0); for(int v=0;v<N;v++) ca[v]=raiz<N>(a,c0,v); cores<N>(b,c0); for(int v=0;v<N;v++) cb[v]=raiz<N>(b,c0,v);
  int v=0; signed char img[N+1]; u32 us=0; img[0]=-1; bool ac=false;
  while(v>=0){ if(img[v]>=0) us&=~(1u<<img[v]); int x=img[v]+1; bool k=false; for(;x<N;x++) if(!((us>>x)&1)&&cb[x]==ca[v]){ k=true; for(int u=0;u<v;u++) if(((a[v]>>u)^(b[x]>>img[u]))&1){ k=false; break; } if(k) break; }
    if(!k){ img[v]=-1; v--; continue; } img[v]=x; us|=1u<<x; if(v==N-1){ ac=true; break; } img[++v]=-1; }
  if(!ac){ u32 q=atomicAdd(cnt,1u); if(q<cap) ruim[q]=w; } }
