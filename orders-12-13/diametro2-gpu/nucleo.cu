// Geracao + K em GPU. Q: ordem do avo; pai: ordem Q+1; filho: ordem Q+2. NIVEL: minimo de adjacencia + vizinhos comuns no filho (1: diametro <= 2; 3: resistente).
typedef unsigned u32; typedef unsigned short u16; typedef unsigned char u8; typedef unsigned long long u64; typedef long long i64;
#define D __device__ __forceinline__
#define KER extern "C" __global__ void
#define TID u64 id=blockIdx.x*(u64)blockDim.x+threadIdx.x; if(id>=(u64)n) return;
#define P 562949953421231ULL
#define M49 ((1ULL<<49)-1)
#define KP (Q+1)
#define N (Q+2)
#ifdef COMPAT      // reproduz a cor inicial constante que o LLVM 22 gera na CPU (ver README); so para comparar registro a registro
#define COR0(g,b) ((i64)6119625724395341612LL)
#else
#define COR0(g,b) mix((g)+(b))
#endif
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
template<int k> D void rodada(const u32*a,i64*c,i64*t){ for(int i=0;i<k;i++){ u64 s=(u64)c[i]*3; for(u32 y=a[i];y;y&=y-1) s+=(u64)c[__ffs(y)-1]; t[i]=mix((i64)s); } for(int i=0;i<k;i++) c[i]=t[i]; }
template<int k> D void cores(const u32*a,i64*c,i64*t){ for(int i=0;i<k;i++) c[i]=COR0(__popc(a[i]),977); for(int r=0;r<3;r++) rodada<k>(a,c,t); }
template<int k> D i64 raiz(const u32*a,int v,i64*c,i64*t){ for(int i=0;i<k;i++) c[i]=COR0(__popc(a[i]),i==v?5381:977); for(int r=0;r<4;r++) rodada<k>(a,c,t);
  u64 s=0; for(int i=0;i<k;i++) s+=(u64)mix((i64)((u64)c[i]+7)); return mix((i64)(s+11*(u64)c[v])); }
template<int k> D bool discreto(const i64*c){ for(int i=0;i<k;i++) for(int j=0;j<i;j++) if(c[i]==c[j]) return false; return true; }
template<int k> __device__ __noinline__ int automorfismos(const u32*a,const i64*c,u8*G){          // mesma ordem e mesmo limite (48) da CPU
  int n=0,v=0; signed char img[k]; u32 usado=0; img[0]=-1;
  while(v>=0){ if(img[v]>=0) usado&=~(1u<<img[v]); int w=img[v]+1; bool ok=false;
    for(;w<k;w++) if(!((usado>>w)&1)&&c[w]==c[v]){ ok=true; for(int u=0;u<v;u++) if(((a[v]>>u)^(a[w]>>img[u]))&1){ ok=false; break; } if(ok) break; }
    if(!ok){ img[v]=-1; v--; continue; }
    img[v]=w; usado|=1u<<w;
    if(v==k-1){ bool tr=true; for(int u=0;u<k;u++) if(img[u]!=u){ tr=false; break; } if(!tr){ for(int u=0;u<k;u++) G[n*k+u]=img[u]; if(++n==48) return n; } }
    else img[++v]=-1; }
  return n; }
template<int k> D bool minimo(u32 S,const u8*G,int ng){ for(int g=0;g<ng;g++){ u32 z=0; for(u32 y=S;y;y&=y-1) z|=1u<<G[g*k+__ffs(y)-1]; if(z<S) return false; } return true; }
template<int k> D bool rapido(const u32*a,const int*d,u32 S,int sz,u32 E0,u32 E1,u32&Qm){            // grau e soma dos quadrados; Qm: empatados
  Qm=0; u32 T=E0|(E1&S); if(!T) return true; int f=0; for(u32 y=S;y;y&=y-1){ int i=__ffs(y)-1; f+=(d[i]+1)*(d[i]+1); }
  for(;T;T&=T-1){ int i=__ffs(T)-1; int h=((S>>i)&1)?sz*sz:0; for(u32 y=a[i];y;y&=y-1){ int j=__ffs(y)-1; int q=d[j]+((S>>j)&1); h+=q*q; } if(h>f) return false; if(h==f) Qm|=1u<<i; }
  return true; }
template<int k> D bool lento(const u32*a,u32 S,u32 Qm){                                              // cores e raiz do filho
  u32 e[k+1]; i64 c[k+1],t[k+1]; poe<k>(a,S,e); cores<k+1>(e,c,t);
  for(int i=0;i<k;i++) if((Qm>>i)&1){ if(c[i]>c[k]) return false; if(c[i]<c[k]) Qm&=~(1u<<i); }
  if(!Qm) return true; i64 h=raiz<k+1>(e,k,c,t); for(;Qm;Qm&=Qm-1) if(raiz<k+1>(e,__ffs(Qm)-1,c,t)>h) return false; return true; }
D u32 pdep(u32 c,const u8*pos){ u32 r=0; for(;c;c&=c-1) r|=1u<<pos[__ffs(c)-1]; return r; }
D u32 gosper(u32 c){ u32 b=c&-c, r=c+b; return r|(((r^c)>>2)/b); }
// Extensoes de um grafo de k vertices com |S|=sz e nivel>=t, antes de desempate lento e automorfismos. S = T menos U, U nos livres.
template<int k,class F> D void extensoes(const u32*a,const int*d,int t,u32 R,int sz,F emite){
  u32 E0=0,E1=0; for(int i=0;i<k;i++){ if(d[i]>sz) return; if(d[i]==sz) E0|=1u<<i; else if(d[i]==sz-1) E1|=1u<<i; }
  if((R&E0)||__popc(R)>sz) return; u32 T=((1u<<k)-1)&~E0, L=T&~R; int r=__popc(T)-sz, nl=__popc(L); if(r<0||r>nl) return;
  u8 pos[k]; { int p=0; for(u32 y=L;y;y&=y-1) pos[p++]=__ffs(y)-1; }
  u32 nb[k]; for(int i=0;i<k;i++) nb[i]=a[i]|(1u<<i);
  for(u32 c=(1u<<r)-1; c<(1u<<nl); ){ u32 S=T&~pdep(c,pos); bool ok=true; for(int i=0;i<k;i++) if(__popc(nb[i]&S)<t){ ok=false; break; }
    u32 Qm; if(ok&&rapido<k>(a,d,S,sz,E0,E1,Qm)) emite(S,Qm);
    if(!c) break; c=gosper(c); } }
// ---------- filas ---------- cnt: 0 pais, 1 familias, 2 filhos, 3 empates lentos, 4 familias com automorfismo
KER k_pais(const u64*xs,i64 n,i64 m1,i64 m,u64*pais,i64 cap,u32*cnt){ TID
  u32 a[Q]; int d[Q]; linhas(xs[id],a); int R=exigidos<Q>(a,NIVEL-1); if(R<0) return; int dm=NIVEL-1; for(int i=0;i<Q;i++){ d[i]=__popc(a[i]); if(d[i]>dm) dm=d[i]; }
  int ng=-1; u8 G[48*Q];
  for(int s1=dm;s1<=Q;s1++){ int s2=(int)(m-m1)-s1; if(s2<s1||s2>KP) continue;
    extensoes<Q>(a,d,NIVEL-1,R,s1,[&](u32 S,u32 Qm){
      if(ng<0){ i64 c[Q],t[Q]; cores<Q>(a,c,t); ng=discreto<Q>(c)?0:automorfismos<Q>(a,c,G); }
      if(!minimo<Q>(S,G,ng)) return; if(Qm&&!lento<Q>(a,S,Qm)) return;
      u32 p=atomicAdd(cnt,1u); if(p<cap) pais[p]=(id<<16)|S; }); } }
D int pai(const u64*xs,u64 w,i64 m1,i64 m,u32*b,int*d){ u32 a[Q]; linhas(xs[w>>16],a); u32 S=w&65535; poe<Q>(a,S,b); for(int i=0;i<KP;i++) d[i]=__popc(b[i]); return (int)(m-m1)-__popc(S); }
KER k_filhos(const u64*xs,const u64*pais,i64 n,i64 m1,i64 m,u64*fam,i64 cfam,u32*ch,i64 cch,u64*fe,i64 cfe,u32*fa,u32*cnt){ TID
  u32 b[KP]; int d[KP]; int sz=pai(xs,pais[id],m1,m,b,d); int R=exigidos<KP>(b,NIVEL); if(R<0) return;
  u32 L[924]; int z=0,ne=0; extensoes<KP>(b,d,NIVEL,R,sz,[&](u32 S,u32 Qm){ L[z++]=S|(Qm<<12); ne+=Qm!=0; }); if(!z) return;
  u32 h=atomicAdd(cnt+1,1u), p=atomicAdd(cnt+2,(u32)z), q=ne? atomicAdd(cnt+3,(u32)ne) : 0;
  if(h<cfam){ fam[2*h]=id; fam[2*h+1]=((u64)p<<16)|z; }
  if(p+(u64)z<=cch) for(int i=0;i<z;i++) ch[p+i]=L[i];
  if(ne&&q+(u64)ne<=cfe) for(int i=0;i<z;i++) if(L[i]>>12) fe[q++]=((u64)h<<32)|(p+i);
  i64 c[KP],t[KP]; cores<KP>(b,c,t); if(!discreto<KP>(c)){ u32 g=atomicAdd(cnt+4,1u); if(g<cfam) fa[g]=h; } }
#define MORTO 0x80000000u
KER k_lento(const u64*xs,const u64*pais,const u64*fam,u32*ch,const u64*fe,i64 n,i64 m1,i64 m){ TID
  u64 w=fe[id]; u32 i=(u32)w, b[KP]; int d[KP]; pai(xs,pais[fam[2*(w>>32)]],m1,m,b,d); u32 v=ch[i]&~MORTO; if(!lento<KP>(b,v&4095,v>>12)) atomicOr(ch+i,MORTO); }
KER k_autom(const u64*xs,const u64*pais,const u64*fam,u32*ch,const u32*fa,i64 n,i64 m1,i64 m){ TID
  u64 h=fa[id]; u32 b[KP]; int d[KP]; pai(xs,pais[fam[2*h]],m1,m,b,d); i64 c[KP],t[KP]; u8 G[48*KP]; cores<KP>(b,c,t); int ng=automorfismos<KP>(b,c,G); if(!ng) return;
  u32 p=(u32)(fam[2*h+1]>>16), z=fam[2*h+1]&65535; for(u32 i=p;i<p+z;i++) if(!minimo<KP>(ch[i]&4095,G,ng)) atomicOr(ch+i,MORTO); }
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
struct Soma{ u64 n,s,p; };
D void soma(u64*tot,Soma t){ if(t.n){ atomicAdd(tot,t.n); atomicAdd(tot+1,t.s); if(t.p) atomicAdd(tot+2,t.p); } }
KER k_filtro(const u64*fam,const i64*Ks,i64 n,i64 np,i64 pas,i64 nf,const u32*F1,i64 C1,u32*A,u32*B,i64 C,u64*tot){ TID       // nf: filtros ja prontos (0 ou 1)
  u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535; Soma t={0,0,0}; for(u32 i=p;i<p+z;i++){ i64 K=Ks[i]; if(K<0) continue; u64 e=emb(K); t.n++; t.s+=e; if(!parte(e,np,pas)) continue; if(nf&&!bit(F1,cel(e,1,C1))) continue; t.p++;
    u64 c=cel(e,1+(int)nf,C); u32 v=1u<<(c&31); if(atomicOr(A+(c>>5),v)&v) atomicOr(B+(c>>5),v); } soma(tot,t); }
KER k_guarda(const u64*xs,const u64*pais,const u64*fam,const u32*ch,const i64*Ks,i64 n,i64 np,i64 pas,i64 nf,const u32*F1,i64 C1,const u32*F2,i64 C2,u64*ox,u32*os,i64 cap,u32*cnt,u64*tot){ TID   // os: 9 bits baixos de K | S1 | S
  u32 p=(u32)(fam[2*id+1]>>16), z=fam[2*id+1]&65535; u64 w=pais[fam[2*id]]; Soma t={0,0,0}; for(u32 i=p;i<p+z;i++){ i64 K=Ks[i]; if(K<0) continue; u64 e=emb(K); t.n++; t.s+=e; if(!parte(e,np,pas)) continue; if(nf>0&&!bit(F1,cel(e,1,C1))) continue; if(nf>1&&!bit(F2,cel(e,2,C2))) continue; t.p++;
    u32 q=atomicAdd(cnt,1u); if(q<cap){ ox[q]=xs[w>>16]; os[q]=((u32)(K&511)<<23)|((u32)(w&2047)<<12)|(ch[i]&4095); } } soma(tot,t); }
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
  u32 a[N],b[N]; i64 ca[N],cb[N],c[N],t[N]; u64 w=par[id]; neto(ox[w>>32],os[w>>32],a); neto(ox[(u32)w],os[(u32)w],b); for(int v=0;v<N;v++){ ca[v]=raiz<N>(a,v,c,t); cb[v]=raiz<N>(b,v,c,t); }
  int v=0; signed char img[N+1]; u32 us=0; img[0]=-1; bool ac=false;
  while(v>=0){ if(img[v]>=0) us&=~(1u<<img[v]); int x=img[v]+1; bool k=false; for(;x<N;x++) if(!((us>>x)&1)&&cb[x]==ca[v]){ k=true; for(int u=0;u<v;u++) if(((a[v]>>u)^(b[x]>>img[u]))&1){ k=false; break; } if(k) break; }
    if(!k){ img[v]=-1; v--; continue; } img[v]=x; us|=1u<<x; if(v==N-1){ ac=true; break; } img[++v]=-1; }
  if(!ac){ u32 q=atomicAdd(cnt,1u); if(q<cap) ruim[q]=w; } }
