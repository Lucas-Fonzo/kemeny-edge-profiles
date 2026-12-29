// Grafos de diametro <= 2, ordem Q+2, a partir de TODOS os de ordem Q: geracao, escolha da fatia e chave de K em GPU.
// Cada passada cuida de um intervalo do valor real de K. O K de todo candidato sai em FP32 comum, so em registradores; os testes caros (repeticoes, chave modular, filtro) so rodam no pouco que cai no intervalo.
// Folga: dois grafos com o mesmo K podem sair com K em FP32 um pouco diferentes; cada fatia avanca H - (hi-lo)/2 para os lados, bem mais que o erro, entao o par sempre se encontra em alguma fatia.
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
template<int k> D void inversa(u64 X[k][k]){            // varredura simetrica; sai a inversa completa
  u64 u[k];
  for(int q=0;q<k;q++){ u64 v=inv(X[q][q]); for(int i=0;i<k;i++) u[i]= i<q? X[i][q] : X[q][i];
    for(int i=0;i<k;i++){ if(i==q) continue; u64 f=mul(u[i],v), g=P-f; for(int j=i;j<k;j++) if(j!=q){ Ac s(X[i][j]); s.ma(g,u[j]); X[i][j]=s.r(); } if(i<q) X[i][q]=f; else X[q][i]=f; }
    X[q][q]=P-v; }
  for(int i=0;i<k;i++) for(int j=i;j<k;j++){ u64 x=X[i][j]; x= x? P-x : 0; X[i][j]=x; X[j][i]=x; } }
// ---------- filas: um atomico por warp ----------
#define LANE (threadIdx.x&31)
D u32 reserva(u32*H,u32 nk,u32*cc){ u32 s=nk; for(u32 k=1;k<32;k<<=1){ u32 t=__shfl_up_sync(~0u,s,k); if(LANE>=k) s+=t; } u32 t=__shfl_sync(~0u,s,31),q=0; if(!t) return 0; if(LANE==31){ q=atomicAdd(H,t); atomicAdd(cc,t); } return __shfl_sync(~0u,q,31)+s-nk; }
D u32 um(u32*H,bool ok){ u32 v=__ballot_sync(~0u,ok); if(!v) return 0; u32 l=__ffs(v)-1,q=0; if(LANE==l) q=atomicAdd(H,__popc(v)); return __shfl_sync(~0u,q,l)+__popc(v&((1u<<LANE)-1)); }
// cadeia sem idas ao computador: a contagem de entrada e lida na placa; fila estourada (nc>cap) vale zero, ninguem mais trabalha e quem lancou refaz. n threads em laco, warps inteiros
#define LAC const u64 id0=blockIdx.x*(u64)blockDim.x+threadIdx.x; u64 nc=*pn; if(nc>(u64)cap) nc=0;
#define PARA(id) for(u64 id=id0;(id&~31ULL)<nc;id+=n)
#define TIDW u64 id=blockIdx.x*(u64)blockDim.x+threadIdx.x; bool ok=id<(u64)n;                    // todas as 32 threads ficam ate o fim: as filas acima exigem

// ---------- K mod p em FP32 (p < 4096): residuos centrados, |soma| < 2^24, sempre exato ----------
struct Pr{ float p,ip; };
#define INFI __int_as_float(0x7F800000)
#define MAG 12582912.f
#define V12 12
D float rd(float s,const Pr z){ float q=fmaf(s,z.ip,MAG)-MAG; return fmaf(q,-z.p,s); }
D constexpr int IX(int i,int j){ return i<=j? i*(2*V12-i-1)/2+j : j*(2*V12-j-1)/2+i; }
D float ti_(const float*t,float x){ float r=*(const float*)((const char*)t+(__float_as_uint(fmaf(fabsf(x),4.f,MAG))&0x1FFC)); return x<0? -r : r; }      // 1/x por tabela; 1/0 = infinito, que vira NaN na reducao
template<int NV> D constexpr int IXn(int i,int j){ return i<=j? i*(2*NV-i-1)/2+j : j*(2*NV-j-1)/2+i; }
template<int q,bool PRI,int NV=V12> D void bloco4(float*M,const float*ti,const Pr z){
  auto rd=[&](float s){ return ::rd(s,z); };
  float a=M[IXn<NV>(q,q)],b=M[IXn<NV>(q,q+1)],c=M[IXn<NV>(q+1,q+1)],i1=ti_(ti,rd(a*c-b*b)),p00=rd(c*i1),p01=rd(-b*i1),p11=rd(a*i1);
  float e20=M[IXn<NV>(q,q+2)],e21=M[IXn<NV>(q+1,q+2)],e30=M[IXn<NV>(q,q+3)],e31=M[IXn<NV>(q+1,q+3)],g20=rd(e20*p00+e21*p01),g21=rd(e20*p01+e21*p11),g30=rd(e30*p00+e31*p01),g31=rd(e30*p01+e31*p11);
  float s22=rd(M[IXn<NV>(q+2,q+2)]-g20*e20-g21*e21),s23=rd(M[IXn<NV>(q+2,q+3)]-g20*e30-g21*e31),s33=rd(M[IXn<NV>(q+3,q+3)]-g30*e30-g31*e31),i2=ti_(ti,rd(s22*s33-s23*s23)),r22=rd(s33*i2),r23=rd(-s23*i2),r33=rd(s22*i2);
  float r20=rd(-r22*g20-r23*g30),r21=rd(-r22*g21-r23*g31),r30=rd(-r23*g20-r33*g30),r31=rd(-r23*g21-r33*g31),r00=rd(p00-g20*r20-g30*r30),r01=rd(p01-g20*r21-g30*r31),r11=rd(p11-g21*r21-g31*r31);
  const float W4[4][4]={{r00,r01,r20,r30},{r01,r11,r21,r31},{r20,r21,r22,r23},{r30,r31,r23,r33}}; float o[NV][4],F_[NV][4];
  UR for(int i=0;i<NV;i++) if(i<q||i>q+3){ UR for(int k=0;k<4;k++) o[i][k]=M[IXn<NV>(i,q+k)]; UR for(int k=0;k<4;k++){ float s=o[i][0]*W4[0][k]; s=fmaf(o[i][1],W4[1][k],s); s=fmaf(o[i][2],W4[2][k],s); s=fmaf(o[i][3],W4[3][k],s); F_[i][k]=PRI? s : rd(s); } }
  UR for(int i=0;i<NV;i++) if(i<q||i>q+3) UR for(int j=i;j<NV;j++) if(j<q||j>q+3){ float s=M[IXn<NV>(i,j)]; UR for(int k=0;k<4;k++) s=fmaf(-F_[i][k],o[j][k],s); M[IXn<NV>(i,j)]=rd(s); }
  UR for(int i=0;i<NV;i++) if(i<q||i>q+3) UR for(int k=0;k<4;k++) M[IXn<NV>(i,q+k)]=PRI? rd(F_[i][k]) : F_[i][k];
  UR for(int i=0;i<4;i++) UR for(int j=i;j<4;j++) M[IXn<NV>(q+i,q+j)]=-W4[i][j]; }

// ---------- linhas de adjacencia prontas por avo: 16 x u16 (bits 0-10 vizinhos, 12-15 grau) ----------
D void linha(const u16*ln,u64 w,u32*b){ const u64*p=(const u64*)(ln+16*(w&0xFFFFF)); u64 t[3]={p[0],p[1],p[2]}; u32 S=(u32)(w>>20)&2047; UR for(int i=0;i<Q;i++) b[i]=((u32)(t[i>>2]>>(16*(i&3)))&2047)|(((S>>i)&1)<<Q); b[Q]=S; }
KER k_linhas(const u64*x,u16*ln,i64 n){ TID u32 a[Q]; linhas(x[id]&((1ULL<<55)-1),a); u16*l=ln+16*id; for(int i=0;i<Q;i++) l[i]=(u16)(a[i]|(__popc(a[i])<<12)); for(int i=Q;i<16;i++) l[i]=0; }
// ---------- cores em FP32: inteiros exatos, invariantes por isomorfismo ---------- servem de criterio de desempate (grau, f, cor, depois lento) e para achar simetrias
#define PC Pr{4093.f,1.f/4093.f}
template<int k> D void cor(const float*J,const float*d,float*c){ float t[k]; UR for(int i=0;i<k;i++) c[i]=d[i]*d[i];                    // J: 0/1 do triangulo superior, indice i*k+j
  _Pragma("unroll 1") for(int r=0;r<3;r++){ UR for(int i=0;i<k;i++){ float s=c[i]*3.f; UR for(int j=0;j<k;j++) if(j!=i) s=fmaf(J[i<j?i*k+j:j*k+i],c[j],s); t[i]=rd(s,PC); } UR for(int i=0;i<k;i++) c[i]=fmaf(rd(t[i]*t[i],PC),2.f,6200.f+rd(t[i]*611.f,PC)); } }
template<int k> D void matriz(const u32*b,float*J,float*d){ UR for(int i=0;i<k;i++){ d[i]=(float)__popc(b[i]); UR for(int j=i+1;j<k;j++) J[i*k+j]=((b[i]>>j)&1)? 1.f : 0.f; } }
template<int k> D int decide(const u32*b,u32 Qm){                                  // empatados com o ultimo vertice em grau e f. -1: algum ganha na cor; senao, os que continuam empatados
  float J[k*k],d[k],c[k]; matriz<k>(b,J,d); cor<k>(J,d,c); int r=0; UR for(int i=0;i<k-1;i++) if((Qm>>i)&1){ if(c[i]>c[k-1]) r=-1; else if(c[i]==c[k-1]&&r>=0) r|=1<<i; } return r; }
D u32 sel(const u32*a,int i){ u32 r=0; UR for(int j=0;j<Q;j++) if(j==i) r=a[j]; return r; }
template<int k> D int empates(const u32*b,u32 S){                                  // vertices do filho empatados com o novo em grau e em f; -1 se algum ganha
  int s=__popc(S),q[k],f=0; u32 M=0,E=0; UR for(int i=0;i<k;i++){ int g=__popc(b[i])+((S>>i)&1); q[i]=g*g; if((S>>i)&1) f+=q[i]; M|=(u32)(g==s)<<i; }
  UR for(int i=0;i<k;i++) if((M>>i)&1){ int h=((S>>i)&1)? s*s : 0; UR for(int j=0;j<k;j++) h+=q[j]&-(int)((b[i]>>j)&1); if(h>f) return -1; E|=(u32)(h==f)<<i; } return (int)E; }
// ---------- pais em blocos: classe -> blocos de CH pais num fundo comum; nao ha capacidade por classe a prever ----------
#define CHB 12
#define CH (1u<<CHB)
#define NCH 4096u                                                                  // blocos por classe na tabela V
#define CEMP 255                                                                   // classe dos que ainda precisam de desempate por cor
#define HFUNDO 256                                                                 // H: 0-255 pais por classe, 256 blocos usados, 257 e 258 proximos da fila
// uma operacao atomica por grupo de 32: os lideres de todas as classes presentes vao juntos
D void anexa(bool ok,u32 cl,u64 w,u32*H,u32*V,u64*pais,u32 nch){ if(!__any_sync(~0u,ok)) return; u32 g=__match_any_sync(~0u,ok? cl : 0xFFFFu),ld=__ffs(g)-1,q=0;
  if(ok&&LANE==ld){ u32 k=__popc(g); q=atomicAdd(H+cl,k); const u32 a=(q+k-1+CH/2)>>CHB; if(!q||a!=(q-1+CH/2)>>CHB){ const u32 c=atomicAdd(H+HFUNDO,1u)+1; if(a<NCH) atomicExch(V+cl*NCH+a,c); } }      // o bloco seguinte e reservado quando o atual chega a metade: ninguem espera por ele
  q=__shfl_sync(~0u,q,ld)+__popc(g&((1u<<LANE)-1)); if(ok){ u32 a=q>>CHB; if(a<NCH){ u32*p=V+cl*NCH+a,c=*p; while(!c) c=atomicOr(p,0u); if(c<=nch) pais[(c-1)*(u64)CH+(q&(CH-1))]=w; } } }
D u64 umpai(const u64*pais,const u32*Vc,u64 i){ return pais[(Vc[i>>CHB]-1)*(u64)CH+(i&(CH-1))]; }
D u64 esp4(u32 b){ return (b*0x0000200040008001ULL)&0x0001000100010001ULL; }        // 4 bits -> 4 campos de 16 bits
#define UNS 0x0001000100010001ULL
#define T40(t,S) t[(S)&15],t[16+(((S)>>4)&15)],t[32+((S)>>8)]
#ifdef PAIS
// ---------- pais: um avo por warp, em laco ate a fila acabar ---------- renumera o avo por grau crescente (gemeos vizinhos) e testa todos os S1 por tabelas parciais
// pai: bits 0-19 avo | 20-30 S1 | 31 empate | 32-43 livres | 44-55 T (grau < s2). Classe: posto*16+livres; posto 0 vai todo para a classe 0. xr: bit 63 = avo com simetria alem de gemeos
KER k_pais(const u64*xs,u64*xr,u16*ln,i64 n,i64 M,const u16*cb,const u32*ci,u64*pais,u32*H,u32*V,i64 nch){
  __shared__ u32 sa_[4][12],sT_[4][40],sC_[4][64]; __shared__ u64 sD_[4][3][40],sP_[4][64]; const int l=LANE,wi=threadIdx.x>>5; u32*sa=sa_[wi],*sT=sT_[wi],*sC=sC_[wi]; u64(*sD)[40]=sD_[wi],*sP=sP_[wi]; u32 prox=0,ate=0,np=0,h0=0;      // sP, sC: roda de 64 pais prontos (h0: inicio, np: quantos); so vao para as filas de 32 em 32
  for(;;){ if(prox==ate){ if(!l) prox=atomicAdd(H+257,4u); prox=__shfl_sync(~0u,prox,0); ate=prox+4; } const u32 id=prox++; if(id>=(u64)n){ if(id>=(u64)n) break; }
    // linhas: cada thread decodifica a sua
    const u64 x=xs[id]&((1ULL<<55)-1); u32 al=0,b[Q],dg[Q],J=0,ch=0; if(l<Q){ al=(u32)(x>>(l*(l-1)/2))&((1u<<l)-1); UR for(int i=1;i<Q;i++) if(i>l) al|=((u32)(x>>(i*(i-1)/2+l))&1)<<i; sa[l]=al; } __syncwarp(); UR for(int j=0;j<Q;j++) b[j]=sa[j]; __syncwarp();
    { u32 c=31; if(l<Q){ UR for(int j=Q-1;j>=0;j--) if((al&~(1u<<j))==(b[j]&~(1u<<l))) c=j; ch=((u32)__popc(al)<<8)|(c<<4)|l; sa[l]=ch; } __syncwarp(); int p=0,dm=0,dn=Q; UR for(int j=0;j<Q;j++){ u32 k=sa[j]; p+=k<ch; int g=k>>8; dm=max(dm,g); dn=min(dn,g); dg[j]=g; } __syncwarp();
#ifdef MINIMO
      int lo=max(max(dm,(int)M-dn-2),(int)M>>1),hi=min(Q,(int)M-1);      // ninguem pode acabar com menos que s2 vizinhos; ganha no maximo dois
#else
      int lo=max(dm,(int)M-KP),hi=min(Q,(int)M>>1);
#endif
      if(lo==dm){ int k=0; UR for(int j=0;j<Q;j++) k+=dg[j]<dm; if(k<dm) lo++; } if(lo>hi) continue;      // um terco dos avos nao gera nada
      // renumera por grau crescente, gemeos vizinhos
      if(l<Q) sa[l]=p; __syncwarp(); u32 r=0; UR for(int j=0;j<Q;j++) r|=((al>>j)&1)<<sa[j]; __syncwarp(); if(l<Q) sa[p]=r|((ch>>8)<<12)|((u32)(c<(u32)l)<<11); __syncwarp(); UR for(int j=0;j<Q;j++){ u32 k=sa[j]; b[j]=k&2047; J|=((k>>11)&1)<<j; dg[j]=k>>12; } __syncwarp();
      const u32 bl=sel(b,l),gl=sel(dg,l); u32 bx[Q]; { u32 q=0; if(l<Q){ UR for(int j=0;j<Q;j++) if(j!=l&&!((bl>>j)&1)&&!(bl&b[j])) q|=1u<<j; sa[l]=q? q|(1u<<l) : 0; } __syncwarp(); UR for(int j=0;j<Q;j++) bx[j]=sa[j]; __syncwarp(); }      // pares sem vizinho comum
      { u32 k=mx(gl+977); _Pragma("unroll 1") for(int t=0;t<4;t++){ if(l<Q) sa[l]=k; __syncwarp(); u32 s=k*3; UR for(int j=0;j<Q;j++) if((bl>>j)&1) s+=sa[j]; k=mx(s); __syncwarp(); } if(l<Q) sa[l]=k; __syncwarp(); bool g=false; if(l<Q) UR for(int j=0;j<Q;j++) if(j<l&&sa[j]==k&&(bl&~(1u<<j))!=(b[j]&~(1u<<l))) g=true; g=__any_sync(~0u,g); __syncwarp();
        if(l<16) ln[16*id+l]=l<Q? (u16)(bl|(gl<<12)) : 0; if(!l){ u64 y=0; UR for(int i=1;i<Q;i++) y|=(u64)(b[i]&((1u<<i)-1))<<(i*(i-1)/2); xr[id]=y|((u64)g<<63); } }
      // vizinhos cobertos por S1 | exigidos pelos que ficam fora: 16+16+8 entradas
      { u32 t=0; UR for(int i=0;i<4;i++) t|= l<16? ((l>>i)&1? b[i]<<12 : bx[i]) : ((l>>i)&1? b[4+i]<<12 : bx[4+i]); sT[l]=t; if(l<8){ t=0; UR for(int i=0;i<Q-8;i++) t|= (l>>i)&1? b[8+i]<<12 : bx[8+i]; sT[32+l]=t; } }
      { int s=0; UR for(int j=0;j<Q;j++) if((bl>>j)&1) s+=(int)(dg[j]*dg[j]); if(l<Q) sa[l]=s; } __syncwarp();      // f de cada vertice no avo
      const u64 SG=0x8000800080008000ULL;
      _Pragma("unroll 1") for(int s1=lo;s1<=hi;s1++){ const int s2=(int)M-s1; int nT=0,n1=0; UR for(int j=0;j<Q;j++){ nT+=(int)dg[j]<s1; n1+=(int)dg[j]==s1-1; } const int rk=nT-s1; if(rk<0) continue; const u32 T=(1u<<nT)-1;
#ifdef MINIMO
        if(s2*(s1+1)<KP) continue; int v2=0,v1=0; UR for(int j=0;j<Q;j++){ v2+=(int)dg[j]<s2-1; v1+=(int)dg[j]<s2; } const u32 V2=(1u<<v2)-1,V1=(1u<<v1)-1;      // s2 vizinhos nao cobrem os outros | V2: precisam entrar nos dois passos; V1: os que nao entram em S1 entram em S2
#endif
        const int q0=nT-n1,w0=s1>dm+1? 3 : q0>>2; u64 bs[3];
        // empates em f: soma por campo de 16 bits, base + parcelas dos que entram em S1. 0x7FFF = empate, bit 15 = algum vertice ganha do novo
        UR for(int w=0;w<3;w++) if(w>=w0){ u64 y=0; UR for(int k=0;k<4;k++){ int q=4*w+k; u32 v=0x1000; if(q<Q&&q>=q0) v=0x7FFF+sa[q<Q?q:0]-(q<nT? 8192 : 0); y|=(u64)v<<(16*k); } bs[w]=y; }
        __syncwarp();
        UR for(int w=0;w<3;w++) if(w>=w0){ UR for(int parte=0;parte<2;parte++) if(!parte||l<8){ u64 t=0; UR for(int i=0;i<4;i++) if((l>>i)&1){ int j= parte? 8+i : (l<16? i : 4+i); u32 bj= parte? (8+i<Q? b[8+i<Q?8+i:0] : 0) : (l<16? b[i] : b[4+i]), g= parte? (8+i<Q? dg[8+i<Q?8+i:0] : 0) : (l<16? dg[i] : dg[4+i]);
              t-=g*g*UNS+(2*g+1)*esp4((~bj>>(4*w))&15); if((j>>2)==w&&j>=q0&&j<nT) t+=(u64)(s1*s1+8192)<<(16*(j&3)); } sD[w][parte? 32+l : l]=t; } }
        __syncwarp();
        u32 A1=(1u<<q0)-1; const u32 c0=ci[nT*16+rk],nc=ci[nT*16+rk+1]-c0;
        _Pragma("unroll 1") for(u32 i0=0;i0<nc;i0+=32){ bool ok=i0+l<nc,tie=false; u32 S=ok? T^cb[c0+i0+l] : 0; const u32 h1=S&15,h2=16+((S>>4)&15),h3=32+(S>>8);
          UR for(int w=0;w<3;w++) if(w>=w0){ u64 p=bs[w]+sD[w][h1]+sD[w][h2]+sD[w][h3]; if(p&SG) ok=false; else if((p+UNS)&SG) tie=true; }
          if((S&J)&~(S<<1)) ok=false; u32 t=sT[h1]|sT[h2]|sT[h3],F=~S&((1u<<Q)-1),un=F&~(t>>12),R2=(t&((1u<<Q)-1))|un|((u32)(un!=0)<<Q);
#ifdef MINIMO
          const u32 T2=R2|V2|(V1&F)|((u32)(s1<s2)<<Q),L=((1u<<KP)-1)&~T2; const int r2=s2-__popc(T2),nl=__popc(L); if((V2&F)||r2<0||r2>nl) ok=false;      // T: os obrigatorios; faltam r2 entre os livres
#else
          const u32 T2= s2>s1? (1u<<KP)-1 : (S&A1)|(T&F); if(R2&~T2) ok=false; u32 L=T2&~R2; int r2=__popc(T2)-s2,nl=__popc(L); if(r2<0||r2>nl) ok=false;
#endif
         
          const u32 mk=__ballot_sync(~0u,ok); if(ok){ const u32 q=(h0+np+__popc(mk&((1u<<l)-1)))&63; sP[q]=id|((u64)S<<20)|((u64)tie<<31)|((u64)L<<32)|((u64)T2<<44); sC[q]=tie? CEMP : r2? r2*16+nl : 0; }
          np+=__popc(mk); if(np>=32){ __syncwarp(); const u64 w=sP[h0+l]; const u32 c=sC[h0+l]; __syncwarp(); h0^=32; np-=32; anexa(true,c,w,H,V,pais,(u32)nch); } }
        __syncwarp(); } } }
  __syncwarp(); const bool ok=(u32)l<np; u64 w=0; u32 c=0; if(ok){ w=sP[(h0+l)&63]; c=sC[(h0+l)&63]; } anexa(ok,c,w,H,V,pais,(u32)nch); }
// pais empatados em grau e f: decide pela cor e devolve os que ficam as suas classes. Warps em laco ate a fila acabar
KER k_desempata(const u16*ln,i64 M,u64*pais,u32*H,u32*V,i64 nch){ if(H[HFUNDO]>(u32)nch) return; const u32 n=H[CEMP]; for(;;){      // fundo esgotado: o motor divide o lote e refaz
    u32 q=0; if(!LANE) q=atomicAdd(H+258,32u); q=__shfl_sync(~0u,q,0); if(q>=n) break; q+=LANE; bool ok=q<n,tie=false; u64 w=0; u32 cl=0;
    if(ok){ w=umpai(pais,V+CEMP*NCH,q); const u16*lp=ln+16*(w&0xFFFFF); u32 a[Q],b[KP],S=(u32)(w>>20)&2047; UR for(int i=0;i<Q;i++) a[i]=lp[i]&2047; int E=empates<Q>(a,S); poe<Q>(a,S,b); int y=decide<KP>(b,E); ok=y>=0; tie=y>0; w=(w&~(1ULL<<31))|((u64)tie<<31); int r2=abs(__popc((u32)(w>>44))-((int)M-__popc(S))); cl= r2? r2*16+__popc((u32)(w>>32)&4095) : 0; }
    anexa(ok,cl,w,H,V,pais,(u32)nch); } }
#endif
// ---------- fatia: |K - C| < H em FP32 comum (sem modulo), todas as combinacoes de cada pai, sem desvios ----------
// base: S2 = T. K(S2 = T menos U) = bs + tr(A_U^-1 B_U), A = I - X, B = X diag(b) X - c z z' - I. Cada folha vira um bit; a ordem das folhas esta na tabela od (motor)
D constexpr int bin(int n,int k){ int r=1; for(int i=0;i<k;i++) r=r*(n-i)/(i+1); return r; }
struct Ms{ u32*w; u32 a; int k; D void poe(float s){ a=__funnelshift_l(__float_as_uint(s),a,1); if(!(++k&31)) w[(k>>5)-1]=a; } D void fim(){ if(k&31) w[k>>5]=a<<(32-(k&31)); } };
#ifdef MINIMO
#define MIN_ true
#else
#define MIN_ false
#endif
D float rcp(float x){ float r; asm("rcp.approx.ftz.f32 %0, %1;":"=f"(r):"f"(x)); return r; }                  // uma instrucao, erro de 1 ulp; a divisao comum gasta sete
template<int NV=V12> D void varredura(float*M){ UR for(int q=0;q<NV;q++){ float v=rcp(M[IXn<NV>(q,q)]),u[NV],f[NV]; UR for(int i=0;i<NV;i++) if(i!=q){ u[i]=M[IXn<NV>(i,q)]; f[i]=u[i]*v; }      // sai M = -inversa
    UR for(int j=0;j<NV;j++) if(j!=q) UR for(int i=0;i<=j;i++) if(i!=q) M[IXn<NV>(i,j)]=fmaf(-f[i],u[j],M[IXn<NV>(i,j)]); UR for(int i=0;i<NV;i++) if(i!=q) M[IXn<NV>(i,q)]=f[i]; M[IXn<NV>(q,q)]=-v; } }
// A, B: triangulos; fora da diagonal B guarda o dobro
#define TESTE(de,nu,e) { float d_=de; ms.poe(fabsf(fmaf(e,d_,nu))-H*d_); }
template<int R,int NL> D void folhas4(const float*A,const float*B,const float e,const float H,Ms&ms);
template<int R,int u> D void nivel(const float*A,const float*B,const float e,const float H,Ms&ms){      // tira u (o maior de U) e segue com os menores
  float iu=rcp(A[IX(u,u)]),bu=B[IX(u,u)],e1=fmaf(bu,iu,e),f[V12],h[V12];
  UR for(int v=0;v<u;v++){ f[v]=A[IX(v,u)]*iu; h[v]=fmaf(-f[v],bu,B[IX(v,u)]); }                    // h = 2(B_uv - f B_uu/2)
  if constexpr(R==3){ float a1[V12],b1[V12]; UR for(int v=0;v<u;v++){ a1[v]=fmaf(-f[v],A[IX(v,u)],A[IX(v,v)]); b1[v]=fmaf(-f[v],h[v],B[IX(v,v)]); }
    UR for(int w=1;w<u;w++) UR for(int v=0;v<w;v++){ float x=fmaf(-f[v],A[IX(w,u)],A[IX(v,w)]),y=fmaf(-f[w],h[v],fmaf(-f[v],h[w],B[IX(v,w)])); TESTE(fmaf(a1[v],a1[w],-x*x),fmaf(-x,y,fmaf(a1[v],b1[w],a1[w]*b1[v])),e1) } }
  else { float A1[78],B1[78]; UR for(int w=0;w<u;w++) UR for(int v=0;v<=w;v++){ A1[IX(v,w)]=fmaf(-f[v],A[IX(w,u)],A[IX(v,w)]); B1[IX(v,w)]= v==w? fmaf(-f[v],h[v],B[IX(v,v)]) : fmaf(-f[w],h[v],fmaf(-f[v],h[w],B[IX(v,w)])); } folhas4<R-1,u>(A1,B1,e1,H,ms); }
  if constexpr(u>R-1) nivel<R,u-1>(A,B,e,H,ms); }
template<int R,int NL> D void folhas4(const float*A,const float*B,const float e,const float H,Ms&ms){
  if constexpr(R==1){ UR for(int w=0;w<NL;w++) TESTE(A[IX(w,w)],B[IX(w,w)],e) }
  else if constexpr(R==2){ UR for(int w=1;w<NL;w++) UR for(int v=0;v<w;v++){ float x=A[IX(v,w)],av=A[IX(v,v)],aw=A[IX(w,w)]; TESTE(fmaf(av,aw,-x*x),fmaf(-x,B[IX(v,w)],fmaf(av,B[IX(w,w)],aw*B[IX(v,v)])),e) } }
  else nivel<R,NL-1>(A,B,e,H,ms); }
// 4 entre 12: o giro i -> i+4 parte as 495 folhas em 165 orbitas de 3 (nenhuma e fixa: 4 nao e multiplo de 3). O codigo visita um representante de cada (pelo menos 2 em {0..3}) e gira as matrizes: um terco do codigo, que assim cabe no cache de instrucoes
#define GIRO(X) { UR for(int i=0;i<4;i++) UR for(int j=i;j<4;j++){ const float x=X[IX(i,j)]; X[IX(i,j)]=X[IX(i+4,j+4)]; X[IX(i+4,j+4)]=X[IX(i+8,j+8)]; X[IX(i+8,j+8)]=x; } UR for(int i=0;i<4;i++) UR for(int j=0;j<4;j++){ const float x=X[IX(i,j+4)]; X[IX(i,j+4)]=X[IX(i+4,j+8)]; X[IX(i+4,j+8)]=X[IX(j,i+8)]; X[IX(j,i+8)]=x; } }
// Arvore sem matrizes intermediarias: so a base (A, B) e os vetores de cada vertice retirado ficam vivos; o par (v,w) e montado na hora do teste. Custa 1 e 2 contas a mais por par e nivel, mas cabe nos registradores
// a parcela do nivel mais fundo entra primeiro: assim nao ha subexpressao comum entre ramos, que o compilador guardaria (e voltariam as matrizes)
template<class T> struct Le{ D float A(int v,int w)const{ const T&t=*(const T*)this; return t.sA(v,w,t.A0(v,w)); } D float B(int v,int w)const{ const T&t=*(const T*)this; return t.sB(v,w,t.B0(v,w)); } D float a(int v)const{ const T&t=*(const T*)this; return t.da(v,t.a0(v)); } D float b(int v)const{ const T&t=*(const T*)this; return t.db(v,t.b0(v)); } };
struct Raiz:Le<Raiz>{ const float*M,*C; D float A0(int v,int w)const{ return M[IX(v,w)]; } D float B0(int v,int w)const{ return C[IX(v,w)]; } D float a0(int v)const{ return M[IX(v,v)]; } D float b0(int v)const{ return C[IX(v,v)]; }
  D float sA(int,int,float x)const{ return x; } D float sB(int,int,float x)const{ return x; } D float da(int,float x)const{ return x; } D float db(int,float x)const{ return x; } };
template<class Pa> struct Sai:Le<Sai<Pa>>{ const Pa&p; float f[V12],h[V12],r[V12],e; D Sai(const Pa&p_):p(p_){} D float A0(int v,int w)const{ return p.A0(v,w); } D float B0(int v,int w)const{ return p.B0(v,w); } D float a0(int v)const{ return p.a0(v); } D float b0(int v)const{ return p.b0(v); }
  D float sA(int v,int w,float x)const{ return p.sA(v,w,fmaf(-f[v],r[w],x)); } D float sB(int v,int w,float x)const{ return p.sB(v,w,fmaf(-f[w],h[v],fmaf(-f[v],h[w],x))); } D float da(int v,float x)const{ return p.da(v,fmaf(-f[v],r[v],x)); } D float db(int v,float x)const{ return p.db(v,fmaf(-f[v],h[v],x)); } };
template<int u,class Pa> D Sai<Pa> tira(const Pa&p,float e0){ Sai<Pa> s(p); const float iu=rcp(p.a(u)),bu=p.b(u); s.e=fmaf(bu,iu,e0); UR for(int v=u+1;v<V12;v++){ s.r[v]=p.A(u,v); s.f[v]=s.r[v]*iu; s.h[v]=fmaf(-s.f[v],bu,p.B(u,v)); } return s; }
// pares (v,w), v0<=v<v1 (sem 'v<=3' se !BX), w>v, w>=w0
template<int v0,int v1,int w0,class Pa> D void pares(const Pa&p,const float e,const float H,Ms&ms){ float a[V12],b[V12]; UR for(int v=v0;v<V12;v++) if(v<v1||v>=w0){ a[v]=p.a(v); b[v]=p.b(v); }
  UR for(int v=v0;v<v1;v++) UR for(int w=v+1;w<V12;w++) if(w>=w0){ const float x=p.A(v,w),y=p.B(v,w); TESTE(fmaf(a[v],a[w],-x*x),fmaf(-x,y,fmaf(a[v],b[w],a[w]*b[v])),e) } }
template<int b,int a,class Pa> D void par_(const Pa&p,const float e1,const float H,Ms&ms){ const Sai<Pa> s=tira<b>(p,e1); pares<(a+b<4&&b<3? b+1 : 4),8,0>(s,s.e,H,ms); }      // a+b<4 e b<3: tambem os trios de {0..3} cujos dois menores sao a e b
// 5 entre 12: 264 orbitas de 3. Representantes com pelo menos 3 em {0..3}, ou 2 em {0..3}, 2 em {4..7} e 1 em {8..11}
template<int u,class Pa> D void trio_(const Pa&p,const float e1,const float H,Ms&ms){ const Sai<Pa> s=tira<u>(p,e1); pares<u+1,(u<4? 11 : 8),(u<4? 4 : 8)>(s,s.e,H,ms); }
template<int b,class Pa> D void dupla_(const Pa&p,const float e1,const float H,Ms&ms){ const Sai<Pa> s=tira<b>(p,e1); if constexpr(b<2) trio_<2>(s,s.e,H,ms); if constexpr(b<3) trio_<3>(s,s.e,H,ms); trio_<4>(s,s.e,H,ms); trio_<5>(s,s.e,H,ms); trio_<6>(s,s.e,H,ms); }
// a ja saiu (p, e1): os demais
template<int R,int a,class Pa> D void resto_(const Pa&p,const float e1,const float H,Ms&ms){ if constexpr(R==4){ par_<a+1,a>(p,e1,H,ms); if constexpr(a<2) par_<a+2,a>(p,e1,H,ms); if constexpr(a<1) par_<a+3,a>(p,e1,H,ms); }
  else { if constexpr(a<1) dupla_<1>(p,e1,H,ms); if constexpr(a<2) dupla_<2>(p,e1,H,ms); dupla_<3>(p,e1,H,ms); } }
template<int R,int a> D void primeiro_(const float*A,const float*B,const float e,const float H,Ms&ms){ Raiz z; z.M=A; z.C=B; const Sai<Raiz> s=tira<a>(z,e); resto_<R,a>(s,s.e,H,ms); }
// regra do grau minimo sem nenhum vizinho obrigatorio: com o vertice novo solto a base e singular, entao o primeiro vizinho u entra em forma fechada
// X0=(L+dd'/mu)^-1, mu=soma dos graus do pai, C=X0 D X0 (fora da diagonal, o dobro), M=-X0. Ligado so em u: X_ij = X0_ij-X0_iu-X0_ju+X0_uu+1 e K0 = k0+al(X0_uu+1); A=I+X, B=X diag(b) X-c z z'+I. Somar uma constante a X0 ou C nao muda nada
struct Bs{ float al,k0,H; };
template<int R,int u,int LIM=V12> D float solto(const float*M,const float*C2,const Bs z,float*A1,float*B1,int de,int ate){ const float ka=1.f-M[IX(u,u)],cu=C2[IX(u,u)]+1.f; float a[V12],y[V12],y2[V12],q[V12];
  UR for(int i=0;i<V12;i++) if(i>=de&&i<ate){ const float x=M[IX(i,u)]; y[i]=x+ka; a[i]=fmaf(.5f,ka,x); q[i]=C2[IX(i,u)]-cu; y2[i]=y[i]*(z.al+z.al); }
  UR for(int j=0;j<V12;j++) if(j>=de&&j<ate) UR for(int i=0;i<=j;i++) if(i>=de&&(i==j||(R>2&&i<LIM))){ A1[IX(i,j)]= i==j? fmaf(2.f,a[i],1.f-M[IX(i,i)]) : a[i]+a[j]-M[IX(i,j)]; B1[IX(i,j)]= i==j? fmaf(z.al*y[i],y[i],C2[IX(i,i)]+1.f-q[i]) : fmaf(y2[i],y[j],C2[IX(i,j)]-q[i]-q[j]); }
  return -fmaf(z.al,ka,z.k0); }
template<int R,int u> D void raizes(const float*M,const float*C2,const Bs z,Ms&ms){ if constexpr(R<3&&u>R-1) raizes<R,u-1>(M,C2,z,ms);      // a ordem das folhas e a de desce() no motor
  if constexpr(R==1) ms.poe(fabsf(fmaf(z.al,1.f-M[IX(u,u)],z.k0))-z.H);
  else if constexpr(R==3){ const float ka=1.f-M[IX(u,u)],cu=C2[IX(u,u)]+1.f,H=z.H,e=-fmaf(z.al,ka,z.k0); float a[V12],y[V12],y2[V12],q[V12],ad[V12],bd[V12];      // cada par na hora: guardar as matrizes nao caberia nos registradores
    UR for(int i=0;i<u;i++){ const float x=M[IX(i,u)]; y[i]=x+ka; a[i]=fmaf(.5f,ka,x); q[i]=C2[IX(i,u)]-cu; y2[i]=y[i]*(z.al+z.al); ad[i]=fmaf(2.f,a[i],1.f-M[IX(i,i)]); bd[i]=fmaf(z.al*y[i],y[i],C2[IX(i,i)]+1.f-q[i]); }
    UR for(int w=1;w<u;w++) UR for(int v=0;v<w;v++){ const float x=a[v]+a[w]-M[IX(v,w)],s=fmaf(y2[v],y[w],C2[IX(v,w)]-q[v]-q[w]); TESTE(fmaf(ad[v],ad[w],-x*x),fmaf(-x,s,fmaf(ad[v],bd[w],ad[w]*bd[v])),e) } }
  else { float A1[78],B1[78]; const float e=solto<R,u>(M,C2,z,A1,B1,0,u); folhas4<R-1,u>(A1,B1,e,z.H,ms); }
  if constexpr(R>2&&u>R-1) raizes<R,u-1>(M,C2,z,ms); }
struct Solto:Le<Solto>{ const float*M,*C; float a_[V12],y[V12],y2[V12],q[V12],al; D float A0(int v,int w)const{ return -M[IX(v,w)]; } D float B0(int v,int w)const{ return C[IX(v,w)]; } D float a0(int v)const{ return 1.f-M[IX(v,v)]; } D float b0(int v)const{ return C[IX(v,v)]+1.f; }
  D float sA(int v,int w,float x)const{ return x+a_[v]+a_[w]; } D float sB(int v,int w,float x)const{ return fmaf(y2[v],y[w],x-q[v]-q[w]); } D float da(int v,float x)const{ return fmaf(2.f,a_[v],x); } D float db(int v,float x)const{ return fmaf(al*y[v],y[v],x-q[v]); } };
template<int R,int a> D void primeiroS_(const float*M,const float*C2,const Bs z,Ms&ms){ Solto s; s.M=M; s.C=C2; s.al=z.al; const float ka=1.f-M[IX(a,a)],cu=C2[IX(a,a)]+1.f; UR for(int i=a+1;i<V12;i++){ const float x=M[IX(a,i)]; s.y[i]=x+ka; s.a_[i]=fmaf(.5f,ka,x); s.q[i]=C2[IX(a,i)]-cu; s.y2[i]=s.y[i]*(z.al+z.al); } resto_<R,a>(s,-fmaf(z.al,ka,z.k0),z.H,ms); }
// posto 5 sem obrigatorios: a base fica "aterrada" no primeiro vizinho u. Fora da diagonal A=X+1 e G=2C+2, na diagonal X+2 e C+2, com a linha de u constante (1, 2, 2, 2); y = sqrt(2 al)(X0_uu-X0_iu+1); B = G + y y'.
// trocar de u para v e uma soma de linha e coluna, no lugar: 144 valores vivos em vez de 156 mais os vetores de u, e um nivel a menos nos pares
struct Terra:Le<Terra>{ float X[78],G[78],y[V12],ka,sg; D float A0(int v,int w)const{ return X[IX(v,w)]; } D float B0(int v,int w)const{ return G[IX(v,w)]; } D float a0(int v)const{ return X[IX(v,v)]; } D float b0(int v)const{ return G[IX(v,v)]; }
  D float sA(int,int,float x)const{ return x; } D float sB(int v,int w,float x)const{ return fmaf(y[v],y[w],x); } D float da(int,float x)const{ return x; } D float db(int v,float x)const{ return fmaf(.5f*y[v],y[v],x); }
  template<int u> D void fixa(){ UR for(int i=0;i<V12;i++) if(i!=u){ X[IX(i,u)]=1.f; G[IX(i,u)]=2.f; } X[IX(u,u)]=2.f; G[IX(u,u)]=2.f; y[u]=sg; }
  template<int v> D void muda(){ const float xv=X[IX(v,v)],gv=G[IX(v,v)],yv=y[v]; float s[V12],q[V12]; ka=ka+xv-2.f*yv/sg; UR for(int i=0;i<V12;i++) if(i!=v){ const float x=X[IX(i,v)]; s[i]=fmaf(-.5f,xv,x); q[i]=G[IX(i,v)]-gv; y[i]=fmaf(sg,xv-x,y[i]-yv); }
    UR for(int i=0;i<V12;i++) UR for(int j=i;j<V12;j++) if(i!=v&&j!=v){ X[IX(i,j)]= i==j? fmaf(-2.f,s[i],X[IX(i,i)]) : X[IX(i,j)]-s[i]-s[j]; G[IX(i,j)]= i==j? G[IX(i,i)]-q[i] : G[IX(i,j)]-q[i]-q[j]; } fixa<v>(); } };
template<int a> D void quinto_(Terra&t,const Bs z,Ms&ms){ t.muda<a>(); resto_<5,a>(t,-fmaf(z.al,t.ka,z.k0),z.H,ms); }
struct Pf{ float c,C,H,M2; };                                                     // 1/(2m), centro, meia largura com a folga, 2m

#ifdef VELHO
template<int R,int NL> D void fatia4(const u16*ln,const u64*pais,const u32*Vc,i64 i0,const u64*pm,const u16*od,i64 n,const Pf z_,u64*out,u32*cnt,i64 cap,u32*cc){
  constexpr int NC=bin(NL,R),NW=(NC+31)/32; TIDW u32 mw[NW]; u64 w=0,pe=0; u32 T=0; int nk=0;
  if(ok){ w=umpai(pais,Vc,i0+id); u32 S1=(u32)(w>>20)&2047,L=(u32)(w>>32)&4095; T=(u32)(w>>44)&4095; pe=pm[L]; float M[78],d[V12],b[V12];
    { u32 r[V12],bt[V12]; const u16*l=ln+16*(w&0xFFFFF); UR for(int i=0;i<V12;i++){ int p=(int)(pe>>(4*i))&15; bt[i]=1u<<p; u32 x=l[p],s=(S1>>p)&1; r[i]= p==Q? S1 : (x&2047)|(s<<Q); int g= p==Q? __popc(S1) : (int)((x>>12)+s); d[i]=g; b[i]=g+((T&bt[i])!=0); M[IX(i,i)]= p>Q? 1.f : b[i]; }
      UR for(int i=0;i<V12;i++) UR for(int j=i+1;j<V12;j++) M[IX(i,j)]=(r[i]&bt[j])? -1.f : 0.f; }
    varredura<>(M); float z[V12],t=0,g=0; UR for(int i=0;i<V12;i++){ float s=0; UR for(int j=0;j<V12;j++) s=fmaf(-M[IX(i,j)],d[j],s); z[i]=s; t=fmaf(-M[IX(i,i)],b[i],t); g=fmaf(b[i],s+1.f,g); }
    const float e0=fmaf(-(g-(float)R),z_.c,t+((float)R-z_.C)),H=z_.H; Ms ms{mw,0,0};
    if constexpr(R==0) ms.poe(fabsf(e0)-H);
    else { float A[78],B[78]; UR for(int u=0;u<NL;u++){ float Y[V12],Z=z[u]*z_.c; UR for(int i=0;i<V12;i++) Y[i]=b[i]*M[IX(i,u)]; UR for(int v=(R==1?u:0);v<=u;v++){ float s=fmaf(-z[v],Z, u==v? -1.f : 0.f); UR for(int i=0;i<V12;i++) s=fmaf(Y[i],M[IX(i,v)],s); B[IX(v,u)]= u==v? s : s+s; A[IX(v,u)]= u==v? M[IX(v,u)]+1.f : M[IX(v,u)]; } }
      folhas4<R,NL>(A,B,e0,H,ms); }
    ms.fim(); UR for(int i=0;i<NW;i++) nk+=__popc(mw[i]); }
  u32 q=reserva(cnt,nk,cc); int j=0; u32 m=nk? mw[0]:0; for(int i=0;i<nk;i++){ while(!m) m=mw[++j]; int b=__clz(m); m&=~(0x80000000u>>b); u32 U=0; for(u32 x=od[32*j+b];x;x&=x-1) U|=1u<<((pe>>(4*(__ffs(x)-1)))&15); if(q+i<cap) out[q+i]=(w&0x7FFFFFFFull)|((u64)(T^U)<<31)|(((w>>31)&1)<<43); } }
#else
// monta M = diag(b) - adjacencia com os livres na frente. O vertice Q (o ultimo do pai, linha S1) e o ultimo do seu grupo: so pode estar em NL-1 ou em Q. FIX: ordem natural, sem permutar
template<int R,int NL> D void monta(const u16*ln,u64 w,u32 S1,u64 pe,float s2,u32 T,float*M,float*d,float*b){ constexpr bool FIX=R==0||NL==KP; constexpr int q1=FIX?Q:NL-1; const u32 av=32*((u32)w&0xFFFFF); u32 r[V12],bt[V12]; u64 t[3];
  if(FIX){ const u64*lp=(const u64*)((const char*)ln+av); t[0]=lp[0]; t[1]=lp[1]; t[2]=lp[2]; } const u32 pl=(u32)pe,ph=(u32)(pe>>32);
  UR for(int i=0;i<V12;i++){ const bool tq= FIX? i==Q : i==q1||i==Q; const u32 p= FIX? i : (i<8? pl>>(4*i) : ph>>(4*(i-8)))&15; bt[i]=1u<<p; const bool eq=tq&&p==Q,fora=Q<11&&(FIX? i>Q : i>Q);      // enchimento (so nas ordens menores) fica depois de Q
    u32 x= FIX? (i<Q? (i&1? (u32)(t[i>>2]>>(32*((i>>1)&1)))>>16 : (u32)(t[i>>2]>>(32*((i>>1)&1)))&0xFFFF) : 0) : *(const u16*)((const char*)ln+(av+2*p)); float g=fmaf(__uint_as_float((x&0xF000)|0x4B000000),0x1p-12f,-2048.f)+((S1&bt[i])? 1.f : 0.f);
    if(tq){ x=eq? S1 : x; g=eq? (float)__popc(S1) : g; } r[i]=x; d[i]=fora? 0.f : g; b[i]=fora? 0.f : MIN_? (NL>=Q&&R>0? g : g+(FIX? (float)((T>>i)&1) : i<NL? 0.f : 1.f)) : fminf(g,s2-1.f)+1.f; M[IX(i,i)]=fora? 1.f : b[i]; }      // b = grau + (grau < s2); na regra do minimo, grau + (obrigatorio)
  UR for(int i=0;i<V12;i++) UR for(int j=i+1;j<V12;j++){ const u32 v= i==q1&&j==Q? (r[i]&bt[j])|(r[j]&bt[i]) : j==q1||j==Q? r[j]&bt[i] : r[i]&bt[j]; M[IX(i,j)]= Q<11&&j>Q? 0.f : v? -1.f : 0.f; } }
// folhas de A, B em bits; GI: tres giros (voltas e sempre 3; o compilador nao sabe e assim nao desenrola)
template<int R,int NL,bool GI> D int folheia(float*A,float*B,const float e0,const float H,u32*mw){ int nk=0;
  if constexpr(GI){ if(NL<12){ UR for(int v=0;v<NL;v++) A[IX(v,NL)]=B[IX(v,NL)]=0.f; A[IX(11,11)]=1.f; B[IX(11,11)]=1e30f; }
    constexpr int PW=R==4? 6 : 9; const int voltas= H>0.f? 3 : 2; _Pragma("unroll 1") for(int g=0;g<voltas;g++){ u32 p[PW]; Ms ms{p,0,0}; primeiro_<R,0>(A,B,e0,H,ms); primeiro_<R,1>(A,B,e0,H,ms); primeiro_<R,2>(A,B,e0,H,ms); ms.fim(); UR for(int i=0;i<PW;i++){ mw[PW*g+i]=p[i]; nk+=__popc(p[i]); } GIRO(A) GIRO(B) } }
  else { constexpr int NW=(bin(NL,R)+31)/32; Ms ms{mw,0,0}; folhas4<R,NL>(A,B,e0,H,ms); ms.fim(); UR for(int i=0;i<NW;i++) nk+=__popc(mw[i]); } return nk; }
// selecionado: bits 0-19 avo | 20-30 S1 | 31-42 S2 | 43 empate do pai | 44 empate do filho
template<int R,int NL> D void fatia4(const u16*ln,const u64*pais,const u32*Vc,i64 i0,const u64*pm,const u16*od,i64 n,const Pf z_,u64*out,u32*cnt,i64 cap,u32*cc){
  constexpr bool GI=(R==4&&NL>=11)||(R==5&&NL==12); constexpr int NC=bin(NL,R),NW=GI? (R==4? 18 : 27) : (NC+31)/32; constexpr bool FIX=R==0||NL==KP; TIDW u32 mw[NW]; u64 w=0,pe=0; u32 T=0; int nk=0;      // GI: tres giros de 6 ou 9 palavras; com 11 livres o 12o entra com B enorme e nunca passa
  if(ok){ w=umpai(pais,Vc,i0+id); const u32 S1=(u32)(w>>20)&2047,L=(u32)(w>>32)&4095; T=(u32)(w>>44)&4095; if(!FIX) pe=pm[L]; const float nT=(float)__popc(T); float M[78],d[V12],b[V12]; monta<R,NL>(ln,w,S1,pe,nT-(float)R,T,M,d,b);
    if constexpr(MIN_&&R>0&&NL>=Q){ constexpr int GR_=R+KP-NL; const float mu=z_.M2-(float)(2*GR_),im=rcp(mu),al=mu*fmaf(-mu,z_.c,1.f); UR for(int i=0;i<V12;i++){ const float x=d[i]*im; UR for(int j=i;j<V12;j++) M[IX(i,j)]=fmaf(x,d[j],M[IX(i,j)]); }
      varredura<>(M); float t=0,C2[78]; UR for(int i=0;i<V12;i++) t=fmaf(-M[IX(i,i)],d[i],t); UR for(int u=0;u<KP;u++){ float Y[V12]; UR for(int i=0;i<V12;i++) Y[i]=d[i]*M[IX(i,u)]; UR for(int v=0;v<=u;v++){ float s=0; UR for(int i=0;i<V12;i++) s=fmaf(Y[i],M[IX(i,v)],s); C2[IX(v,u)]= u==v? s : s+s; } }
      const Bs z{al,fmaf(-z_.c,mu+mu+(float)GR_,fmaf(-al,im,t+((float)(GR_-1)-z_.C))),z_.H};
      if constexpr(NL<KP){ float A[78],B[78]; const float e0=solto<R+1,NL>(M,C2,z,A,B,0,NL); nk=folheia<R,NL,GI>(A,B,e0,z_.H,mw); }      // um so obrigatorio (na posicao NL): e o primeiro vizinho. Pendurar o novo nele e inverter perderia precisao
      else if constexpr(GI&&R==5){ Terra t; t.sg=sqrtf(2.f*al); { const float x=M[IX(10,10)],c=C2[IX(10,10)]; float s[V12],q[V12]; t.ka=1.f-x; UR for(int i=0;i<V12;i++) if(i!=10){ s[i]=fmaf(.5f,x,-M[IX(i,10)]); q[i]=C2[IX(i,10)]-c; t.y[i]=t.sg*(1.f-x+M[IX(i,10)]); }
          UR for(int i=0;i<V12;i++) UR for(int j=i;j<V12;j++) if(i!=10&&j!=10){ t.X[IX(i,j)]= i==j? 2.f-M[IX(i,i)]-2.f*s[i] : 1.f-M[IX(i,j)]-s[i]-s[j]; t.G[IX(i,j)]= i==j? C2[IX(i,i)]-q[i]+2.f : C2[IX(i,j)]-q[i]-q[j]+2.f; } t.template fixa<10>(); }      // depois do giro a linha constante (2) volta para o lugar 10
        const int voltas= z.H>0.f? 3 : 2; _Pragma("unroll 1") for(int g=0;g<voltas;g++){ u32 p[9]; Ms ms{p,0,0}; quinto_<0>(t,z,ms); quinto_<1>(t,z,ms); quinto_<2>(t,z,ms); ms.fim(); UR for(int i=0;i<9;i++){ mw[9*g+i]=p[i]; nk+=__popc(p[i]); } GIRO(t.X) GIRO(t.G) UR for(int i=0;i<4;i++){ const float x=t.y[i]; t.y[i]=t.y[i+4]; t.y[i+4]=t.y[i+8]; t.y[i+8]=x; } } }
      else if constexpr(GI){ if(NL<12){ UR for(int v=0;v<NL;v++) C2[IX(v,11)]=0.f; C2[IX(11,11)]=1e30f; } constexpr int PW=R==4? 6 : 9; const int voltas= z.H>0.f? 3 : 2; _Pragma("unroll 1") for(int g=0;g<voltas;g++){ u32 p[PW]; Ms ms{p,0,0}; primeiroS_<R,0>(M,C2,z,ms); primeiroS_<R,1>(M,C2,z,ms); primeiroS_<R,2>(M,C2,z,ms); ms.fim(); UR for(int i=0;i<PW;i++){ mw[PW*g+i]=p[i]; nk+=__popc(p[i]); } GIRO(M) GIRO(C2) } }
      else { Ms ms{mw,0,0}; raizes<R,NL-1>(M,C2,z,ms); ms.fim(); UR for(int i=0;i<NW;i++) nk+=__popc(mw[i]); } }
    else { constexpr float RS= MIN_? -(float)R : (float)R; varredura<>(M); float z[V12],t=0,g=z_.M2-nT+2.f*RS; UR for(int i=0;i<V12;i++){ float s=0; UR for(int j=0;j<V12;j++) s=fmaf(-M[IX(i,j)],d[j],s); z[i]=s; t=fmaf(-M[IX(i,i)],b[i],t); g=fmaf(b[i],s,g); }      // soma dos b = 2(m-s2)+|T|
    const float e_=fmaf(-(g-RS),z_.c,t+((float)R-z_.C)),e0= MIN_? -e_ : e_,H=z_.H;
    if constexpr(R==0){ Ms ms{mw,0,0}; ms.poe(fabsf(e0)-H); ms.fim(); }
    else { float A[78],B[78]; UR for(int u=0;u<NL;u++){ float Y[V12],Z=z[u]*z_.c; UR for(int i=0;i<V12;i++) Y[i]=b[i]*M[IX(i,u)]; UR for(int v=(R==1?u:0);v<=u;v++){ float s=fmaf(-z[v],Z, u==v? (MIN_? 1.f : -1.f) : 0.f); UR for(int i=0;i<V12;i++) s=fmaf(Y[i],M[IX(i,v)],s); B[IX(v,u)]= u==v? s : s+s; A[IX(v,u)]= MIN_? (u==v? 1.f-M[IX(v,u)] : -M[IX(v,u)]) : u==v? M[IX(v,u)]+1.f : M[IX(v,u)]; } }
      nk=folheia<R,NL,GI>(A,B,e0,H,mw); }
    if constexpr(R==0) nk+=__popc(mw[0]); } }
  u32 q=reserva(cnt,nk,cc); int j=0; u32 m=nk? mw[0]:0; for(int i=0;i<nk;i++){ while(!m) m=mw[++j]; int b=__clz(m); m&=~(0x80000000u>>b); u32 U=0; if(FIX) U=od[32*j+b]; else for(u32 x=od[32*j+b];x;x&=x-1) U|=1u<<((pe>>(4*(__ffs(x)-1)))&15); if(q+i<cap) out[q+i]=(w&0x7FFFFFFFull)|((u64)(T^U)<<31)|(((w>>31)&1)<<43); } }
#endif
#ifdef POSTO
#define FT(R,NL) KER k_f##R##_##NL(const u16*ln,const u64*pais,const u32*Vc,i64 i0,const u64*pm,const u16*od,i64 n,Pf z,u64*out,u32*cnt,i64 cap,u32*cc){ fatia4<R,NL>(ln,pais,Vc,i0,pm,od,n,z,out,cnt,cap,cc); }
#if POSTO==0
FT(0,0) FT(1,1) FT(1,2) FT(1,3) FT(1,4) FT(1,5) FT(1,6) FT(1,7) FT(1,8) FT(1,9) FT(1,10) FT(1,11) FT(1,12)
#elif POSTO==2
FT(2,2) FT(2,3) FT(2,4) FT(2,5) FT(2,6) FT(2,7) FT(2,8) FT(2,9) FT(2,10) FT(2,11) FT(2,12)
#elif POSTO==3
FT(3,3) FT(3,4) FT(3,5) FT(3,6) FT(3,7) FT(3,8) FT(3,9) FT(3,10) FT(3,11) FT(3,12)
#elif POSTO==4
FT(4,4) FT(4,5) FT(4,6) FT(4,7) FT(4,8) FT(4,9) FT(4,10) FT(4,11) FT(4,12)
#elif POSTO==5
FT(5,5) FT(5,6) FT(5,7) FT(5,8) FT(5,9) FT(5,10) FT(5,11) FT(5,12)
#elif POSTO==6
FT(6,6) FT(6,7) FT(6,8) FT(6,9) FT(6,10) FT(6,11) FT(6,12)
#endif
#endif
#if !defined(POSTO)&&!defined(PAIS)
// ---------- selecionados ----------
D float kreal(const u32*b,u32 S,float c){ float M[78],g_[V12]; UR for(int i=0;i<V12;i++){ g_[i]= i<KP? (float)(__popc(b[i])+((S>>i)&1)) : 0.f; M[IX(i,i)]= i<KP? g_[i] : 1.f; UR for(int j=i+1;j<V12;j++) M[IX(i,j)]= i<KP&&((b[i]>>j)&1)? -1.f : 0.f; }
  varredura<>(M); float t=0,g=0; UR for(int i=0;i<V12;i++){ float s=0; UR for(int j=0;j<V12;j++) s=fmaf(-M[IX(i,j)],g_[j],s); t=fmaf(-M[IX(i,i)],g_[i],t); g=fmaf(g_[i],s,g); } return fmaf(-g,c,t); }
#ifndef CHAVE
// classes sem nucleo proprio (posto alto): abre todas as folhas e filtra pelo K direto
KER k_abre(const u64*pais,const u32*Vc,i64 i0,i64 n,i64 s2d,u64*out,u32*cnt,i64 cap){ TID u64 w=umpai(pais,Vc,i0+id); u32 L=(u32)(w>>32)&4095,T=(u32)(w>>44)&4095; u8 pos[12]; int nl=0; for(u32 y=L;y;y&=y-1) pos[nl++]=__ffs(y)-1; int r=abs(__popc(T)-((int)s2d-__popc((u32)(w>>20)&2047)));
  u32 nc=1; for(int k=0;k<r;k++) nc=nc*(nl-k)/(k+1); u32 q=atomicAdd(cnt,nc); if(q+(u64)nc>(u64)cap) return; u32 c=(1u<<r)-1; for(u32 i=0;i<nc;i++){ u32 U=0; for(u32 x=c;x;x&=x-1) U|=1u<<pos[__ffs(x)-1]; out[q+i]=(w&0x7FFFFFFFull)|((u64)(T^U)<<31)|(((w>>31)&1)<<43); if(c){ u32 b=c&-c,g=c+b; c=g|(((g^c)>>2)/b); } } }
KER k_dentro(const u16*ln,const u64*F,i64 n,const u32*pn,i64 cap,const Pf z,u64*F0,u32*cnt,u32*cc){ LAC u32 a=0; PARA(id){ bool ok=id<nc; u64 w=0; if(ok){ w=F[id]; u32 b[KP]; linha(ln,w,b); ok=fabsf(kreal(b,(u32)(w>>31)&4095,z.c)-z.C)<z.H; } u32 q=um(cnt,ok); a+=ok; if(ok&&q<cap) F0[q]=w; } if(a) atomicAdd(cc,a); }
// a fila de selecionados pode estourar: vale o que veio dos lancamentos completos que couberam (um por classe, em ordem crescente; cc = quantos cada classe pos). cnt[0] = quantos valem, cnt[11] = primeira classe que ficou de fora
KER k_corta(u32*cnt,const u32*cc,i64 cap){ if(blockIdx.x||threadIdx.x) return; u64 s=0; u32 c=0; for(;c<256;c++){ if(s+cc[c]>(u64)cap) break; s+=cc[c]; } cnt[0]=(u32)s; cnt[11]=c; }
KER k_barato(const u16*ln,const u64*F0,i64 n,const u32*pn,i64 cap,u64*F1,u32*cnt){ LAC PARA(id){ bool ok=id<nc; u64 w=0; if(ok){ w=F0[id]; u32 b[KP],S=(u32)(w>>31)&4095; linha(ln,w,b); UR for(int i=0;i<KP;i++) if(!((S>>i)&1)&&!(b[i]&S)) ok=false;      // quem nao e vizinho do novo precisa de vizinho comum
    if(ok){ int e=empates<KP>(b,S); if(e<0) ok=false; else w|=(u64)(e!=0)<<44; } } u32 q=um(cnt,ok); if(ok) F1[q]=w; } }
#endif
struct Pk{ float p[4],ip[4],c[4]; };                                               // primos, inversos e 1/(2m) mod cada um
#define MORTO (~0ULL)
#define CHV ((1ULL<<48)-1)
#define NUC (1ULL<<62)                                                             // K direto no intervalo proprio da fatia: conta na soma dos grafos
D u64 emb(u64 x){ x^=x>>30; x*=0xBF58476D1CE4E5B9ULL; x^=x>>27; x*=0x94D049BB133111EBULL; return x^(x>>31); }
D void somaw(u64*tot,u64 k,u64 s){ for(int h=16;h;h>>=1){ k+=__shfl_down_sync(~0u,k,h); s+=__shfl_down_sync(~0u,s,h); } if(!LANE&&k){ atomicAdd(tot,k); atomicAdd(tot+1,s); } }      // soma no warp (thread 0)
// K do filho mod z.p: inversa 12x12 da laplaciana sem o vertice novo. V>0: outra tentativa, com o vertice V-1 da diagonal somado de 1 e desfeito por posto 1 (muda os pivos e separa K infinito de caso incerto)
template<bool V> D float kdir(const u32*b,u32 S,float c2m,const float*ti,const Pr z,int v0){
  auto rd=[&](float s){ return ::rd(s,z); }; float M[78],g_[V12]; UR for(int i=0;i<V12;i++){ int x=V?(i+v0)%V12:i; u32 r=x<KP?b[x]:0; g_[i]= x<KP? (float)(__popc(r)+((S>>x)&1)) : 0.f; M[IX(i,i)]=(x<KP? g_[i] : 1.f)+(V&&i==0? 1.f : 0.f); UR for(int j=i+1;j<V12;j++) M[IX(i,j)]=((r>>(V?(j+v0)%V12:j))&1)? -1.f : 0.f; }
  bloco4<0,true>(M,ti,z); bloco4<4,false>(M,ti,z); bloco4<8,false>(M,ti,z); float t=0,g=0,z0=0; UR for(int i=0;i<V12;i++){ float s=0; UR for(int j=0;j<V12;j++) s=fmaf(-M[IX(i,j)],g_[j],s); s=rd(s); if(!i) z0=s; t=fmaf(-M[IX(i,i)],g_[i],t); g=fmaf(g_[i],s,g); }
  float k=rd(rd(t)-rd(g)*c2m); if(!V) return k; float nu=rd(-rd(z0*z0)*c2m); UR for(int i=0;i<V12;i++) nu=rd(fmaf(rd(M[IX(i,0)]*g_[i]),M[IX(i,0)],nu)); float s=k+nu*ti_(ti,rd(1.f+M[IX(0,0)])); return fabsf(s)==INFI? s : rd(s); }
// chave em duas etapas: os 4 vertices de menor grau saem por inteiros exatos, uma vez para todos os primos; sobra uma inversa 8x8 por primo
// M=[[A,-b'],[-b,R]], dt=det A, G=b adj(A), S=dt R-G b', T=G diag(d) G', y=dt d2+G d1: K = (k0 + tr((T+dt^2 diag d2) S^-1) - c(k1 + y'S^-1 y))/dt, k0=tr(diag(d1) adj), k1=d1'adj d1
// limites_chave.py percorre todos os casos: dt<=19773, G<=2197, T<2^28; com os 4 graus <=7, T<7.4e6, exato em FP32 (GR=false); senao T vai em inteiro, partido em 4096 h + l
#define V8 8
#define IY(i,j) IXn<V8>(i,j)
template<bool GR> struct Et{ float S[36],T[36],L[GR?36:1],y[8],d2[8],dt,k0,k1; };
template<bool GR> D bool etapa1(const u16*ln,u64 w,Et<GR>&e){ u64 t[3]; { const u16*l=ln+16*(w&0xFFFFF); const u64*lp=(const u64*)l; t[0]=lp[0]; t[1]=lp[1]; t[2]=lp[2]; } const u32 S1=(u32)(w>>20)&2047,S2=(u32)(w>>31)&4095; u32 b[V12]; float d[V12];
  UR for(int i=0;i<V12;i++){ if(i<Q){ u32 x=(u32)(t[i>>2]>>(16*(i&3)))&0xFFFF,s=(S1>>i)&1; b[i]=(x&2047)|(s<<Q); d[i]=(float)((x>>12)+s+((S2>>i)&1)); } else { b[i]= i==Q? S1 : 0; d[i]= i==Q? (float)(__popc(S1)+((S2>>Q)&1)) : 0.f; } }
  if(!GR&&(d[0]>7.f||d[1]>7.f||d[2]>7.f||d[3]>7.f)) return false;
  auto lig=[&](int i,int j){ return ((b[i]>>j)&1)? 1.f : 0.f; }; const float a00=d[0],a11=d[1],a22=d[2],a33=d[3],a01=-lig(0,1),a02=-lig(0,2),a03=-lig(0,3),a12=-lig(1,2),a13=-lig(1,3),a23=-lig(2,3);
  const float s0=fmaf(a00,a11,-a01*a01),s1=fmaf(a00,a12,-a01*a02),s2=fmaf(a00,a13,-a01*a03),s3=fmaf(a01,a12,-a11*a02),s4=fmaf(a01,a13,-a11*a03),s5=fmaf(a02,a13,-a12*a03);
  const float c5=fmaf(a22,a33,-a23*a23),c4=fmaf(a12,a33,-a13*a23),c3=fmaf(a12,a23,-a13*a22),c2=fmaf(a02,a33,-a03*a23),c1=fmaf(a02,a23,-a03*a22),c0=fmaf(a02,a13,-a03*a12);
  e.dt=fmaf(s0,c5,fmaf(-s1,c4,fmaf(s2,c3,fmaf(s3,c2,fmaf(-s4,c1,s5*c0))))); float J[4][4];
  J[0][0]=fmaf(a11,c5,fmaf(-a12,c4,a13*c3)); J[0][1]=fmaf(-a01,c5,fmaf(a02,c4,-a03*c3)); J[0][2]=fmaf(a13,s5,fmaf(-a23,s4,a33*s3)); J[0][3]=fmaf(-a12,s5,fmaf(a22,s4,-a23*s3));
  J[1][1]=fmaf(a00,c5,fmaf(-a02,c2,a03*c1)); J[1][2]=fmaf(-a03,s5,fmaf(a23,s2,-a33*s1)); J[1][3]=fmaf(a02,s5,fmaf(-a22,s2,a23*s1)); J[2][2]=fmaf(a03,s4,fmaf(-a13,s2,a33*s0)); J[2][3]=fmaf(-a02,s4,fmaf(a12,s2,-a23*s0)); J[3][3]=fmaf(a02,s3,fmaf(-a12,s1,a22*s0));
  UR for(int i=0;i<4;i++) UR for(int j=0;j<i;j++) J[i][j]=J[j][i];
  float f[4][8],G[8][4],Gd[8][4]; UR for(int k=0;k<4;k++) UR for(int i=0;i<8;i++) f[k][i]=lig(k,i+4);
  UR for(int i=0;i<8;i++){ e.d2[i]=d[i+4]; float y=e.dt*d[i+4]; UR for(int j=0;j<4;j++){ float s=f[0][i]*J[0][j]; UR for(int k=1;k<4;k++) s=fmaf(f[k][i],J[k][j],s); G[i][j]=s; Gd[i][j]=s*d[j]; y+=Gd[i][j]; } e.y[i]=y; }
  UR for(int i=0;i<8;i++) UR for(int j=i;j<8;j++){ float s= i==j? (i+4<KP? e.dt*d[i+4] : e.dt) : (((b[i+4]>>(j+4))&1)? -e.dt : 0.f); UR for(int k=0;k<4;k++) s=fmaf(-G[i][k],f[k][j],s); e.S[IY(i,j)]=s; }
  if constexpr(GR){ int a[8][4],g[8][4]; UR for(int i=0;i<8;i++) UR for(int j=0;j<4;j++){ a[i][j]=(int)Gd[i][j]; g[i][j]=(int)G[i][j]; } UR for(int i=0;i<8;i++) UR for(int j=i;j<8;j++){ int s=0; UR for(int k=0;k<4;k++) s+=a[i][k]*g[j][k]; e.T[IY(i,j)]=(float)(s>>12); e.L[IY(i,j)]=(float)(s&4095); } }
  else UR for(int i=0;i<8;i++) UR for(int j=i;j<8;j++){ float s=0; UR for(int k=0;k<4;k++) s=fmaf(Gd[i][k],G[j][k],s); e.T[IY(i,j)]=s; }
  float k0=0,k1=0; UR for(int i=0;i<4;i++){ k0=fmaf(d[i],J[i][i],k0); float s=0; UR for(int j=0;j<4;j++) s=fmaf(J[i][j],d[j],s); k1=fmaf(s,d[i],k1); } e.k0=k0; e.k1=k1; return true; }
// tr(T S^-1) - c y'S^-1 y = tr((T - c y y') S^-1): um traco so
template<bool GR> D float kmod(const Et<GR>&e,float c2m,const float*ti,const Pr z){ auto rd=[&](float s){ return ::rd(s,z); }; float M[36],y[V8],cy[V8]; UR for(int i=0;i<36;i++) M[i]=rd(e.S[i]); const float dt=rd(e.dt),dq=rd(dt*dt),r12=4096.f-z.p;
  bloco4<0,false,V8>(M,ti,z); bloco4<4,false,V8>(M,ti,z); float t=0,f=0; int n=0;      // M = -S^-1
  UR for(int i=0;i<V8;i++){ y[i]=rd(e.y[i]); cy[i]=rd(-c2m*y[i]); }
  auto tp=[&](int i,int j){ const int x=IY(i,j); float s=fmaf(cy[i],y[j],GR? fmaf(e.T[x],r12,e.L[GR?x:0]) : e.T[x]); if(i==j) s=fmaf(dq,e.d2[i],s); return rd(s); };
  UR for(int i=0;i<V8;i++) UR for(int j=i+1;j<V8;j++){ f=fmaf(tp(i,j),M[IY(i,j)],f); if((++n&3)==0) f=rd(f); }
  UR for(int i=0;i<V8;i++){ t=fmaf(tp(i,i),M[IY(i,i)],t); if((i&3)==3) t=rd(t); }
  return rd(rd(fmaf(-c2m,rd(e.k1),e.k0-(t+f+f)))*ti_(ti,dt)); }
// o mesmo K em FP32 comum: confere a fatia e diz a que passada o grafo pertence
// so fmaf explicitos: o compilador nao tem o que fundir, e as duas variantes dao o mesmo valor bit a bit
template<bool GR> D float kfp(const Et<GR>&e,float c){ const float v=rcp(e.dt),v2=v*v,cv=-c*v2; float M[36],t=0,f=0; UR for(int i=0;i<36;i++) M[i]=e.S[i]*v; varredura<V8>(M); auto T=[&](int i,int j){ const int x=IY(i,j); return GR? fmaf(e.T[x],4096.f,e.L[GR?x:0]) : e.T[x]; };
  UR for(int i=0;i<V8;i++){ const float w=cv*e.y[i]; t=fmaf(fmaf(w,e.y[i],fmaf(T(i,i),v2,e.d2[i])),M[IY(i,i)],t); UR for(int j=i+1;j<V8;j++) f=fmaf(fmaf(w,e.y[j],T(i,j)*v2),M[IY(i,j)],f); }
  return fmaf(fmaf(-c,e.k1,e.k0),v,-fmaf(2.f,f,t)); }
#define NUCW (1ULL<<45)                                                            // marca provisoria em F1; vai para o bit NUC da chave
// real!=0: marca quem tem o K direto em [lo,hi) e acusa em mau[2] quem cai fora da folga dobrada. falha (cnt[0]): pivo nulo; alto (cnt[1]): grau acima de 7, refeito por k_chaveG
template<bool GR> D void chave_(const u16*ln,u64*F1,const u32*lista,i64 n,const u32*pn,i64 cap,const float*tis,const Pk z,const Pf y_,float lo,float hi,i64 real,u64*ch,u32*falha,u32*alto,u32*cnt,u64*tot,u32*mau){ LAC u64 k0=0,s0=0,k1=0,s1=0; const float fo=2*(y_.H-(hi-lo)*.5f);
  PARA(id){ bool ok=id<nc,nan=false,gr=false; u64 c=0; u32 i=(u32)id; Et<GR> e; if(ok&&lista) i=lista[id]; if(ok&&!etapa1<GR>(ln,F1[i],e)) gr=true; const bool vai=ok&&!gr; if(vai){ if(real){ float k=kfp<GR>(e,y_.c); if(k>=lo&&k<hi) c=NUC; else if(k<lo-fo||k>hi+fo) atomicAdd(mau+2,1u); }
      _Pragma("unroll 1") for(int j=0;j<4;j++){ const Pr y{z.p[j],z.ip[j]}; float k=kmod<GR>(e,z.c[j],tis+2048*j,y); if(k!=k) nan=true; c|=(u64)(u32)((int)k+2048)<<(12*j); } if(nan&&(c&NUC)) F1[i]|=NUCW; ch[i]=nan?MORTO:c; }
    u32 q=um(cnt,nan); if(nan) falha[q]=i; if constexpr(!GR){ q=um(cnt+1,gr); if(gr) alto[q]=i; } if(vai&&!nan){ const u64 h=emb(c&CHV); k0++; s0+=h; if(c&NUC){ k1++; s1+=h; } } }
  somaw(tot,k0,s0); if(real) somaw(tot+4,k1,s1); }
#define KCH(nome,GR) KER nome(const u16*ln,u64*F1,const u32*lista,i64 n,const u32*pn,i64 cap,const float*tis,Pk z,Pf y,float lo,float hi,i64 real,u64*ch,u32*falha,u32*alto,u32*cnt,u64*tot,u32*mau){ chave_<GR>(ln,F1,lista,n,pn,cap,tis,z,y,lo,hi,real,ch,falha,alto,cnt,tot,mau); }
#ifdef CHAVE
KCH(k_chave,false)
#else
KCH(k_chaveG,true)
#ifdef TESTE
KER k_chaveV(const u16*ln,const u64*F1,i64 n,const u32*lista,const float*tis,Pk z,u64*ch,u32*falha,u32*cnt,i64 cf,u64*tot){ TIDW u32 i=(u32)id; bool nan=false; u64 c=0; if(ok){ u64 w=F1[id]; u32 b[KP],S=(u32)(w>>31)&4095; linha(ln,w,b);
    _Pragma("unroll 1") for(int j=0;j<4;j++){ const Pr y{z.p[j],z.ip[j]}; float k=kdir<false>(b,S,z.c[j],tis+2048*j,y,0); if(k!=k) nan=true; c|=(u64)(u32)((int)k+2048)<<(12*j); } ch[i]=nan?MORTO:c; } u32 q=um(cnt,nan); if(nan&&q<cf) falha[q]=i; if(tot) somaw(tot,ok&&!nan,ok&&!nan?emb(c):0); }
#endif
KER k_chave2(const u16*ln,const u64*F1,i64 n,const u32*pn,i64 cap,const u32*lista,i64 v,const float*tis,Pk z,u64*ch,u32*falha,u32*cnt,u64*tot){ LAC u64 k0=0,s0=0,k1=0,s1=0; PARA(id){ const bool ok=id<nc; bool nan=false; u32 i=0; if(ok){ i=lista[id]; u64 c=0,w=F1[i]; const u64 nu=w&NUCW?NUC:0; u32 b[KP],S=(u32)(w>>31)&4095; linha(ln,w,b);      // infinito vira codigo 0
    _Pragma("unroll 1") for(int j=0;j<4;j++){ const Pr y{z.p[j],z.ip[j]}; float k=kdir<true>(b,S,z.c[j],tis+2048*j,y,(int)v); if(k!=k) nan=true; c|=(u64)(fabsf(k)==INFI? 0u : (u32)((int)k+2048))<<(12*j); } ch[i]=nan?MORTO:c|nu; if(!nan){ const u64 h=emb(c); k0++; s0+=h; if(nu){ k1++; s1+=h; } } } u32 q=um(cnt,nan); if(nan) falha[q]=i; } somaw(tot,k0,s0); somaw(tot+4,k1,s1); }
D u32 pot(u64 a,u32 e,u32 p){ u64 r=1; a%=p; for(;e;e>>=1){ if(e&1) r=r*a%p; a=a*a%p; } return (u32)r; }
// K = (2m*tau*t - tau*g)/(2m*tau) com numerador e tau inteiros: tau < P sai exato mod P; o numerador sai mod P e o multiplo de P que falta, de dupla precisao. Residuos sao funcao do racional K. confere!=0: so compara com ch
KER k_exato(const u16*ln,const u64*F1,const u32*lista,i64 n,const u32*pn,i64 cap,i64 m,const u32*pr,u64*ch,u32*mau,u64*tot,i64 confere){ LAC if(confere&&nc>(u64)confere) nc=confere; for(u64 id=id0;id<nc;id+=n){      // confere: so os primeiros
  u32 i_=lista?lista[id]:(u32)id; u64 w=F1[i_]; u32 b[KP],e[N]; linha(ln,w,b); poe<KP>(b,(u32)(w>>31)&4095,e); u64 X[KP][KP]; double Y[KP][KP]; for(int i=0;i<KP;i++) for(int j=0;j<KP;j++){ int v=i==j? __popc(e[i]) : -(int)((e[i]>>j)&1); X[i][j]=v<0? P-1 : v; Y[i][j]=v; }
  u64 tau=1; for(int q=0;q<KP;q++){ tau=mul(tau,X[q][q]); u64 v=inv(X[q][q]); double y=1/Y[q][q]; X[q][q]=1; Y[q][q]=1; for(int j=0;j<KP;j++){ X[q][j]=mul(X[q][j],v); Y[q][j]*=y; }      // Gauss-Jordan; os menores principais sao < P e nao nulos
    for(int i=0;i<KP;i++) if(i!=q){ u64 f=P-X[i][q]; double z=Y[i][q]; X[i][q]=0; Y[i][q]=0; for(int j=0;j<KP;j++){ Ac s(X[i][j]); s.ma(f,X[q][j]); X[i][j]=s.r(); Y[i][j]-=z*Y[q][j]; } } }
  Ac tt,g; double td=0,gd=0; for(int i=0;i<KP;i++){ u32 bi=__popc(e[i]); tt.ma(X[i][i],bi); td+=Y[i][i]*bi; for(int j=0;j<KP;j++){ g.ma(X[i][j],bi*__popc(e[j])); gd+=Y[i][j]*(double)(bi*__popc(e[j])); } }
  u64 nm=mul(tau,sub(mul(2*m,tt.r()),g.r())); double x=(double)tau*(2.0*m*td-gd), k=(x-(double)nm)/(double)P; i64 kk=(i64)floor(k+.5); if(fabs(k-(double)kk)>.01||kk<0||kk>1000) atomicAdd(mau,1u);
  u64 c=0; for(int j=0;j<4;j++){ u32 p=pr[j]; u64 num=nm+(u64)kk*P,den=tau; while(den%p==0&&num%p==0){ den/=p; num/=p; } u64 r=0; if(den%p){ int y=(int)((num%p)*pot((den%p)*(u64)(2*m)%p,p-2,p)%p); if(y>(int)(p/2)) y-=p; r=y+2048; } c|=r<<(12*j); }
  if(confere){ if(ch[i_]!=MORTO&&(ch[i_]&CHV)!=c) atomicAdd(mau+1,1u); continue; } ch[i_]=c|(w&NUCW?NUC:0); atomicAdd(tot,1ULL); atomicAdd(tot+1,emb(c)); if(w&NUCW){ atomicAdd(tot+4,1ULL); atomicAdd(tot+5,emb(c)); } } }
KER k_histo(const u16*ln,const u64*F1,const u64*ch,i64 n,const u32*pn,i64 cap,const Pf z,u32*H,i64 nb){ LAC for(u64 id=id0;id<nc;id+=n) if(ch[id]!=MORTO){ u64 w=F1[id]; u32 b[KP]; linha(ln,w,b); float k=(kreal(b,(u32)(w>>31)&4095,z.c)-z.C)*z.H; atomicAdd(H+(k<0? 0 : k>=(float)nb? nb-1 : (i64)k),1u); } }      // H: caixas por unidade de K
// repeticoes. Cores iguais em lados opostos de S2: a_i=+cor (em S2) ou -cor, escala exata (potencia de 2, senao a fusao de multiplicacao e soma esconde o zero); soma zero denuncia
KER k_canon(const u16*ln,const u64*xr,const u64*F1,const u64*ch,i64 n,const u32*pn,i64 cap,u32*L0,u32*L1,u32*cnt){ LAC PARA(id){ bool e=false,s=false; if(id<nc&&ch[id]!=MORTO){ u64 w=F1[id]; u32 b[KP],S=(u32)(w>>31)&4095; linha(ln,w,b); e=(w>>43)&3; float J[KP*KP],d[KP],c[KP]; matriz<KP>(b,J,d); cor<KP>(J,d,c); float a[KP]; UR for(int i=0;i<KP;i++) a[i]=((S>>i)&1)? c[i]*0x1p-12f : -c[i]*0x1p-12f;
    UR for(int i=1;i<KP;i++){ float p=1; UR for(int j=0;j<i;j++) p*=a[i]+a[j]; s|=p==0; } s|=(bool)(xr[w&0xFFFFF]>>63); }
  u32 q=um(cnt,e); if(e) L0[q]=(u32)id; q=um(cnt+1,s); if(s) L1[q]=(u32)id; } }
KER k_empate(const u16*ln,const u64*F1,u64*ch,const u32*L0,i64 n,const u32*pn,i64 cap,u32*L2,u32*cnt){ LAC PARA(id){ u32 i=0; bool r=false; if(id<nc){ i=L0[id]; u64 w=F1[i]; r=(w>>43)&1; if((w>>44)&1){ u32 b[KP],e[N],S=(u32)(w>>31)&4095; linha(ln,w,b); int E=empates<KP>(b,S); poe<KP>(b,S,e); int y=decide<N>(e,E); if(y<0){ ch[i]=MORTO; r=false; } else r|=y>0; } } u32 q=um(cnt,r); if(r) L2[q]=i; } }
KER k_lento(const u16*ln,const u64*F1,u64*ch,const u32*L0,i64 n,const u32*pn,i64 cap){ LAC for(u64 id=id0;id<nc;id+=n){ u32 i=L0[id]; u64 w=F1[i]; u32 b[KP],e[N],a[Q]; linha(ln,w,b); u32 S1=(u32)(w>>20)&2047,S2=(u32)(w>>31)&4095; bool v=true; if((w>>44)&1){ poe<KP>(b,S2,e); int y=decide<N>(e,empates<KP>(b,S2)); v=!y||lento<KP>(b,S2,y); }
  if(v&&((w>>43)&1)){ for(int j=0;j<Q;j++) a[j]=b[j]&((1u<<Q)-1); int y=decide<KP>(b,empates<Q>(a,S1)); v=!y||lento<Q>(a,S1,y); } if(!v) ch[i]=MORTO; } }
template<int k> D int gemeos(const u32*b,const u32*c,u32 S){ bool r=false,s=false; UR for(int i=0;i<k;i++) UR for(int j=i+1;j<k;j++) if(c[i]==c[j]&&(((S>>i)^(S>>j))&1)){ if((b[i]&~(1u<<j))==(b[j]&~(1u<<i))) r|=(S>>j)&1; else s=true; } return r? -1 : s; }      // -1 repetido, 0 minimo, 1 procurar
KER k_gemeos(const u16*ln,const u64*xr,const u64*F1,u64*ch,const u32*L1,i64 n,const u32*pn,i64 cap,u32*L2,u32*cnt){ LAC PARA(id){ u32 i=0; bool r=false; if(id<nc){ i=L1[id]; u64 w=F1[i]; if(ch[i]!=MORTO){ u32 b[KP],c[KP]; linha(ln,w,b); cores<KP>(b,c); int y=gemeos<KP>(b,c,(u32)(w>>31)&4095); if(y<0) ch[i]=MORTO; else r=y>0||(xr[w&0xFFFFF]>>63); } } u32 q=um(cnt,r); if(r) L2[q]=i; } }
template<int k> D bool orbita(const u32*b,u32 S){ u32 c[k]; cores<k>(b,c); int y=gemeos<k>(b,c,S); if(y<=0) return !y; u8 G[48*k]; int ng=automorfismos<k>(b,c,G); return minimo<k>(S,G,ng); }
KER k_autom(const u16*ln,const u64*xr,const u64*F1,u64*ch,const u32*L1,i64 n,const u32*pn,i64 cap){ LAC for(u64 id=id0;id<nc;id+=n){ u32 i=L1[id]; if(ch[i]==MORTO) continue; u64 w=F1[i]; u32 a[Q],b[KP]; linha(ln,w,b); bool v=orbita<KP>(b,(u32)(w>>31)&4095); if(v&&(xr[w&0xFFFFF]>>63)){ for(int j=0;j<Q;j++) a[j]=b[j]&((1u<<Q)-1); v=orbita<Q>(a,(u32)(w>>20)&2047); } if(!v) ch[i]=MORTO; } }
// ---------- filtro ---------- palavra de 64 bits e k bits por chave num so atomico: a segunda de duas chaves iguais sempre ve os bits acesos, entao nunca ha falso negativo
D u64 pal(u64 h,u64 W){ return __umul64hi(h,W); }
D u64 masc(u64 h,int k){ u64 v=0; u32 x=(u32)h; for(;k;k--){ v|=1ULL<<(x&63); x>>=6; } return v; }
D bool tem(const u64*B,u64 e,int s,u64 W,int k){ u64 h=emb(e+s),v=masc(h,k); return (B[pal(h,W)]&v)==v; }
D bool marca(u64*A,u64 e,int s,u64 W,int k){ u64 h=emb(e+s),v=masc(h,k); return (atomicOr(A+pal(h,W),v)&v)==v; }
#define KA1 4
#define KB1 5
#define KA2 4
#define KB2 5
struct Fi{ u64*A,*B1,*B2; u64 WA,W1,W2; i64 nf; };                                 // nf: filtros prontos
// poucas threads em laco: enquanto esperam a memoria, sobra lugar na placa para os calculos dos outros operarios
KER k_passa(const u64*F1,const u64*ch,i64 n,const u32*pn,i64 cap,Fi f,u64*F2,u64*c2,u32*cnt){ LAC PARA(i){ bool ok=i<nc; u64 c=0; if(ok){ c=ch[i]; ok=c!=MORTO; } if(ok){ u64 e=emb(c&CHV); ok=tem(f.B1,e,2,f.W1,KB1)&&(f.nf<2||tem(f.B2,e,4,f.W2,KB2)); } u32 q=um(cnt,ok); if(ok){ F2[q]=F1[i]; c2[q]=c; } } }
KER k_filtra(const u64*ch,i64 n,const u32*pn,i64 cap,Fi f,u64*tot){ LAC u64 k=0,a=0; for(u64 i=id0;i<nc;i+=n) if(ch[i]!=MORTO){ k++; a+=(ch[i]>>62)&1; u64 e=emb(ch[i]&CHV); if(f.nf){ if(marca(f.A,e,3,f.WA,KA2)) marca(f.B2,e,4,f.W2,KB2); } else if(marca(f.A,e,1,f.WA,KA1)) marca(f.B1,e,2,f.W1,KB1); } if(k) atomicAdd(tot+2,k); if(a) atomicAdd(tot+3,a); }      // tot: 2 postos no filtro, 3 no intervalo proprio
D u32 h9(u64 c){ return (u32)(emb((c&CHV)+9)>>55); }
KER k_itens(const u32*os,i64 n,u64*F1){ TID u32 v=os[id]; F1[id]=id|((u64)((v>>12)&2047)<<20)|((u64)(v&4095)<<31); }      // lista final: volta ao formato de selecionado (avo = posicao no bloco)
KER k_h9(const u32*os,const u64*ch,i64 n,u32*mau){ TID if(h9(ch[id])!=os[id]>>23) atomicAdd(mau+3,1u); }
KER k_junta(u64*K,const u64*ch,i64 n){ TID K[id]=emb(K[id])+(ch[id]&CHV)*0x9E3779B97F4A7C15ULL; }      // K e chave num so numero
KER k_volta(const u64*ox,const u32*os,const u64*F2,i64 n,u64*ox2,u32*os2){ TID u32 i=F2[id]&0xFFFFF; ox2[id]=ox[i]; os2[id]=os[i]; }
KER k_guarda(const u64*xr,const u64*F1,const u64*ch,i64 n,const u32*pn,i64 cap,u64*ox,u32*os,i64 capl,u32*cnt){ LAC PARA(id){ bool ok=id<nc; u64 c=0; if(ok){ c=ch[id]; ok=c!=MORTO; } u32 q=um(cnt,ok); if(ok&&q<capl){ u64 w=F1[id]; ox[q]=xr[w&0xFFFFF]&((1ULL<<55)-1); os[q]=(h9(c)<<23)|((u32)(w>>20)&2047)<<12|((u32)(w>>31)&4095); } else if(ok) cnt[1]=1; } }
// para cada par (i, primeiro) da lista: bit 0 = i no intervalo proprio da fatia, bit 1 = primeiro no intervalo proprio
KER k_pnuc(const u64*ox,const u32*os,const u64*par,i64 n,const Pf z,float lo,float hi,u32*out){ TID u64 w=par[id]; u32 r=0; _Pragma("unroll 1") for(int t=0;t<2;t++){ u32 i=t? (u32)w : (u32)(w>>32); u32 a[Q],s=os[i]; linhas(ox[i],a); alignas(8) u16 l[16]={0}; for(int k=0;k<Q;k++) l[k]=(u16)(a[k]|(__popc(a[k])<<12)); Et<true> e; etapa1<true>(l,((u64)((s>>12)&2047)<<20)|((u64)(s&4095)<<31),e); float k=kfp<true>(e,z.c); if(k>=lo&&k<hi) r|=1u<<t; } out[id]=r; }
// ---------- D1: retirar uma aresta e atualizacao de posto 1 da inversa ----------
D void neto(u64 x,u32 s,u32*e){ u32 a[Q],b[KP]; linhas(x,a); poe<Q>(a,(s>>12)&2047,b); poe<KP>(b,s&4095,e); }
KER k_D1(const u64*ox,const u32*os,i64*ok,i64 n,i64 iV,i64 iV2,i64*oh,u32*cnt){ TID       // iV=1/(2m), iV2=1/(2m-2). h = D1 ^ K*c, como na CPU
  u32 e[N]; neto(ox[id],os[id],e); u64 X[KP][KP],y[KP]; int b[KP]; for(int i=0;i<KP;i++){ b[i]=__popc(e[i]); for(int j=0;j<KP;j++) X[i][j]=((e[i]>>j)&1)?P-1:0; X[i][i]=b[i]; }
  inversa<KP>(X); Ac t0,g0; for(int i=0;i<KP;i++){ Ac s; for(int j=0;j<KP;j++) s.ma(X[i][j],b[j]); y[i]=s.r(); t0.ma(X[i][i],b[i]); g0.ma(y[i],b[i]); }
  u64 t=t0.r(), g=g0.r(); u64 K=sub(t,mul(g,iV)); ok[id]=K; 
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
KER k_difere(const u64*par,i64 n,const u64*h,u64*out,i64 cap,u32*cnt){ TID u64 w=par[id]; if(h[w>>32]!=h[(u32)w]){ u32 q=atomicAdd(cnt,1u); if(q<cap) out[q]=w; } }      // pares de K igual e chave diferente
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
#endif
#endif
