"""Controle positivo do fechamento: o par de Whitney de ordem 12 (K e D1 iguais, nao isomorfos) precisa ser acusado, e copias renomeadas, descartadas. Uso: python testa_empate4.py"""
import random; from motor4 import *
sys.path.insert(0, str(AQUI/'cpu')); from nucleo13 import neto, kgeral, D1
M0 = [(0,4),(0,6),(0,9),(2,6),(2,8),(4,8),(4,9)]; cop = [tuple(x if x > 7 else x+1 for x in e) for e in M0]; Pz = [(x, 10+i) for i in range(2) for x in (8, 9)]; sw = {8: 9, 9: 8}; par = [M0+c+Pz for c in (cop, [tuple(sw.get(x, x) for x in e) for e in cop])]
R = random.Random(3)
def cod(E):
    a = [0]*12
    for u, v in E: a[u] |= 1 << v; a[v] |= 1 << u
    return sum(1 << (i*(i-1)//2+j) for i in range(10) for j in range(i) if a[i] >> j & 1), ((a[10] & 1023) << 12) | (a[11] & 2047)
def ren(E): p = R.sample(range(12), 12); return [(p[u], p[v]) for u, v in E]
def h9(c):
    x = ((c & ((1 << 48)-1))+9) & (2**64-1); x ^= x >> 30; x = x*0xBF58476D1CE4E5B9 % 2**64; x ^= x >> 27; x = x*0x94D049BB133111EB % 2**64; return (x ^ (x >> 31)) >> 55
s = Motor(12, sys.argv[1] if len(sys.argv) > 1 else '.', vram=5e8, ops=1); o = s.op[0]; m = len(par[0]); s.prepara(m, f32(5.), f32(1000.))
enche = [ren([(i, (i+1) % 12) for i in range(12)]+[(0, 3+k), (1, 5+k), (2, 7+k), (4, 9), (6, 10), (8, 11)][:m-12]) for k in range(3)]      # outros grafos com as mesmas arestas
casos = {'par': ([par[0], par[1]], 2, 0, 2), 'par + 3 copias': ([par[0], par[1], ren(par[0]), ren(par[1]), ren(par[1])], 5, 3, 2), 'so copias': ([par[0], ren(par[0]), ren(par[0])], 3, 2, 0), 'par entre outros': (enche[:1]+[par[1]]+enche[1:2]+[par[0]], 2, 0, 2)}
for nome, (gs, ek, rep, ed) in casos.items():
    assert all(len({frozenset(e) for e in E}) == m for E in gs); g = [cod(E) for E in gs]; X = np.array([v[0] for v in g], np.uint64); S = np.array([v[1] for v in g], np.uint32); n = len(g); W = s.M//8; ini = W//2; ox, os_ = des(s.ar, ini), des(s.ar, ini+1000, np.dtype(np.uint32)); ox.poe(X); os_.poe(S)
    o._r('k_itens', n, os_, n, o.F1); o._r('k_linhas', n, ox, o.ln, n); o.chaves(n); c = o.ch.le(n); assert (c != np.uint64(2**64-1)).all(); os_.poe(np.array([h9(int(k)) << 23 | int(z) for k, z in zip(c, S)], np.uint32)); o.mau.zera()
    res = dict(empates_K=0, repetidos=0, pontes=0); emp = []; s.fecha(ox, os_, n, ini, res, emp); e = np.zeros(12, np.int64); a = np.zeros(12, np.int64); b = np.zeros(12, np.int64); V = np.zeros((2, 12, 13), np.int64); K = []
    for x, r in zip(X, S): neto(np.int64(x), np.int64(r), 10, a, b, e); K.append(kgeral(e, 12, V))
    d = D1(X.astype(np.int64), S.astype(np.int64), 10) ^ (np.array(K)*0x2545F4914F6CDD1D); ox.poe(X); os_.poe(S); ka, kb = des(s.ar, 0, np.dtype(np.int64)), des(s.ar, 1000, np.dtype(np.int64)); o._r('k_D1', n, ox, os_, ka, n, pow(2*m, -1, P), pow(2*m-2, -1, P), kb, o.cnt); assert (kb.le(n) == d).all() and (ka.le(n) == np.array(K)).all(), 'K ou D1 diferente da CPU'; tem = (res['empates_K'], res['repetidos'], len(emp)); print(nome, '| (empates de K, repetidos, empates de D1) =', tem, 'esperado', (ek, rep, ed)); assert tem == (ek, rep, ed)
print('PASS: empate real acusado, copias descartadas, D1 da placa igual ao da CPU')
