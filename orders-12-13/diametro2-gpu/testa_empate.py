"""Controle positivo: o par de Whitney de ordem 12 (K e D1 iguais, nao isomorfos) precisa ser acusado, e uma copia renomeada, descartada."""
import random; from busca_gpu import *
sys.path.insert(0, str(AQUI/'cpu')); from nucleo13 import *
M0 = [(0,4),(0,6),(0,9),(2,6),(2,8),(4,8),(4,9)]; cop = [tuple(x if x > 7 else x+1 for x in e) for e in M0]; Pz = [(x, 10+i) for i in range(2) for x in (8, 9)]; sw = {8: 9, 9: 8}; par = [M0+c+Pz for c in (cop, [tuple(sw.get(x, x) for x in e) for e in cop])]
R = random.Random(3)
def cod(E):                                              # (x de ordem 10, S1<<12 | S)
    a = [0]*12
    for u, v in E: a[u] |= 1 << v; a[v] |= 1 << u
    return sum(1 << (i*(i-1)//2+j) for i in range(10) for j in range(i) if a[i] >> j & 1), ((a[10] & 1023) << 12) | (a[11] & 2047)
def ren(E): p = R.sample(range(12), 12); return [(p[u], p[v]) for u, v in E]
s = Motor(12, '.', vram=5e8); m = len(par[0]); casos = {'par': [par[0], par[1]], 'par + 3 copias': [par[0], par[1], ren(par[0]), ren(par[1]), ren(par[1])], 'so copias': [par[0], ren(par[0]), ren(par[0])]}
for nome, gs in casos.items():
    g = [cod(E) for E in gs]; X = np.array([v[0] for v in g], np.uint64); S = np.array([v[1] for v in g], np.uint32); e = np.zeros(12, np.int64); a = np.zeros(12, np.int64); b = np.zeros(12, np.int64); W = np.zeros((2, 12, 13), np.int64); K = []
    for x, r in zip(X, S): neto(np.int64(x), np.int64(r), 10, a, b, e); K.append(kgeral(e, 12, W))
    res = dict(empates_K=0, repetidos=0); emp = []; base = 3*s.M//4; ox, os_ = fatia(s.ar, base, 100, np.uint64), fatia(s.ar, base+800, 100, np.uint32); ox.poe(X); os_.poe(((np.array(K) & 511) << 23 | S).astype(np.uint32)); s.fecha(m, len(g), ox, os_, res, emp); assert not res.pop('pontes')
    d = D1(X.astype(np.int64), S.astype(np.int64), 10) ^ (np.array(K)*0x2545F4914F6CDD1D); quer = (len(g), len(g)-len({'par': 2, 'par + 3 copias': 2, 'so copias': 1}[nome]*'x'), 0 if nome == 'so copias' else 2); tem = (res['empates_K'], res['repetidos'], len(emp)); print(nome, '| (empates K, repetidos, empates D1) =', tem, 'esperado', quer); assert tem == quer and all(z[0] == d[0] for z in emp)
print('PASS: empate real acusado, copias descartadas, D1 da GPU igual ao da CPU')
