"""O Numba 0.66 (LLVM otimizado) erra mix(pop(x)+977)? O erro depende do rotulo do vertice? Usa a copia em cpu/.
Um invariante errado mas igual para vertices equivalentes nao causa omissoes; um que dependa do rotulo causaria."""
import os, sys, random; os.environ['K12_THREADS'] = '1'; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cpu'))
from nucleo13 import *
import numba, llvmlite, llvmlite.binding as ll
W = lambda z: (z+2**63) % 2**64-2**63
def mx(x): x = W((x ^ (x >> 31))*0x3C79AC492BA7B653); x = W((x ^ (x >> 29))*0x1C69B3F74AC4AE35); return x ^ (x >> 32)
print('numba', numba.__version__, 'llvmlite', llvmlite.__version__, 'LLVM', ll.llvm_version_info, 'cpu', ll.get_host_cpu_name(), 'OPT', numba.config.OPT)
def py_cores(A, n, rod, raizv=None):
    p = [mx(bin(v).count('1')+(5381 if i == raizv else 977)) for i, v in enumerate(A)]
    for _ in range(rod): p = [mx(W(p[i]*3+sum(p[j] for j in range(n) if A[i] >> j & 1))) for i in range(n)]
    return p
R = random.Random(5); c = np.zeros(16, np.int64); t = np.zeros(16, np.int64)
# 1) primeira cor em funcao do grau e da posicao
tab = {}
for _ in range(4000):
    n = R.choice((9, 10, 11, 12, 13)); a = np.array([R.getrandbits(n) for _ in range(n)]+[0]*(16-n), np.int64); cores(a, n, 0, c, t)
    for i in range(n): tab.setdefault(bin(int(a[i])).count('1'), {}).setdefault(int(c[i]), set()).add((n, i))
print('cores, rodada 0: valores diferentes por grau:', {g: len(v) for g, v in sorted(tab.items())}, '| corretos:', sum(set(v) == {mx(g+977)} for g, v in tab.items()), 'de', len(tab), '| graus distinguidos:', len({x for v in tab.values() for x in v}))
# 2) invariancia por isomorfismo de cores e raiz; igualdade com a definicao
ruim = [0]*4; T = 3000
for _ in range(T):
    n = R.choice((9, 10, 11, 12, 13)); q = R.choice((.4, .6, .7, .85)); A = [0]*n
    for i in range(n):
        for j in range(i):
            if R.random() < q: A[i] |= 1 << j; A[j] |= 1 << i
    pi = R.sample(range(n), n); B = [0]*n
    for i in range(n): B[pi[i]] = sum(1 << pi[j] for j in range(n) if A[i] >> j & 1)
    a = np.array(A+[0]*3, np.int64); b = np.array(B+[0]*3, np.int64)
    cores(a, n, 3, c, t); ca = c[:n].tolist(); cores(b, n, 3, c, t); cb = c[:n].tolist(); ruim[0] += any(ca[i] != cb[pi[i]] for i in range(n)); ruim[1] += ca != py_cores(A, n, 3)
    ra = [int(raiz(a, n, v, c, t)) for v in range(n)]; rb = [int(raiz(b, n, v, c, t)) for v in range(n)]; ruim[2] += any(ra[i] != rb[pi[i]] for i in range(n))
    def rz(v): p = py_cores(A, n, 4, v); return mx(W(sum(mx(W(x+7)) for x in p)+11*p[v]))
    ruim[3] += ra != [rz(v) for v in range(n)]
print(f'em {T} grafos renomeados: cores depende do rotulo {ruim[0]}, raiz depende do rotulo {ruim[2]}; diferente da definicao: cores {ruim[1]}, raiz {ruim[3]}')
