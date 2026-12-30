"""CUDA por ctypes: nvcuda.dll (driver) + NVRTC (a que vier com o torch, ou $NVRTC). Nao importa o torch."""
import ctypes as C, os, sys, glob, hashlib, importlib.util
import numpy as np
from pathlib import Path
AQUI = Path(__file__).resolve().parent
def _nvrtc():
    if os.environ.get('NVRTC'): return os.environ['NVRTC']
    s = importlib.util.find_spec('torch'); d = Path(s.origin).parent/'lib' if s else None
    f = sorted(glob.glob(str(d/'nvrtc64_*.dll'))+glob.glob(str(d/'libnvrtc*.so*'))+glob.glob(str(d.parent.parent/'nvidia/cuda_nvrtc/lib/libnvrtc.so*'))) if d else []
    f = [x for x in f if 'builtins' not in x]; assert f, 'NVRTC nao encontrada: defina NVRTC'
    return f[0]
WIN = sys.platform == 'win32'
cu = C.WinDLL('nvcuda.dll') if WIN else C.CDLL('libcuda.so.1')
V, U64, I32 = C.c_void_p, C.c_uint64, C.c_int
def ck(r, o=''):
    if r: s = C.c_char_p(); cu.cuGetErrorString(r, C.byref(s)); raise RuntimeError(f'CUDA {o}: {r} {s.value}')
class GPU:
    def __init__(s, i=0):
        ck(cu.cuInit(0)); s.dev = I32(); ck(cu.cuDeviceGet(C.byref(s.dev), i)); s.ctx = V(); ck(cu.cuCtxCreate_v2(C.byref(s.ctx), 4, s.dev))      # 4: espera bloqueante, nao gasta CPU
        n = C.create_string_buffer(100); cu.cuDeviceGetName(n, 100, s.dev); s.nome = n.value.decode(); a = I32(); b = I32(); cu.cuDeviceGetAttribute(C.byref(a), 75, s.dev); cu.cuDeviceGetAttribute(C.byref(b), 76, s.dev); s.arq = a.value*10+b.value; s.q = V(0)
    def compila(s, fonte, **defs):
        ops = [f'-arch=compute_{min(s.arq, 90)}', '-std=c++17', '-default-device']+[f'-D{k}={v}' for k, v in defs.items()]; h = hashlib.sha256((fonte+'|'.join(ops)).encode()).hexdigest()[:20]; arq = AQUI/'cache'/f'{h}.cubin'
        if not arq.exists():
            p = _nvrtc(); 
            if WIN: os.add_dll_directory(os.path.dirname(p))
            rt = C.CDLL(p); g = V(); assert not rt.nvrtcCreateProgram(C.byref(g), fonte.encode(), b'k.cu', 0, None, None)
            ops[0] = f'-arch=sm_{min(s.arq, 90)}'; r = rt.nvrtcCompileProgram(g, len(ops), (C.c_char_p*len(ops))(*[o.encode() for o in ops])); n = C.c_size_t(); rt.nvrtcGetProgramLogSize(g, C.byref(n)); l = C.create_string_buffer(n.value+1); rt.nvrtcGetProgramLog(g, l)
            if r: raise RuntimeError(l.value.decode())
            rt.nvrtcGetCUBINSize(g, C.byref(n)); b = C.create_string_buffer(n.value); rt.nvrtcGetCUBIN(g, b); arq.parent.mkdir(exist_ok=True); arq.write_bytes(b.raw)
        m = V(); d = arq.read_bytes(); ck(cu.cuModuleLoadData(C.byref(m), d), 'modulo'); return Mod(s, m)
    def aloca(s, n, t=np.int64): return Buf(s, int(n), np.dtype(t))
    def poe(s, x): b = Buf(s, len(x), x.dtype); b.poe(x); return b
    def sinc(s): ck(cu.cuCtxSynchronize(), 'sinc')
    def livre(s): a = C.c_size_t(); b = C.c_size_t(); cu.cuMemGetInfo_v2(C.byref(a), C.byref(b)); return a.value
class Buf:
    def __init__(s, g, n, t): s.n, s.t, s.p = n, t, U64(); ck(cu.cuMemAlloc_v2(C.byref(s.p), C.c_size_t(max(1, n)*t.itemsize)), f'memoria {n*t.itemsize/1e6:.0f} MB')
    def poe(s, x, i=0): x = np.ascontiguousarray(x, s.t); assert i+len(x) <= s.n; len(x) and ck(cu.cuMemcpyHtoD_v2(U64(s.p.value+i*s.t.itemsize), x.ctypes.data_as(V), C.c_size_t(x.nbytes)), 'HtoD')
    def le(s, n=None, i=0, em=None):
        n = s.n-i if n is None else int(n); assert i+n <= s.n; x = np.empty(n, s.t) if em is None else em[:n]
        if n: ck(cu.cuMemcpyDtoH_v2(x.ctypes.data_as(V), U64(s.p.value+i*s.t.itemsize), C.c_size_t(n*s.t.itemsize)), 'DtoH')
        return x
    def zera(s): ck(cu.cuMemsetD8_v2(s.p, C.c_ubyte(0), C.c_size_t(s.n*s.t.itemsize)))
    def solta(s):
        if s.p.value: cu.cuMemFree_v2(s.p); s.p = U64()
class Mod:
    def __init__(s, g, m): s.g, s.m, s.f = g, m, {}
    def __call__(s, nome, n, *args, bloco=256):
        """Lanca nome(args...) com pelo menos n threads."""
        if n <= 0: return
        if nome not in s.f: f = V(); ck(cu.cuModuleGetFunction(C.byref(f), s.m, nome.encode()), nome); s.f[nome] = f
        c = [a.p if isinstance(a, Buf) else C.c_int64(a) if isinstance(a, (int, np.integer)) else a for a in args]; v = (V*max(1, len(c)))(*[C.cast(C.byref(x), V) for x in c])
        ck(cu.cuLaunchKernel(s.f[nome], int(-(-n//bloco)), 1, 1, bloco, 1, 1, 0, s.g.q, v, None), nome)
