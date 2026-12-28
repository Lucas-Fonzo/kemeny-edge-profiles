"""Mantem a tela ligada (sem mudar configuracao do Windows) ate a busca acabar e as passadas indicadas serem refeitas. Uso: python acorda.py CAT11 m:passada ..."""
import ctypes, subprocess, sys, time, psutil; from pathlib import Path
r = ctypes.windll.kernel32.SetThreadExecutionState(0x80000003); print(time.strftime('%H:%M:%S'), 'tela mantida ligada' if r else 'FALHOU', flush=True); assert r
def viva():
    for p in psutil.process_iter(['cmdline']):
        c = p.info['cmdline'] or []
        if 'busca_gpu.py' in c and 'resultados' in c: return True
log = Path('busca13-log.txt'); falta = 0; fim = lambda: '== FIM' in log.read_text(encoding='utf8', errors='replace')
while not fim():
    falta = 0 if viva() else falta+1
    if falta > 12: print('a busca parou sem terminar'); sys.exit(1)
    time.sleep(15)
print(time.strftime('%H:%M:%S'), 'busca terminou; refazendo', sys.argv[2:], flush=True); time.sleep(5); sys.exit(subprocess.run([sys.executable, '-u', 'refaz.py', *sys.argv[1:]]).returncode)
