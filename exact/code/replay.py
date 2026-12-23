"""Run the packaged comparisons and check their expected output, offline."""
import ast
import difflib
from pathlib import Path
import subprocess
import sys
import tempfile
from time import monotonic

ROOT = Path(__file__).resolve().parent
LOG = ROOT.parent/'evidence'

def execute(cmd,expected=None):
    start = monotonic()
    p = subprocess.run(cmd,cwd=ROOT,check=True,text=True,stdout=subprocess.PIPE)
    if expected:
        baseline = (LOG/expected).read_text(encoding='utf8')
        if p.stdout != baseline:
            print(''.join(difflib.unified_diff(baseline.splitlines(True),p.stdout.splitlines(True))))
            raise RuntimeError('output mismatch for '+expected)
    print('PASS',expected or Path(cmd[0]).name,round(monotonic()-start,2),'seconds',flush=True)
    return p.stdout

def main():
    if not __debug__:
        sys.exit('Run Python with assertions enabled.')
    py = [sys.executable,'-B']
    if '--full' not in sys.argv:
        execute(py+['verify.py'],'verify-small.txt')
        execute(py+['glue.py','10'],'glue10.txt')
        return
    report = execute(py+['verify.py','--full'],'verify-full.txt')
    execute(py+['glue.py','14'],'glue14.txt')
    execute(py+['structure.py'],'structure.txt')
    execute(py+['extensions.py'],'extensions.txt')
    with tempfile.TemporaryDirectory() as tmp:
        binary = str(Path(tmp)/'rotation8')
        execute(['g++','-O3','-std=c++17','rotation8.cpp','-o',binary])
        data = execute([binary],'rotation8.txt')
    row = next(line for line in report.splitlines() if line.startswith('PASS closed 8 H 4 '))
    got = dict(ast.literal_eval(row[row.index('['):]))
    want = {}
    for line in data.splitlines():
        i,j,n = map(int,line.split())
        want[i,j,0] = n
    assert got==want
    print('PASS complete N=8 coefficient comparison')

if __name__=='__main__':
    main()
