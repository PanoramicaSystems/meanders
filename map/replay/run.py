"""Compare each independently executed check with its frozen plain-text output."""
from pathlib import Path
import sys
import difflib
import subprocess

def main():
    folder=Path(__file__).resolve().parent
    if sys.version_info<(3,10): raise SystemExit('Use Python 3.10 or later')
    for name in ('audit','orders','surgery','gap','blocks','short','profiles'):
        # Isolate each process from ambient Python packages and environment.
        child='import runpy,sys; sys.path.insert(0,"."); runpy.run_path(sys.argv[1],run_name="__main__")'
        result=subprocess.run([sys.executable,'-IBS','-c',child,name+'.py'],
                              cwd=folder,text=True,stdout=subprocess.PIPE,check=True)
        expected=(folder/(name+'.out')).read_text(encoding='utf-8')
        if expected!=result.stdout:
            print(''.join(difflib.unified_diff(expected.splitlines(True),
                    result.stdout.splitlines(True),fromfile=name+'.out',tofile='actual')))
            raise SystemExit('Output mismatch in '+name)
        print('PASS',name,flush=True)
if __name__=='__main__': main()
