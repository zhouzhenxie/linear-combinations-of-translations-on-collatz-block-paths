"""Run the finite checks and compare their output with results.txt."""
from pathlib import Path
import subprocess
import sys
import os
base=Path(__file__).resolve().parent
def run():
    env=os.environ.copy()
    env.pop('PYTHONOPTIMIZE',None)
    for p in sorted(base.glob('check_*.py')):
        yield p.name
        out=subprocess.check_output([sys.executable,'-B',p.name],cwd=base,env=env,text=True)
        yield out.strip()
if __name__=='__main__':
    data='\n'.join(run())+'\n'
    print(data,end='')
    if data!=(base/'results.txt').read_text():
        raise SystemExit('The comparison transcript differs.')
    print('All finite checks match.')
