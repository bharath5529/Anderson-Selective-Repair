"""Rebuild in a new sibling directory. Original results stay unchanged."""
from pathlib import Path
import sys,subprocess,shutil,datetime
if __name__=='__main__':
    root=Path(__file__).resolve().parent
    target=root.parent/('rebuild_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
    target.mkdir()
    for f in [*root.glob('*.py'),root/'karate.txt']:
        shutil.copy(f,target)
    print('Output:',target,flush=True)
    for f in ['run','timing','extra','confirm','audit','recovery','stats','report','plots','diagnostics','checkfiles']:
        print(f,flush=True)
        subprocess.run([sys.executable,f+'.py'],cwd=target,check=True)
