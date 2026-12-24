"""Rebuild the validation in an empty sibling folder."""
from pathlib import Path
from datetime import datetime
import subprocess,sys
src=Path(__file__).resolve().parent
dest=src.parent.parent/('Validation_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
dest.mkdir()
print(dest,flush=True)
for f in ['timing','structured','stress','analyze','summary']:
    print(f,flush=True)
    subprocess.run([sys.executable,'-B',str(src/(f+'.py'))],cwd=dest,check=True)
