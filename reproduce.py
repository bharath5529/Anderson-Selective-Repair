"""Rebuild Version 3 in a fresh sibling directory. Keep archived results unchanged."""
import sys,shutil,datetime,subprocess
from pathlib import Path
if __name__=='__main__':
    source=Path(__file__).resolve().parent
    target=source.parent/('SelectiveRepair_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
    target.mkdir()
    print('Output folder:',target,flush=True)
    for p in source.glob('*.py'):shutil.copy2(p,target)
    (target/'V2').mkdir()
    for name in ['karate.txt','recovery.csv']:shutil.copy2(source/'V2'/name,target/'V2')
    for job in ['study.py','study.py large','benchmarks.py','followup.py','timing_v3.py','replay.py','analysis_v3.py','posthoc.py','figures_v3.py','checks.py','validate_v3.py','results_review.py','summarize.py']:
        print(job,flush=True)
        subprocess.run([sys.executable]+job.split(),cwd=target,check=True)
