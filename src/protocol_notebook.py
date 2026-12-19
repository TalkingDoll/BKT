"""Notebook entry points for the same fixed protocol runners used by the CLI."""
import subprocess,sys
from protocol_common import ROOT

COMMANDS={'a2':('protocol_synthetic.py','a2'),'multi':('protocol_synthetic.py','multi'),
          'a10':('protocol_synthetic.py','a10'),'ou':('protocol_synthetic.py','ou'),
          'comparison':('protocol_comparison.py',),'product10':('protocol_products.py','10'),
          'product50':('protocol_products.py','50'),**{'alanine_'+s:('protocol_alanine.py',s) for s in ('cost','variability','iid')}}

def ensure_stages(*names):
    for name in names:
        script,*args=COMMANDS[name]
        subprocess.run([sys.executable,'-u','-B',str(ROOT/'src'/script),*args],cwd=ROOT,check=True)
