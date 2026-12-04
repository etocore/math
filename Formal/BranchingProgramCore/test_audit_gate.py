"""Use fabricated logs to test the parser only. They are not kernel reports."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
names=[line.split()[-1] for line in Path('Audit.lean').read_text().splitlines() if line.startswith('#print axioms ')]
valid='\n'.join(f"'{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" for n in names)
with TemporaryDirectory() as d:
    p=Path(d)/'test.log'
    cases=[('allowed',valid,0),('missing',valid.rsplit('\n',1)[0],1),('duplicate',valid+'\n'+valid.splitlines()[0],1),('sorryAx',valid.replace('propext','sorryAx',1),1),('new axiom',valid.replace('propext','custom_axiom',1),1),('no axioms','\n'.join(f"'{n}' does not depend on any axioms" for n in names),0)]
    for label,log,status in cases:
        p.write_text(log)
        r=run(['python3','check_axioms.py',str(p)],capture_output=True,text=True)
        assert (r.returncode==0)==(status==0),(label,r.stdout,r.stderr)
        print(label, 'passed')
print('All synthetic audit-gate tests passed (not a kernel audit).')
