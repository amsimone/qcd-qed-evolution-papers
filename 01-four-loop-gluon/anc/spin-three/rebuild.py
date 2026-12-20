"""Regenerate every numerator from graph rules. Does not invoke FORM or FORCER."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent


def regenerate(folder):
    sys.path.insert(0,str(folder/'scripts'))
    import spin3_fast as fast
    import spin3_direct as direct
    from spin3_production import census, group_jobs, read
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-ftrapv',
                    folder/'native/spin3_trace.cpp','-o',fast.RUN/'trace'],check=True)
    visited=set()
    def check_one(rec, p, m, k, r):
        assert rec['tag']==k+str(len(p))+'-'+''.join(str(x)+str(y) for x,y in p)+'-'+str(m)+'r'+str(r)
        if rec['tag'] in visited:return
        visited.add(rec['tag'])
        def saved(source,tag,cap):
            step = rec['trace' if tag.endswith('trace') else 'reduction']
            log = direct.WORK/step['log']
            assert log.with_suffix('.frm').read_text() == '#-\n'+source,log
            return log.read_text(),step
        # Replay the original FORM trace log through the slow symbolic projector.
        direct.run=saved
        value,_ = direct.reduce_one(p,m,k,r)
        if k=='g':
            assert fast.raw(fast.trace(p,m)) == direct.form_polynomial((direct.WORK/rec['trace']['log']).read_text())
        assert value==direct.s.sympify(rec.get('bare',rec.get('value')))
    for k in 'qg':
        for n in (1,2,3):
            records = read(direct.OUT/(k+str(n)+'.json'))['graphs']
            diagrams=list(direct.graphs(n,k))
            assert len(diagrams)==len(records)
            for (p,m,r),rec in zip(diagrams,records):
                if (k,n)==('q',3):p,m,r=min((p,m,r),direct.mirror(p,m,r))
                check_one(rec,p,m,k,r)
            print('Rebuilt',k,n,flush=True)
    ds,c=census()
    for rec in read(direct.OUT/'sample.json')['cases']+[read(fast.RUN/'crossed.json')]:
        check_one(rec,*ds[rec['index']],'g',0)
    print('Rebuilt individual inputs and checked all 39 gluon traces',flush=True)
    count=0
    for k,ids in group_jobs().items():
        f=fast.RUN/('G%03d'%k)/'reduce.frm'
        src=fast.source_for([(*ds[i],len(c[i])) for i in ids])
        assert f.read_text()=='#-\n'+src,k
        count+=1
    print('Rebuilt',count,'grouped FORM inputs',flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    with tempfile.TemporaryDirectory() as tmp:
        with ZipFile(ROOT/'reductions.zip') as archive:
            archive.extractall(tmp)
        regenerate(Path(tmp))
