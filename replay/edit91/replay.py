"""Rebuild one exact certificate. Usage and resource estimates in README.md."""
import argparse, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path
from fractions import Fraction as F
from arithmetic import rate
S=Path(__file__).resolve().parent
def require(h,msg):
    if not h:raise ValueError(msg)
def read(path):
    return json.loads(path.read_bytes())
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
recipes={
 '54':('rebuild','weights','orig',None,2729,10**4),
 '55':('rebuild','weights','candidate5b','h5b',27294639,10**8),
 '65':('rectangle','weight_pair','candidate65','pair65',27390482,10**8),
 '66':('both','weight_full','candidate66','full66',27503791,10**8)}
def run(a):
    t=time.monotonic()
    which=a.case
    graph,weight,tag,spec,num,den=recipes[which]
    full=which=='66'
    work=a.output.resolve()
    work.mkdir(parents=True)
    env={**os.environ,'OMP_NUM_THREADS':str(a.threads),'OPENBLAS_NUM_THREADS':'1'}
    require(1<=a.threads<=1024,'positive worker count')
    source=S/'evidence'/tag
    expected=read(source/'summary.json')
    require(expected['threshold']==[num,den],'fixed threshold')
    def call(log,*cmd):
        print('+',*cmd,flush=True)
        with (work/log).open('xb') as f:
            p=subprocess.run(cmd,cwd=work,env=env,stdout=f,stderr=subprocess.STDOUT)
        out=(work/log).read_text(errors='replace')
        if p.returncode:raise RuntimeError(log+'\n'+out[-2500:])
        return out
    def build(name,*args):
        call(name+'.build',os.getenv('CXX','g++'),'-O3','-fopenmp','-std=c++20','-march=native',
             '-Wall','-Wextra','-Werror',*args,S/(name+'.cc'),'-o',name)
        return './'+name
    def py(name,*args):
        return call(name+'.log',sys.executable,'-B',S/(name+'.py'),*args)
    extra=['-DHIST='+which[1]] if graph=='rebuild' else []
    make=build(graph,*extra)
    check=build('strict_rows' if full else 'potentials')
    trial=call('short.log',make,'test')
    require(trial.splitlines()==['length %s words %s'%(i,4**i) for i in range(9)],'short strings')
    if a.smoke:
        print('PASS short strings only, no certificate claim');return
    g=work/'graph'
    p=work/'weights'
    if a.existing_graph:g=a.existing_graph.resolve()
    else:
        log=call('graph.log',make,g)
        require(log.endswith('PASS complete\n'),'generation')
    for name,h in expected['graph_sha256'].items():
        require(sha(g/name)==h,'graph digest '+name)
    py(weight,g,p,*(['--settings',S/(spec+'.json')] if spec else []))
    data=read(p/'weights.json')
    require(data==read(source/'weights.json') and sha(p/'weights.bin')==expected['weights'],'weight computation')
    param=data['parameters']
    require((p/'settings.txt').read_text().split()==
            [str(param[x]) for x in ['b','initial','steps']],'iteration parameters')
    xx=F(param['x'],param['scale']); tt=F(param['t'],param['scale'])
    low,high=rate(xx,tt)
    require(low>F(num,den),'inadequate exponent')
    if a.vector:
        binary=a.vector.resolve()
    elif a.cuda:
        binary=p/'cuda.bin'
        if full:
            call('pack.log',build('pack_rows'),g,'packed')
            py('stream','strict',g,'packed',p,binary)
        else:py('iterate',g,p,binary)
    else:binary=p/('generated.bin' if full else 'potential.bin')
    logs=call('rows.log',check,g,p,*([binary] if a.vector or a.cuda else []))
    require(logs.endswith('PASS strict inequalities\n'),'row certificate')
    require(sha(binary)==expected['potential'],'potential digest')
    ref=(source/('log' if which in ('54','55') else 'check.log')).read_text()
    require(ref.splitlines()[-4:]==logs.splitlines()[-4:],'row totals')
    count,edges,bad,weak=map(int,re.search(
        r'rows (\d+) edges (\d+) failed (\d+) slack_less_than_V (\d+)',logs).groups())
    require([count,edges,bad,weak]==[expected['checked_rows'],expected['edges'],0,0],'rows')
    report=dict(case=which,seconds=round(time.monotonic()-t,2),checked_rows=count,
        edges=edges,potential_sha256=expected['potential'],failed=bad,method='given' if a.vector else
        ('cuda' if a.cuda else 'cpu'),graph='existing' if a.existing_graph else 'generated',
        strict_threshold=[num,den],log_lower_e18=low*10**18//1,log_upper_e18=-((-high*10**18)//1))
    with (work/'pass.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(logs.split('rows ')[-1],flush=True)
    print('PASS',json.dumps(report),flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',choices=recipes)
    cli.add_argument('output',type=Path,help='fresh directory')
    cli.add_argument('--existing-graph',type=Path)
    cli.add_argument('--threads',type=int,default=8)
    cli.add_argument('--smoke',action='store_true',help='compile and test up to length 8 only')
    motor=cli.add_mutually_exclusive_group()
    motor.add_argument('--vector',type=Path,help='recheck existing witness')
    motor.add_argument('--cuda',action='store_true',help='integer CUDA generation followed by CPU verification')
    run(cli.parse_args())
