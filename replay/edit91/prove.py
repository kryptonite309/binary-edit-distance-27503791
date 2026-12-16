"""Core Lean proof replay. No external packages. Optional leanchecker /
lean4export / Nanoda and negative controls, described in README.md."""
import argparse, hashlib, json, os, re, shutil, subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def need(v,m):
    if not v:raise RuntimeError(m)
def run(args):
    d=args.output.resolve()
    d.mkdir(parents=True)
    src=['Exponent','Finite','Result']
    env={**os.environ,'LEAN_PATH':str(d),'MALLOC_ARENA_MAX':'2','LEAN_NUM_THREADS':'2','RAYON_NUM_THREADS':'2'}
    def call(name,cmd,negative=False,timeout=480):
        print('checking',name,flush=True)
        run=subprocess.run(cmd,cwd=d,env=env,stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT,timeout=timeout)
        (d/name).write_bytes(run.stdout)
        if negative:need(run.returncode!=0,name+' unexpectedly succeeded')
        else:need(run.returncode==0,run.stdout[-1500:])
        return run.stdout.decode('utf-8',errors='replace')
    cfg=json.loads((HERE/'kernel.json').read_bytes())
    roots=cfg['pp_declars']
    report={'sources':{},'negative':{}}
    report['version']=call('version.log',['lean','--version']).strip()
    need('4.36.0' in report['version'],'reproduce with Lean 4.36.0')
    for x in src:
        filename=x+'.lean'
        shutil.copyfile(HERE/filename,d/filename)
        report['sources'][filename]=sha(d/filename)
        output=call(x+'.log',['lean','-j1','-DwarningAsError=true','-o',x+'.olean',filename])
        need('sorryAx' not in output and 'sorry' not in output,'unexpected axiom')
    raw=(d/'Result.lean').read_text(encoding='utf8')
    need(raw.count('275037911')>=4,'missing exponent')
    wrong=raw.replace('275037911','275037912')
    (d/'Higher.lean').write_text(wrong,encoding='utf8')
    reject=call('higher.log',['lean','-j1','Higher.lean'],True)
    need('decide' in reject and ('false' in reject.lower() or 'failed' in reject.lower()),reject[:420])
    report['negative']['raise_fraction_in_lean']=True
    if args.fresh:
        for x in src:
            a=call(x+'.kernel',['leanchecker','--fresh','-v',x],timeout=900)
            need('replaying '+x+' with --fresh' in a,x)
        report['fresh']=True
    if args.external:
        tools=['lean','leanchecker','leanexport','nanoda_bin']
        report['tools']={exe:sha(shutil.which(exe)) for exe in tools}
        with (d/'proof.ndjson').open('xb') as f:
            subprocess.run(['leanexport','Result','--',*roots],cwd=d,env=env,check=True,stdout=f)
        report['export_sha256']=sha(d/'proof.ndjson')
        (d/'kernel.json').write_text(json.dumps(cfg,indent=2)+'\n')
        (d/'terms.txt').touch()
        output=call('nanoda.log',['nanoda_bin','kernel.json'])
        match=re.fullmatch(r'Checked (\d+) declarations with no errors',output.strip())
        need(match,output)
        report['declarations']=int(match.group(1))
        terms=(d/'terms.txt').read_text(encoding='utf8')
        need(set(re.findall(r'^theorem (\S+)',terms,re.M))==set(roots),'missing theorem')
        ax=sorted(set(x.split('.{')[0] for x in re.findall(r'^axiom (\S+)',terms,re.M)))
        need(ax==sorted(cfg['permitted_axioms']),'axioms')
        report['axioms']=ax
        report['terms_sha256']=sha(d/'terms.txt')
        proof=(d/'proof.ndjson').read_bytes()
        k=b'"natVal":"275037911"'
        need(proof.count(k)==1,'unexpected literal count')
        (d/'higher.ndjson').write_bytes(proof.replace(k,b'"natVal":"275037912"'))
        cfg['export_file_path']='higher.ndjson'
        cfg['pp_output_path']='higher.txt'
        (d/'higher.txt').touch()
        (d/'fault.json').write_text(json.dumps(cfg)+'\n')
        bad=call('fault.log',['nanoda_bin','fault.json'],True)
        need('extra_digit' in bad or 'assertion' in bad or 'type mismatch' in bad.lower(),bad[-480:])
        report['negative']['raise_fraction_in_export']=True
    (d/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS',json.dumps(report),flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path,help='fresh local output directory')
    cli.add_argument('--fresh',action='store_true',help='replay each module in leanchecker')
    cli.add_argument('--external',action='store_true',help='require leanexport and nanoda_bin')
    run(cli.parse_args())
