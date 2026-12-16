"""Read-only six-lag geometric verification and independent integer certificates."""
import argparse,copy,json,os,sys,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from audit import require
from verify import build,control,execute
from paired import audit,as_solution,weights

def graph_controls(graph,h,routes,words):
    args=[routes,graph,"6","5"] if h==5 else [routes,graph]
    tests={}
    threads=os.environ.get("OMP_NUM_THREADS","4")
    os.environ["OMP_NUM_THREADS"]="1"
    try:
        for mode,msg in (("badcap","uncleared slot" if h==5 else "destination history/run"),
                         ("badflip","destination history/run"),("badweight","edge key")):
            tests[mode]=control([*args,mode],msg)
        for mode,msg in (("allblocks","noncanonical block"),("swap","separate marks"),
                         ("lost","missing canonical"),("last","separate marks")):
            tests[mode]=control([words,graph,str(h),"8",mode],msg)
    finally:
        os.environ["OMP_NUM_THREADS"]=threads
    return tests

def candidate_controls(graph,solution,p,integer):
    tests={"badroot":control([integer,graph,solution,"badroot"],"nonpositive slack")}
    for mode in ["wrong_support"]+(["swapped_weights"] if "zz" in p and p["z"]!=p["zz"] else []):
        edited=copy.deepcopy(p)
        if mode=="wrong_support":
            edited["z"][-1]=[2,1]
        else:
            edited["z"],edited["zz"]=p["zz"],p["z"]
        try:
            weights(graph,solution,edited)
        except ValueError as e:
            require("wrong rounded value" in str(e),str(e))
            tests[mode]=str(e)
        else:
            raise RuntimeError(mode+" escaped")
    return tests

def run(folder,graph,h,solution,vector,p,part):
    result={}
    if part!="rows":
        routes=build(folder,"rectroutes" if h==5 else "dual",HERE)
        words=build(folder,"rectwords",HERE)
        args=[routes,graph,"6","5"] if h==5 else [routes,graph]
        result["routes"]=execute(*args)
        result["words"]=execute(words,graph,str(h),"11")
        result["graph_controls"]=graph_controls(graph,h,routes,words)
    if part!="graph":
        require(h==p["H"], "history argument and parameters disagree")
        integer=build(folder,"integer",HERE.parent) if h==5 else build(folder,"biginteger",HERE)
        with as_solution(solution,vector) as linked:
            rows=execute(integer,graph,linked)
            result["certificate"]=audit(graph,linked,p,rows)
            result["certificate_controls"]=candidate_controls(graph,linked,p,integer)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph",type=Path)
    parser.add_argument("H",type=int,choices=[5,6])
    parser.add_argument("--part",choices=["all","graph","rows"],default="all")
    parser.add_argument("--solution",type=Path)
    parser.add_argument("--vector",default="gpu.bin")
    parser.add_argument("--parameters",type=Path)
    args=parser.parse_args()
    if args.part!="graph" and not (args.solution and args.parameters):
        parser.error("a solution and parameter file are needed for the row check")
    params=json.loads(args.parameters.read_bytes()) if args.parameters else None
    os.environ.setdefault("OMP_NUM_THREADS","4")
    with tempfile.TemporaryDirectory(prefix="rectangle-audit-") as folder:
        output=run(folder,args.graph,args.H,args.solution,args.vector,params,args.part)
    print(json.dumps(output,indent=2))
