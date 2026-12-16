"""Build local auditors, test read-only arrays and emit one JSON report."""
from audit import Q, Path, argparse, attestation, ceilings, json, require, subprocess
import copy, os, tempfile
HERE = Path(__file__).resolve().parent

def build(folder, name, src=HERE):
    output = Path(folder)/name
    subprocess.run(["g++","-std=c++20","-O3","-fopenmp","-Wall","-Wextra",
                    str(src/(name+".cpp")),"-o",str(output)], check=True)
    return output

def execute(*cmd):
    return json.loads(subprocess.check_output(cmd))

def control(cmd, expected):
    result = subprocess.run(cmd,capture_output=True,text=True)
    require(result.returncode == 1 and "Audit failure: "+expected in result.stderr,
            f"negative control failed: {result.returncode}, {result.stderr}")
    return result.stderr.strip().splitlines()[-1]

def altered_weights(graph,solution,params):
    altered = copy.deepcopy(params)
    altered["z"][0] = [2,1]
    try:
        ceilings(altered,graph,solution)
    except ValueError as e:
        require("inexact ceiling" in str(e),str(e))
        return str(e)
    raise RuntimeError("altered feature escaped")

def run(folder,g4,g5,s4,s5,replay):
    routes,words,integer = (build(folder,name) for name in ("routes","words","integer"))
    info = {"routes":execute(routes,g4,g5),"words":execute(words,g4,g5,"11")}
    tests = info["negative_controls"] = {}
    for test,error in (("badto","destination history/run"),("badtag","edge key"),
                       ("badcount","destination"),("badpending","destination history/run")):
        tests[test] = control([routes,g4,g5,test],error)
    for test,error in (("missing","canonical path missing"),("spin","direct string mark")):
        tests[test] = control([words,g4,g5,"6",test],error)
    for h,g,s,d,l in [(4,g4,s4,"0.2729","0.272916"),(5,g5,s5,"0.27294639","0.272946390852")]:
        p = json.loads((HERE/f"h{h}.json").read_text())
        tests[f"badroot{h}"] = control([integer,g,s,"badroot"],"nonpositive slack")
        tests[f"wrong_weight{h}"] = altered_weights(g,s,p)
        extra = (["replay","280"] if h==5 else ["replay"]) if replay else []
        result = execute(integer,g,s,*extra)
        if h==5 and replay:
            require(result["nonpositive_rows"]==797019,"checkpoint count")
        info[f"h{h}"] = attestation(g,s,p,result,Q(d),Q(l))
    require(info["h4"]["sha256"]["to"]==info["h5"]["sha256"]["to"] and
            info["h4"]["sha256"]["rows"]==info["h5"]["sha256"]["rows"], "indexed topologies")
    return info

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("base","extended","solution4","solution5"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--replay",action="store_true",help="check all 100 and 640 updates")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS","4")
    with tempfile.TemporaryDirectory(prefix="edit-recheck-") as folder:
        data = run(folder,args.base,args.extended,args.solution4,args.solution5,args.replay)
    print(json.dumps(data,indent=2))
