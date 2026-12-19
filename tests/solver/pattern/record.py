"""Retain all changed support positions and each update norm."""
from pathlib import Path
import sys, json, re, math, hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from compare_assembly import compare

def verify_inputs(folder):
    # MSYS2 does not necessarily include cmp. Recompute both manifests and
    # require the exact set of model inputs, including generated load files.
    required={"BESLE.nml","Mesh/General/General.nml","Mesh/General/Meshes/Obj/mesh.obj",
              "Mesh/General/Meshes/DAT/Input_data.dat","Mesh/General/General.log"}
    required.update("Material/Data/Others/Composite/"+p+".dat" for p in ("List_Mat","Mat_0","Mat_1"))
    for n in (1,2):
        required.add(f"Mesh/General/BCs/BCs_Obj/BCs_{n}.obj")
        required.add(f"Mesh/General/BCs/BCs_DAT/BCs_{n}.dat")
    reference=None
    for mode in ("fast","strict"):
        base=folder/mode
        inputs={}
        for line in (base/"input.sha256").read_text().splitlines():
            match=re.fullmatch(r"([0-9a-f]{64}) [ *](.+)",line)
            if not match or match[2] not in required or match[2] in inputs:
                raise ValueError("Unknown or duplicate manifest entry")
            actual=hashlib.sha256((base/match[2]).read_bytes()).hexdigest()
            if actual!=match[1]:
                raise ValueError(f"Hash mismatch for {mode}/{match[2]}")
            inputs[match[2]]=actual
        if set(inputs)!=required or (reference is not None and inputs!=reference):
            raise ValueError("Incomplete or different paired inputs")
        reference=inputs
    print("PASS: paired P3 inputs and generator log verified")
    return reference


def inspect(folder):
    inputs=verify_inputs(folder)
    strict=folder/'strict/BESLE.log'
    text=strict.read_text()
    data=compare(folder/'fast/BESLE.log',strict)
    counts=list(map(int,re.search(r'PATTERN_COUNTS (.*)',text)[1].split()))
    if counts[1:3] != [data['left'],data['right']] or counts[0]!=797433336:
        raise ValueError(counts)
    indices={}
    for i,j,a,b in re.findall(r'PATTERN_ENTRY (\d+) (\d+)\s+(\S+)\s+(\S+)',text):
        indices[int(i),int(j)]=dict(row=int(i),column=int(j),fast=float(a),strict=float(b))
    if len(indices)!=counts[-1]:raise ValueError('Incomplete support record')
    for mode in ('fast','strict'):
        if (folder/mode/'cutoff.txt').exists():
            with (folder/mode/'cutoff.txt').open('rb') as f:
                for line in f:
                    i,j,raw,keep=line.split()
                    key=(int(i),int(j))
                    if key in indices:
                        value=float(raw)
                        if indices[key][mode]!=(value if keep==b'T' else 0.0):
                            raise ValueError('Recorded filter and stored entry disagree')
                        indices[key][mode+'_before_filter']=value
    steps=[dict(step=int(j),relative_l2=float(r),max_abs=float(a),max_scaled=float(t))
           for j,r,a,t in re.findall(r'PATTERN_EFFECT (\d+)\s+(\S+)\s+(\S+)\s+(\S+)',text)]
    if indices and [s['step'] for s in steps]!=list(range(1,51)):
        raise ValueError('Missing load')
    report=dict(input_sha256=inputs,checked=counts[0],fast=counts[1],strict=counts[2],shared=counts[3],
        different_common_values=counts[4],changes=list(indices.values()),steps=steps,
        assembly=data,diagnostics=[s.strip() for s in text.splitlines() if s.startswith('PATTERN_')])
    (folder/'difference.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if indices and max(s['relative_l2'] for s in steps)>1.e-10:raise ValueError("Review solution sensitivity")
if __name__=='__main__':
    (verify_inputs if '--inputs-only' in sys.argv else inspect)(Path(sys.argv[1]))
