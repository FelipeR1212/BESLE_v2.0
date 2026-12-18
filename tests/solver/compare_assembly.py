"""Compare opt-in pre-factorization records, including interrupted P3 runs."""
from collections import Counter
import json
from pathlib import Path
import re
import sys


def load(path):
    records = {}
    near = {}
    end = None
    for line in path.read_text(errors="replace").splitlines():
        match = re.search(r"\bA_(END|BLOCK|SMALL) +(.*)", line)
        if not match:
            continue
        name, data = match.groups()
        if name=="BLOCK":
            group, bucket, nnz, total, parity = map(int, data.split())
            if (group,bucket) in records:
                raise ValueError("Duplicate block")
            records[group,bucket] = (nnz,total,parity)
        elif name=="SMALL":
            i,j,x = data.split()
            near[int(i),int(j)] = float(x)
        else:
            if end:
                raise ValueError("More than one assembly in log")
            end = tuple(map(int,data.split()))
    if not end:
        raise ValueError(f"No complete assembly trace in {path}")
    n, nnz, small = end
    blocks = (n+63)//64
    if set(records)!={(g,b) for g in (1,2) for b in range(1,blocks+1)}:
        raise ValueError("Missing or extra block")
    for g in (1,2):
        if sum(records[g,b][0] for b in range(1,blocks+1))!=nnz:
            raise ValueError("Inconsistent number of entries")
    return n,nnz,records,near,small


def compare(left,right):
    n,nl,a,x,sx = load(left)
    m,nr,b,y,sy = load(right)
    if m!=n:
        raise ValueError("Different matrix orders")
    identified = Counter()
    unresolved = []
    changes = []
    for key,(na,sa,xa) in a.items():
        nb,sb,xb = b[key]
        if (na,sa,xa)==(nb,sb,xb):
            continue
        changes.append([*key,na-nb,sa-sb,xa^xb])
        code = abs(sa-sb)
        i,j = divmod(code-1,n)
        expected = i//64+1 if key[0]==1 else i%((n+63)//64)+1
        if abs(na-nb)!=1 or xa^xb!=code or not 0<code<=n*n or expected!=key[1]:
            unresolved.append(list(key))
            continue
        identified[i+1,j+1,na-nb]+=1
    both = [dict(row=i,column=j,extra_in="left" if sign>0 else "right",
                 left_small=x.get((i,j)),right_small=y.get((i,j)))
            for (i,j,sign),count in sorted(identified.items()) if count==2]
    return dict(order=n, left=nl, right=nr, count_difference=nl-nr,
                matching_summaries=not changes, different_blocks=changes,
                candidates_confirmed_by_both_partitions=both, unresolved_blocks=unresolved,
                small_entries=[sx,sy], small_log_capped=sx>4096 or sy>4096,
                scope="Index summaries only. Matching summaries do not prove entrywise or solution equality.")


if __name__=="__main__":
    result=compare(Path(sys.argv[1]),Path(sys.argv[2]))
    print(json.dumps(result,indent=2,allow_nan=False))
    sys.exit(0 if result["matching_summaries"] else 1)
