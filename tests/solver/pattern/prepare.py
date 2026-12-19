"""Instrument only a disposable checkout, never the shipping executable."""
from pathlib import Path
import sys
root=Path(sys.argv[1]).resolve()
if root==Path.cwd() or root.name not in ('pair-fast','pair-strict') or (root/'.git').exists():
    raise ValueError("Require a separate test directory")
path=root/'BESLE_ROOT/src/Static_front.inc'
s=path.read_text()
def once(a,b):
    global s
    if s.count(a)!=1:
        raise ValueError(a)
    s=s.replace(a,b)
if root.name=='pair-fast':
    # Finalize all ranks immediately after the known MPI handoff. The
    # assembly-only process deliberately produces no solution files.
    once('    call factor_fronts(aunit,lunit,piece,last,fac,nthreads)',"""    close(aunit)
    close(lunit)
    write(*,'(A)') 'PATTERN_ASSEMBLY_ONLY'
    flush(output_unit)
    return
    call factor_fronts(aunit,lunit,piece,last,fac,nthreads)""")
    once('    if (rank==0) then\n        if (any(b(:,1)/=rhs(:,step)))',"""    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    call MPI_Finalize(ierr)
    stop
    if (rank==0) then
        if (any(b(:,1)/=rhs(:,step)))""")
else:
    once('    close(aunit)\n    close(lunit)',"""    call pattern_sensitivity(aunit,lunit,piece,fac,sol,nthreads)
    close(aunit)
    close(lunit)""")
    s+='\n'+Path(__file__).with_name('sensitivity.inc').read_text()
path.write_text(s)
