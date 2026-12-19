! Test-only procedure, linked into an isolated copy of the strict solver.
! Read both original (unscaled) equation streams. Compare every stored index
! and value. Hold all common coefficients and all load vectors fixed.
subroutine pattern_sensitivity(aunit,lunit,piece,fac,sol,nthreads)
    use iso_fortran_env, only: output_unit
    integer, intent(in) :: aunit,lunit,nthreads
    type(front_data), intent(in) :: piece(:)
    real(8), intent(in) :: fac(:),sol(:,:)
    integer, parameter :: cap=64
    integer :: i,j,k,r,p,q,w,m,u,ios,changes,n,steps,offset,span,info
    integer :: rows(cap),columns(cap),ipiv(cap)
    integer(8) :: compared,both,altered,old_nnz,new_nnz
    integer, allocatable :: ids(:)
    real(8) :: diff(cap),maxdiff,maxbase,term,err,ref,ratio
    real(8), allocatable :: prior(:,:),current(:,:),d(:,:),z(:,:),rem(:,:),corr(:,:),berr(:)
    real(8), allocatable :: small(:,:),action(:,:),update(:,:),check(:,:)
    character :: trailing
    n=size(sol,1)
    steps=size(sol,2)
    if (n/=77760 .or. steps/=50) call front_fail('wrong diagnostic model')
    open(newunit=u,file='../fast/OOC/original.bin',status='old',access='stream',form='unformatted',action='read')
    changes=0
    compared=0
    both=0
    old_nnz=0
    new_nnz=0
    altered=0
    maxdiff=0.d0
    maxbase=0.d0
    do r=1,size(piece)
        read(u) m,w
        if (m/=piece(r)%rows .or. w/=size(piece(r)%col)) call front_fail('different panel dimensions')
        allocate(ids(w),prior(w,tile),current(w,tile))
        read(u) ids
        if (any(ids/=piece(r)%col)) call front_fail('different regional column map')
        read(aunit,pos=piece(r)%original)
        do offset=0,m-1,tile
            span=min(tile,m-offset)
            read(u) prior(:,1:span)
            read(aunit) current(:,1:span)
            do q=1,span
                i=piece(r)%first+offset+q-1
                do p=1,w
                    if (.not.ieee_is_finite(prior(p,q)) .or. .not.ieee_is_finite(current(p,q))) &
                        call front_fail('nonfinite paired matrix entry')
                    compared=compared+1
                    if (prior(p,q)/=0.d0) old_nnz=old_nnz+1
                    if (current(p,q)/=0.d0) new_nnz=new_nnz+1
                    if (prior(p,q)/=0.d0 .and. current(p,q)/=0.d0) then
                        both=both+1
                        if (prior(p,q)/=current(p,q)) altered=altered+1
                        maxdiff=max(maxdiff,abs(prior(p,q)-current(p,q)))
                        maxbase=max(maxbase,abs(current(p,q)))
                    else if (prior(p,q)/=current(p,q)) then
                        changes=changes+1
                        if (changes>cap) call front_fail('too many sparsity changes for the small update')
                        rows(changes)=i
                        columns(changes)=ids(p)
                        diff(changes)=prior(p,q)-current(p,q)
                        write(*,'(A,2(1X,I0),2(1X,ES24.16E3))') 'PATTERN_ENTRY',i,ids(p),prior(p,q),current(p,q)
                    end if
                end do
            end do
        end do
        deallocate(ids,prior,current)
    end do
    read(u,iostat=ios) trailing
    if (.not.is_iostat_end(ios)) call front_fail('unexpected data in the fast stream')
    close(u)
    write(*,'(A,6(1X,I0))') 'PATTERN_COUNTS',compared,old_nnz,new_nnz,both,altered,changes
    write(*,'(A,2(1X,ES24.16E3))') 'PATTERN_COMMON_MAX',maxdiff,maxbase
    flush(output_unit)
    if (changes==0) return
    if (old_nnz+new_nnz/=2*both+changes .or. new_nnz/=nzA) call front_fail('paired matrix count')
    ! If A is strict and D(:,k) = e(row_k) * (old_k-new_k), then
    ! A + D*V^T has the fast sparsity pattern with all common values and
    ! loads still strict. V(:,k) is a coordinate selector for column k.
    k=changes
    allocate(d(n,k),z(n,k),rem(n,k),corr(n,k),berr(k),small(k,k),action(k,steps),update(n,steps),check(k,steps))
    d=0.d0
    do i=1,k
        d(rows(i),i)=diff(i)
    end do
    call apply_lu(lunit,piece,fac,d,z)
    call residuals(aunit,piece,d,z,rem,berr,nthreads)
    call apply_lu(lunit,piece,fac,rem,corr)
    z=z+corr
    call residuals(aunit,piece,d,z,rem,berr,nthreads)
    write(*,'(A,2(1X,ES24.16E3))') 'PATTERN_RESPONSES',maxval(berr),maxval(abs(rem))
    if (maxval(berr)>1.d-10) call front_fail('insufficient accuracy of auxiliary responses')
    do i=1,k
        small(i,:)=z(columns(i),:)
        small(i,i)=small(i,i)+1.d0
        action(i,:)=sol(columns(i),:)
    end do
    check=action
    call dgesv(k,steps,small,k,ipiv,action,k,info)
    if (info/=0) call front_fail('singular low-rank update')
    ! x_modified = sol - update. Report the small change directly to avoid
    ! cancellation from subtracting two nearly identical final solutions.
    update=matmul(z,action)
    if (.not.all(ieee_is_finite(update))) call front_fail('nonfinite sensitivity')
    do i=1,k
        check(i,:)=check(i,:)-action(i,:)-update(columns(i),:)
    end do
    ref=maxval(abs(sol(columns(1:k),:)))
    err=maxval(abs(check))/max(tiny(1.d0),ref)
    write(*,'(A,1X,ES24.16E3)') 'PATTERN_SMALL_RESIDUAL',err
    if (.not.ieee_is_finite(err) .or. err>1.d-10) call front_fail('inaccurate update solve')
    do j=1,steps
        ref=norm2(sol(:,j))
        if (ref<=0.d0) call front_fail('zero solution')
        ratio=norm2(update(:,j))/ref
        term=maxval(abs(update(:,j))/(1.d-9+1.d-6*abs(sol(:,j))))
        write(*,'(A,1X,I0,3(1X,ES24.16E3))') 'PATTERN_EFFECT',j,ratio,maxval(abs(update(:,j))),term
    end do
    flush(output_unit)
end subroutine
