! Opt-in direct linear solve for fixed, multi-region static systems.
! Matrix assembly is unchanged. Each front contains the uneliminated rows
! of the previous front followed by the rows of one additional region.
! Columns can be pivoted out ONLY after the last region using them.
! The main process uses scratch streams for LU and the original equations.
! LAPACK panel pivots apply to all assembled rows, including carry-over rows.
subroutine front_fail(reason)
    use mpi
    use iso_fortran_env, only: error_unit
    character(*), intent(in) :: reason
    integer :: ierr
    write(error_unit,'(A)') 'BESLE ABORTED: static front: '//reason
    flush(error_unit)
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    error stop
end subroutine

subroutine select_front(enabled,rank)
    use mpi
    character(32) :: option
    integer, intent(in) :: rank
    logical, intent(out) :: enabled
    integer :: stat,ierr
    enabled=.false.
    if (rank==0) then
        option=' '
        call get_environment_variable('BESLE_STATIC_SOLVER',option,status=stat)
        if (stat<0) call front_fail('invalid BESLE_STATIC_SOLVER')
        if (stat==0) then
            select case(trim(option))
            case('frontal')
                enabled=.true.
            case('mumps','')
                enabled=.false.
            case default
                call front_fail('expected BESLE_STATIC_SOLVER=mumps or frontal')
            end select
        end if
        if (enabled) then
            if (quasi_static/=1 .or. transient/=0 .or. failure/=0 .or. bodyforces/=0 .or. &
                nreg<2 .or. crack/=0 .or. config_bc(1)/=0) &
                call front_fail('requires linear multi-region statics without body forces, cracks or point constraints')
            write(*,'(A)') 'Static solver: frontal LU on rank 0, MPI assembly, scratch storage.'
        end if
    end if
    call MPI_Bcast(enabled,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
end subroutine

subroutine solve_front(rank,ranks,step,nrhs,elapsed)
    use mpi
    use iso_fortran_env, only: output_unit
    integer, intent(in) :: rank,ranks,step,nrhs
    real(8), intent(out) :: elapsed
    integer :: ierr,j,msg,status(MPI_STATUS_SIZE)
    logical :: ready
    real(8) :: tick
    real(8), allocatable, save :: rhs(:,:), answer(:,:)
    tick=MPI_Wtime()
    if (step==1) then
        if (rank==0) then
            if (nrhs<1 .or. int(nrhs,8)*n_total>100000000_8) call front_fail('too many right-hand sides')
            allocate(rhs(n_total,nrhs),answer(n_total,nrhs))
            call collect_loads(rhs)
            call trace_assembly()
            call solve_batch(rhs,answer)
            msg=1
            do j=1,ranks-1
                call MPI_Send(msg,1,MPI_INTEGER,j,2043,MPI_COMM_WORLD,ierr)
            end do
        else
            ! Leave the host cores available for the factorization.
            do
                call MPI_Iprobe(0,2043,MPI_COMM_WORLD,ready,status,ierr)
                if (ready) exit
                call sleep(1)
            end do
            call MPI_Recv(msg,1,MPI_INTEGER,0,2043,MPI_COMM_WORLD,status,ierr)
        end if
    end if
    if (rank==0) then
        if (any(b(:,1)/=rhs(:,step))) call front_fail('load changed between batch and output')
        allocate(x_BEM(n_total,1))
        x_BEM(:,1)=answer(:,step)
        write(*,'(A,I0)') ' Frontal verified load ',step
        flush(output_unit)
        if (step==nrhs) deallocate(rhs,answer)
    end if
    elapsed=MPI_Wtime()-tick
end subroutine

subroutine collect_loads(load)
    real(8), intent(out) :: load(:,:)
    real(8), allocatable :: saved_bc(:,:),saved_g(:,:)
    real(8) :: dt_load
    integer :: j
    ! Use the normal load builder at every step, even for proportional loads.
    ! Restore step 1 and let the production loop reproduce each later load.
    load(:,1)=b(:,1)
    if (size(load,2)==1) return
    if (bc_groups==0) call front_fail('multiple load steps require prescribed groups')
    allocate(saved_bc,source=BC_elem)
    allocate(saved_g,source=B_geral)
    do j=2,size(load,2)
        call b_update(dt_load,j)
        load(:,j)=b(:,1)
    end do
    BC_elem=saved_bc
    B_geral=saved_g
    b(:,1)=load(:,1)
    b_cte=b
end subroutine

subroutine pack_matrix(aunit,piece,last,fac)
    integer, intent(in) :: aunit
    type(front_data), intent(inout) :: piece(:)
    integer, intent(out) :: last(:)
    real(8), intent(out) :: fac(:)
    integer :: n,r,j,q,c,p,lo,hi,first,prev,width,l,ios
    integer(8) :: t,used
    integer, allocatable :: index(:),owner(:)
    logical, allocatable :: present_col(:,:)
    real(8), allocatable :: data(:,:)
    real(8) :: val
    n=size(last)
    if (n<1 .or. int(n,8)*nreg>100000000_8) call front_fail('unsupported region index size')
    allocate(present_col(n,nreg),index(n),owner(n))
    present_col=.false.
    first=1
    do r=1,nreg
        piece(r)%first=first
        piece(r)%rows=El_reg(r,1)*nnos_el*3
        if (piece(r)%rows<=0 .or. piece(r)%rows>n-first+1) call front_fail('invalid region size')
        owner(first:first+piece(r)%rows-1)=r
        first=first+piece(r)%rows
    end do
    if (first/=n+1) call front_fail('inconsistent region row counts')
    fac=0.d0
    last=0
    prev=0
    used=0
    do p=1,size(scounts_A)
        do t=1,scounts_A(p)
            j=S_E(p)%row_A(t)
            c=S_E(p)%col_A(t)
            val=S_E(p)%At(t)
            if (j<1 .or. j>n .or. j<prev .or. c<1 .or. c>n) call front_fail('invalid sparse triplet')
            if (.not.ieee_is_finite(val)) call front_fail('nonfinite coefficient')
            prev=j
            r=owner(j)
            last(c)=r
            present_col(c,r)=.true.
            fac(c)=max(fac(c),abs(val))
            used=used+1
        end do
    end do
    if (used/=nzA .or. any(fac==0.d0)) call front_fail('incomplete matrix or empty column')
    ! Exact powers of two equilibrate columns without rounding the entries.
    fac=scale(1.d0,-exponent(fac))
    p=1
    t=1
    used=0
    do r=1,nreg
        piece(r)%col=pack([(j,j=1,n)],present_col(:,r))
        width=size(piece(r)%col)
        write(aunit) piece(r)%rows,width,piece(r)%col
        if (width==0) call front_fail('empty region')
        index(piece(r)%col)=[(j,j=1,width)]
        allocate(data(width,tile))
        first=piece(r)%first
        inquire(unit=aunit,pos=piece(r)%original)
        do lo=first,first+piece(r)%rows-1,tile
            hi=min(lo+tile-1,first+piece(r)%rows-1)
            l=hi-lo+1
            data(:,1:l)=0.d0
            do while(p<=size(scounts_A))
                if (t>scounts_A(p)) then
                    deallocate(S_E(p)%At,S_E(p)%col_A,S_E(p)%row_A)
                    p=p+1
                    t=1
                    cycle
                end if
                j=S_E(p)%row_A(t)
                if (j>hi) exit
                c=S_E(p)%col_A(t)
                q=index(c)
                if (data(q,j-lo+1)/=0.d0) call front_fail('duplicate sparse entry')
                data(q,j-lo+1)=S_E(p)%At(t)
                t=t+1
                used=used+1
            end do
            write(aunit,iostat=ios) data(:,1:l)
            if (ios/=0) call front_fail('cannot write original equations to scratch')
        end do
        deallocate(data)
    end do
    if (used/=nzA) call front_fail('incomplete triplet conversion')
    write(*,'(A,I0)') ' Frontal original entries: ',used
end subroutine

subroutine factor_panels(a,m,n,k,ipiv,nthreads)
    integer, intent(in) :: m,n,k,nthreads
    integer, intent(out) :: ipiv(k)
    real(8), intent(inout) :: a(m,n)
    integer :: i,j,h,w,next,info
    ! Right-looking rectangular LU. Apply each pivot to all other tiles,
    ! including L from earlier panels. Leave the trailing complement in place.
    do i=1,k,panel
        h=min(panel,k-i+1)
        next=i+h
        call dgetrf(m-i+1,h,a(i,i),m,ipiv(i),info)
        if (info/=0) call front_fail('singular pivot panel or invalid LAPACK argument')
        ipiv(i:next-1)=ipiv(i:next-1)+i-1
        if (i>1) call dlaswp(i-1,a,m,i,next-1,ipiv,1)
        !$omp parallel do schedule(static) num_threads(nthreads) private(w)
        do j=next,n,panel
            w=min(panel,n-j+1)
            call dlaswp(w,a(1,j),m,i,next-1,ipiv,1)
            call dtrsm('L','L','N','U',h,w,1.d0,a(i,i),m,a(i,j),m)
            if (next<=m) call dgemm('N','N',m-next+1,w,h,-1.d0,a(next,i),m,a(i,j),m,1.d0,a(next,j),m)
        end do
        !$omp end parallel do
    end do
end subroutine

subroutine factor_fronts(aunit,lunit,piece,last,fac,nthreads)
    use iso_fortran_env, only: output_unit
    integer, intent(in) :: aunit,lunit,last(:),nthreads
    type(front_data), intent(inout) :: piece(:)
    real(8), intent(in) :: fac(:)
    real(8), allocatable :: old(:,:),mat(:,:),data(:,:)
    logical, allocatable :: active(:)
    integer, allocatable :: index(:),ids(:),keep(:)
    integer :: i,j,k,r,m,n,prior,offset,width,span,ios,nel
    integer(8) :: peak
    allocate(active(size(last)),index(size(last)))
    ids=[(i,i=1,size(last))]
    active=.false.
    prior=0
    nel=0
    peak=0
    do r=1,size(piece)
        active(piece(r)%col)=.true.
        m=prior+piece(r)%rows
        n=count(active)
        k=count(active .and. last==r)
        if (k>m .or. n<m .or. int(m,8)*n>1000000000_8) call front_fail('invalid or oversized front')
        write(*,'(A,4(1X,I0))') ' FRONT region rows columns pivots',r,m,n,k
        flush(output_unit)
        piece(r)%m=m
        piece(r)%k=k
        piece(r)%order=[pack(ids,active.and.last==r),pack(ids,active.and.last>r)]
        if (size(piece(r)%order)/=n) call front_fail('invalid elimination order')
        index(piece(r)%order)=[(i,i=1,n)]
        allocate(mat(m,n),stat=ios)
        if (ios/=0) call front_fail('insufficient memory for active front')
        peak=max(peak,int(m,8)*n)
        mat=0.d0
        if (r>1) then
            do j=1,size(keep)
                mat(1:prior,index(keep(j)))=old(:,j)
            end do
            deallocate(old,keep)
        end if
        width=size(piece(r)%col)
        allocate(data(width,tile))
        read(aunit,pos=piece(r)%original)
        do offset=0,piece(r)%rows-1,tile
            span=min(tile,piece(r)%rows-offset)
            read(aunit,iostat=ios) data(:,1:span)
            if (ios/=0) call front_fail('cannot read original equations')
            do j=1,width
                i=piece(r)%col(j)
                mat(prior+offset+1:prior+offset+span,index(i))=data(j,1:span)*fac(i)
            end do
        end do
        deallocate(data)
        allocate(piece(r)%pivot(k))
        call factor_panels(mat,m,n,k,piece(r)%pivot,nthreads)
        inquire(unit=lunit,pos=piece(r)%lower)
        write(lunit,iostat=ios) mat(:,1:k)
        if (ios/=0) call front_fail('cannot save pivot panels')
        inquire(unit=lunit,pos=piece(r)%upper)
        if (k>0 .and. n>k) then
            write(lunit,iostat=ios) mat(1:k,k+1:n)
            if (ios/=0) call front_fail('cannot save coupling panels')
        end if
        prior=m-k
        nel=nel+k
        keep=piece(r)%order(k+1:n)
        allocate(old(prior,n-k))
        old=mat(k+1:m,k+1:n)
        deallocate(mat)
        active(piece(r)%order(1:k))=.false.
    end do
    if (nel/=size(last) .or. prior/=0 .or. any(active)) call front_fail('incomplete elimination')
    write(*,'(A,2(1X,I0))') ' FRONT factorized order and peak front bytes',nel,peak*8
    flush(output_unit)
end subroutine

subroutine apply_lu(lunit,piece,fac,rhs,sol)
    integer, intent(in) :: lunit
    type(front_data), intent(in) :: piece(:)
    real(8), intent(in) :: fac(:),rhs(:,:)
    real(8), intent(out) :: sol(:,:)
    real(8), allocatable :: piv(:,:),top(:,:),vec(:,:),pass(:,:),local(:,:),tail(:,:)
    integer :: m,k,n,nrhs,r,lo,hi,i,ios
    nrhs=size(rhs,2)
    allocate(pass(0,nrhs))
    sol=0.d0
    do r=1,size(piece)
        m=piece(r)%m
        k=piece(r)%k
        lo=piece(r)%first
        hi=lo+piece(r)%rows-1
        i=m-piece(r)%rows
        allocate(vec(m,nrhs))
        vec(1:i,:)=pass
        vec(i+1:m,:)=rhs(lo:hi,:)
        deallocate(pass)
        if (k>0) then
            allocate(piv(m,k))
            read(lunit,pos=piece(r)%lower,iostat=ios) piv
            if (ios/=0) call front_fail('cannot read lower factor')
            call dlaswp(nrhs,vec,m,1,k,piece(r)%pivot,1)
            call dtrsm('L','L','N','U',k,nrhs,1.d0,piv,m,vec,m)
            if (m>k) call dgemm('N','N',m-k,nrhs,k,-1.d0,piv(k+1,1),m,vec,m,1.d0,vec(k+1,1),m)
            sol(piece(r)%order(1:k),:)=vec(1:k,:)
            deallocate(piv)
        end if
        allocate(pass(m-k,nrhs))
        pass=vec(k+1:m,:)
        deallocate(vec)
    end do
    do r=size(piece),1,-1
        m=piece(r)%m
        k=piece(r)%k
        if (k==0) cycle
        n=size(piece(r)%order)
        allocate(piv(m,k),local(k,nrhs))
        local=sol(piece(r)%order(1:k),:)
        read(lunit,pos=piece(r)%lower,iostat=ios) piv
        if (ios/=0) call front_fail('cannot read diagonal factor')
        if (n>k) then
            allocate(top(k,n-k),tail(n-k,nrhs))
            read(lunit,pos=piece(r)%upper,iostat=ios) top
            if (ios/=0) call front_fail('cannot read upper factor')
            tail=sol(piece(r)%order(k+1:n),:)
            call dgemm('N','N',k,nrhs,n-k,-1.d0,top,k,tail,n-k,1.d0,local,k)
            deallocate(top,tail)
        end if
        call dtrsm('L','U','N','N',k,nrhs,1.d0,piv,m,local,k)
        sol(piece(r)%order(1:k),:)=local
        deallocate(piv,local)
    end do
    do i=1,nrhs
        sol(:,i)=sol(:,i)*fac
    end do
    if (.not.all(ieee_is_finite(sol))) call front_fail('nonfinite solution')
end subroutine

subroutine residuals(aunit,piece,rhs,sol,delta,berr,nthreads)
    ! Re-evaluate all original equations, including entries excluded from
    ! a front after elimination. Use extended precision for the dot products.
    integer, intent(in) :: aunit,nthreads
    type(front_data), intent(in) :: piece(:)
    real(8), intent(in) :: rhs(:,:),sol(:,:)
    real(8), intent(out) :: delta(:,:),berr(:)
    integer, parameter :: ext=selected_real_kind(18)
    real(ext) :: num,den,term
    real(8), allocatable :: data(:,:),part(:,:)
    integer :: r,offset,i,j,col,span,width,q,ios
    berr=0.d0
    do r=1,size(piece)
        width=size(piece(r)%col)
        allocate(data(width,tile),part(width,size(rhs,2)))
        part=sol(piece(r)%col,:)
        read(aunit,pos=piece(r)%original)
        do offset=0,piece(r)%rows-1,tile
            span=min(tile,piece(r)%rows-offset)
            read(aunit,iostat=ios) data(:,1:span)
            if (ios/=0) call front_fail('cannot read matrix for residual')
            !$omp parallel do schedule(static) num_threads(nthreads) private(num,den,term,q,i,col)
            do j=1,size(rhs,2)
                do q=1,span
                    i=piece(r)%first+offset+q-1
                    num=rhs(i,j)
                    den=abs(num)
                    do col=1,width
                        term=real(data(col,q),ext)*real(part(col,j),ext)
                        num=num-term
                        den=den+abs(term)
                    end do
                    delta(i,j)=real(num,8)
                    if (den>0) berr(j)=max(berr(j),real(abs(num)/den,8))
                end do
            end do
            !$omp end parallel do
        end do
        deallocate(data,part)
    end do
    if (.not.all(ieee_is_finite(delta)) .or. .not.all(ieee_is_finite(berr))) call front_fail('nonfinite residual')
end subroutine

subroutine solve_batch(rhs,sol)
    use iso_fortran_env, only: output_unit
    real(8), intent(in) :: rhs(:,:)
    real(8), intent(out) :: sol(:,:)
    type(front_data), allocatable :: piece(:)
    real(8), allocatable :: fac(:),delta(:,:),correction(:,:),berr(:)
    integer, allocatable :: last(:)
    integer :: aunit,lunit,n,nrhs,ios,j,nthreads
    character(8) :: value
    n=size(rhs,1)
    nrhs=size(rhs,2)
    if (.not.all(ieee_is_finite(rhs))) call front_fail('nonfinite load')
    nthreads=1
    call get_environment_variable('BESLE_FRONT_THREADS',value,status=ios)
    if (ios==0) then
        read(value,*,iostat=ios) nthreads
        if (ios/=0 .or. nthreads<1 .or. nthreads>8) call front_fail('expected 1 to 8 front threads')
    end if
    write(*,'(A,3(1X,I0))') ' FRONT order loads threads',n,nrhs,nthreads
    allocate(piece(nreg),last(n),fac(n),delta(n,nrhs),correction(n,nrhs),berr(nrhs))
    call get_environment_variable('BESLE_FRONT_AUDIT',value,status=ios)
    if (ios==0 .and. value=='1') then
        open(newunit=aunit,file='OOC/original.bin',status='new',form='unformatted',access='stream',iostat=ios)
    else
        open(newunit=aunit,status='scratch',form='unformatted',access='stream',iostat=ios)
    end if
    if (ios/=0) call front_fail('cannot create matrix scratch stream')
    open(newunit=lunit,status='scratch',form='unformatted',access='stream',iostat=ios)
    if (ios/=0) call front_fail('cannot create factor scratch stream')
    call pack_matrix(aunit,piece,last,fac)
    flush(aunit)
    call factor_fronts(aunit,lunit,piece,last,fac,nthreads)
    call apply_lu(lunit,piece,fac,rhs,sol)
    call residuals(aunit,piece,rhs,sol,delta,berr,nthreads)
    write(*,'(A,ES24.16E3)') ' FRONT maximum backward error before refinement: ',maxval(berr)
    flush(output_unit)
    call apply_lu(lunit,piece,fac,delta,correction)
    sol=sol+correction
    call residuals(aunit,piece,rhs,sol,delta,berr,nthreads)
    do j=1,nrhs
        write(*,'(A,I0,2(1X,ES24.16E3))') ' FRONT residual ',j,berr(j),maxval(abs(delta(:,j)))
    end do
    close(aunit)
    close(lunit)
    if (.not.all(ieee_is_finite(sol)) .or. any(berr>1.d-10)) call front_fail('componentwise backward error above 1e-10')
    write(*,'(A,I0)') ' FRONT verified right-hand sides: ',nrhs
    flush(output_unit)
end subroutine
