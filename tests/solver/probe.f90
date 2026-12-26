! Small tests of the production Fortran routines, including runtime configuration.
program solver_probe
    use mpi
    use Global_variables, only: C_tot, ELEM_GEO_NODES_global, PHY_NODES_global, &
        Displacement, Traction, dNda_i, N_total, nzA, S_E, scounts_A, b
    use Response_S_S, only: gradient_u, strain_t
    use Global_functions, only: Distr_mat2, Join_mat2
    use Module_Solver, only: Solver_MUMPS, MUMPS_Abort
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ierr, rank, nproc
    character(len=32) :: mode

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)
    call get_command_argument(1, mode)
    if (mode /= 'p3' .and. mode /= 'allocation' .and. mode /= 'wide' .and. nproc /= 2) &
        error stop 'Run with two MPI ranks'
    select case (mode)
    case ('normal')
        call sparse_checks()
        call layout_checks()
        call cohesive_checks()
        if (rank == 0) then
            call regional_lu()
            call deformed_normals()
            call simple_shear()
            call tetrahedron()
        end if
        call scatter_columns()
        if (rank == 0) print *, 'PASS: column distribution'
    case ('singular')
        call singular_system()
        error stop 'MUMPS returned from a singular solve'
    case ('allocation')
        ! Inject the global status into the real handler without exhausting RAM.
        if (nproc /= 8) error stop 'Expected eight ranks for the diagnostic'
        call MUMPS_Abort(rank,6,-13,0)
        error stop 'Allocation error handler returned'
    case ('p3')
        call p3_inputs()
    case ('wide')
        call scatter_wide()
    case ('faces')
        call face_settings()
    case default
        error stop 'Expected normal, singular, allocation, p3, wide or faces'
    end select
    call MPI_Finalize(ierr)

contains
    subroutine face_settings()
        use Set_parameters, only: Setup
        use Global_variables, only: box_face_1, box_face_3, box_face_5, box_face_6, Int_type
        call Setup(rank)
        if (Int_type /= 16) error stop 'Wrong integration subdivision'
        if (any(box_face_1 /= [0,0,0,0,0,1])) error stop 'Wrong Y min'
        if (any(box_face_3 /= [1.d-3,0.d0,0.d0,0.d0,0.d0,1.d0])) error stop 'Wrong Y max'
        if (any(box_face_5 /= [0,1,0,1,0,0])) error stop 'Wrong Z min'
        if (any(box_face_6 /= [0,1,0,1,0,1])) error stop 'Wrong Z max'
        call MPI_Barrier(MPI_COMM_WORLD, ierr)
        if (rank == 0) print *, 'PASS: Y and Z faces and int_type on both ranks'
    end subroutine

    subroutine p3_inputs()
        ! Exercise the production input stages without allocating H/G or solving P3.
        use Set_parameters, only: Setup
        use Global_variables, only: Transient, Quasi_static, Static_steps, BC_groups, &
            fileplace_BCs, n_Materials, Material_coefficients_database, nreg, Mat_reg, ELEM, BCs
        use Int_points, only: Integration_Points
        use Input, only: Prepare_geometry
        use Discretization, only: Subregions_Interfaces, Discretization_Matrices
        use BC_Module, only: BC_Ninterfaces_matrices
        real(8) :: elapsed
        integer :: k
        if (.not.any(nproc == [2,4,8])) error stop 'Expected two, four or eight ranks for P3'
        call Setup(rank)
        if (Transient /= 0 .or. Quasi_static /= 1 .or. Static_steps /= 50) error stop 'Wrong P3 mode'
        if (BC_groups /= 2 .or. fileplace_BCs /= 'Mesh/General/BCs/BCs_DAT/') error stop 'Wrong groups'
        if (n_Materials /= 57 .or. Material_coefficients_database /= 'Composite') error stop 'Wrong materials'
        call Integration_Points(rank,elapsed)
        if (rank == 0) then
            call Prepare_geometry(elapsed)
            if (nreg /= 57 .or. size(ELEM,1) /= 8640) error stop 'Wrong mesh'
            if (count(Mat_reg(:,2)==0) /= 5 .or. count(Mat_reg(:,2)==1) /= 52) error stop 'Wrong material map'
        end if
        call Subregions_Interfaces(nproc,rank,elapsed)
        if (rank == 0) then
            call Discretization_Matrices(elapsed)
            call BC_Ninterfaces_matrices(elapsed,Static_steps)
            do k=1,BC_groups
                if (BCs(k)%nel <= 0 .or. any(BCs(k)%el < 1) .or. any(BCs(k)%el > size(ELEM,1))) &
                    error stop 'Invalid P3 group indices'
                if (.not.all(ieee_is_finite(BCs(k)%bc))) error stop 'Nonfinite group data'
                print *, 'P3 group, elements, load rows:', k, BCs(k)%nel, size(BCs(k)%bc,1)
            end do
            if (any(BCs(1)%bc /= 0.d0) .or. any(BCs(2)%bc(:,1) <= 0.d0)) error stop 'Bad load history'
            write(*,'(A,I0,A)') 'PASS: P3 inputs on ',nproc, &
                ' ranks, 57 regions, 8640 elements, 2 groups, 50 load rows each'
        end if
    end subroutine

    subroutine regional_lu()
        use DRM, only: ordered_right_solve, solve_regional_mass
        ! Non-symmetric F, forced pivots across panels and a partial final
        ! row tile. Form R from a known right solution before overwriting F.
        integer, parameter :: n=103
        integer :: i,j,piv(n),info
        real(8) :: f(n,n),a(n,n),expected(n,n),r(n,n),x(n,n),ref(n,n)
        do j=1,n
            do i=1,n
                f(i,j)=dble(mod(17*i+23*j,31)-15)/n
                expected(i,j)=dble(mod(5*i+7*j,27)-13)/17.d0
            end do
            i=1+mod(j+36,n)
            f(i,j)=4.d0
        end do
        r=matmul(expected,f)
        a=f
        call solve_regional_mass(a,r,x,1,.true.)
        a=f
        call solve_regional_mass(a,r,ref,1,.false.)
        if (.not.all(ieee_is_finite(x)) .or. maxval(abs(x-expected))>1.d-12 .or. &
            maxval(abs(x-ref))>1.d-12 .or. maxval(abs(matmul(x,f)-r))>1.d-12) &
            error stop 'Incorrect regional right solve or permutation'
        ! Exact singularity in the second panel.
        a=0.d0
        do j=1,n
            a(j,j)=1.d0
        end do
        a(35,35)=0.d0
        call ordered_right_solve(n,a,piv,x,info)
        if (info/=35) error stop 'Expected singular regional pivot 35'
        print *, 'PASS: regional mass known solution, LAPACK, residual and singular pivot'
    end subroutine

    subroutine deformed_normals()
        use Response_D_T, only: Normal_vector
        real(8) :: n(3), target(3), ref(3), a(3), b_edge(3)
        integer :: winding, side
        allocate(ELEM_GEO_NODES_global(1,4), PHY_NODES_global(3,4), Displacement(3,4))
        PHY_NODES_global=0.d0
        PHY_NODES_global(2,2)=1.d0
        PHY_NODES_global(3,3)=1.d0
        Displacement=0.d0
        Displacement(2,4)=0.01d0
        Displacement(3,4)=-0.02d0
        a=[1.d0,0.d0,0.01d0]
        b_edge=[0.d0,1.d0,-0.02d0]
        do winding=1,2
            ELEM_GEO_NODES_global(1,:)=[1,1,1+winding,4-winding]
            do side=-1,1,2
                ref=[0.d0,0.d0,dble(side)]
                target=side*[-0.01d0,0.02d0,1.d0]
                target=target/norm2(target)
                call Normal_vector(ref,1,n)
                if (.not.all(ieee_is_finite(n))) error stop 'Nonfinite normal'
                if (maxval(abs(n-target))>1.d-14) error stop 'Winding changed deformed normal'
                if (max(abs(dot_product(n,a)),abs(dot_product(n,b_edge)))>1.d-14) &
                    error stop 'Normal is not perpendicular to both deformed edges'
            end do
        end do
        deallocate(ELEM_GEO_NODES_global, PHY_NODES_global, Displacement)
        print *, 'PASS: tilted face, both windings and outward directions'
    end subroutine

    subroutine simple_shear()
        ! On the z=0 face, t=0. Recover xy shear entirely from u_x=gamma*y.
        real(8), parameter :: gamma=1.d-3, mu=210.d9/(2.d0*1.3d0), lambda=1.5d0*mu
        real(8) :: grad(3,9), stress(3,6), strain(3,6), normal(3)
        integer :: k

        allocate(C_tot(1), ELEM_GEO_NODES_global(1,4), PHY_NODES_global(3,4))
        allocate(Displacement(3,4), Traction(3,4))
        C_tot(1)%C_reg = 0.d0
        C_tot(1)%C_reg(1:3,1:3) = lambda
        do k=1,3
            C_tot(1)%C_reg(k,k) = lambda + 2.d0*mu
            C_tot(1)%C_reg(k+3,k+3) = mu
        end do
        ELEM_GEO_NODES_global(1,:) = [1,1,2,3]
        PHY_NODES_global = 0.d0
        PHY_NODES_global(2,2) = 1.d0
        PHY_NODES_global(3,3) = 1.d0
        dNda_i(1,:) = [-1.d0,1.d0,0.d0]
        dNda_i(2,:) = [-1.d0,0.d0,1.d0]
        normal = [0.d0,0.d0,-1.d0]
        Displacement = 0.d0
        Displacement(3,2) = gamma
        Traction = 0.d0
        call gradient_u(1,1,normal,grad,stress)
        call strain_t(1,grad,strain)
        if (.not.all(ieee_is_finite(stress)) .or. .not.all(ieee_is_finite(strain))) error stop 'Nonfinite tensor'
        if (maxval(abs(stress(:,6)/(mu*gamma)-1.d0)) > 1.d-10) error stop 'Wrong xy stress'
        if (maxval(abs(strain(:,6)-gamma/2.d0)) > 1.d-12) error stop 'Wrong xy strain'
        print *, 'PASS: shear stress (MPa), tensor strain', stress(1,6)/1.d6, strain(1,6)
        call gradient_u(1,1,normal,grad,stress,use_balanced=.true.)
        call strain_t(1,grad,strain)
        if (.not.all(ieee_is_finite(stress)) .or. .not.all(ieee_is_finite(strain))) error stop 'Nonfinite local solve'
        if (maxval(abs(stress(:,6)/(mu*gamma)-1.d0)) > 1.d-10) error stop 'Wrong scaled xy stress'
        if (maxval(abs(strain(:,6)-gamma/2.d0)) > 1.d-12) error stop 'Wrong scaled xy strain'
        ! Three different loads test RHS order and the conversion back to Pa.
        Displacement = 0.d0
        Traction(:,4) = [-1.d6,2.d6,-3.d6]
        call gradient_u(1,1,normal,grad,stress,use_balanced=.true.)
        if (.not.all(ieee_is_finite(stress))) error stop 'Nonfinite normal stress'
        if (maxval(abs(stress(:,3)+Traction(:,4))) > 1.d-7) error stop 'Wrong nodal zz stresses'
        if (maxval(abs(stress(:,1)-stress(:,3)*lambda/(lambda+2.d0*mu))) > 1.d-7) &
            error stop 'Wrong constrained xx stresses'
        print *, 'PASS: balanced shear and three distinct nodal tractions'
        deallocate(C_tot, ELEM_GEO_NODES_global, PHY_NODES_global, Displacement, Traction)
    end subroutine

    subroutine tetrahedron()
        ! Three coordinate faces and one sloping face outside the box faces.
        use Global_variables, only: nreg, POINTS, ELEM, NORMAL_VECTORS, El_reg, &
            Subregions, GEO_NODES_global, BC_elem, box_face_5, IDcomp, nodes_conectivity
        use BC_Module, only: BC_Ninterfaces_matrices
        use Input, only: Check_mesh_orientation
        integer :: i, k
        real(8) :: elapsed

        nreg = 1
        allocate(POINTS(4,3), ELEM(4,3), NORMAL_VECTORS(4,3))
        POINTS = 0.d0
        do i=1,3
            POINTS(i+1,i) = 1.d0
        end do
        ELEM(1,:) = [1,3,2]
        ELEM(2,:) = [1,2,4]
        ELEM(3,:) = [1,4,3]
        ELEM(4,:) = [2,3,4]
        NORMAL_VECTORS(1,:) = [0.d0,0.d0,-1.d0]
        NORMAL_VECTORS(2,:) = [0.d0,-1.d0,0.d0]
        NORMAL_VECTORS(3,:) = [-1.d0,0.d0,0.d0]
        NORMAL_VECTORS(4,:) = 1.d0/sqrt(3.d0)
        call Check_mesh_orientation()
        NORMAL_VECTORS = -NORMAL_VECTORS
        call Check_mesh_orientation()
        NORMAL_VECTORS = -NORMAL_VECTORS

        allocate(El_reg(1,1), Subregions(1,4), ELEM_GEO_NODES_global(4,4), GEO_NODES_global(12,4))
        El_reg(1,1) = 4
        Subregions(1,:) = [1,2,3,4]
        do i=1,4
            k = 3*i
            ELEM_GEO_NODES_global(i,:) = [i,k-2,k-1,k]
            GEO_NODES_global(k-2:k,2:4) = POINTS(ELEM(i,:),:)
        end do
        box_face_5 = 0.d0
        IDcomp = 3 ! Force the shared-node table to grow under bounds checking.
        call BC_Ninterfaces_matrices(elapsed,1)
        if (size(nodes_conectivity,1) /= 4 .or. any(nodes_conectivity(:,2) /= 2)) &
            error stop 'Wrong shared-node count for tetrahedron'
        if (BC_elem(1,1) /= 5 .or. any(BC_elem(1,2:19) /= 0.d0)) error stop 'Lost box constraint'
        if (BC_elem(4,1) /= 0 .or. any(BC_elem(4,2:18:2) /= 1.d0) .or. &
            any(BC_elem(4,3:19:2) /= 0.d0)) error stop 'Sloping face is not traction free'
        print *, 'PASS: fixed base and traction-free sloping face'
    end subroutine

    subroutine sparse_checks()
        use General_Matrices, only: MakeSparse
        use General_Sparce_Vectors, only: trim_partition, complete_rows
        use Vectors_b, only: MATMUL_Mumps
        use Global_functions, only: Par_Div
        integer(8), allocatable :: counts(:), offsets(:), row(:)
        integer(8) :: n, workers
        integer, allocatable :: ir(:), ic(:)
        real(8), allocatable :: matrix(:,:), data(:), x(:,:), y(:,:)
        if (rank/=0) return
        allocate(matrix(2,3))
        matrix = reshape([0.d0,1.d0,2.d0,1.d-24,0.d0,3.d0],[2,3])
        call MakeSparse(matrix,ir,ic,data,n)
        if (n/=3 .or. allocated(matrix)) error stop 'Sparse extent'
        if (any(ir/=[1,2,2]) .or. any(ic/=[2,1,3]) .or. any(data/=[2.d0,1.d0,3.d0])) error stop 'Triplets'
        allocate(row(4),counts(4),offsets(4))
        workers=4
        n=1
        call Par_Div(workers,n,counts,offsets)
        if (any(counts/=[1,0,0,0]) .or. any(offsets/=[0,1,1,1])) error stop 'Empty tail'
        n=12000000001_8
        call Par_Div(workers,n,counts,offsets)
        call trim_partition(counts,offsets,3000000001_8)
        if (any(counts/=[3000000000_8,1_8,0_8,0_8])) error stop '64-bit count trimming'
        row=[1_8,0_8,3000000001_8,0_8]
        call complete_rows(row,3000000005_8)
        if (any(row/=[1_8,3000000001_8,3000000001_8,3000000006_8])) error stop '64-bit row pointer'
        row=[1,0,3,0]
        call complete_rows(row,3_8)
        counts=[1,2,0,0]
        offsets=[0,1,3,3]
        allocate(S_E(4),x(3,1),y(3,1))
        S_E(1)%G_t=[2.d0]
        S_E(1)%col_G=[1]
        S_E(2)%G_t=[3.d0,5.d0]
        S_E(2)%col_G=[2,3]
        x(:,1)=[4.d0,5.d0,6.d0]
        y=-1.d0
        call MATMUL_Mumps(1,offsets,counts,row,x,y)
        if (any(y(:,1)/=[23.d0,0.d0,30.d0])) error stop 'Sparse product near empty row'
        deallocate(S_E)
        print *, 'PASS: sparse triplets, 64-bit offsets, empty row and worker tails'
    end subroutine

    subroutine layout_checks()
        use BESLE_MPI, only: chunk_entries,window_layout,gather_vector,broadcast_buffer
        integer(8), parameter :: big=2147483648_8, blocksize=chunk_entries
        integer(8) :: limits(0:4)
        integer :: lens(4),disp(4)
        integer, allocatable :: ix(:),iy(:)
        real(8), allocatable :: v(:),w(:)
        limits = [0_8,big-3,big-3,big+2,big+blocksize+5]
        call window_layout(limits,big-4,blocksize,lens,disp)
        if (any(lens/=[1,0,5,int(blocksize)-6]) .or. any(disp/=[0,0,1,6])) error stop 'Large window'
        call window_layout(limits,big+blocksize,5_8,lens,disp)
        if (any(lens/=[0,0,0,5]) .or. any(disp/=0)) error stop 'Large remainder'
        allocate(ix(rank*3),v(rank*3))
        if (rank==1) then
            ix=[17,19,23]
            v=[0.125d0,0.375d0,1.5d0]
        end if
        call gather_vector(ix,iy,MPI_COMM_WORLD)
        call gather_vector(v,w,MPI_COMM_WORLD)
        if (rank==0) then
            if (any(iy/=[17,19,23]) .or. any(w/=[0.125d0,0.375d0,1.5d0])) error stop 'Empty root'
        else
            deallocate(iy,w)
            allocate(iy(3),w(3))
        end if
        call broadcast_buffer(iy,MPI_COMM_WORLD)
        call broadcast_buffer(w,MPI_COMM_WORLD)
        if (any(iy/=[17,19,23]) .or. any(w/=[0.125d0,0.375d0,1.5d0])) error stop 'Packed broadcast'
        if (rank==0) print *, 'PASS: 64-bit windows, empty ranks and packed broadcasts'
    end subroutine

    subroutine cohesive_checks()
        use Cohesive_process, only: Cohesive_elapsed, New_cohesive_matrices
        use Global_variables, only: Interfaces, ELEM, El_reg, Cohesive, Transient
        real(8) :: elapsed
        integer :: k
        call Cohesive_elapsed(0.125d0+rank,elapsed)
        if (elapsed/=1.125d0) error stop 'Lost fractional MPI time'
        if (rank/=0) return
        Transient=0
        allocate(Interfaces(2,20),ELEM(2,14),El_reg(2,8),Cohesive(2))
        Interfaces=0
        ELEM=0
        El_reg=0
        Interfaces(1,2:5)=[1,2,1,2]
        Interfaces(2,2:5)=[2,1,2,1]
        Interfaces(:,18)=1
        Interfaces(:,10)=1
        El_reg(:,2)=1
        do k=1,2
            allocate(Cohesive(k)%H_local(9,9),Cohesive(k)%G_local(9,9))
            Cohesive(k)%alloc=0
            Cohesive(k)%H_local=k*1.d0
            Cohesive(k)%G_local=k*10.d0
        end do
        do k=1,2
            call New_cohesive_matrices()
            if (any(Cohesive(1)%H_cohe/=1.d0)) error stop 'Unexpected first cohesive H'
            if (any(Cohesive(2)%H_cohe(:,1)/=2.d0) .or. any(Cohesive(2)%H_cohe(:,2)/=0.d0)) error stop 'Paired H'
            if (any(Cohesive(2)%G_cohe(:,1)/=-20.d0) .or. any(Cohesive(2)%G_cohe(:,2)/=2.d0)) error stop 'Paired G'
            if (any(Cohesive(1)%G_cohe(:,1)/=10.d0) .or. any(Cohesive(1)%G_cohe(:,2)/=0.d0)) error stop 'Lower G'
        end do
        deallocate(Interfaces,ELEM,El_reg,Cohesive)
        print *, 'PASS: optional cohesive H/G assembly, separation, rebuild and MPI double timing'
    end subroutine

    subroutine scatter_columns()
        integer, allocatable :: counts(:), offsets(:)
        real(8), allocatable :: full(:,:), part(:,:)
        integer :: k, first, last, comm
        allocate(counts(2), offsets(2), full(3,5))
        counts = [3,2]
        offsets = [0,3]
        full = reshape([(real(k,8),k=1,15)],shape(full))
        comm = MPI_COMM_WORLD
        call Distr_mat2(nproc,rank,comm,counts,offsets,3,5,full,part)
        first = 1+offsets(rank+1)
        last = first+counts(rank+1)-1
        if (any(part /= full(:,first:last))) error stop 'Wrong MPI column block'
        call MPI_Barrier(MPI_COMM_WORLD, ierr)
    end subroutine

    subroutine scatter_wide()
        ! A dense block larger than 2 GiB, independent of regional mesh sizes.
        integer, parameter :: n=16416
        integer, allocatable :: counts(:), offsets(:)
        real(8), allocatable :: full(:,:), part(:,:)
        integer :: i, j, comm, good, total
        if (nproc /= 8) error stop 'Expected eight ranks for the large block'
        allocate(counts(nproc),offsets(nproc))
        counts = n/nproc
        offsets = [(i*(n/nproc),i=0,nproc-1)]
        if (rank == 0) then
            allocate(full(n,n))
            do j=1,n
                do i=1,n
                    full(i,j) = real((j-1)*n+i,8)
                end do
            end do
        else
            allocate(full(1,1))
        end if
        comm = MPI_COMM_WORLD
        call Distr_mat2(nproc,rank,comm,counts,offsets,n,n,full,part)
        good = 0
        do j=1,counts(rank+1)
            do i=1,n
                if (part(i,j) == real((offsets(rank+1)+j-1)*n+i,8)) good = good+1
            end do
        end do
        call MPI_Allreduce(good,total,1,MPI_INTEGER,MPI_SUM,comm,ierr)
        if (total /= n*n) error stop 'Truncated or misplaced column block'
        if (rank==0) full=-1.d0
        call Join_mat2(nproc,rank,comm,counts,offsets,part,full)
        if (rank==0) then
            do j=1,n
                do i=1,n
                    if (full(i,j)/=real((j-1)*n+i,8)) error stop 'Large join changed a value'
                end do
            end do
            print *, 'PASS: large Join_mat2',total,'values',8_8*total,'bytes'
        end if
        if (rank == 0) print *, 'PASS: large Distr_mat2',total,'values',8_8*total,'bytes'
    end subroutine

    subroutine singular_system()
        ! Exact duplicate rows trigger a numerical singularity without exhausting RAM.
        real(8) :: elapsed
        N_total = 2
        block
            use Global_variables, only: nreg
            nreg=1
        end block
        nzA = 4_8
        if (rank == 0) then
            allocate(b(2,1), S_E(1), scounts_A(1))
            b(:,1) = [1.d0,2.d0]
            scounts_A(1) = nzA
            S_E(1)%row_A = [1,1,2,2]
            S_E(1)%col_A = [1,2,1,2]
            S_E(1)%At = [1.d0,1.d0,1.d0,1.d0]
        end if
        call Solver_MUMPS(rank,nproc,elapsed)
    end subroutine
end program
