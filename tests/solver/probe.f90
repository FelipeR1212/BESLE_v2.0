! Small tests of the production Fortran routines, independent of the namelist.
program solver_probe
    use mpi
    use Global_variables, only: C_tot, ELEM_GEO_NODES_global, PHY_NODES_global, &
        Displacement, Traction, dNda_i, N_total, nzA, S_E, scounts_A, b
    use Response_S_S, only: gradient_u, strain_t
    use Global_functions, only: Distr_mat2
    use Module_Solver, only: Solver_MUMPS
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ierr, rank, nproc
    character(len=32) :: mode

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)
    call get_command_argument(1, mode)
    if (nproc /= 2) error stop 'Run with two MPI ranks'
    select case (mode)
    case ('normal')
        if (rank == 0) then
            call simple_shear()
            call tetrahedron()
        end if
        call scatter_columns()
        if (rank == 0) print *, 'PASS: column distribution'
    case ('singular')
        call singular_system()
        error stop 'MUMPS returned from a singular solve'
    case default
        error stop 'Expected normal or singular'
    end select
    call MPI_Finalize(ierr)

contains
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
        deallocate(C_tot, ELEM_GEO_NODES_global, PHY_NODES_global, Displacement, Traction)
    end subroutine

    subroutine tetrahedron()
        ! Three coordinate faces and one sloping face outside the box faces.
        use Global_variables, only: nreg, POINTS, ELEM, NORMAL_VECTORS, El_reg, &
            Subregions, GEO_NODES_global, BC_elem, box_face_5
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
        call BC_Ninterfaces_matrices(elapsed,1)
        if (BC_elem(1,1) /= 5 .or. any(BC_elem(1,2:19) /= 0.d0)) error stop 'Lost box constraint'
        if (BC_elem(4,1) /= 0 .or. any(BC_elem(4,2:18:2) /= 1.d0) .or. &
            any(BC_elem(4,3:19:2) /= 0.d0)) error stop 'Sloping face is not traction free'
        print *, 'PASS: fixed base and traction-free sloping face'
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

    subroutine singular_system()
        ! Exact duplicate rows trigger a numerical singularity without exhausting RAM.
        real(8) :: elapsed
        N_total = 2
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
