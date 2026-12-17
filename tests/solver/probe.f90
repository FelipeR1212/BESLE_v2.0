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
        if (rank == 0) call simple_shear()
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
