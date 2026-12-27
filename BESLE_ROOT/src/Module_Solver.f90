!
!  This file is part of MUMPS 5.0.2, released
!  on Fri Jul 15 09:12:54 UTC 2016
!
      MODULE Module_Solver

      USE Global_variables
      USE Global_functions

      ! 512 MiB at most for REAL(8), below the MS-MPI message size limit.
      USE BESLE_MPI, ONLY: chunk_entries
      PRIVATE :: chunk_entries
      PRIVATE :: choose_z_datum, datum_error, check_z_constraints, prepare_z_column, project_z_rhs, finish_z_solution

      CONTAINS

!     Evaluate only on the host, after assembly. This is also the guard
!     for retaining a small linear transient's single in-memory factor.
      LOGICAL FUNCTION shared_transient_block(nt)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: nt
      INTEGER(8) :: dense_size
      INTEGER :: shared_status, recovery_status
      CHARACTER(8) :: shared_cpu, postprocessor
      shared_transient_block = .FALSE.
      IF (nt<=4 .OR. Transient/=1 .OR. Failure/=0 .OR. Working_memory/=0) RETURN
      CALL GET_ENVIRONMENT_VARIABLE('BESLE_LOCAL_SHARED_CPU',shared_cpu,STATUS=shared_status)
      CALL GET_ENVIRONMENT_VARIABLE('BESLE_STRESS_RECOVERY',postprocessor,STATUS=recovery_status)
      IF (shared_status/=0 .OR. recovery_status/=0) RETURN
      dense_size=INT(N_total,8)*N_total
      shared_transient_block = shared_cpu=='1' .AND. postprocessor=='balanced' .AND. &
          dense_size<=33554432_8 .AND. nzA>=(dense_size+7_8)/8_8
      END FUNCTION shared_transient_block

!     Translation datum for a linear single-region problem with only translation
!     in Z free. No face is supported and no physical load is added. This
!     path reports the component of the discrete RHS outside the range of A.
      SUBROUTINE datum_error(message)
      USE, INTRINSIC :: iso_fortran_env, ONLY: output_unit
      USE mpi
      IMPLICIT NONE
      CHARACTER(*), INTENT(IN) :: message
      INTEGER :: ierr
      WRITE(*,'(A)') ' BESLE DATUM ERROR: '//message
      FLUSH(output_unit)
      CALL MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      ERROR STOP 1
      END SUBROUTINE datum_error

!     Decide once, before either solver is entered. Only rank zero owns
!     the effective element boundary data. Never select by mesh filename.
      SUBROUTINE select_static_datum(me)
      USE mpi
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: me
      INTEGER :: ierr
      IF (me==0) CALL choose_z_datum()
      CALL MPI_BCAST(mean_z_active,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      END SUBROUTINE select_static_datum

      SUBROUTINE choose_z_datum()
      IMPLICIT NONE
      CHARACTER(32) :: choice
      INTEGER :: status
      LOGICAL :: requested

      mean_z_active=.FALSE.
      orient_static_normals=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('BESLE_STATIC_DATUM',choice,STATUS=status)
      IF (status==1 .OR. (status==0 .AND. choice=='')) choice='auto'
      IF (status<0 .OR. status>1) CALL datum_error('invalid option')
      SELECT CASE (choice)
      CASE ('legacy')
        WRITE(*,'(A)') ' WARNING: legacy static solve requested. No rigid translation is removed.'
        RETURN
      CASE ('auto','mean-z')
        requested=choice=='mean-z'
      CASE DEFAULT
        CALL datum_error('invalid option')
      END SELECT

      ! A physical Z support does not remove the need for a true unit
      ! normal. This flag affects recovery only, including grouped loads.
      ! The explicit legacy path above retains its original orientation.
      orient_static_normals=nreg==1 .AND. Transient==0 .AND. Quasi_static==1 .AND. &
                            Failure==0 .AND. Crack==0
      IF (orient_static_normals) WRITE(*,'(A)') ' Static recovery: full normal orientation'

      IF (nreg/=1 .OR. Transient/=0 .OR. Quasi_static/=1 .OR. &
          BC_groups/=0 .OR. Bodyforces/=0 .OR. Failure/=0 .OR. Crack/=0 .OR. ANY(Config_BC/=0)) THEN
        IF (requested) CALL datum_error('requires one static increment, one region and face data')
        RETURN
      END IF
      IF (Static_steps/=1) THEN
        IF (requested) CALL datum_error('requires a single solve')
        RETURN
      END IF
      IF (.NOT.ALLOCATED(BC_elem)) CALL datum_error('missing boundary conditions')
      IF (SIZE(BC_elem,2)/=19) CALL datum_error('unsupported mesh')
      IF (ANY(BC_elem(:,6:18:6)/=1.d0)) THEN
        IF (requested) CALL datum_error('Z displacement already prescribed')
        RETURN
      END IF
      ! With no Z support, never erase prescribed vertical loads or
      ! conceal an incompatible problem behind a projected solution.
      IF (ANY(BC_elem(:,7:19:6)/=0.d0)) CALL datum_error('nonzero Z traction')
      mean_z_active=.TRUE.
      WRITE(*,'(A)') ' Static datum: mean-z ('//TRIM(choice)//')'
      END SUBROUTINE choose_z_datum

      SUBROUTINE check_z_constraints()
      USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
      IMPLICIT NONE
      REAL(8), ALLOCATABLE :: modes(:,:), work(:)
      REAL(8) :: low(3), high(3), center(3), span, pos(3), values(5), dummy(1)
      INTEGER :: node, el, col, m, ierr

      IF (.NOT.ALLOCATED(PHY_NODES_global)) CALL datum_error('missing geometry')
      IF (N_total<9 .OR. SIZE(BC_elem,1,kind=8)*9/=N_total .OR. &
          SIZE(PHY_NODES_global,1)/=N_total/3) CALL datum_error('unsupported mesh')
      ! Rigid modes [Tx,Ty,Rx,Ry,Rz], restricted to prescribed components.
      ! Centering and scaling make the rank test independent of length units.
      low=MINVAL(PHY_NODES_global(:,2:4),DIM=1)
      high=MAXVAL(PHY_NODES_global(:,2:4),DIM=1)
      center=(low+high)/2.d0
      span=MAXVAL(high-low)
      IF (.NOT.ieee_is_finite(span) .OR. span<=0.d0) CALL datum_error('degenerate mesh')
      m=2*(N_total/3)
      ALLOCATE(modes(m,5),work(m+320))
      modes=0.d0
      DO node=1,N_total/3
        el=(node-1)/3+1
        col=2+6*MOD(node-1,3)
        pos=(PHY_NODES_global(node,2:4)-center)/span
        IF (BC_elem(el,col)==0.d0) modes(2*node-1,:)=[1.d0,0.d0,0.d0,pos(3),-pos(2)]
        IF (BC_elem(el,col+2)==0.d0) modes(2*node,:)=[0.d0,1.d0,-pos(3),0.d0,pos(1)]
      END DO
      CALL DGESVD('N','N',m,5,modes,m,values,dummy,1,dummy,1,work,SIZE(work),ierr)
      IF (ierr/=0) CALL datum_error('constraint rank unavailable')
      IF (.NOT.ALL(ieee_is_finite(values)) .OR. values(5)<=m*EPSILON(1.d0)*values(1)) &
        CALL datum_error('additional free rigid mode')
      END SUBROUTINE check_z_constraints

      SUBROUTINE prepare_z_column(saved)
      USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
      IMPLICIT NONE
      REAL(8), ALLOCATABLE, INTENT(OUT) :: saved(:)
      REAL(8), ALLOCATABLE :: rigid(:)
      INTEGER :: k, row, col
      INTEGER(8) :: entry

      CALL check_z_constraints()
      ! B equals A with one Z column replaced by its diagonal only. Keep
      ! this column to check the original equations after the two solves.
      ALLOCATE(saved(N_total),rigid(N_total))
      saved=0.d0
      rigid=0.d0
      DO k=1,SIZE(scounts_A)
        DO entry=1,scounts_A(k)
          col=S_E(k)%col_A(entry)
          IF (MOD(col,3)/=0) CYCLE
          row=S_E(k)%row_A(entry)
          rigid(row)=rigid(row)+S_E(k)%At(entry)
          IF (col==3) THEN
            saved(row)=S_E(k)%At(entry)
            IF (row/=3) S_E(k)%At(entry)=0.d0
          END IF
        END DO
      END DO
      IF (.NOT.ALL(ieee_is_finite(rigid)) .OR. .NOT.ALL(ieee_is_finite(saved)) .OR. &
          ABS(saved(3))<=TINY(1.d0)) &
        CALL datum_error('invalid translation column')
      IF (MAXVAL(ABS(rigid))>64.d0*EPSILON(1.d0)*N_total*ABS(saved(3))) &
        CALL datum_error('translation is not a null mode')
      END SUBROUTINE prepare_z_column

      SUBROUTINE project_z_rhs(rhs,removed)
      USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
      IMPLICIT NONE
      REAL(8), INTENT(INOUT) :: rhs(:)
      REAL(8), ALLOCATABLE, INTENT(OUT) :: removed(:)
      REAL(8) :: length, defect

      ! B^T q = e_3 makes q orthogonal to all columns retained in B.
      ! The missing column is dependent because A annihilates rigid Z.
      IF (.NOT.ALL(ieee_is_finite(b(:,1)))) CALL datum_error('invalid loading')
      length=NORM2(rhs)
      IF (.NOT.ieee_is_finite(length) .OR. length<=TINY(1.d0)) CALL datum_error('invalid left null mode')
      rhs=rhs/length
      removed=rhs*DOT_PRODUCT(rhs,b(:,1))
      defect=NORM2(removed)/MAX(NORM2(b(:,1)),TINY(1.d0))
      WRITE(*,'(A,ES24.16)') ' Mean-Z relative RHS projection: ',defect
      ! Bound the discrete load correction independently of VTK acceptance.
      IF (.NOT.ieee_is_finite(defect) .OR. defect>1.d-5) CALL datum_error('incompatible discrete loading')
      rhs=b(:,1)-removed
      END SUBROUTINE project_z_rhs

      SUBROUTINE finish_z_solution(x,saved,removed)
      USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
      IMPLICIT NONE
      REAL(8), INTENT(INOUT) :: x(:)
      REAL(8), INTENT(IN) :: saved(:),removed(:)
      REAL(8), ALLOCATABLE :: residual(:)
      REAL(8) :: relative,scale,original
      INTEGER :: k,row,col
      INTEGER(8) :: entry

      ! The replaced unknown is auxiliary. Set it to zero, then choose
      ! mean collocation Z = 0 before recovering tractions and tensors.
      x(3)=0.d0
      x(3::3)=x(3::3)-SUM(x(3::3))/SIZE(x(3::3))
      residual=saved*x(3)-b(:,1)
      DO k=1,SIZE(scounts_A)
        DO entry=1,scounts_A(k)
          col=S_E(k)%col_A(entry)
          IF (col==3) CYCLE
          row=S_E(k)%row_A(entry)
          residual(row)=residual(row)+S_E(k)%At(entry)*x(col)
        END DO
      END DO
      scale=MAX(NORM2(b(:,1)),TINY(1.d0))
      relative=NORM2(residual+removed)/scale
      original=NORM2(residual)/scale
      WRITE(*,'(A,ES24.16)') ' Mean-Z residual against original RHS: ',original
      WRITE(*,'(A,ES24.16)') ' Mean-Z residual against projected RHS: ',relative
      IF (.NOT.ALL(ieee_is_finite(x)) .OR. .NOT.ieee_is_finite(relative) .OR. &
          .NOT.ieee_is_finite(original) .OR. relative>SQRT(EPSILON(1.d0))) CALL datum_error('projected system residual')
      WRITE(*,'(A)') ' WARNING: mean-Z datum set before recovery. Absolute Z depends on this choice.'
      END SUBROUTINE finish_z_solution

      SUBROUTINE Solver_MUMPS(me,nt,time,reuse,keep)

      USE mpi
      IMPLICIT NONE
      INCLUDE 'dmumps_struc.h'
      TYPE (DMUMPS_STRUC), SAVE :: mumps_par
      LOGICAL, OPTIONAL, INTENT(IN) :: reuse, keep
      LOGICAL :: solve_only, keep_factors, local_dense, mean_z
      REAL(8), ALLOCATABLE :: saved_z(:),removed_z(:)
      INTEGER IERR, I
      !REAL(8), ALLOCATABLE :: b(:,:), A_values(:)
      !INTEGER, ALLOCATABLE :: rows_A(:), columns_A(:)

      INTEGER :: me, nt, sub_nt, j, root=0, status(MPI_STATUS_SIZE)
      REAL(8) :: t1, t2, duration, time

      t1 = MPI_Wtime();
      CALL MPI_BARRIER(MPI_COMM_WORLD,IERR);

      IF (me.EQ.0) THEN

        WRITE (*,*) '----------------------------------------------------------------------------'
        WRITE (*,*) ' '
        WRITE (*,'(A)',advance='no') ' 8. Solver MUMPS'
        WRITE (*,*) ' '
      END IF

      solve_only = .FALSE.
      keep_factors = .FALSE.
      IF (PRESENT(reuse)) solve_only = reuse
      IF (PRESENT(keep)) keep_factors = keep
      mean_z=mean_z_active
      IF (mean_z .AND. me==0) THEN
        IF (solve_only .OR. keep_factors) CALL datum_error('requires a single solve')
        CALL prepare_z_column(saved_z)
      END IF
      IF (solve_only) THEN
        IF (me.EQ.0) THEN
          mumps_par%RHS = b(:,1)
          IF (Transient==1) THEN
            WRITE(*,*) '    -- Reuse transient LU factors for updated right-hand side.'
          ELSE
            WRITE(*,*) '    -- Reuse static LU factors for updated load.'
          END IF
        END IF
        mumps_par%JOB = 3
      ELSE
! Define a communicator for the package.
      mumps_par%COMM = MPI_COMM_WORLD

      IF (me.EQ.0) THEN
           WRITE (*,*) ' '
      	   WRITE (*,*) '     -- Define a communicator for the package.'
      END IF
!  Initialize an instance of the package
      IF (me==0) WRITE (*,*) '     -- Initialize an instance of the package'
      mumps_par%WRITE_PROBLEM = 'A_values'
      mumps_par%JOB = -1
      mumps_par%SYM = 0
      mumps_par%PAR = 0

      CALL DMUMPS(mumps_par)
      IF (mumps_par%INFOG(1).LT.0) THEN
       CALL MUMPS_Abort(me,mumps_par%JOB,mumps_par%INFOG(1),mumps_par%INFOG(2))
      END IF



!  Define problem on the host (processor 0)

      IF (me.EQ.0) THEN
      	   WRITE (*,*) '     -- Define problem on all processors except the host.'
		   WRITE (*,*) '        Size: N = ', N_total, 'NZ = ', nzA
      END IF

      IF ( mumps_par%MYID .eq. 0 ) THEN

        mumps_par%ICNTL(14) = 50
        IF (Transient.EQ.0.AND.nreg.GT.1) THEN
          ! Keep the assembled matrix distributed across nt-1 workers.
          ! With a sequential root, MUMPS may still split it when the
          ! number of workers exceeds ICNTL(13). For small interfaces
          ! with more than three workers keep that last front intact.
          mumps_par%ICNTL(13) = 1
          IF (nt>4 .AND. INT(N_total,8)*N_total <= 67108864_8) THEN
            ! SCOTCH avoids the split intermediate fronts observed with
            ! automatic METIS ordering on the small Windows interface test.
            ! The matrix remains distributed and the solve remains exact LU.
            mumps_par%ICNTL(6) = 0
            mumps_par%ICNTL(7) = 3
            WRITE(*,*) '    -- Requesting SCOTCH for small static interfaces.'
            mumps_par%ICNTL(13) = nt-1
          END IF
          WRITE(*,*) '    -- Static interfaces: sequential MUMPS root.'
          WRITE(*,'(A,I0)') ' MUMPS root threshold (ICNTL(13)): ',mumps_par%ICNTL(13)
        END IF
        mumps_par%ICNTL(22) = Out_of_core
        ! The Windows launcher knows when local MPI ranks outnumber CPUs.
        ! Only the opt-in linear transient profile uses one symbolic block
        ! in this case. Keep all MPI ranks for assembly, input and solve.
        ! Limit a dense factor to 256 MiB and at most 8x the input entries.
        local_dense = shared_transient_block(nt)
        IF (local_dense) THEN
          mumps_par%ICNTL(6) = 0
          mumps_par%ICNTL(13) = nt - 1
          mumps_par%ICNTL(15) = -N_total
          mumps_par%ICNTL(22) = 0
          WRITE(*,'(A,I0)') ' MUMPS shared CPU transient, single block of size ',N_total
        END IF
        ! For small static interface matrices, skip asynchronous disk I/O.
        ! This bounds only the size of a dense input, not total solver memory.
        ! Keep explicit memory limits and the large-model out-of-core path.
        IF (Transient==0 .AND. nreg>1 .AND. Working_memory==0) THEN
          IF (INT(N_total,8)*N_total <= 67108864_8) mumps_par%ICNTL(22) = 0
        END IF
        WRITE(*,'(A,I0)') ' MUMPS out-of-core (ICNTL(22)): ',mumps_par%ICNTL(22)
        mumps_par%ICNTL(23) = 1024*Working_memory
        WRITE(*,'(A,I0)') ' MUMPS ICNTL(23) in MB (0 = automatic): ',mumps_par%ICNTL(23)
        mumps_par%ICNTL(4) = 1
        IF (Transient.EQ.0.AND.nreg.GT.1) mumps_par%ICNTL(4) = 2
		mumps_par%ICNTL(5) = 0
		mumps_par%ICNTL(18) = 3

        mumps_par%N = N_total
        mumps_par%NNZ = nzA
        IF (nreg>1) CALL trace_assembly()

		ALLOCATE( mumps_par%RHS ( mumps_par%N  ) )
		mumps_par%RHS = b(:,1)


	  END IF

	  sub_nt = nt-1

	  IF (mumps_par%MYID .EQ. 0 ) THEN

	  		DO j=1,sub_nt

				CALL MPI_Send(scounts_A(j),1,MPI_INTEGER8,j,100,MPI_COMM_WORLD,IERR)

		    END DO

	  ELSE

		CALL MPI_Recv(mumps_par%NNZ_loc,1,MPI_INTEGER8,0,100,MPI_COMM_WORLD,status,IERR )

	  END IF

      IF (me/=0) THEN
        ALLOCATE( mumps_par%IRN_loc(mumps_par%NNZ_loc) )
		ALLOCATE(mumps_par%JCN_loc(mumps_par%NNZ_loc) )
		ALLOCATE(mumps_par%A_loc(mumps_par%NNZ_loc) )
	  END IF

	   IF (mumps_par%MYID .EQ. 0 ) THEN

	  		DO j=1,sub_nt

				! FIX: counts are INTEGER(8); send in chunks (< 2 GB per message)
				CALL Send_int_chunks(S_E(j)%row_A,scounts_A(j),j,101)
				CALL Send_int_chunks(S_E(j)%col_A,scounts_A(j),j,102)
                CALL Send_real_chunks(S_E(j)%At,scounts_A(j),j,103)
                ! A completed blocking send transfers ownership to the worker.
                ! Static repeated solves use its retained copy and LU factors.
                IF (keep_factors) DEALLOCATE(S_E(j)%row_A,S_E(j)%col_A,S_E(j)%At)

		    END DO

	  ELSE

			CALL Recv_int_chunks(mumps_par%IRN_loc,mumps_par%NNZ_loc,0,101)
			CALL Recv_int_chunks(mumps_par%JCN_loc,mumps_par%NNZ_loc,0,102)
			CALL Recv_real_chunks(mumps_par%A_loc,mumps_par%NNZ_loc,0,103)

	  END IF

      mumps_par%OOC_TMPDIR = 'OOC'

!  Call package for solution

      IF (me.EQ.0) THEN
      	   WRITE (*,*) '     -- Call package for solution.'
      END IF

      mumps_par%JOB = 6
      IF (mean_z .AND. me==0) THEN
        mumps_par%ICNTL(9)=0
        mumps_par%RHS=0.d0
        mumps_par%RHS(3)=1.d0
      END IF
      IF (keep_factors) THEN
        mumps_par%JOB = 1
        CALL DMUMPS(mumps_par)
        IF (mumps_par%INFOG(1).LT.0) THEN
          CALL MUMPS_Abort(me,mumps_par%JOB,mumps_par%INFOG(1),mumps_par%INFOG(2))
        END IF
        IF (me.EQ.0) THEN
          WRITE(*,'(A,2(1X,I0))') ' MUMPS estimated out-of-core MB (maximum, sum):',mumps_par%INFOG(26:27)
        END IF
        mumps_par%JOB = 5
      END IF
      END IF

      CALL DMUMPS(mumps_par)

      IF (mumps_par%INFOG(1).LT.0) THEN
       CALL MUMPS_Abort(me,mumps_par%JOB,mumps_par%INFOG(1),mumps_par%INFOG(2))
      END IF
      IF (mean_z) THEN
        IF (me==0) THEN
          CALL project_z_rhs(mumps_par%RHS,removed_z)
          mumps_par%ICNTL(9)=1
        END IF
        ! Reuse the same distributed LU for the projected forward solve.
        mumps_par%JOB=3
        CALL DMUMPS(mumps_par)
        IF (mumps_par%INFOG(1)<0) THEN
          CALL MUMPS_Abort(me,mumps_par%JOB,mumps_par%INFOG(1),mumps_par%INFOG(2))
        END IF
        IF (me==0) CALL finish_z_solution(mumps_par%RHS,saved_z,removed_z)
      END IF
!  Solution has been assembled on the host

      IF (me.EQ.0) THEN
           WRITE(*,'(A,4(1X,I0))') ' MUMPS INFOG(18,19,21,22):',mumps_par%INFOG(18:19),mumps_par%INFOG(21:22)
           IF (Transient.EQ.1) WRITE(*,'(A,I0)') ' MUMPS refinement steps: ',mumps_par%INFOG(15)
      	   WRITE (*,*) '     -- Solution has been assembled on the host.'
      END IF

      IF ( mumps_par%MYID .eq. 0 ) THEN

        ALLOCATE( x_BEM ( mumps_par%N,1  ) )
        x_BEM(:,1) = mumps_par%RHS
      END IF
      IF (.NOT.keep_factors) THEN
!  Deallocate user data

      IF (me.EQ.0) THEN
      	   WRITE (*,*) '     -- Deallocate user data.'
      END IF

	  IF (me/=0) THEN
	  	DEALLOCATE( mumps_par%IRN_loc )
      	DEALLOCATE( mumps_par%JCN_loc )
      	DEALLOCATE( mumps_par%A_loc   )
	  END IF
      IF ( mumps_par%MYID .eq. 0 )THEN
        DEALLOCATE( mumps_par%RHS )
      END IF
!  Destroy the instance (deallocate internal data structures)

      IF (me.EQ.0) THEN
      	   WRITE (*,*) '     -- Destroy the instance (deallocate internal data structures).'
      END IF
      mumps_par%JOB = -2
      CALL DMUMPS(mumps_par)
      IF (mumps_par%INFOG(1).LT.0) THEN
       CALL MUMPS_Abort(me,mumps_par%JOB,mumps_par%INFOG(1),mumps_par%INFOG(2))
      END IF

      END IF
      !---------------------------------------------------------------------------------
      t2 = MPI_Wtime()
      duration = t2-t1
      CALL MPI_REDUCE(duration,time,1,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,IERR);
      IF (me.EQ.0) THEN
	    WRITE (*,*) ' '
        WRITE(*,'(A,F15.3,A)') '                                  ...COMPLETED! (Time :',time,'s)'
        WRITE (*,*) ''
      END IF
      CALL MPI_Bcast(time,1,MPI_DOUBLE_PRECISION,root,MPI_COMM_WORLD,IERR)
      !---------------------------------------------------------------------------------

      END SUBROUTINE Solver_MUMPS

!     FIX: a negative INFOG(1) used to jump to the normal end of the solver
!     (printing "COMPLETED!") and the run continued with an undefined solution.
!     INFOG(1) is identical on all processes, so every rank calls MPI_ABORT.
      SUBROUTINE MUMPS_Abort(me,job,infog1,infog2)
      USE, INTRINSIC :: iso_fortran_env, ONLY: output_unit
      USE mpi
      IMPLICIT NONE
      INTEGER :: me, job, infog1, infog2, ierr
      IF (me.EQ.0) THEN
        WRITE(*,*) ' '
        WRITE(*,'(A,I3,A,I6,A,I12)') ' MUMPS ERROR (JOB=',job,'): INFOG(1)=',infog1,'  INFOG(2)=',infog2
        IF ((infog1.EQ.-9).OR.(infog1.EQ.-19)) THEN
          WRITE(*,*) ' Insufficient MUMPS workspace. Review ICNTL(14), ICNTL(23) and available memory.'
        ELSEIF (infog1.EQ.-13) THEN
          WRITE(*,*) ' Memory allocation failed. Reduce the problem size or the number of'
          WRITE(*,*) ' MPI processes per node. Check available memory and disk space.'
        ELSEIF (infog1.EQ.-10) THEN
          WRITE(*,*) ' Numerically singular matrix: check the boundary conditions.'
        END IF
        WRITE(*,*) ' See the MUMPS Users Guide (INFOG(1)). BESLE ABORTED.'
        FLUSH(output_unit)
      END IF
!     All ranks returned from DMUMPS with the same global error. An early
!     MPI_ABORT from a worker can terminate rank zero before it flushes.
      CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
      CALL MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      END SUBROUTINE MUMPS_Abort

!     Use 64-bit offsets and a bounded default-integer count per MPI call.
      SUBROUTINE Send_int_chunks(buf,n,dest,tag)
      USE mpi
      IMPLICIT NONE
      INTEGER(8) :: n, i0, nc
      INTEGER :: buf(*), dest, tag, ierr
      i0 = 1
      DO WHILE (i0.LE.n)
        nc = MIN(chunk_entries, n-i0+1)
        CALL MPI_Send(buf(i0),INT(nc),MPI_INTEGER,dest,tag,MPI_COMM_WORLD,ierr)
        i0 = i0 + nc
      END DO
      END SUBROUTINE Send_int_chunks

      SUBROUTINE Recv_int_chunks(buf,n,src,tag)
      USE mpi
      IMPLICIT NONE
      INTEGER(8) :: n, i0, nc
      INTEGER :: buf(*), src, tag, ierr, status(MPI_STATUS_SIZE)
      i0 = 1
      DO WHILE (i0.LE.n)
        nc = MIN(chunk_entries, n-i0+1)
        CALL MPI_Recv(buf(i0),INT(nc),MPI_INTEGER,src,tag,MPI_COMM_WORLD,status,ierr)
        i0 = i0 + nc
      END DO
      END SUBROUTINE Recv_int_chunks

      SUBROUTINE Send_real_chunks(buf,n,dest,tag)
      USE mpi
      IMPLICIT NONE
      INTEGER(8) :: n, i0, nc
      REAL(8) :: buf(*)
      INTEGER :: dest, tag, ierr
      i0 = 1
      DO WHILE (i0.LE.n)
        nc = MIN(chunk_entries, n-i0+1)
        CALL MPI_Send(buf(i0),INT(nc),MPI_REAL8,dest,tag,MPI_COMM_WORLD,ierr)
        i0 = i0 + nc
      END DO
      END SUBROUTINE Send_real_chunks

      SUBROUTINE Recv_real_chunks(buf,n,src,tag)
      USE mpi
      IMPLICIT NONE
      INTEGER(8) :: n, i0, nc
      REAL(8) :: buf(*)
      INTEGER :: src, tag, ierr, status(MPI_STATUS_SIZE)
      i0 = 1
      DO WHILE (i0.LE.n)
        nc = MIN(chunk_entries, n-i0+1)
        CALL MPI_Recv(buf(i0),INT(nc),MPI_REAL8,src,tag,MPI_COMM_WORLD,status,ierr)
        i0 = i0 + nc
      END DO
      END SUBROUTINE Recv_real_chunks

! Opt-in diagnostic for comparing large sparse patterns before factorization.
! Report two independent partitions of the rows. Entries use one-based
! coordinates, code = (row-1)*N + column. This diagnostic never changes A.
      SUBROUTINE trace_assembly()
      USE iso_fortran_env, ONLY: output_unit
      IMPLICIT NONE
      CHARACTER(8) :: flag
      INTEGER :: ios, k, r, col, bucket, group, nblocks, small
      INTEGER(8) :: j, code, count, sums, parity
      INTEGER(8), ALLOCATABLE :: degree(:), indices(:), xor_code(:)
      REAL(8) :: coefficient
      flag = ' '
      CALL GET_ENVIRONMENT_VARIABLE('BESLE_TRACE_ASSEMBLY',flag,STATUS=ios)
      IF (ios/=0 .OR. flag/='1') RETURN
      ! The diagnostic is for <= 100k rows. The bounded bucket sums fit int64.
      IF (N_total>100000 .OR. nzA>2000000000_8) THEN
          WRITE(*,*) 'Assembly trace exceeds diagnostic size limit.'
          RETURN
      END IF
      ALLOCATE(degree(N_total),indices(N_total),xor_code(N_total))
      degree=0
      indices=0
      xor_code=0
      small=0
      DO k=1,SIZE(scounts_A)
        DO j=1,scounts_A(k)
          r=S_E(k)%row_A(j)
          col=S_E(k)%col_A(j)
          code=(r-1_8)*N_total+col
          degree(r)=degree(r)+1
          indices(r)=indices(r)+code
          xor_code(r)=IEOR(xor_code(r),code)
          coefficient=S_E(k)%At(j)
          IF (ABS(coefficient)<1.D-23) THEN
            small=small+1
            IF (small<=4096) WRITE(*,'(A,2(1X,I0),1X,ES24.16E3)') 'A_SMALL',r,col,coefficient
          END IF
        END DO
      END DO
      nblocks=(N_total+63)/64
      DO group=1,2
        DO bucket=1,nblocks
          count=0
          sums=0
          parity=0
          DO j=1,64
            IF (group==1) THEN
              r=INT(64*(bucket-1)+j)
            ELSE
              r=INT((j-1)*nblocks+bucket)
            END IF
            IF (r>N_total) EXIT
            count=count+degree(r)
            sums=sums+indices(r)
            parity=IEOR(parity,xor_code(r))
          END DO
          WRITE(*,'(A,5(1X,I0))') 'A_BLOCK',group,bucket,count,sums,parity
        END DO
      END DO
      WRITE(*,'(A,3(1X,I0))') 'A_END',N_total,nzA,small
      FLUSH(output_unit)
      END SUBROUTINE trace_assembly

      END MODULE Module_Solver
