!===============================================================================!
! Runtime configuration for BESLE.
!
! Values are initialized with the legacy Set_parameters.f90 defaults and may be
! overridden from BESLE.nml without recompiling the solver. Rank 0 reads and
! validates the file, then broadcasts the effective values to every MPI rank.
!===============================================================================!
MODULE Set_parameters

    USE Global_variables
    USE mpi
    USE, INTRINSIC :: iso_fortran_env, ONLY: error_unit

    IMPLICIT NONE

    PRIVATE
    PUBLIC :: Setup

    ! Launcher setting only: MPI itself determines the actual communicator size.
    INTEGER :: mpi_processes = 2

CONTAINS

    SUBROUTINE Setup(me)

        INTEGER, INTENT(IN) :: me
        INTEGER, PARAMETER :: root = 0
        INTEGER, PARAMETER :: config_unit = 97
        INTEGER :: mpierr, config_status, config_loaded
        INTEGER :: io_status, actual_processes
        LOGICAL :: config_exists, config_required
        CHARACTER(LEN=1024) :: config_file
        CHARACTER(LEN=1024) :: config_message
        CHARACTER(LEN=1024) :: io_message

        NAMELIST /BESLE_CONFIG/ Mesh_file, fileplace_mesh, scale_size_1, &
            Material_coefficients_file, fileplace_material, scale_prop_mat, &
            n_Materials, Material_coefficients_database, Int_type, &
            Transient, Time_steps, Dt, density, Quasi_static, Static_steps, &
            load_profile, omega, phase, BC_groups, fileplace_BCs, &
            box_face_1, box_face_2, box_face_3, box_face_4, box_face_5, box_face_6, &
            Results_file, fileplace_results, mpi_processes

        CALL Set_default_parameters

        config_status = 0
        config_loaded = 0
        config_required = .FALSE.
        config_file = 'BESLE.nml'
        config_message = ''
        io_message = ''

        IF (me.EQ.root) THEN
            CALL Resolve_config_file(config_file,config_required,config_status, &
                config_message)

            IF (config_status.EQ.0) THEN
                INQUIRE(FILE=TRIM(config_file),EXIST=config_exists, &
                    IOSTAT=io_status,IOMSG=io_message)

                IF (io_status.NE.0) THEN
                    config_status = 10
                    config_message = 'Could not inspect the configuration: '// &
                        TRIM(io_message)
                ELSEIF (config_exists) THEN
                    OPEN(UNIT=config_unit,FILE=TRIM(config_file),STATUS='OLD', &
                        ACTION='READ',IOSTAT=io_status,IOMSG=io_message)

                    IF (io_status.NE.0) THEN
                        config_status = 11
                        config_message = 'Could not open the configuration: '// &
                            TRIM(io_message)
                    ELSE
                        READ(config_unit,NML=BESLE_CONFIG,IOSTAT=io_status, &
                            IOMSG=io_message)
                        ! The old default is transient. If both switches are on,
                        ! distinguish an omitted transient (P3) from an explicit 1.
                        ! Let Fortran handle comments, case and repeated assignments.
                        IF (io_status.EQ.0.AND.Quasi_static.EQ.1.AND.Transient.EQ.1) THEN
                            REWIND(config_unit,IOSTAT=io_status,IOMSG=io_message)
                            IF (io_status.EQ.0) THEN
                                Transient = 0
                                READ(config_unit,NML=BESLE_CONFIG,IOSTAT=io_status,IOMSG=io_message)
                            END IF
                        END IF
                        CLOSE(config_unit)

                        IF (io_status.NE.0) THEN
                            config_status = 12
                            config_message = 'BESLE.nml contains an invalid value: '// &
                                TRIM(io_message)
                        ELSE
                            config_loaded = 1
                            CALL Normalize_paths
                            CALL Validate_parameters(config_status,config_message)
                        END IF
                    END IF
                ELSEIF (config_required) THEN
                    config_status = 14
                    config_message = 'BESLE_CONFIG_FILE does not exist: '//TRIM(config_file)
                END IF
            END IF
        END IF

        CALL MPI_BCAST(config_status,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)

        IF (config_status.NE.0) THEN
            IF (me.EQ.root) THEN
                WRITE(error_unit,'(A)') 'BESLE CONFIGURATION ERROR: '// &
                    TRIM(config_message)
                FLUSH(error_unit)
            END IF
            CALL MPI_ABORT(MPI_COMM_WORLD,config_status,mpierr)
            RETURN
        END IF

        CALL Broadcast_parameters(root,mpierr)

        IF (me.EQ.root) THEN
            CALL MPI_COMM_SIZE(MPI_COMM_WORLD,actual_processes,mpierr)
            WRITE(*,'(A,I0)') 'Active MPI processes: ',actual_processes
            IF (actual_processes.NE.mpi_processes) THEN
                WRITE(*,'(A,I0,A)') 'Warning: BESLE.nml requests ',mpi_processes, &
                    ' processes; the mpiexec/mpirun count is used.'
            END IF
            IF (BC_groups.GT.0) THEN
                WRITE(*,'(A)') 'NOTE: bc_groups > 0. Element groups override all box_face settings.'
            END IF
            IF (config_loaded.EQ.1) THEN
                WRITE(*,'(A)') 'BESLE configuration loaded from: '//TRIM(config_file)
            ELSE
                WRITE(*,'(A)') 'BESLE.nml was not found; using legacy defaults.'
            END IF
        END IF

    END SUBROUTINE Setup


    SUBROUTINE Set_default_parameters

        mpi_processes = 2

        ! These expressions intentionally match the published implementation.
        Mesh_file = 'Transient'
        fileplace_mesh = 'Mesh/Box/'
        scale_size_1 = 1e-3

        Material_coefficients_file = 'Material_9'
        fileplace_material = 'Material/Data/Isotropic/'
        scale_prop_mat = 1e6
        n_Materials = 0
        Material_coefficients_database = ''
        Int_type = 4

        Transient = 1
        Quasi_static = 0
        Static_steps = 0
        Time_steps = 200
        Dt = 1e-6
        density = 7850.d0

        load_profile = 'harmonic'
        omega = 0.99*79286.645975178
        phase = 0
        BC_groups = 0
        fileplace_BCs = ''
        box_face_1 = -1.d0
        box_face_3 = -1.d0
        box_face_5 = -1.d0
        box_face_6 = -1.d0
        box_face_4 = (/0.d0,0.d0,0.d0,0.d0,0.d0,0.d0/)
        box_face_2 = (/100.d0*(1e6),1.d0,0.d0,1.d0,0.d0,1.d0/)

        Results_file = 'Results'
        fileplace_results = 'Results/'

    END SUBROUTINE Set_default_parameters


    SUBROUTINE Resolve_config_file(config_file,config_required,config_status, &
        config_message)

        CHARACTER(LEN=*), INTENT(INOUT) :: config_file
        LOGICAL, INTENT(OUT) :: config_required
        INTEGER, INTENT(OUT) :: config_status
        CHARACTER(LEN=*), INTENT(OUT) :: config_message
        INTEGER :: env_status, env_length
        CHARACTER(LEN=1024) :: env_value

        config_status = 0
        config_required = .FALSE.
        config_message = ''
        env_value = ''

        CALL GET_ENVIRONMENT_VARIABLE('BESLE_CONFIG_FILE',env_value, &
            LENGTH=env_length,STATUS=env_status)

        IF ((env_status.EQ.0).AND.(env_length.GT.0)) THEN
            config_file = TRIM(env_value)
            config_required = .TRUE.
        ELSEIF (env_status.EQ.-1) THEN
            config_status = 13
            config_message = 'The BESLE_CONFIG_FILE path exceeds 1024 characters.'
        ELSE
            config_file = 'BESLE.nml'
        END IF

    END SUBROUTINE Resolve_config_file


    SUBROUTINE Normalize_paths

        CALL Ensure_trailing_separator(fileplace_mesh)
        CALL Ensure_trailing_separator(fileplace_material)
        CALL Ensure_trailing_separator(fileplace_BCs)
        CALL Ensure_trailing_separator(fileplace_results)

    END SUBROUTINE Normalize_paths


    SUBROUTINE Ensure_trailing_separator(path_value)

        CHARACTER(LEN=*), INTENT(INOUT) :: path_value
        INTEGER :: path_length

        path_length = LEN_TRIM(path_value)
        IF (path_length.EQ.0) RETURN

        IF ((path_value(path_length:path_length).NE.'/').AND. &
            (path_value(path_length:path_length).NE.ACHAR(92))) THEN
            IF (path_length.LT.LEN(path_value)) THEN
                path_value = TRIM(path_value)//'/'
            END IF
        END IF

    END SUBROUTINE Ensure_trailing_separator


    SUBROUTINE Validate_parameters(config_status,config_message)

        INTEGER, INTENT(OUT) :: config_status
        CHARACTER(LEN=*), INTENT(OUT) :: config_message

        config_status = 0
        config_message = ''

        IF (mpi_processes.LT.2) THEN
            config_status = 33
            config_message = 'mpi_processes must be an integer of at least 2.'
        ELSEIF (LEN_TRIM(Mesh_file).EQ.0) THEN
            config_status = 20
            config_message = 'mesh_file must not be empty.'
        ELSEIF (LEN_TRIM(fileplace_mesh).EQ.0) THEN
            config_status = 21
            config_message = 'fileplace_mesh must not be empty.'
        ELSEIF (scale_size_1.LE.0.d0) THEN
            config_status = 22
            config_message = 'scale_size_1 must be greater than zero.'
        ELSEIF (n_Materials.LT.0) THEN
            config_status = 34
            config_message = 'n_materials must be zero or greater.'
        ELSEIF (n_Materials.GT.0.AND.LEN_TRIM(Material_coefficients_database).EQ.0) THEN
            config_status = 35
            config_message = 'material_coefficients_database is required when n_materials > 0.'
        ELSEIF (n_Materials.EQ.0.AND.LEN_TRIM(Material_coefficients_file).EQ.0) THEN
            config_status = 23
            config_message = 'material_coefficients_file must not be empty.'
        ELSEIF (LEN_TRIM(fileplace_material).EQ.0) THEN
            config_status = 24
            config_message = 'fileplace_material must not be empty.'
        ELSEIF (scale_prop_mat.LE.0.d0) THEN
            config_status = 25
            config_message = 'scale_prop_mat must be greater than zero.'
        ELSEIF ((Transient.NE.0).AND.(Transient.NE.1)) THEN
            config_status = 26
            config_message = 'transient must be 0 or 1.'
        ELSEIF (Quasi_static.NE.0.AND.Quasi_static.NE.1) THEN
            config_status = 36
            config_message = 'quasi_static must be 0 or 1.'
        ELSEIF (Transient.EQ.1.AND.Quasi_static.EQ.1) THEN
            config_status = 37
            config_message = 'transient and quasi_static cannot both be 1.'
        ELSEIF ((Transient.EQ.1).AND.(Time_steps.LE.0)) THEN
            config_status = 27
            config_message = 'time_steps must be positive for transient analysis.'
        ELSEIF ((Transient.EQ.1).AND.(Dt.LE.0.d0)) THEN
            config_status = 28
            config_message = 'dt must be positive for transient analysis.'
        ELSEIF (Transient.EQ.1.AND.density.LE.0.d0) THEN
            config_status = 29
            config_message = 'density must be greater than zero.'
        ELSEIF ((TRIM(load_profile).NE.'ramp').AND. &
            (TRIM(load_profile).NE.'Heaviside').AND. &
            (TRIM(load_profile).NE.'harmonic')) THEN
            config_status = 30
            config_message = 'load_profile must be ramp, Heaviside or harmonic.'
        ELSEIF (.NOT.ANY(Int_type.EQ.[1,4,8,16])) THEN
            config_status = 38
            config_message = 'int_type must be 1, 4, 8 or 16.'
        ELSEIF (BC_groups.LT.0) THEN
            config_status = 39
            config_message = 'bc_groups must be zero or greater.'
        ELSEIF (BC_groups.GT.0.AND.LEN_TRIM(fileplace_BCs).EQ.0) THEN
            config_status = 40
            config_message = 'fileplace_BCs is required when bc_groups > 0.'
        ELSEIF (LEN_TRIM(Results_file).EQ.0) THEN
            config_status = 31
            config_message = 'results_file must not be empty.'
        ELSEIF (LEN_TRIM(fileplace_results).EQ.0) THEN
            config_status = 32
            config_message = 'fileplace_results must not be empty.'
        END IF

        IF (config_status.NE.0) RETURN
        IF (BC_groups.EQ.0) THEN
            CALL Validate_face(1,box_face_1)
            CALL Validate_face(2,box_face_2)
            CALL Validate_face(3,box_face_3)
            CALL Validate_face(4,box_face_4)
            CALL Validate_face(5,box_face_5)
            CALL Validate_face(6,box_face_6)
        END IF

    CONTAINS

        SUBROUTINE Validate_face(id,face)
            INTEGER, INTENT(IN) :: id
            REAL(8), INTENT(IN) :: face(6)
            REAL(8) :: flags(3)

            IF (config_status.NE.0.OR.face(2).EQ.-1.d0) RETURN
            flags = face(2:6:2)
            IF (ANY(flags.NE.0.d0.AND.flags.NE.1.d0)) THEN
                config_status = 41
                WRITE(config_message,'(A,I0,A)') 'box_face_',id, &
                    ' needs 0 or 1 in positions 2, 4 and 6, or -1 in position 2 to disable it.'
            END IF
        END SUBROUTINE Validate_face

    END SUBROUTINE Validate_parameters


    SUBROUTINE Broadcast_parameters(root,mpierr)

        INTEGER, INTENT(IN) :: root
        INTEGER, INTENT(OUT) :: mpierr

        CALL MPI_BCAST(mpi_processes,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Mesh_file,LEN(Mesh_file),MPI_CHARACTER,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(fileplace_mesh,LEN(fileplace_mesh),MPI_CHARACTER,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(scale_size_1,1,MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)

        CALL MPI_BCAST(Material_coefficients_file, &
            LEN(Material_coefficients_file),MPI_CHARACTER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(fileplace_material,LEN(fileplace_material),MPI_CHARACTER, &
            root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(scale_prop_mat,1,MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)

        CALL MPI_BCAST(n_Materials,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Material_coefficients_database,LEN(Material_coefficients_database), &
            MPI_CHARACTER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Int_type,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)

        CALL MPI_BCAST(Quasi_static,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Static_steps,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Transient,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Time_steps,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(Dt,1,MPI_DOUBLE_PRECISION,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(density,1,MPI_DOUBLE_PRECISION,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(load_profile,LEN(load_profile),MPI_CHARACTER,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(omega,1,MPI_DOUBLE_PRECISION,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(phase,1,MPI_DOUBLE_PRECISION,root,MPI_COMM_WORLD,mpierr)

        CALL MPI_BCAST(BC_groups,1,MPI_INTEGER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(fileplace_BCs,LEN(fileplace_BCs),MPI_CHARACTER,root,MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(box_face_1,SIZE(box_face_1),MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(box_face_2,SIZE(box_face_2),MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(box_face_3,SIZE(box_face_3),MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(box_face_4,SIZE(box_face_4),MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(box_face_5,SIZE(box_face_5),MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(box_face_6,SIZE(box_face_6),MPI_DOUBLE_PRECISION,root, &
            MPI_COMM_WORLD,mpierr)

        CALL MPI_BCAST(Results_file,LEN(Results_file),MPI_CHARACTER,root, &
            MPI_COMM_WORLD,mpierr)
        CALL MPI_BCAST(fileplace_results,LEN(fileplace_results),MPI_CHARACTER,root, &
            MPI_COMM_WORLD,mpierr)

    END SUBROUTINE Broadcast_parameters

END MODULE Set_parameters
