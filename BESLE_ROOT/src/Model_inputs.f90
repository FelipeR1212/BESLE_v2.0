! Rank zero loads the model once, before any integration or matrix allocation.
! No worker waits inside assembly if an input is missing or malformed.
MODULE Model_inputs
    USE Global_variables
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite, ieee_value, ieee_quiet_nan
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: Load_model, Full_path

CONTAINS

    FUNCTION Full_path(path) RESULT(resolved)
        CHARACTER(*), INTENT(IN) :: path
        CHARACTER(:), ALLOCATABLE :: resolved
        CHARACTER(4096) :: cwd
        INTEGER :: ios

        resolved = TRIM(path)
        IF (INDEX(path,'/').EQ.1.OR.INDEX(path,ACHAR(92)).EQ.1.OR.INDEX(path,':').EQ.2) RETURN
        CALL GETCWD(cwd,ios)
        IF (ios.EQ.0) resolved = TRIM(cwd)//'/'//TRIM(path)
    END FUNCTION

    SUBROUTINE Load_model(steps,status,message)
        INTEGER, INTENT(IN) :: steps
        INTEGER, INTENT(OUT) :: status
        CHARACTER(*), INTENT(OUT) :: message
        CHARACTER(:), ALLOCATABLE :: path, database
        CHARACTER(20) :: number
        CHARACTER(100) :: problem
        INTEGER :: unit, ios, i, id
        INTEGER(8) :: bytes
        REAL(8) :: missing
        LOGICAL, ALLOCATABLE :: assigned(:)

        status = 42
        missing = ieee_value(0.d0,ieee_quiet_nan)
        path = TRIM(fileplace_mesh)//TRIM(Mesh_file)//'.dat'
        IF (.NOT.open_input()) RETURN
        CALL read_mesh()
        CLOSE(unit)
        IF (problem.NE.'') THEN
            message = TRIM(problem)//' in '//Full_path(path)
            RETURN
        END IF

        IF (n_Materials.EQ.0) THEN
            path = TRIM(fileplace_material)//TRIM(Material_coefficients_file)//'.dat'
            IF (.NOT.valid_material()) RETURN
        ELSE
            database = TRIM(fileplace_material)//TRIM(Material_coefficients_database)//'/'
            path = database//'List_Mat.dat'
            IF (.NOT.open_input()) RETURN
            ALLOCATE(Mat_reg(nreg,2))
            DO i = 1,nreg
                id = -1
                READ(unit,*,IOSTAT=ios) id
                IF (ios.NE.0.OR.id.LT.0) THEN
                    message = 'Missing or invalid material ID in '//Full_path(path)
                    CLOSE(unit)
                    RETURN
                END IF
                Mat_reg(i,:) = [i,id]
            END DO
            CLOSE(unit)
            DO i = 1,nreg
                id = Mat_reg(i,2)
                IF (ANY(Mat_reg(1:i-1,2).EQ.id)) CYCLE
                WRITE(number,'(I0)') id
                path = database//'Mat_'//TRIM(number)//'.dat'
                IF (.NOT.valid_material()) RETURN
            END DO
        END IF

        IF (BC_groups.GT.0) THEN
            IF (BC_groups.GT.SIZE(ELEM,1)) THEN
                message = 'bc_groups exceeds the number of mesh elements.'
                RETURN
            END IF
            ALLOCATE(BCs(BC_groups),assigned(SIZE(ELEM,1)))
            assigned = .FALSE.
            DO i = 1,BC_groups
                WRITE(number,'(I0)') i
                path = TRIM(fileplace_BCs)//'BCs_'//TRIM(number)//'.dat'
                IF (.NOT.open_input()) RETURN
                CALL read_group(BCs(i))
                CLOSE(unit)
                IF (problem.NE.'') THEN
                    message = TRIM(problem)//' in '//Full_path(path)
                    RETURN
                END IF
            END DO
        END IF
        status = 0
        message = ''

    CONTAINS

        LOGICAL FUNCTION open_input()
            OPEN(NEWUNIT=unit,FILE=path,STATUS='OLD',ACTION='READ',IOSTAT=ios)
            open_input = ios.EQ.0
            IF (.NOT.open_input) THEN
                message = 'Cannot open input file: '//Full_path(path)
                RETURN
            END IF
            INQUIRE(UNIT=unit,SIZE=bytes)
        END FUNCTION

        SUBROUTINE read_mesh()
            INTEGER :: j, n, ne, np, tri(3)
            REAL(8) :: xyz(3)

            ! Counts cannot exceed the number of bytes in the input. Check
            ! before allocating, even when the first record is corrupted.
            problem = 'Invalid region count'
            nreg = 0
            READ(unit,*,IOSTAT=ios) nreg
            IF (ios.NE.0.OR.nreg.LT.1.OR.nreg.GT.bytes) RETURN
            problem = 'Invalid point count'
            np = 0
            READ(unit,*,IOSTAT=ios) np
            IF (ios.NE.0.OR.np.LT.3.OR.np.GT.bytes) RETURN
            ALLOCATE(POINTS(np,3),STAT=ios)
            IF (ios.NE.0) RETURN
            problem = 'Invalid point coordinates'
            DO j = 1,np
                xyz = missing
                READ(unit,*,IOSTAT=ios) xyz
                IF (ios.NE.0.OR..NOT.ALL(ieee_is_finite(xyz))) RETURN
                POINTS(j,:) = xyz
            END DO
            problem = 'Invalid element count'
            ne = 0
            READ(unit,*,IOSTAT=ios) ne
            IF (ios.NE.0.OR.ne.LT.nreg.OR.ne.GT.bytes) RETURN
            ALLOCATE(ELEM(ne,14),STAT=ios)
            IF (ios.NE.0) RETURN
            ELEM = 0
            ELEM(:,14) = nnos_el*3
            problem = 'Invalid triangle connectivity'
            DO j = 1,ne
                tri = 0
                READ(unit,*,IOSTAT=ios) tri
                IF (ios.NE.0.OR.ANY(tri.LT.1).OR.ANY(tri.GT.np)) RETURN
                IF (ANY(tri.EQ.CSHIFT(tri,1))) RETURN
                ELEM(j,1:3) = tri
            END DO
            problem = 'Normal count does not match element count'
            n = 0
            READ(unit,*,IOSTAT=ios) n
            IF (ios.NE.0.OR.n.NE.ne) RETURN
            ALLOCATE(NORMAL_VECTORS(ne,3),NORMAL_VEC_Def(ne,3),STAT=ios)
            IF (ios.NE.0) RETURN
            NORMAL_VEC_Def = 0.d0
            problem = 'Invalid normal vector'
            DO j = 1,ne
                xyz = missing
                READ(unit,*,IOSTAT=ios) xyz
                IF (ios.NE.0.OR..NOT.ALL(ieee_is_finite(xyz)).OR.ALL(xyz.EQ.0.d0)) RETURN
                NORMAL_VECTORS(j,:) = xyz
            END DO
            problem = 'Invalid number of elements per region'
            n = 0
            READ(unit,*,IOSTAT=ios) n
            IF (ios.NE.0.OR.n.NE.nreg) RETURN
            ALLOCATE(El_reg(nreg,8),STAT=ios)
            IF (ios.NE.0) RETURN
            El_reg = 0
            DO j = 1,nreg
                READ(unit,*,IOSTAT=ios) El_reg(j,1)
                IF (ios.NE.0.OR.El_reg(j,1).LT.1) RETURN
            END DO
            IF (SUM(INT(El_reg(:,1),8)).NE.ne) RETURN
            problem = ''
        END SUBROUTINE

        LOGICAL FUNCTION valid_material()
            ! Match Read_Fourier_Coeff's fixed-width file layout. Check each
            ! distinct file once, without allocating the Fourier matrices.
            INTEGER :: order, width, row, cols
            REAL(8), ALLOCATABLE :: values(:)
            valid_material = .FALSE.
            IF (.NOT.open_input()) RETURN
            message = 'Invalid Fourier coefficients in '//Full_path(path)
            order = 0
            READ(unit,'(10X,I12)',IOSTAT=ios) order
            IF (ios.EQ.0.AND.order.GT.0.AND.order.LE.bytes/24) THEN
                width = 3*order
                ALLOCATE(values(MAX(width,6)),STAT=ios)
                IF (ios.EQ.0) THEN
                    DO row = 1,8*width+11
                        cols = 3
                        IF (row.EQ.2) cols = 1
                        IF (row.GT.2.AND.row.LE.4*width+2) cols = width
                        IF (row.GT.8*width+5) THEN
                            READ(unit,'(6F30.16)',IOSTAT=ios) values(1:6)
                            cols = 6
                        ELSE
                            READ(unit,'(*(E30.17))',IOSTAT=ios) values(1:cols)
                        END IF
                        IF (ios.NE.0) EXIT
                        IF (.NOT.ALL(ieee_is_finite(values(1:cols)))) EXIT
                    END DO
                    valid_material = row.GT.8*width+11
                END IF
            END IF
            CLOSE(unit)
        END FUNCTION

        SUBROUTINE read_group(group)
            TYPE(Cell14), INTENT(OUT) :: group
            INTEGER :: j, el
            CHARACTER(1024) :: record
            problem = 'Invalid group size'
            group%nel = 0
            READ(unit,*,IOSTAT=ios) group%nel
            IF (ios.NE.0.OR.group%nel.LT.1.OR.group%nel.GT.SIZE(ELEM,1)) RETURN
            ALLOCATE(group%el(group%nel))
            problem = 'Invalid or repeated group element'
            DO j = 1,group%nel
                el = 0
                READ(unit,*,IOSTAT=ios) el
                IF (ios.NE.0.OR.el.LT.1.OR.el.GT.SIZE(ELEM,1)) RETURN
                IF (assigned(el)) RETURN
                assigned(el) = .TRUE.
                group%el(j) = el
            END DO
            problem = 'Invalid group boundary type'
            group%type_bc = -1
            READ(unit,'(A)',IOSTAT=ios) record
            IF (ios.NE.0) RETURN
            READ(record,*,IOSTAT=ios) group%type_bc
            IF (ios.NE.0) RETURN
            SELECT CASE (group%type_bc(1))
            CASE (0,1)
                IF (ANY(group%type_bc.LT.0).OR.ANY(group%type_bc.GT.1)) RETURN
            CASE (2,3)
                ! Normal displacement or traction uses only the first component.
            CASE DEFAULT
                RETURN
            END SELECT
            problem = 'Missing or invalid group load row'
            IF (steps.GT.bytes) RETURN
            ALLOCATE(group%bc(steps,3),STAT=ios)
            IF (ios.NE.0) RETURN
            DO j = 1,steps
                READ(unit,'(A)',IOSTAT=ios) record
                IF (ios.NE.0) RETURN
                group%bc(j,:) = missing
                IF (nreg.GT.1) THEN
                    IF (LEN_TRIM(record).LE.54) RETURN
                    READ(record,'(3F27.15)',IOSTAT=ios) group%bc(j,:)
                ELSE
                    READ(record,*,IOSTAT=ios) group%bc(j,:)
                END IF
                IF (ios.NE.0.OR..NOT.ALL(ieee_is_finite(group%bc(j,:)))) RETURN
            END DO
            problem = ''
        END SUBROUTINE
    END SUBROUTINE Load_model

END MODULE Model_inputs
