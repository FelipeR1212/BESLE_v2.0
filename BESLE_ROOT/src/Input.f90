!===============================================================================!
!-------------------------------------------------------------------------------!
!                               MODULE FOR INPUT DATA                           !
!-------------------------------------------------------------------------------!
!===============================================================================!
MODULE Input
!-------------------------------------------------------------------------------!
USE Global_variables
!-------------------------------------------------------------------------------!
CONTAINS
    SUBROUTINE start_greet
        WRITE(*,*) ''
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '                                  BESLE:                               '
	    WRITE(*,*) '               Boundary Element Software for 3D Linear Elasticity '
		WRITE(*,*) '        An MPI-parallelized Fortran package for heterogeneous materials                    '
        WRITE(*,*) ''
		WRITE(*,*) 'By Andres F. Galvis'
		WRITE(*,*) 'Contributions: Daniel M. Prada'
		WRITE(*,*) '               Lucas S. Moura'
		WRITE(*,*) '               Rahim Si Hadj Mohand'
		WRITE(*,*) '               Andres F. Ramirez Correa'
		WRITE(*,*) 'Coordinator: Paulo Sollero'
		WRITE(*,*) 'School of Mechanical Engineering'
		WRITE(*,*) 'University of Campinas'
		WRITE(*,*) 'Brazil'
		WRITE(*,*) '28/10/2020'
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '*****************************************************************************'
        WRITE(*,*) '*****************************************************************************'
    END SUBROUTINE start_greet
!===============================================================================!
    SUBROUTINE Prepare_geometry(ts1)
        INTEGER :: t0,t1,rate,axis
        REAL(8), INTENT(OUT) :: ts1
        CALL SYSTEM_CLOCK(t0,rate)
        WRITE(*,'(A)',advance='no') ' 1. Preparing input geometry       ...'
        POINTS = POINTS*scale_size_1
        DO axis = 1,3
            POINTS(:,axis) = POINTS(:,axis) - MINVAL(POINTS(:,axis))
        END DO
        CALL Check_mesh_orientation
        CALL SYSTEM_CLOCK(t1)
        ts1 = REAL(t1-t0)/rate
        WRITE(*,'(A,F15.2,A)') 'COMPLETED! (Time :',ts1,'s)'
        WRITE(*,*) ''
    END SUBROUTINE Prepare_geometry
!===============================================================================!
    SUBROUTINE Check_mesh_orientation
    ! Single region: volume from the divergence theorem with the normals of the
    ! mesh file, V = (1/3) sum_e A_e (x_e . n_e). V <= 0 means inward normals.
        INTEGER :: e
        REAL(8) :: p1(3), p2(3), p3(3), c(3), vol
        IF (nreg.NE.1) RETURN
        IF (SIZE(NORMAL_VECTORS,1).NE.SIZE(ELEM,1)) RETURN
        vol = 0.d0
        DO e = 1, SIZE(ELEM,1)
            p1 = POINTS(ELEM(e,1),:); p2 = POINTS(ELEM(e,2),:); p3 = POINTS(ELEM(e,3),:)
            c = (/ (p2(2)-p1(2))*(p3(3)-p1(3)) - (p2(3)-p1(3))*(p3(2)-p1(2)), &
                   (p2(3)-p1(3))*(p3(1)-p1(1)) - (p2(1)-p1(1))*(p3(3)-p1(3)), &
                   (p2(1)-p1(1))*(p3(2)-p1(2)) - (p2(2)-p1(2))*(p3(1)-p1(1)) /)
            vol = vol + 0.5d0*SQRT(DOT_PRODUCT(c,c)) * &
                  DOT_PRODUCT((p1+p2+p3)/3.d0, NORMAL_VECTORS(e,:)) / 3.d0
        END DO
        IF (vol.LE.0.d0) THEN
            WRITE(*,*) ''
            WRITE(*,'(A,ES12.4)') ' WARNING: the volume computed with the mesh normals is ', vol
            WRITE(*,*) '         The normals seem to point INTO the solid; results would be wrong.'
        END IF
    END SUBROUTINE Check_mesh_orientation
!===============================================================================!
    SUBROUTINE release_mem

        DEALLOCATE(FACES,POINTS,ELEM,NORMAL_VECTORS,El_reg,Volumes)
        DEALLOCATE(GEO_PHY_ELEM,Subregions)

        DEALLOCATE(GEO_PHY_NODES,GEO_NODES_global,PHY_NODES_global)
        DEALLOCATE(ELEM_GEO_NODES_global)

        DEALLOCATE(bcd_0,bcd_1,bcd_2)
        DEALLOCATE(bcsd_3)
        DEALLOCATE(bct_0,bct_1,bct_2)
        DEALLOCATE(bcs_3)
        DEALLOCATE(BC_elem, bc_new)
        
        DEALLOCATE(Angles)

        IF (nreg.GT.1) THEN
            
            DEALLOCATE(Non_interfaces,Non_int_plot)

            DEALLOCATE(Int_reg,Interfaces)

            IF (Transient.EQ.1) THEN
            !    DEALLOCATE(rows_V,V_values,columns_V)
                DEALLOCATE(b_step,u_t, Disp_p)
            END IF

            IF (Bodyforces.EQ.1) THEN
                !DEALLOCATE(rows_V,bhat,V_values,columns_V)
		DEALLOCATE(rows_V,bhat)
            END IF
            IF (Quasi_static.EQ.1) THEN
                DEALLOCATE(Disp_p)
            END IF
            !DEALLOCATE(A_values,columns_A, rows_A)
            !DEALLOCATE(G_values,columns_G, rows_G)

        ELSE

            !DEALLOCATE(acsr_aux,ja_aux,ia_aux)

            !DEALLOCATE(A,G_geral)
            !DEALLOCATE(G_geral)
            IF (Transient.EQ.1) THEN
                DEALLOCATE(V,b_step,u_t,Disp_p)
            END IF
            IF (Bodyforces.EQ.1) THEN
                DEALLOCATE(V,bhat)
            END IF
            IF (Quasi_static.EQ.1) THEN
                DEALLOCATE(Disp_p)
            END IF

        END IF

        DEALLOCATE(b,b_cte)
        DEALLOCATE(B_geral, Displacement, Traction)
           
    END SUBROUTINE release_mem
!===============================================================================!
END MODULE Input
