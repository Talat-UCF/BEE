MODULE INTERACTION 

  USE KINDS,      ONLY: DP
  USE MP,	 		    ONLY: MP_DIVIDE_SEQ, MP_FKQ_SUM, RANK, NPROC
  USE CONSTANTS,  ONLY: PI, N_MIN, II

  IMPLICIT NONE
  SAVE
  
  INTERFACE CAL_INTERACTION
    MODULE PROCEDURE CAL_INTERACTION
  END INTERFACE


  CONTAINS

  SUBROUTINE CAL_INTERACTION( GGRID, CG, N, NP, NPP, FUNC, NV, NC, F_KQ )
    
    ! Calculate interaction
    INTEGER, INTENT(IN)           :: GGRID(:,:,:)
    COMPLEX(DP), INTENT(IN)       :: CG(:,:,:)

    INTEGER, INTENT(IN)           :: NV, NC
    CHARACTER(len=20), INTENT(IN) :: FUNC
    COMPLEX(DP), INTENT(IN)       :: N(:,:,:), NP(:,:,:), NPP(:,:,:)

    COMPLEX(DP), INTENT(INOUT)    :: F_KQ(:,:)
	  COMPLEX(DP), INTENT
	  
	  ! Dummy
	  INTEGER						:: I, J, IX, IY, IZ, ILOOPSIZE, JLOOPSIZE
	  INTEGER						:: KSTART, KEND
	  COMPLEX(DP)				:: NVAL, NPVAL, NPPVAL
	  COMPLEX(DP)			  :: F_KQ_TASK(:,:)

	  ILOOPSIZE = SIZE(F_KQ,1)
	  JLOOPSIZE = SIZE(F_KQ,2)
    NUM_ELEMENTS = ILOOPSIZE*JLOOPSIZE
	  NX = SIZE(N,1)
	  NY = SIZE(N,2)
	  NZ = SIZE(N,3)
    F_KQ = (0.0_DP,0.0_DP)
	  F_KQ_TASK = (0.0_DP,0.0_DP)
	  
	  ! PSI is formed as such in the original code. This (along with volume)
	  ! should be calculated once and broadcast.
	  ! Does G_X, G_Y, G_Z correspond with GGRID(KPT,1:3,?)
	  ! How do I calculate N_K, N_G, N_BANDS, N_1_MAX to N_3_MAX from input gathered in io.f90?
	  ! A1, A2, A3 come from the A(1:3,1:3) matrix, i.e. A(x/y/z,#)
	  ! I presume that the CG(:,:,:) matrix has the same form 
	  ! in his code vs. this one
	  !
	  ! First, volume is calculated as such:
	  ! 
    ! Volume= a1x*(a2y*a3z-a2z*a3y) &
    !         -a1y*(a2x*a3z-a2z*a3x) &
    !         +a1z*(a2x*a3y-a2y*a3x)
	  !
	  ! Then the PSI loop:
	  !
	  ! DO I = 1, N_K, 1
	  !   DO J = 1, N_BANDS, 1
	  !     DO IX = 1, N_1_MAX, 1
	  !
	  !	      VX = (1.0_DP/N_1_MAX)*IX
	  !		    
	  !		 	  DO IY = 1, N_2_MAX, 1
	  !			   
	  !			    VY = (1.0_DP/N_2_MAX)*IY
	  !			   
	  !         DO IZ = 1, N_3_MAX, 1
	  !			      
	  !           VZ=(1.0_DP/N_3_MAX)*IZ
	  !	  
	  !	  		    RX = VX*A1X + VY*A2X + VZ*A3X
	  !			      RY = VX*A1Y + VY*A2Y + VZ*A3Y
	  !			      RZ = VX*A1Z + VY*A2Z + VZ*A3Z         
    !
    !			      PSI_VAL = 0.0_DP
	  !
	  !			      DO KPT = 1, N_G, 1
	  !				      PSI_VAL = PSI_VAL + &
	  !		          EXP(-II*(G_X(KPT)*RX+G_Y(KPT)*RY+G_Z(KPT)*RZ))*C_G(I,J,KPT)
	  !			      END DO
	  !			         
    !				    PSI(I,J,IX,IY,IZ)=PSI_VAL/SQRT(VOLUME)
	  !			   
	  !         END DO
	  !		    END DO
	  !	    END DO
	  !   END DO
	  ! END DO
  
	  ! Only parallelizing first loop in F_kq for now
	  CALL MP_DIVIDE_SEQ( ILOOPSIZE, KSTART, KEND )
	  
	  ! F_KQ LDA Routine
	  IF (FUNC == "LDA") THEN
	  
      DO I = KSTART, KEND, 1
        DO J = 1, JLOOPSIZE, 1
		  
          DO IX = 1, NX, 1
            DO IY = 1, NY, 1
              DO IZ = 1, NZ, 1
				
                NVAL = N(IX,IY,IZ)
                CALL CAL_LDA( NVAL, N_MIN, LDA )
                F_KQ_TASK(I,J) = F_KQ_TASK(I,J) + &
                CONJG( PSI(I,N_C,IX,IY,IZ) ) * PSI(I,N_V,IX,IY,IZ) * &
                LDA * &
                PSI(J,N_C,IX,IY,IZ) * CONJG( PSI(J,N_V,IX,IY,IZ) )
				  
              END DO
            END DO
          END DO
			
          F_KQ_TASK(I,J) = F_KQ_TASK(I,J) * (VOLUME/(N_1_MAX*N_2_MAX*N_3_MAX))
			
        END DO
		  END DO
            
      CALL MP_FKQ_SUM( F_KQ_TASK, F_KQ, NUM_ELEMENTS )
      
	  END IF
 
  END SUBROUTINE

	SUBROUTINE CAL_LDA( N, N_MIN, LDA )
	  
	  ! Calculate LDA Factor
	  IMPLICIT NONE

    REAL(DP), INTENT(IN)	:: N, N_MIN
	  REAL(DP), INTENT(OUT)	:: LDA
	  
	  LDA = 0.0_DP                                                    
    IF ( N > N_MIN ) THEN
      LDA = -((9.0_DP*PI)**(-1.0_DP/3.0_DP))*(N**(-2.0_DP/3.0_DP))
    END IF

	END SUBROUTINE

END MODULE
