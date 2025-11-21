      PROGRAM STOICH
 
C     *************************************************************************
C
C     STOICH
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     16-JUN-2020:  CREATED
C
C     DESCRIPTION
C     -----------
C     THIS PROGRAM COMPUTES MASS FRACTIONS FOR FUEL-AIR MIXTURES
C
C     *************************************************************************


C     PARAMETERS
C     ==========
      DOUBLE PRECISION EMASO2,EMASN2,AIRNUM,AIRDEN
      PARAMETER(EMASO2 = 3.2D1, EMASN2 = 2.8D1)
      PARAMETER(AIRNUM = 7.9D1, AIRDEN = 2.1D1)
      

C     LOCAL DATA
C     ==========
      DOUBLE PRECISION FMASFU,FMASO2,FMASN2
      DOUBLE PRECISION SOXMOL,TOTMAS
      DOUBLE PRECISION EQSTRT,EQFINI,EQINTV,EQRVAL
      DOUBLE PRECISION FRACFU,FRACO2,FRACN2
      INTEGER IEQVAL,NEQVAL


C     BEGIN
C     =====

C     =========================================================================
 
C     INITIALISATION
C     ==============
      FMASO2 = EMASO2
      FMASN2 = EMASN2*AIRNUM/AIRDEN

C     READ THE FUEL MOLAR MASS AND THE STOICHIOMETRIC OXYGEN MOLE NUMBER
      WRITE(6,*)'Enter fuel mol mass and stoic O2 mol number:'
      READ(5,*)FMASFU,SOXMOL
      WRITE(6,*)'Enter equiv ratio start, finish and no of values:'
      READ(5,*)EQSTRT,EQFINI,NEQVAL

C     =========================================================================
 
C     TERMINATION
C     ===========
      EQINTV = (EQFINI - EQSTRT)/REAL(NEQVAL-1)
      DO IEQVAL = 1,NEQVAL
        EQRVAL = EQSTRT + (IEQVAL-1)*EQINTV
        FRACO2 = SOXMOL*FMASO2/EQRVAL
        FRACN2 = SOXMOL*FMASN2/EQRVAL
        TOTMAS = FMASFU + FRACO2 + FRACN2
        FRACFU = FMASFU/TOTMAS
        FRACO2 = FRACO2/TOTMAS
        FRACN2 = FRACN2/TOTMAS
        WRITE(6,'(4(1PE16.8))')EQRVAL,FRACFU,FRACO2,FRACN2
      ENDDO

C     =========================================================================


      STOP
      END
