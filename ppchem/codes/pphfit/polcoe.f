      SUBROUTINE POLCOE(XPOINT,YPOINT,NPOINT,ACOEFS)
 
C     *************************************************************************
C
C     POLCOE
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     18-MAY-2017:  CREATED
C      
C     DESCRIPTION
C     -----------
C     FITS A POLYNOMIAL TO THE CP TRANSPORT DATA FOR PPTHRM
C
C     *************************************************************************


C     PARAMETERS
C     ==========
      DOUBLE PRECISION ZERO, ONE
      PARAMETER(ZERO = 0.0D0, ONE = 1.0D0)
      INTEGER NFITMX
      PARAMETER(NFITMX = 20)


C     ARGUMENTS
C     =========
      DOUBLE PRECISION XPOINT(NPOINT),YPOINT(NPOINT)
      DOUBLE PRECISION ACOEFS(NPOINT)
      INTEGER NPOINT


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION SVECTR(NFITMX)
      DOUBLE PRECISION PHIVAL,BVALUE,FRATIO
      INTEGER IPOINT,JPOINT,KPOINT


C     BEGIN
C     =====

C     =========================================================================

C     INITIALISE
      DO IPOINT = 1, NPOINT
        SVECTR(IPOINT) = ZERO
        ACOEFS(IPOINT) = ZERO
      ENDDO

C     COEFFICIENTS OF LAGRANGE POLYNOMIAL BY RECURRENCE
      SVECTR(NPOINT) = -XPOINT(1)
      DO IPOINT = 2, NPOINT
        DO JPOINT = NPOINT+1-IPOINT, NPOINT-1
          SVECTR(JPOINT) = SVECTR(JPOINT)
     1                   - XPOINT(IPOINT)*SVECTR(JPOINT+1)
        ENDDO
        SVECTR(NPOINT) = SVECTR(NPOINT) - XPOINT(IPOINT)
      ENDDO

      DO JPOINT = 1, NPOINT
        PHIVAL = REAL(NPOINT)
        DO KPOINT = NPOINT-1,1,-1
          PHIVAL = REAL(KPOINT)*SVECTR(KPOINT+1) + XPOINT(JPOINT)*PHIVAL
        ENDDO
        FRATIO = YPOINT(JPOINT)/PHIVAL
        BVALUE = ONE
        DO KPOINT = NPOINT,1,-1
          ACOEFS(KPOINT) = ACOEFS(KPOINT) + BVALUE*FRATIO
          BVALUE = SVECTR(KPOINT) + XPOINT(JPOINT)*BVALUE
        ENDDO  
      ENDDO


      RETURN
      END
