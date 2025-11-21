      SUBROUTINE FLAMIN 
 
C     *************************************************************************
C
C     FLAMIN
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     28-DEC-2003:  CREATED
C 
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     SETS INITIAL THERMOCHEMICAL FIELD
C     CHANNEL FLOW PROFILE
C     OPTIONS:
C     PARABOLIC
C     DOUBLE ERROR FUNCTION
C     
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     PARAMETERS
C     ==========
C     VELOCITY AMPLITUDE
      DOUBLE PRECISION URPEAK
      PARAMETER(URPEAK = 3.9D-1)

C     VELOCITY LAYER THICKNESS
      DOUBLE PRECISION UTHICK
      PARAMETER(UTHICK = 3.0D-1)


C     FUNCTION
C     ========
      DOUBLE PRECISION ERFUNC
      EXTERNAL ERFUNC


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION DELTGX,DELTGY,DELTGZ,XCOORD,YCOORD,ZCOORD
      DOUBLE PRECISION ARGMN1,ARGMN2,BDELTA
      INTEGER IC,JC,KC
      INTEGER ICPROC,IGOFST,JGOFST,KGOFST,IX,JX,KX


C     BEGIN
C     =====

C     =========================================================================

C     SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
C     =========================================

C     GLOBAL COORDINATES
C     ------------------
      DELTGX = XGDLEN/(REAL(NXGLBL-1))
      DELTGY = YGDLEN/(REAL(NYGLBL-1))
      DELTGZ = ZGDLEN/(REAL(NZGLBL-1))

      IGOFST = 0
      DO ICPROC = 0, IXPROC-1
        IGOFST = IGOFST + NPMAPX(ICPROC)
      ENDDO

      JGOFST = 0
      DO ICPROC = 0, IYPROC-1
        JGOFST = JGOFST + NPMAPY(ICPROC)
      ENDDO

      KGOFST = 0
      DO ICPROC = 0, IZPROC-1
        KGOFST = KGOFST + NPMAPZ(ICPROC)
      ENDDO


C     SET VELOCITY PROFILE
C     --------------------
      DO KC = KSTAB,KSTOB
        DO JC = JSTAB,JSTOB
          DO IC = ISTAB,ISTOB

            IX = IGOFST + IC
            JX = JGOFST + JC
            KX = KGOFST + KC
            XCOORD = REAL(IX-1)*DELTGX
            YCOORD = REAL(JX-1)*DELTGY
            ZCOORD = REAL(KX-1)*DELTGZ

C           PARABOLIC
            BDELTA = YGDLEN*YGDLEN
            BDELTA = 6.0D0/BDELTA
            ARGMN1 = YCOORD
            ARGMN2 = YGDLEN-YCOORD
            URUN(IC,JC,KC) = URPEAK*BDELTA*ARGMN1*ARGMN2

CC           DOUBLE ERROR FUNCTION
C            BDELTA = UTHICK*YGDLEN
C            ARGMN1 = YCOORD/BDELTA
C            ARGMN2 = (YGDLEN-YCOORD)/BDELTA
C            URUN(IC,JC,KC) = URPEAK*ERFUNC(ARGMN1)*ERFUNC(ARGMN2)

CC           DIAGNOSTICS
C            WRITE(6,'(6I5,4(1PE12.4))')IC,JC,KC,IX,JX,KX,
C     +                                 YCOORD,ARGMN1,ARGMN2

          ENDDO
        ENDDO
      ENDDO

CC     DIAGNOSTICS
C      IC = 2
C      KC = 1
C      DO JC = JSTAL,JSTOL
C        YCOORD = REAL(JC-1)*DELTGY
C        WRITE(6,'(2I5,4(1PE12.4))')JC,JX,YCOORD,URUN(IC,JC,KC)
C      ENDDO

C     =========================================================================


      RETURN
      END
