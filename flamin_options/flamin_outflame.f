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
C     08-JAN-2005:  RSC INITIAL 1D LAMINAR FLAME PROFILE
C 
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     SETS INITIAL THERMOCHEMICAL FIELD
C     1D LAMINAR FLAME PROFILE (RADIAL OUTWARDS)
C     SPECIAL FOR 1-STEP CHEMISTRY
C     
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     PARAMETERS
C     ==========
C     ESTIMATED FLAME LOCATION AND THICKNESS
      DOUBLE PRECISION CENTRX,CENTRY,CENTRZ
      DOUBLE PRECISION CRADIS,CTHICK
      PARAMETER(CENTRX = 5.0D-3, CENTRY = 5.0D-3, CENTRZ = 0.0D0)
      PARAMETER(CRADIS = 2.0D-3, CTHICK = 1.0D-3)


C     FUNCTION
C     ========
      DOUBLE PRECISION ERFUNC
      EXTERNAL ERFUNC


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION CRIN(1:NXSIZE,1:NYSIZE,1:NZSIZE)
      DOUBLE PRECISION YRINR(NSPCMX),YRINP(NSPCMX)
      DOUBLE PRECISION TRINR,TRINP
      DOUBLE PRECISION DELTGX,DELTGY,DELTGZ
      DOUBLE PRECISION XCOORD,YCOORD,ZCOORD
      DOUBLE PRECISION ARGMNT,RADCOR
C      DOUBLE PRECISION FLXMAS
      INTEGER ICPROC,JCPROC,KCPROC
      INTEGER IGOFSX,IGOFSY,IGOFSZ
      INTEGER IX,JX,KX
      INTEGER IC,JC,KC
      INTEGER ISPEC


C     BEGIN
C     =====

C     =========================================================================

C     SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
C     =========================================


C     SET PRODUCT TEMPERATURE
C     -----------------------
C     REACTANT TEMPERATURE SET IN CONTROL FILE
      TRINR = TRIN
      TRINP = 2300.0D0


C     SET SPECIES MASS FRACTIONS
C     --------------------------
C     OVERRIDE MASS FRACTION VALUES SET IN CONTROL FILE

C     REACTANTS
      YRINR(1) = ONE

      YRINR(NSPEC) = ZERO
      DO ISPEC = 1,NSPM1
        YRINR(NSPEC) = YRINR(NSPEC) + YRINR(ISPEC)
      ENDDO
      YRINR(NSPEC) = ONE - YRINR(NSPEC)

C     PRODUCTS
      YRINP(1) = ZERO

      YRINP(NSPEC) = ZERO
      DO ISPEC = 1,NSPM1
        YRINP(NSPEC) = YRINP(NSPEC) + YRINP(ISPEC)
      ENDDO
      YRINP(NSPEC) = ONE - YRINP(NSPEC)

C     WRITE TO REPORT FILE
      IF(IPROC.EQ.0)THEN

C        OPEN(UNIT=NCREPT,FILE=FNREPT,STATUS='OLD',FORM='FORMATTED')

CC       GO TO EOF
C1000    CONTINUE
C          READ(NCREPT,9000,END=1010)
C          GOTO 1000
C1010    BACKSPACE(NCREPT)

        WRITE(NCREPT,*)
        WRITE(NCREPT,*)'FLAMIN: reactant mass fractions:'
        DO ISPEC = 1,NSPEC
          WRITE(NCREPT,'(I5,1PE15.7)')ISPEC,YRINR(ISPEC)
        ENDDO
        WRITE(NCREPT,*)

        WRITE(NCREPT,*)'FLAMIN: product mass fractions:'
        DO ISPEC = 1,NSPEC
          WRITE(NCREPT,'(I5,1PE15.7)')ISPEC,YRINP(ISPEC)
        ENDDO
        WRITE(NCREPT,*)

        WRITE(NCREPT,*)'FLAMIN: reactant and product temperatures:'
        WRITE(NCREPT,'(2(1PE15.7))')TRINR,TRINP
        WRITE(NCREPT,*)

C        CLOSE(NCREPT)

      ENDIF


C     GLOBAL INDEXING
C     ---------------
      DELTGX = XGDLEN/(REAL(NXGLBL-1))
      DELTGY = YGDLEN/(REAL(NYGLBL-1))
C      DELTGZ = ZGDLEN/(REAL(NZGLBL-1))
      DELTGZ = ZERO

      IGOFSX = 0
      IGOFSY = 0
      IGOFSZ = 0
      DO KCPROC = 0, IZPROC - 1 
        IGOFSZ = IGOFSZ + NPMAPZ(KCPROC)
      ENDDO
      DO JCPROC = 0, IYPROC - 1
        IGOFSY = IGOFSY + NPMAPY(JCPROC)
      ENDDO
      DO ICPROC = 0, IXPROC - 1
        IGOFSX = IGOFSX + NPMAPX(ICPROC)
      ENDDO


C     SET REACTION PROGRESS VARIABLE PROFILE
C     --------------------------------------
C     RADIAL ERROR FUNCTION PROFILE
      DO KC = KSTAL,KSTOL
        DO JC = JSTAL,JSTOL
          DO IC = ISTAL,ISTOL

            IX = IGOFSX + IC
            JX = IGOFSY + JC
            KX = IGOFSZ + KC
            XCOORD = REAL(IX-1)*DELTGX
            YCOORD = REAL(JX-1)*DELTGY
            ZCOORD = REAL(KX-1)*DELTGZ
            XCOORD = XCOORD - CENTRX
            YCOORD = YCOORD - CENTRY
            ZCOORD = ZCOORD - CENTRZ
            RADCOR = XCOORD*XCOORD + YCOORD*YCOORD + ZCOORD*ZCOORD
            RADCOR = SQRT(RADCOR)
            ARGMNT = (RADCOR-CRADIS)/CTHICK
            CRIN(IC,JC,KC) = HALF*(ONE+ERFUNC(ARGMNT))
            CRIN(IC,JC,KC) = ONE - CRIN(IC,JC,KC)

          ENDDO
        ENDDO
      ENDDO

CC     SIMPLE 1D RIGHT-FACING ERROR FUNCTION PROFILE
C      DO IC = ISTAL,ISTOL
C
C        IX = IGOFST + IC
C        XCOORD = REAL(IX-1)*DELTAG
C        ARGMNT = (XCOORD-CLOCAT)/CTHICK
C        CRIN(IC,JC,KC) = HALF*(ONE+ERFUNC(-ARGMNT))
C
C      ENDDO


C     SET SPECIES MASS FRACTION PROFILES
C     ----------------------------------
      DO ISPEC = 1, NSPM1

        DO KC = KSTAL,KSTOL
          DO JC = JSTAL,JSTOL
            DO IC = ISTAL,ISTOL

              YRUN(IC,JC,KC,ISPEC) = YRINR(ISPEC)
     +                   + CRIN(IC,JC,KC)*(YRINP(ISPEC) - YRINR(ISPEC))

            ENDDO
          ENDDO
        ENDDO

      ENDDO

      DO KC = KSTAL,KSTOL
        DO JC = JSTAL,JSTOL
          DO IC = ISTAL,ISTOL

            YRUN(IC,JC,KC,NSPEC) = ZERO

          ENDDO
        ENDDO
      ENDDO

      DO ISPEC = 1, NSPM1
        DO KC = KSTAL,KSTOL
          DO JC = JSTAL,JSTOL
            DO IC = ISTAL,ISTOL

              YRUN(IC,JC,KC,NSPEC) = YRUN(IC,JC,KC,NSPEC)
     +                             + YRUN(IC,JC,KC,ISPEC)

            ENDDO
          ENDDO
        ENDDO
      ENDDO

      DO KC = KSTAL,KSTOL
        DO JC = JSTAL,JSTOL
          DO IC = ISTAL,ISTOL

            YRUN(IC,JC,KC,NSPEC) = ONE - YRUN(IC,JC,KC,NSPEC)

          ENDDO
        ENDDO
      ENDDO


C     SET TEMPERATURE PROFILE
C     -----------------------
      DO KC = KSTAL,KSTOL
        DO JC = JSTAL,JSTOL
          DO IC = ISTAL,ISTOL

            TRUN(IC,JC,KC) = TRINR +  CRIN(IC,JC,KC)*(TRINP - TRINR)

          ENDDO
        ENDDO
      ENDDO


C     SET DENSITY PROFILE ASSUMING CONSTANT PRESSURE
C     -------------------
C     PRESSURE SET IN CONTROL FILE

      DO KC = KSTAL,KSTOL
        DO JC = JSTAL,JSTOL
          DO IC = ISTAL,ISTOL

            STORE1(IC,JC,KC) = ZERO

          ENDDO
        ENDDO
      ENDDO

      DO ISPEC = 1,NSPEC
        DO KC = KSTAL,KSTOL
          DO JC = JSTAL,JSTOL
            DO IC = ISTAL,ISTOL

              STORE1(IC,JC,KC) = STORE1(IC,JC,KC)
     +                         + RGSPEC(ISPEC)*YRUN(IC,JC,KC,ISPEC)

            ENDDO
          ENDDO
        ENDDO
      ENDDO

      DO KC = KSTAL,KSTOL
        DO JC = JSTAL,JSTOL
          DO IC = ISTAL,ISTOL

            DRUN(IC,JC,KC) = PRIN/(STORE1(IC,JC,KC)*TRUN(IC,JC,KC))

          ENDDO
        ENDDO
      ENDDO


CC     SET VELOCITY PROFILE ASSUMING CONSTANT MASS FLUX
CC     --------------------
CC     INITIAL (INLET) VELOCITY SET IN CONTROL FILE
C      FLXMAS = DRIN*URIN
C      DO KC = KSTAL,KSTOL
C        DO JC = JSTAL,JSTOL
C          DO IC = ISTAL,ISTOL
C
C            URUN(IC,JC,KC) = FLXMAS/DRUN(IC,JC,KC)
C
C          ENDDO
C        ENDDO
C      ENDDO

C     =========================================================================


      RETURN

C9000  FORMAT(A)

      END
