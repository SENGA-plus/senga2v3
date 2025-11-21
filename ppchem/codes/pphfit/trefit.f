      SUBROUTINE TREFIT 
 
C     *************************************************************************
C
C     TREFIT
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     28-MAY-2017:  CREATED
C      
C     DESCRIPTION
C     -----------
C     FILTERS THE THERMOCHEMICAL DATA
C     TO USE ONLY A SINGLE TEMPERATURE INTERVAL
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_pphfit.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========


C     BEGIN
C     =====

C     =========================================================================


C     PARAMETERS
C     ==========
      DOUBLE PRECISION TSNGLO,TSNGHI
      PARAMETER(TSNGLO = 3.0D2, TSNGHI = 3.0D3)
      DOUBLE PRECISION ACPTOL
      PARAMETER(ACPTOL = 1.0D-6)
      INTEGER NTMAX
      PARAMETER(NTMAX = 1000)
      INTEGER NCPMAX
      PARAMETER(NCPMAX = 15)


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TVALUE(NTMAX),CPMVAL(NTMAX),CPMDRV(NTMAX)
      DOUBLE PRECISION ACOEFS(NCPMAX)
      DOUBLE PRECISION TTEMP,TLOWER,TUPPER,TINCRM
      DOUBLE PRECISION FORNOW
      INTEGER NCPCOF,NTEMPS
      INTEGER IC,ISPEC,ITEMP,ITINT
CC     OPTIONAL OUTPUT FOR PLOTTING
C      CHARACTER*12 FNPLOT
C      CHARACTER*2 FNSPEC
      

C     BEGIN
C     =====

C     =========================================================================

C     RUN THROUGH ALL SPECIES
      DO ISPEC = 1,NSPEC

C       =======================================================================

C       CHECK ORIGINAL COEFFICIENTS ON EACH INTERVAL
C       --------------------------------------------

C       RUN THROUGH INTERVALS
        WRITE(NCREPT,'("Species no:",I5)')ISPEC
        WRITE(NCREPT,*)'Checking original coefficients:'
        DO ITINT = 1, NTINT(ISPEC)

          NCPCOF = NCOFCP(ITINT,ISPEC) - 2
          TLOWER = TINTLO(ITINT,ISPEC)
          TUPPER = TINTHI(ITINT,ISPEC)
          TINCRM = (TUPPER - TLOWER)/REAL(NCPCOF-1)
          DO ITEMP = 1, NCPCOF

            TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
            TTEMP = TVALUE(ITEMP)

C           MOLAR CP
            FORNOW = AMOLCP(NCPOLY(ITINT,ISPEC),ITINT,ISPEC)
            DO IC = NCPOM1(ITINT,ISPEC),1,-1
              FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)
            ENDDO
            CPMVAL(ITEMP) = FORNOW

          ENDDO

          CALL POLCOE(TVALUE,CPMVAL,NCPCOF,ACOEFS)

C         CHECK ORIGINAL COEFFICIENTS
          DO IC = 1, NCPCOF

C            WRITE(NCREPT,'(3I5,2(1PE15.7))')ISPEC,ITINT,IC,
C     +               AMOLCP(IC,ITINT,ISPEC),ACOEFS(IC)

            FORNOW = AMOLCP(IC,ITINT,ISPEC) - ACOEFS(IC)
            FORNOW = ABS(FORNOW/(AMOLCP(IC,ITINT,ISPEC)+ACPTOL))
            IF(FORNOW.GT.ACPTOL)THEN
        WRITE(NCREPT,*)'PPFLTR: warning: coefficient error too large'
        WRITE(NCREPT,*)ISPEC,ITINT,IC,AMOLCP(IC,ITINT,ISPEC),ACOEFS(IC)
            ENDIF

          ENDDO
C         CHECK ORIGINAL COEFFICIENTS
C          WRITE(NCREPT,*)

        ENDDO 
C        WRITE(NCREPT,*)

C       RUN THROUGH INTERVALS

C       =======================================================================

C       REFIT THE DATA TO A SINGLE INTERVAL
C       -----------------------------------

C       TEST DATA: SINGLE INTERVAL
C        NCPCOF = 6
C        TVALUE(1) = 300.0
C        TVALUE(2) = 533.3
C        TVALUE(3) = 766.7
C        TVALUE(4) = 1000.0
C        TVALUE(5) = 2000.0
C        TVALUE(6) = 3000.0
C        NCPCOF = 6
C        TVALUE(1) = 300.0
C        TVALUE(2) = 475.0
C        TVALUE(3) = 650.0
C        TVALUE(4) = 825.0
C        TVALUE(5) = 1000.0
C        TVALUE(6) = 3000.0
C        NCPCOF = 7
C        TVALUE(1) = 300.0
C        TVALUE(2) = 533.3
C        TVALUE(3) = 766.7
C        TVALUE(4) = 1000.0
C        TVALUE(5) = 1666.7
C        TVALUE(6) = 2333.3
C        TVALUE(7) = 3000.0
C        NCPCOF = 7
C        TVALUE(1) = 300.0
C        TVALUE(2) = 533.3
C        TVALUE(3) = 766.7
C        TVALUE(4) = 1000.0
C        TVALUE(5) = 2000.0
C        TVALUE(6) = 3000.0
C        TVALUE(7) = 5000.0
C        NCPCOF = 7
C        TVALUE(1) = 300.0
C        TVALUE(2) = 475.0
C        TVALUE(3) = 650.0
C        TVALUE(4) = 825.0
C        TVALUE(5) = 1000.0
C        TVALUE(6) = 3000.0
C        TVALUE(7) = 5000.0
C        NCPCOF = 7
C        TVALUE(1) = 300.0
C        TVALUE(2) = 475.0
C        TVALUE(3) = 650.0
C        TVALUE(4) = 825.0
C        TVALUE(5) = 1000.0
C        TVALUE(6) = 2500.0
C        TVALUE(7) = 3000.0
C        NCPCOF = 7
C        TVALUE(1) = 200.0
C        TVALUE(2) = 400.0
C        TVALUE(3) = 600.0
C        TVALUE(4) = 800.0
C        TVALUE(5) = 1000.0
C        TVALUE(6) = 2000.0
C        TVALUE(7) = 3000.0
C        NCPCOF = 8
C        TVALUE(1) = 300.0
C        TVALUE(2) = 533.3
C        TVALUE(3) = 766.7
C        TVALUE(4) = 1000.0
C        TVALUE(5) = 1500.0
C        TVALUE(6) = 2000.0
C        TVALUE(7) = 2500.0
C        TVALUE(8) = 3000.0
        NCPCOF = 9
        TVALUE(1) = 300.0
        TVALUE(2) = 533.3
        TVALUE(3) = 766.7
        TVALUE(4) = 1000.0
        TVALUE(5) = 1500.0
        TVALUE(6) = 2000.0
        TVALUE(7) = 2500.0
        TVALUE(8) = 2750.0
        TVALUE(9) = 3000.0

        TLOWER = TSNGLO
C        TLOWER = 273.0
        TUPPER = TSNGHI
        TINCRM = (TUPPER - TLOWER)/REAL(NCPCOF-1)
        DO ITEMP = 1, NCPCOF

C          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

C         LOCATE TEMPERATURE IN AN INTERVAL
          ITINT = 1
1000      CONTINUE
            IF(TTEMP.GT.TINTHI(ITINT,ISPEC))THEN
              IF(ITINT.LT.NTINT(ISPEC))THEN
                ITINT = ITINT + 1
                GOTO 1000
              ENDIF
            ENDIF
C         END OF LOOP 1000

C         MOLAR CP
          FORNOW = AMOLCP(NCPOLY(ITINT,ISPEC),ITINT,ISPEC)
          DO IC = NCPOM1(ITINT,ISPEC),1,-1
            FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)
          ENDDO
          CPMVAL(ITEMP) = FORNOW

        ENDDO

        CALL POLCOE(TVALUE,CPMVAL,NCPCOF,ACOEFS)

C       SINGLE INTERVAL COEFFICIENTS
        WRITE(NCREPT,*)'Computing single interval coefficients:'
C        DO IC = 1, NCPCOF
C          WRITE(NCREPT,'(2I6,1PE15.7)')ISPEC,IC,ACOEFS(IC)
C        ENDDO
C        WRITE(NCREPT,*)

C       =======================================================================

C       TEST MOLAR CP FIT
C       -----------------
        TLOWER = TSNGLO
        TUPPER = TSNGHI
        TINCRM = 5.0D1
        NTEMPS = 1 + NINT((TUPPER - TLOWER)/TINCRM)

C       ORIGINAL MOLAR CP
        DO ITEMP = 1, NTEMPS

          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

C         LOCATE TEMPERATURE IN AN INTERVAL
          ITINT = 1
1010      CONTINUE
            IF(TTEMP.GT.TINTHI(ITINT,ISPEC))THEN
              IF(ITINT.LT.NTINT(ISPEC))THEN
                ITINT = ITINT + 1
                GOTO 1010
              ENDIF
            ENDIF
C         END OF LOOP 1010

C         MOLAR CP
          FORNOW = AMOLCP(NCPOLY(ITINT,ISPEC),ITINT,ISPEC)
          DO IC = NCPOM1(ITINT,ISPEC),1,-1
            FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)
          ENDDO
          CPMVAL(ITEMP) = FORNOW

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMVAL(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

C       REFITTED MOLAR CP
        DO ITEMP = 1, NTEMPS

          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

C         NEW MOLAR CP
          FORNOW = ACOEFS(NCPCOF)
          DO IC = NCPCOF-1,1,-1
            FORNOW = FORNOW*TTEMP + ACOEFS(IC)
          ENDDO
          CPMDRV(ITEMP) = FORNOW

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMDRV(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

CC       OPTIONAL OUTPUT FOR PLOTTING
C        WRITE(FNSPEC,'(I2.2)')ISPEC
C        FNPLOT = 'cpmolf'//FNSPEC//'.res'
C        OPEN(UNIT=8,FILE=FNPLOT,STATUS='UNKNOWN',FORM='FORMATTED')
C        DO ITEMP = 1, NTEMPS
C          WRITE(8,*)TVALUE(ITEMP),CPMVAL(ITEMP)
C        ENDDO
C        WRITE(8,*)
C        DO ITEMP = 1, NTEMPS
C          WRITE(8,*)TVALUE(ITEMP),CPMDRV(ITEMP)
C        ENDDO
C        WRITE(8,*)
C        CLOSE(8)
CC       OPTIONAL OUTPUT FOR PLOTTING

C       EVALUATE THE POINTWISE ERROR IN THE MOLAR CP
        WRITE(NCREPT,*)'Checking pointwise error in molar Cp'
        DO ITEMP = 1, NTEMPS

          CPMDRV(ITEMP) = (CPMDRV(ITEMP)-CPMVAL(ITEMP))/CPMVAL(ITEMP)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMDRV(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

C       =======================================================================

C       RE-EVALUATE MOLAR ENTHALPY CONSTANT
C       -----------------------------------
        TTEMP = TSNGLO
        ITEMP = 1
        ITINT = 1

C       ORIGINAL MOLAR ENTHALPY AT 300K
        IC = NCPOLY(ITINT,ISPEC)
        FORNOW = AMOLCP(IC,ITINT,ISPEC)/REAL(IC)
        DO IC = NCPOM1(ITINT,ISPEC),1,-1
          FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)/REAL(IC)
        ENDDO
        IC = NCENTH(ITINT,ISPEC)
        CPMVAL(ITEMP) = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)

C       NEW MOLAR ENTHALPY AT 300K
        FORNOW = ACOEFS(NCPCOF)/REAL(NCPCOF)
        DO IC = NCPCOF-1,1,-1
          FORNOW = FORNOW*TTEMP + ACOEFS(IC)/REAL(IC)
        ENDDO
        IC = NCENTH(ITINT,ISPEC)
        CPMDRV(ITEMP) = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)

C       NEW MOLAR ENTHALPY CONSTANT
        ACOEFS(NCPCOF+1) = AMOLCP(IC,ITINT,ISPEC)
     +                   - (CPMDRV(ITEMP) - CPMVAL(ITEMP))

C        WRITE(NCREPT,'("New H const:",1PE15.7)')ACOEFS(NCPCOF+1)
C        WRITE(NCREPT,*)

C       =======================================================================

C       TEST MOLAR ENTHALPY FIT
C       -----------------------
        DO ITEMP = 1, NTEMPS

          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

C         LOCATE TEMPERATURE IN AN INTERVAL
          ITINT = 1
1030      CONTINUE
            IF(TTEMP.GT.TINTHI(ITINT,ISPEC))THEN
              IF(ITINT.LT.NTINT(ISPEC))THEN
                ITINT = ITINT + 1
                GOTO 1030
              ENDIF
            ENDIF
C         END OF LOOP 1030

C         ORIGINAL MOLAR ENTHALPY
          IC = NCPOLY(ITINT,ISPEC)
          FORNOW = AMOLCP(IC,ITINT,ISPEC)/REAL(IC)
          DO IC = NCPOM1(ITINT,ISPEC),1,-1
            FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)/REAL(IC)
          ENDDO
          IC = NCENTH(ITINT,ISPEC)
          CPMVAL(ITEMP) = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMVAL(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

C       NEW MOLAR ENTHALPY
        DO ITEMP = 1, NTEMPS

          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

          FORNOW = ACOEFS(NCPCOF)/REAL(NCPCOF)
          DO IC = NCPCOF-1,1,-1
            FORNOW = FORNOW*TTEMP + ACOEFS(IC)/REAL(IC)
          ENDDO
          CPMDRV(ITEMP) = FORNOW*TTEMP + ACOEFS(NCPCOF+1)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMDRV(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

CC       OPTIONAL OUTPUT FOR PLOTTING
C        FNPLOT = 'enthpy'//FNSPEC//'.res'
C        OPEN(UNIT=8,FILE=FNPLOT,STATUS='UNKNOWN',FORM='FORMATTED')
C        DO ITEMP = 1, NTEMPS
C          WRITE(8,*)TVALUE(ITEMP),CPMVAL(ITEMP)
C        ENDDO
C        WRITE(8,*)
C        DO ITEMP = 1, NTEMPS
C          WRITE(8,*)TVALUE(ITEMP),CPMDRV(ITEMP)
C        ENDDO
C        WRITE(8,*)
C        CLOSE(8)
CC       OPTIONAL OUTPUT FOR PLOTTING

C       EVALUATE THE POINTWISE ERROR IN THE MOLAR ENTHALPY
        WRITE(NCREPT,*)'Checking pointwise error in molar H'
        DO ITEMP = 1, NTEMPS

          CPMDRV(ITEMP) = (CPMDRV(ITEMP)-CPMVAL(ITEMP))/CPMVAL(ITEMP)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMDRV(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

C       =======================================================================

C       RE-EVALUATE MOLAR ENTROPY CONSTANT
        TTEMP = TSNGLO
        ITEMP = 1
        ITINT = 1

C       ORIGINAL MOLAR ENTROPY AT 300K
        IC = NCPOLY(ITINT,ISPEC)
        FORNOW = AMOLCP(IC,ITINT,ISPEC)/REAL(IC-1)
        DO IC = NCPOM1(ITINT,ISPEC),2,-1
          FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)/REAL(IC-1)
        ENDDO
        IC = NCENPY(ITINT,ISPEC)
        CPMVAL(ITEMP) = FORNOW*TTEMP
     +                + AMOLCP(1,ITINT,ISPEC)*LOG(TTEMP)
     +                + AMOLCP(IC,ITINT,ISPEC)

C       NEW MOLAR ENTROPY AT 300K
        FORNOW = ACOEFS(NCPCOF)/REAL(NCPCOF-1)
        DO IC = NCPCOF-1,2,-1
          FORNOW = FORNOW*TTEMP + ACOEFS(IC)/REAL(IC-1)
        ENDDO
        IC = NCENPY(ITINT,ISPEC)
        CPMDRV(ITEMP) = FORNOW*TTEMP
     +                + ACOEFS(1)*LOG(TTEMP)
     +                + AMOLCP(IC,ITINT,ISPEC)

C       NEW MOLAR ENTROPY CONSTANT
        ACOEFS(NCPCOF+2) = AMOLCP(IC,ITINT,ISPEC)
     +                   - (CPMDRV(ITEMP) - CPMVAL(ITEMP))

C        WRITE(NCREPT,'("New S const:",1PE15.7)')ACOEFS(NCPCOF+2)
C        WRITE(NCREPT,*)

C       =======================================================================

C       TEST MOLAR ENTROPY FIT
        DO ITEMP = 1, NTEMPS

          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

C         LOCATE TEMPERATURE IN AN INTERVAL
          ITINT = 1
1040      CONTINUE
            IF(TTEMP.GT.TINTHI(ITINT,ISPEC))THEN
              IF(ITINT.LT.NTINT(ISPEC))THEN
                ITINT = ITINT + 1
                GOTO 1040
              ENDIF
            ENDIF
C         END OF LOOP 1040

C         ORIGINAL MOLAR ENTROPY
          IC = NCPOLY(ITINT,ISPEC)
          FORNOW = AMOLCP(IC,ITINT,ISPEC)/REAL(IC-1)
          DO IC = NCPOM1(ITINT,ISPEC),2,-1
            FORNOW = FORNOW*TTEMP + AMOLCP(IC,ITINT,ISPEC)/REAL(IC-1)
          ENDDO
          IC = NCENPY(ITINT,ISPEC)
          CPMVAL(ITEMP) = FORNOW*TTEMP
     +                  + AMOLCP(1,ITINT,ISPEC)*LOG(TTEMP)
     +                  + AMOLCP(IC,ITINT,ISPEC)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMVAL(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

C       NEW MOLAR ENTROPY
        DO ITEMP = 1, NTEMPS

          TVALUE(ITEMP) = TLOWER + TINCRM*REAL(ITEMP-1)
          TTEMP = TVALUE(ITEMP)

          FORNOW = ACOEFS(NCPCOF)/REAL(NCPCOF-1)
          DO IC = NCPCOF-1,2,-1
            FORNOW = FORNOW*TTEMP + ACOEFS(IC)/REAL(IC-1)
          ENDDO
          CPMDRV(ITEMP) = FORNOW*TTEMP
     +                  + ACOEFS(1)*LOG(TTEMP)
     +                  + ACOEFS(NCPCOF+2)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMDRV(ITEMP)

        ENDDO
C        WRITE(NCREPT,*)

CC       OPTIONAL OUTPUT FOR PLOTTING
C        FNPLOT = 'entrpy'//FNSPEC//'.res'
C        OPEN(UNIT=8,FILE=FNPLOT,STATUS='UNKNOWN',FORM='FORMATTED')
C        DO ITEMP = 1, NTEMPS
C          WRITE(8,*)TVALUE(ITEMP),CPMVAL(ITEMP)
C        ENDDO
C        WRITE(8,*)
C        DO ITEMP = 1, NTEMPS
C          WRITE(8,*)TVALUE(ITEMP),CPMDRV(ITEMP)
C        ENDDO
C        WRITE(8,*)
C        CLOSE(8)
CC       OPTIONAL OUTPUT FOR PLOTTING

C       EVALUATE THE POINTWISE ERROR IN THE MOLAR ENTROPY
        WRITE(NCREPT,*)'Checking pointwise error in molar S'
        DO ITEMP = 1, NTEMPS

          CPMDRV(ITEMP) = (CPMDRV(ITEMP)-CPMVAL(ITEMP))/CPMVAL(ITEMP)

C          WRITE(NCREPT,*)TVALUE(ITEMP),CPMDRV(ITEMP)

        ENDDO
        WRITE(NCREPT,*)

C       =======================================================================

C       STORE NEW COEFFICIENTS
C       ----------------------
        NFTINT(ISPEC) = 1
        NFITCP(1,ISPEC) = NCPCOF + 2
        NFPOLY(1,ISPEC) = NCPCOF
        NFPOM1(1,ISPEC) = NCPCOF - 1
        TFNTLO(1,ISPEC) =  3.0D2
        TFNTHI(1,ISPEC) =  3.0D3
        DO IC = 1, NCPCOF
          AFITCP(IC,1,ISPEC) = ACOEFS(IC)
        ENDDO
        IC = NCPCOF + 1
        NFENTH(1,ISPEC) = IC
        AFITCP(IC,1,ISPEC) = ACOEFS(IC)
        IC = NCPCOF + 2
        NFENPY(1,ISPEC) = IC
        AFITCP(IC,1,ISPEC) = ACOEFS(IC)

C       =======================================================================

      ENDDO
C     RUN THROUGH ALL SPECIES

C     =========================================================================


      RETURN
      END
