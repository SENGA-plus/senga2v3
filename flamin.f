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
C     28-DEC-2003:  CREATED FOR SENGA
C     17-NOV-2023:  RSC UPDATED FOR FILE INPUT

C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     SETS INITIAL THERMOCHEMICAL FIELD
C     1D LAMINAR FLAME PROFILE (LEFT OR RIGHT FACING)
C     SPECIAL FOR MULTI-STEP CHEMISTRY
C     SOLUTION READ FROM FILE
C     PLANAR FLAME
C     
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     PARAMETERS
C     ==========
C     PHYSICAL DOMAIN LENGTH FOR 1D FLAME SOLUTION
      DOUBLE PRECISION XGDLEF
      PARAMETER(XGDLEF = 1.0D-2)

C     SOLUTION OFFSET
      DOUBLE PRECISION ROFSET
      PARAMETER(ROFSET = -1.0D-3)

C     SIZE OF INPUT FLAME SOLUTION
      INTEGER NCLFMX
      PARAMETER(NCLFMX = 1024) 

C     FLAME INPUT FILE AND UNIT NUMBER
      CHARACTER*80 PNDMPF
      PARAMETER(PNDMPF = 'dmpi_flamin.dat')
      INTEGER NCDMPF
      PARAMETER(NCDMPF = 4)

C     OTHER USEFUL VALUES
      DOUBLE PRECISION SIXTH
      PARAMETER(SIXTH = 1.0D0/6.0D0)
      DOUBLE PRECISION RCETOL
      PARAMETER(RCETOL = 1.0D-9)

C     TEMPERATURE PARAMETERS
      DOUBLE PRECISION TOLTMP
      PARAMETER(TOLTMP = 1.0D-4)
      DOUBLE PRECISION TININC
      PARAMETER(TININC = 5.0D1)
      DOUBLE PRECISION TLIMLO,TLIMHI
      PARAMETER(TLIMLO = 2.0D2, TLIMHI = 3.0D3)


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION YRUNF(NCLFMX,NSPCMX)
      DOUBLE PRECISION URUNF(NCLFMX),VRUNF(NCLFMX),WRUNF(NCLFMX)
      DOUBLE PRECISION DRUNF(NCLFMX),ERUNF(NCLFMX)
      DOUBLE PRECISION XCENTF(NCLFMX),XCENTR(NXGLBL)
      DOUBLE PRECISION TCOEFF(0:NCTMAX)
      DOUBLE PRECISION ETIMEF,TSTEPF,ERROLF,ERRLDF

      DOUBLE PRECISION YEVAL(NSPCMX)
      DOUBLE PRECISION UEVAL,VEVAL,WEVAL
      DOUBLE PRECISION DEVAL,EEVAL
      DOUBLE PRECISION CCSIZF,OVCSZF,CCSIZE,XSTART
      DOUBLE PRECISION RREDUC,RREDM1,RREDP1,RREDM2
      DOUBLE PRECISION RCOEFF,RCOFM1,RCOFP1,RCOFP2,RINTRP
      DOUBLE PRECISION DRUNLE,URUNLE
      DOUBLE PRECISION UKUK
      DOUBLE PRECISION TEMPOR,TUPPER,TLOWER,TRESID,TUK2ME,CPFORY

      INTEGER NXNODF,NYNODF,NZNODF,NSPECF
      INTEGER INDX1D,INDXM1,INDXP1,INDXP2
      INTEGER NCLFM1
      INTEGER IC,JC,KC,ISPEC,ITINT,ICP
      INTEGER IINDEX,IPOWER
      INTEGER IGOFST,IX,ICPROC
      INTEGER JSPEC
      LOGICAL FNCONV

      CHARACTER*80 FNDMPF


C     BEGIN
C     =====

C     =========================================================================

C     SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
C     =========================================

C     READ THE 1D FLAME SOLUTION DUMP FILE
      FNDMPF = PNDMPF

C     SELECT DUMP FORMAT
      IF(NDIFMT.EQ.0)THEN

C       UNFORMATTED DUMP INPUT
        OPEN(UNIT=NCDMPF,FILE=FNDMPF,STATUS='OLD',
     +       FORM='UNFORMATTED')
        REWIND(NCDMPF)
        READ(NCDMPF)NXNODF,NYNODF,NZNODF,NSPECF,
     +              DRUNF,URUNF,VRUNF,WRUNF,ERUNF,YRUNF,
     +              ETIMEF,TSTEPF,ERROLF,ERRLDF
        CLOSE(NCDMPF)

      ELSE

C       FORMATTED DUMP INPUT
        OPEN(UNIT=NCDMPF,FILE=FNDMPF,STATUS='OLD',
     +       FORM='FORMATTED')
        REWIND(NCDMPF)
        READ(NCDMPF,*)NXNODF,NYNODF,NZNODF,NSPECF
        KC = 1
        JC = 1
        DO IC = 1, NXNODF
          READ(NCDMPF,*)DRUNF(IC),
     +                  URUNF(IC),VRUNF(IC),WRUNF(IC),
     +                  ERUNF(IC),
     +                 (YRUNF(IC,JSPEC),JSPEC = 1,NSPECF)
        ENDDO
        READ(NCDMPF,*)ETIMEF,TSTEPF,ERROLF,ERRLDF
        CLOSE(NCDMPF)

      ENDIF

C     =========================================================================

C     USE 1D FLAME SOLUTION TO SET CELL VALUES

C     MESH FOR 1D FLAME SOLUTION
      CCSIZF = XGDLEF/REAL(NXNODF-1)
      OVCSZF = ONE/CCSIZF
      DO IC = 1, NXNODF
        XCENTF(IC) = REAL(IC-1)*CCSIZF
      ENDDO

C     MESH POINTS FOR DOMAIN
      CCSIZE = XGDLEN/REAL(NXGLBL-1)
      IGOFST = 0
      DO ICPROC = 0, IXPROC-1
        IGOFST = IGOFST + NPMAPX(ICPROC)
      ENDDO
      XSTART = REAL(IGOFST)*CCSIZE
      DO IC = ISTAL,ISTOL
        IX = IGOFST + IC
        XCENTR(IC) = REAL(IX-1)*CCSIZE
      ENDDO

C     REACTANT DENSITY AND VELOCITY
      DRUNLE = DRUNF(1)
      URUNLE = URUNF(1)

C     INTERPOLATION INDEX
      NCLFM1 = NXNODF - 2

C     RUN THROUGH THE DOMAIN
      DO KC = KSTAL, KSTOL
        DO JC = JSTAL, JSTOL
          DO IC = ISTAL, ISTOL

C           OFFSET INTO 1D FLAME SOLUTION
            RINTRP = XCENTR(IC) + ROFSET

C           INTERPOLATE THE 1D FLAME SOLUTION
            INDX1D = INT(RINTRP*OVCSZF)
            INDX1D = MAX(INDX1D,2)
            INDX1D = MIN(INDX1D,NCLFM1)

C           4TH ORDER INTERPOLATION
            INDXM1 = INDX1D - 1
            INDXP1 = INDX1D + 1
            INDXP2 = INDX1D + 2
            RREDUC = RINTRP - XCENTF(INDX1D)
            RREDUC = MAX(RREDUC,XCENTF(1))
            RREDUC = MIN(RREDUC,XCENTF(NXNODF))
            RREDP1 = RREDUC + CCSIZF
            RREDM1 = RREDUC - CCSIZF
            RREDM2 = RREDM1 - CCSIZF
            RREDUC = RREDUC*OVCSZF
            RREDP1 = RREDP1*OVCSZF
            RREDM1 = RREDM1*OVCSZF
            RREDM2 = RREDM2*OVCSZF
            RCOFM1 = -SIXTH*RREDUC*RREDM1*RREDM2
            RCOEFF = HALF*RREDP1*RREDM1*RREDM2
            RCOFP1 = -HALF*RREDP1*RREDUC*RREDM2
            RCOFP2 = SIXTH*RREDP1*RREDUC*RREDM1

            DEVAL = RCOFM1*DRUNF(INDXM1)
     +            + RCOEFF*DRUNF(INDX1D) 
     +            + RCOFP1*DRUNF(INDXP1) 
     +            + RCOFP2*DRUNF(INDXP2) 

            UEVAL = RCOFM1*URUNF(INDXM1)
     +            + RCOEFF*URUNF(INDX1D) 
     +            + RCOFP1*URUNF(INDXP1) 
     +            + RCOFP2*URUNF(INDXP2) 

            VEVAL = RCOFM1*VRUNF(INDXM1)
     +            + RCOEFF*VRUNF(INDX1D) 
     +            + RCOFP1*VRUNF(INDXP1) 
     +            + RCOFP2*VRUNF(INDXP2) 

            WEVAL = RCOFM1*WRUNF(INDXM1)
     +            + RCOEFF*WRUNF(INDX1D) 
     +            + RCOFP1*WRUNF(INDXP1) 
     +            + RCOFP2*WRUNF(INDXP2) 

            EEVAL = RCOFM1*ERUNF(INDXM1)
     +            + RCOEFF*ERUNF(INDX1D) 
     +            + RCOFP1*ERUNF(INDXP1) 
     +            + RCOFP2*ERUNF(INDXP2) 

            DO JSPEC = 1,NSPEC
              YEVAL(JSPEC) = RCOFM1*YRUNF(INDXM1,JSPEC)
     +                     + RCOEFF*YRUNF(INDX1D,JSPEC) 
     +                     + RCOFP1*YRUNF(INDXP1,JSPEC) 
     +                     + RCOFP2*YRUNF(INDXP2,JSPEC) 
            ENDDO

C           RESET VELOCITIES
C            UEVAL = UEVAL - URUNLE

C           SET VALUES
            DRUN(IC,JC,KC) = DEVAL
            URUN(IC,JC,KC) = UEVAL
            VRUN(IC,JC,KC) = VEVAL
            WRUN(IC,JC,KC) = WEVAL
            ERUN(IC,JC,KC) = EEVAL
            DO JSPEC = 1,NSPEC
              YRUN(IC,JC,KC,JSPEC) = YEVAL(JSPEC)
            ENDDO

C           ===================================================================

C           TEMPERATURE AND PRESSURE
C           ------------------------

C           ===================================================================

C           KINETIC ENERGY TERM
            UKUK = (URUN(IC,JC,KC)*URUN(IC,JC,KC)
     +           +  VRUN(IC,JC,KC)*VRUN(IC,JC,KC)
     +           +  WRUN(IC,JC,KC)*WRUN(IC,JC,KC))/DRUN(IC,JC,KC)

            TUK2ME = HALF*UKUK - ERUN(IC,JC,KC)

C           ===================================================================

C           SOLVE FOR TEMPERATURE
C           =====================
C           USING BISECTION
            TLOWER = TLIMLO
            TUPPER = TLIMHI

C           SET NON-CONVERGENCE FLAG
            FNCONV = .TRUE.

C           SET TEMPERATURE FROM INITIAL GUESS
            TEMPOR = TRIN

C           ===================================================================

C           FIRST BRACKET THE ROOT
C           ======================

C           -------------------------------------------------------------------

C           INITIALISE COEFFICIENTS OF TEMPERATURE POLYNOMIAL
            TCOEFF(0) = TUK2ME
            DO ICP = 1, NCTMAX
              TCOEFF(ICP) = ZERO
            ENDDO

C           FOR EACH SPECIES LOCATE TEMPERATURE IN AN INTERVAL
            DO ISPEC = 1,NSPEC

              ITINT = 1
1100          CONTINUE
                IF(TEMPOR.GT.TINTHI(ITINT,ISPEC))THEN
                  IF(ITINT.LT.NTINT(ISPEC))THEN
                    ITINT = ITINT + 1
                    GOTO 1100
                  ENDIF
                ENDIF
C             END OF LOOP 1100

C             CONSTRUCT COEFFICIENTS OF TEMPERATURE POLYNOMIAL
              TCOEFF(0) = TCOEFF(0)
     +                  + YRUN(IC,JC,KC,ISPEC)*
     +                    AMASCP(NCENTH(ITINT,ISPEC),ITINT,ISPEC)

              TCOEFF(1) = TCOEFF(1)
     +                  + YRUN(IC,JC,KC,ISPEC)*AMASCT(1,ITINT,ISPEC)
              DO ICP = 2, NCPOLY(ITINT,ISPEC)
                TCOEFF(ICP) = TCOEFF(ICP)
     +                  + YRUN(IC,JC,KC,ISPEC)*AMASCT(ICP,ITINT,ISPEC)
              ENDDO

            ENDDO
C           END OF RUN THROUGH ALL SPECIES

C           -------------------------------------------------------------------

C           EVALUATE TEMPERATURE RESIDUAL
            TRESID = TCOEFF(NCTMAX)
            DO ICP = NCTMM1,1,-1
              TRESID = TCOEFF(ICP) + TRESID*TEMPOR
            ENDDO
            TRESID = TCOEFF(0) + TRESID*TEMPOR

C           -------------------------------------------------------------------

C           CHECK INITIAL GUESS FOR CONVERGENCE
            IF(ABS(TRESID).LT.TOLTMP)THEN

C             -----------------------------------------------------------------

C             CONVERGED ON FIRST PASS
              FNCONV = .FALSE.

C             -----------------------------------------------------------------

            ELSEIF(TRESID.LT.ZERO)THEN

C             -----------------------------------------------------------------

C             INITIAL GUESS IS TOO LOW
2000          CONTINUE

C               SET INITIAL GUESS AS LOWER LIMIT AND TRY AGAIN
                TLOWER = TEMPOR
                TEMPOR = TEMPOR + TININC

C               ---------------------------------------------------------------

C               INITIALISE COEFFICIENTS OF TEMPERATURE POLYNOMIAL
                TCOEFF(0) = TUK2ME
                DO ICP = 1, NCTMAX
                  TCOEFF(ICP) = ZERO
                ENDDO

C               FOR EACH SPECIES LOCATE TEMPERATURE IN AN INTERVAL
                DO ISPEC = 1,NSPEC

                  ITINT = 1
2100              CONTINUE
                    IF(TEMPOR.GT.TINTHI(ITINT,ISPEC))THEN
                      IF(ITINT.LT.NTINT(ISPEC))THEN
                        ITINT = ITINT + 1
                        GOTO 2100
                      ENDIF
                    ENDIF
C                 END OF LOOP 2100

C                 CONSTRUCT COEFFICIENTS OF TEMPERATURE POLYNOMIAL
                  TCOEFF(0) = TCOEFF(0)
     +                      + YRUN(IC,JC,KC,ISPEC)*
     +                        AMASCP(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
                  TCOEFF(1) = TCOEFF(1)
     +                      + YRUN(IC,JC,KC,ISPEC)*AMASCT(1,ITINT,ISPEC)
                  DO ICP = 2, NCPOLY(ITINT,ISPEC)
                    TCOEFF(ICP) = TCOEFF(ICP)
     +                    + YRUN(IC,JC,KC,ISPEC)*AMASCT(ICP,ITINT,ISPEC)
                  ENDDO

                ENDDO
C               END OF RUN THROUGH ALL SPECIES

C               ---------------------------------------------------------------

C               EVALUATE TEMPERATURE RESIDUAL
                TRESID = TCOEFF(NCTMAX)
                DO ICP = NCTMM1,1,-1
                  TRESID = TCOEFF(ICP) + TRESID*TEMPOR
                ENDDO
                TRESID = TCOEFF(0) + TRESID*TEMPOR

C               ---------------------------------------------------------------

C               CHECK NEW GUESS FOR CONVERGENCE
                IF(ABS(TRESID).LT.TOLTMP)THEN

C                 -------------------------------------------------------------

C                 NEW GUESS HAS CONVERGED
                  FNCONV = .FALSE.

C                 -------------------------------------------------------------

                ELSEIF(TRESID.LT.ZERO)THEN

C                 -------------------------------------------------------------

C                 NEW GUESS IS STILL TOO LOW: GO ROUND AGAIN
                  IF(TEMPOR.LT.TLIMHI)THEN
                    GO TO 2000
                  ELSE
                    WRITE(6,*)
     +              'Fatal: TEMPIN: T upper bracket failed to converge'
                    WRITE(6,*)'processor:',IPROC
                    WRITE(6,*)'at point:',IC,JC,KC
                    WRITE(6,*)'with values:',TEMPOR,TRESID
                    WRITE(6,*)DRUN(IC,JC,KC)
                    WRITE(6,*)URUN(IC,JC,KC)
                    WRITE(6,*)VRUN(IC,JC,KC)
                    WRITE(6,*)WRUN(IC,JC,KC)
                    WRITE(6,*)ERUN(IC,JC,KC)
                    DO ISPEC = 1, NSPEC
                      WRITE(6,*)YRUN(IC,JC,KC,ISPEC)
                    ENDDO
                    STOP
                  ENDIF

C                 -------------------------------------------------------------

                ELSEIF(TRESID.GT.ZERO)THEN

C                 -------------------------------------------------------------

C                 ROOT IS BRACKETED
                  TUPPER = TEMPOR

C                 -------------------------------------------------------------

                ENDIF

C               ---------------------------------------------------------------

C             END OF LOOP 2000

C             -----------------------------------------------------------------

            ELSEIF(TRESID.GT.ZERO)THEN

C             -----------------------------------------------------------------

C             INITIAL GUESS IS TOO HIGH
3000          CONTINUE

C               SET INITIAL GUESS AS UPPER LIMIT AND TRY AGAIN
                TUPPER = TEMPOR
                TEMPOR = TEMPOR - TININC

C               ---------------------------------------------------------------

C               INITIALISE COEFFICIENTS OF TEMPERATURE POLYNOMIAL
                TCOEFF(0) = TUK2ME
                DO ICP = 1, NCTMAX
                  TCOEFF(ICP) = ZERO
                ENDDO

C               FOR EACH SPECIES LOCATE TEMPERATURE IN AN INTERVAL
                DO ISPEC = 1,NSPEC

                  ITINT = 1
3100              CONTINUE
                    IF(TEMPOR.GT.TINTHI(ITINT,ISPEC))THEN
                      IF(ITINT.LT.NTINT(ISPEC))THEN
                        ITINT = ITINT + 1
                        GOTO 3100
                      ENDIF
                    ENDIF
C                 END OF LOOP 3100

C                 CONSTRUCT COEFFICIENTS OF TEMPERATURE POLYNOMIAL
                  TCOEFF(0) = TCOEFF(0)
     +                      + YRUN(IC,JC,KC,ISPEC)*
     +                        AMASCP(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
                  TCOEFF(1) = TCOEFF(1)
     +                      + YRUN(IC,JC,KC,ISPEC)*AMASCT(1,ITINT,ISPEC)
                  DO ICP = 2, NCPOLY(ITINT,ISPEC)
                    TCOEFF(ICP) = TCOEFF(ICP)
     +                    + YRUN(IC,JC,KC,ISPEC)*AMASCT(ICP,ITINT,ISPEC)
                  ENDDO

                ENDDO
C               END OF RUN THROUGH ALL SPECIES

C               ---------------------------------------------------------------

C               EVALUATE TEMPERATURE RESIDUAL
                TRESID = TCOEFF(NCTMAX)
                DO ICP = NCTMM1,1,-1
                  TRESID = TCOEFF(ICP) + TRESID*TEMPOR
                ENDDO
                TRESID = TCOEFF(0) + TRESID*TEMPOR

C               ---------------------------------------------------------------

C               CHECK NEW GUESS FOR CONVERGENCE
                IF(ABS(TRESID).LT.TOLTMP)THEN

C                 -------------------------------------------------------------

C                 NEW GUESS HAS CONVERGED
                  FNCONV = .FALSE.

C                 -------------------------------------------------------------

                ELSEIF(TRESID.GT.ZERO)THEN

C                 -------------------------------------------------------------

C                 NEW GUESS IS STILL TOO HIGH: GO ROUND AGAIN
                  IF(TEMPOR.GT.TLIMLO)THEN
                    GO TO 3000
                  ELSE
                    WRITE(6,*)
     +              'Fatal: TEMPIN: T lower bracket failed to converge'
                    WRITE(6,*)'processor:',IPROC
                    WRITE(6,*)'at point:',IC,JC,KC
                    WRITE(6,*)'with values:',TEMPOR,TRESID
                    WRITE(6,*)DRUN(IC,JC,KC)
                    WRITE(6,*)URUN(IC,JC,KC)
                    WRITE(6,*)VRUN(IC,JC,KC)
                    WRITE(6,*)WRUN(IC,JC,KC)
                    WRITE(6,*)ERUN(IC,JC,KC)
                    DO ISPEC = 1, NSPEC
                      WRITE(6,*)YRUN(IC,JC,KC,ISPEC)
                    ENDDO
                    STOP
                  ENDIF

C                 -------------------------------------------------------------

                ELSEIF(TRESID.LT.ZERO)THEN

C                 -------------------------------------------------------------

C                 ROOT IS BRACKETED
                  TLOWER = TEMPOR

C                 -------------------------------------------------------------

                ENDIF

C               ---------------------------------------------------------------

C             END OF LOOP 3000

C             -----------------------------------------------------------------

            ENDIF
C           END OF CHECK INITIAL GUESS FOR CONVERGENCE

C           ===================================================================

C           ROOT IS BRACKETED
C           =================
C           NOW USE BISECTION TO REFINE THE ROOT

            IF(FNCONV)THEN

4000          CONTINUE

C               BISECT
                TEMPOR = HALF*(TLOWER+TUPPER)

C               ---------------------------------------------------------------

C               INITIALISE COEFFICIENTS OF TEMPERATURE POLYNOMIAL
                TCOEFF(0) = TUK2ME
                DO ICP = 1, NCTMAX
                  TCOEFF(ICP) = ZERO
                ENDDO

C               FOR EACH SPECIES LOCATE TEMPERATURE IN AN INTERVAL
                DO ISPEC = 1,NSPEC

                  ITINT = 1
4100              CONTINUE
                    IF(TEMPOR.GT.TINTHI(ITINT,ISPEC))THEN
                      IF(ITINT.LT.NTINT(ISPEC))THEN
                        ITINT = ITINT + 1
                        GOTO 4100
                      ENDIF
                    ENDIF
C                 END OF LOOP 4100

C                 CONSTRUCT COEFFICIENTS OF TEMPERATURE POLYNOMIAL
                  TCOEFF(0) = TCOEFF(0)
     +                      + YRUN(IC,JC,KC,ISPEC)*
     +                        AMASCP(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
                  TCOEFF(1) = TCOEFF(1)
     +                      + YRUN(IC,JC,KC,ISPEC)*AMASCT(1,ITINT,ISPEC)
                  DO ICP = 2, NCPOLY(ITINT,ISPEC)
                    TCOEFF(ICP) = TCOEFF(ICP)
     +                    + YRUN(IC,JC,KC,ISPEC)*AMASCT(ICP,ITINT,ISPEC)
                  ENDDO

                ENDDO
C               END OF RUN THROUGH ALL SPECIES

C               ---------------------------------------------------------------

C               EVALUATE TEMPERATURE RESIDUAL
                TRESID = TCOEFF(NCTMAX)
                DO ICP = NCTMM1,1,-1
                  TRESID = TCOEFF(ICP) + TRESID*TEMPOR
                ENDDO
                TRESID = TCOEFF(0) + TRESID*TEMPOR

C               ---------------------------------------------------------------

                IF(ABS(TRESID).LT.TOLTMP)THEN

C                 CONVERGED
                  TRUN(IC,JC,KC) = TEMPOR

                ELSEIF(TRESID.LT.ZERO)THEN

                  TLOWER = TEMPOR
                  GOTO 4000

                ELSEIF(TRESID.GT.ZERO)THEN

                  TUPPER = TEMPOR
                  GOTO 4000

                ENDIF

C             -----------------------------------------------------------------
C             END OF LOOP 4000

            ENDIF
C           END OF BISECTION

C           ===================================================================

C           SET THE NEW TEMPERATURE
            TRUN(IC,JC,KC) = TEMPOR

C           ===================================================================

C           CONSTRUCT THE TEMPERATURE INTERVAL INDEX
C           EVALUATE PRESSURE
C           EVALUATE MIXTURE SPECIFIC HEAT CP
            DO IINDEX = 1,NINTMX
              ITNDEX(IC,JC,KC,IINDEX) = 0
            ENDDO
            STORE7(IC,JC,KC) = ZERO
            TRANSP(IC,JC,KC) = ZERO
            DO ISPEC = 1,NSPEC

              ITINT = 1
5100          CONTINUE
                IF(TRUN(IC,JC,KC).GT.TINTHI(ITINT,ISPEC))THEN
                  IF(ITINT.LT.NTINT(ISPEC))THEN
                    ITINT = ITINT + 1
                    GOTO 5100
                  ENDIF
                ENDIF
C             END OF LOOP 5100

C             SET THE TEMPERATURE INDEX
              IINDEX = 1 + (ISPEC-1)/NSPIMX
              IPOWER = ISPEC - (IINDEX-1)*NSPIMX - 1
              ITNDEX(IC,JC,KC,IINDEX) = ITNDEX(IC,JC,KC,IINDEX)
     +                                + (ITINT-1)*NTBASE**IPOWER

C             =================================================================

C             EVALUATE MIXTURE SPECIFIC HEAT CP
              CPFORY = AMASCP(NCPOLY(ITINT,ISPEC),ITINT,ISPEC)
              DO ICP = NCPOM1(ITINT,ISPEC),1,-1
                CPFORY = CPFORY*TRUN(IC,JC,KC) + AMASCP(ICP,ITINT,ISPEC)
              ENDDO
              TRANSP(IC,JC,KC) = TRANSP(IC,JC,KC)
     +                         + YRUN(IC,JC,KC,ISPEC)*CPFORY

C             =================================================================

C             EVALUATE (DENSITY TIMES) MIXTURE GAS CONSTANT FOR PRESSURE
              STORE7(IC,JC,KC) = STORE7(IC,JC,KC)
     +                         + YRUN(IC,JC,KC,ISPEC)*RGSPEC(ISPEC)

C             =================================================================

            ENDDO
            TRANSP(IC,JC,KC) = TRANSP(IC,JC,KC)/DRUN(IC,JC,KC)

C           ===================================================================

C           EVALUATE PRESSURE
            PRUN(IC,JC,KC) = TRUN(IC,JC,KC)*STORE7(IC,JC,KC)

C           ===================================================================

C           CONVERT VARIABLES TO PRIMITIVE FORM
            URUN(IC,JC,KC) = URUN(IC,JC,KC)/DRUN(IC,JC,KC)
            VRUN(IC,JC,KC) = VRUN(IC,JC,KC)/DRUN(IC,JC,KC)
            WRUN(IC,JC,KC) = WRUN(IC,JC,KC)/DRUN(IC,JC,KC)
            ERUN(IC,JC,KC) = ERUN(IC,JC,KC)/DRUN(IC,JC,KC)
            DO JSPEC = 1, NSPEC
              YRUN(IC,JC,KC,JSPEC) = YRUN(IC,JC,KC,JSPEC)/DRUN(IC,JC,KC)
            ENDDO

C           ===================================================================

          ENDDO
        ENDDO
      ENDDO

C     =========================================================================


      RETURN
      END
