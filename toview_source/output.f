      SUBROUTINE OUTPUT
 
C     *************************************************************************
C
C     OUTPUT
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     01-AUG-1996:  CREATED
C     28-DEC-2003:  RSC MODIFIED FOR SENGA2
C     11-JUL-2009:  RSC ADD A DUMP FORMAT SWITCH; REPORT THE DUMP
C     29-AUG-2009:  RSC UPDATE NUMBER OF PROCESSORS
C     25-MAR-2020:  RSC RESULTS FOR VISUALISATION
C     15-OCT-2023:  RSC TIME STEP HISTORY FILE
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     PROCESSES THE RESULTS
C
C     FILES: REPORT FILE       - UNIT NCREPT - NAME FNREPT  - FORMATTED
C            DUMP OUTPUT FILES - UNIT NCDMPO - NAMES FNDMPO - UNFORMATTED
C            STATISTICS FILE   - UNIT NCSTAT - NAME FNSTAT  - FORMATTED
C            TIME HISTORY FILE - UNIT NCTIME - NAME FNTIME  - FORMATTED
C            RESULTS FILES     - UNIT NCRESO - NAME FNRESO  - FORMATTED
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     LOCAL PARAMETERS
C     ================
      DOUBLE PRECISION DELTOL
      PARAMETER(DELTOL = 1.0D-8)

      CHARACTER*4 PNXRES
      PARAMETER(PNXRES = '.res')
      CHARACTER*2 PNXRYF
      PARAMETER(PNXRYF = 'yf')
      INTEGER NCDIAG
      PARAMETER(NCDIAG = 11)
      INTEGER NCRESO
      PARAMETER(NCRESO = 12)


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION XCRD(NXBIGL:NXBIGR)
      DOUBLE PRECISION YCRD(NYBIGL:NYBIGR)
      DOUBLE PRECISION ZCRD(NZBIGL:NZBIGR)
      DOUBLE PRECISION DELTAG,FORNOW
      INTEGER ISTALQ,ISTOLQ,JSTALQ,JSTOLQ,KSTALQ,KSTOLQ
      INTEGER ISPEC
      INTEGER IC,JC,KC
      INTEGER IXOFST,IYOFST,IZOFST,IX
      INTEGER IRFLAG,NTRESO
      INTEGER JTIME,NJTIME
      CHARACTER*14 FNDIAG
      CHARACTER*18 FNRESO
      CHARACTER*4 PNFLAG
C     RSC UPDATE NUMBER OF PROCESSORS
      CHARACTER*6 PNPROC
      CHARACTER*4 STRQTY
      CHARACTER*2 STRSPC
      LOGICAL BCFLAG


C     BEGIN
C     =====

C     =========================================================================

C     REPORT OUTPUT 
C     =============
      IF(MOD(ITIME,NTREPT).EQ.0)THEN

C       REPORT ON PROCESSOR NO.1 ONLY
C       ------
        IF(IPROC.EQ.0)THEN

          OPEN(UNIT=NCREPT,FILE=FNREPT,STATUS='OLD',FORM='FORMATTED')

C         GO TO EOF
1000      CONTINUE
            READ(NCREPT,9000,END=1010)
            GOTO 1000
1010      BACKSPACE(NCREPT)

          WRITE(NCREPT,9100)ITIME
          WRITE(NCREPT,9110)ETIME,TSTEP
          CLOSE(NCREPT)

        ENDIF

C       =======================================================================

C       1D FLAME RESULTS
        JC = MAX(NYGLBL/2,1)
        KC = MAX(NZGLBL/2,1)

        WRITE(PNPROC,'(I6.6)')IPROC

C       GLOBAL INDEXING
        DELTAG = XGDLEN/(REAL(NXGLBL-1))

        IXOFST = 0
        DO IC = 0, IXPROC-1
          IXOFST = IXOFST + NPMAPX(IC)
        ENDDO

        STRQTY = 'pres'
        FNDIAG = STRQTY//PNPROC//PNXRES
        OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
C       GO TO EOF
8000    CONTINUE
          READ(NCDIAG,9000,END=8001)
          GOTO 8000
8001    BACKSPACE(NCDIAG)
        DO IC = ISTAL,ISTOL
          IX = IXOFST + IC
          WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,PRUN(IC,JC,KC)
        ENDDO
        WRITE(NCDIAG,*)
        CLOSE(NCDIAG)

        STRQTY = 'uvel'
        FNDIAG = STRQTY//PNPROC//PNXRES
        OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
C       GO TO EOF
8010    CONTINUE
          READ(NCDIAG,9000,END=8011)
          GOTO 8010
8011    BACKSPACE(NCDIAG)
        DO IC = ISTAL,ISTOL
          IX = IXOFST + IC
          WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,
     +                      URUN(IC,JC,KC)/DRUN(IC,JC,KC)
        ENDDO
        WRITE(NCDIAG,*)
        CLOSE(NCDIAG)

        STRQTY = 'temp'
        FNDIAG = STRQTY//PNPROC//PNXRES
        OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
C       GO TO EOF
8020    CONTINUE
          READ(NCDIAG,9000,END=8021)
          GOTO 8020
8021    BACKSPACE(NCDIAG)
        DO IC = ISTAL,ISTOL
          IX = IXOFST + IC
          WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,TRUN(IC,JC,KC)
        ENDDO
        WRITE(NCDIAG,*)
        CLOSE(NCDIAG)

        STRQTY = 'dens'
        FNDIAG = STRQTY//PNPROC//PNXRES
        OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
C       GO TO EOF
8030    CONTINUE
          READ(NCDIAG,9000,END=8031)
          GOTO 8030
8031    BACKSPACE(NCDIAG)
        DO IC = ISTAL,ISTOL
          IX = IXOFST + IC
          WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,DRUN(IC,JC,KC)
        ENDDO
        WRITE(NCDIAG,*)
        CLOSE(NCDIAG)

        STRQTY = 'ener'
        FNDIAG = STRQTY//PNPROC//PNXRES
        OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
C       GO TO EOF
8040    CONTINUE
          READ(NCDIAG,9000,END=8041)
          GOTO 8040
8041    BACKSPACE(NCDIAG)
        DO IC = ISTAL,ISTOL
          IX = IXOFST + IC
          WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,
     +                      ERUN(IC,JC,KC)/DRUN(IC,JC,KC)
        ENDDO
        WRITE(NCDIAG,*)
        CLOSE(NCDIAG)

        DO ISPEC = 1, NSPEC

          WRITE(STRSPC,'(I2.2)')ISPEC
          STRQTY = PNXRYF//STRSPC
          FNDIAG = STRQTY//PNPROC//PNXRES
          OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
C         GO TO EOF
8050      CONTINUE
            READ(NCDIAG,9000,END=8051)
            GOTO 8050
8051      BACKSPACE(NCDIAG)
          DO IC = ISTAL,ISTOL
            IX = IXOFST + IC
              FORNOW = YRUN(IC,JC,KC,ISPEC)/DRUN(IC,JC,KC)
              FORNOW = MAX(FORNOW,1.0D-30)
            WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,FORNOW
C     +                        YRUN(IC,JC,KC,ISPEC)/DRUN(IC,JC,KC)
          ENDDO
          WRITE(NCDIAG,*)
          CLOSE(NCDIAG)

        ENDDO

C        ISPEC = NSPEC
C        WRITE(STRSPC,'(I2.2)')ISPEC
C        STRQTY = PNXRYF//STRSPC
C        FNDIAG = STRQTY//PNPROC//PNXRES
C        OPEN(UNIT=NCDIAG,FILE=FNDIAG,FORM='FORMATTED')
CC       GO TO EOF
C8050    CONTINUE
C          READ(NCDIAG,9000,END=8051)
C          GOTO 8050
C8051    BACKSPACE(NCDIAG)
C        DO IC = ISTAL,ISTOL
C          IX = IXOFST + IC
C          WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,
C     +                      YRUN(IC,JC,KC,ISPEC)/DRUN(IC,JC,KC)
C        ENDDO
C        WRITE(NCDIAG,*)
C        CLOSE(NCDIAG)

      ENDIF

C     ========================================================================= 

C     FULL DUMP OUTPUT 
C     ================
      IF(MOD(ITIME,NTDUMP).EQ.0)THEN

C       CARRY OUT A FULL DUMP
C       ---------------------
C       USE THE DUMP FILE INDICATED BY IDFLAG
C       RSC 11-JUL-2009 ADD A DUMP FORMAT SWITCH
        IF(NDOFMT.EQ.0)THEN

C         UNFORMATTED DUMP OUTPUT
          OPEN(UNIT=NCDMPO,FILE=FNDMPO(IDFLAG+1),STATUS='OLD',
     +         FORM='UNFORMATTED')
          REWIND(NCDMPO)
          WRITE(NCDMPO)NXNODE,NYNODE,NZNODE,NSPEC,
     +                 DRUN,URUN,VRUN,WRUN,ERUN,YRUN,
     +                 ETIME,TSTEP,ERROLD,ERRLDR
          CLOSE(NCDMPO)

        ELSE

C         FORMATTED DUMP OUTPUT
          OPEN(UNIT=NCDMPO,FILE=FNDMPO(IDFLAG+1),STATUS='OLD',
     +         FORM='FORMATTED')
          REWIND(NCDMPO)
          WRITE(NCDMPO,*)NXNODE,NYNODE,NZNODE,NSPEC
          DO KC = 1,NZNODE
            DO JC = 1,NYNODE
              DO IC = 1,NXNODE
                WRITE(NCDMPO,*)DRUN(IC,JC,KC),
     +                     URUN(IC,JC,KC),VRUN(IC,JC,KC),WRUN(IC,JC,KC),
     +                         ERUN(IC,JC,KC),
     +                        (YRUN(IC,JC,KC,ISPEC),ISPEC=1,NSPEC)
              ENDDO
            ENDDO
          ENDDO
          WRITE(NCDMPO,*)ETIME,TSTEP,ERROLD,ERRLDR
          CLOSE(NCDMPO)

        ENDIF

C       REPORT THE DUMP
C       RSC 11-JUL-2009
        IF(IPROC.EQ.0)THEN

          OPEN(UNIT=NCREPT,FILE=FNREPT,STATUS='OLD',FORM='FORMATTED')
3000      CONTINUE
            READ(NCREPT,9000,END=3010)
            GOTO 3000
3010      BACKSPACE(NCREPT)
          WRITE(NCREPT,9120)FNDMPO(IDFLAG+1)
          CLOSE(NCREPT)

        ENDIF

C       RESET THE DUMP FLAG
        IDFLAG = MOD(IDFLAG+1,2)

      ENDIF

C     =========================================================================

C     DUMP BC INFORMATION AS REQUIRED
C     ===============================
      IF(MOD(ITIME,NTDUMP).EQ.0)THEN

        BCFLAG = (NSBCXL.EQ.NSBCI2).OR.(NSBCXL.EQ.NSBCI3)
        BCFLAG = BCFLAG.AND.(NXLPRM(1).EQ.3)

        IF(BCFLAG)THEN

C         DUMP THE INLET TURBULENT VELOCITY FIELD
          OPEN(UNIT=NCTIXL,FILE=FNTIXL,STATUS='OLD',
     +         FORM='UNFORMATTED')
          REWIND(NCTIXL)
          WRITE(NCTIXL)UFXL,VFXL,WFXL,SLOCXL,SVELXL,BVELXL
          CLOSE(NCTIXL)

        ENDIF

      ENDIF

C     =========================================================================

C     TIME STEP HISTORY
C     =================
C     RSC 15-OCT-2023 TIME STEP HISTORY FILE
C     TIME STEP HISTORY INTERVAL SAME AS REPORT INTERVAL
      IF(NTREPT.GE.0)THEN

C       TIME STEP HISTORY ON ONE PROCESSOR ONLY
C       -----------------
        IF(IPROC.EQ.0)THEN

C         NOT ON THE FIRST TIME STEP
          IF(ITIME.GT.0)THEN

C           STORE TIME STEP HISTORY
            ITTIME = ITTIME + 1
            ITIMEX(ITTIME) = ITIME
            TSTEPX(ITTIME) = TSTEP
            INDERX(ITTIME) = INDERR

            NJTIME = MIN(NTREPT,NTHSMX)
            IF(ITTIME.EQ.NJTIME)THEN
        
              OPEN(UNIT=NCTIME,FILE=FNTIME,STATUS='OLD',
     +             FORM='FORMATTED')

C             GO TO EOF
4000          CONTINUE
                READ(NCTIME,*,END=4010)
                GOTO 4000
4010          BACKSPACE(NCTIME)

              DO JTIME = 1, NJTIME
                WRITE(NCTIME,'(I7,1PE12.4,I5)')ITIMEX(JTIME),
     +                                         TSTEPX(JTIME),
     +                                         INDERX(JTIME)
              ENDDO

              CLOSE(NCTIME)
              ITTIME = 0

            ENDIF

          ENDIF

        ENDIF

      ENDIF

C     ========================================================================= 

C     STATISTICS ON THE FLY
C     =====================

C     STATISTICS MASTER SWITCH
C     ------------------------
      IF(NTSTAT.GE.0)THEN

C       ======================================================================= 

C       OUTPUT STATISTICS
C       =================

C       STATISTICS ON ONE PROCESSOR ONLY
C       ----------
        IF(IPROC.EQ.0)THEN

          IF(MOD(ITIME,NTSTAT).EQ.0)THEN

            OPEN(UNIT=NCSTAT,FILE=FNSTAT,STATUS='OLD',FORM='FORMATTED')

C           GO TO EOF
2000        CONTINUE
              READ(NCSTAT,9200,END=2010)
              GOTO 2000
2010        BACKSPACE(NCSTAT)

            WRITE(NCSTAT,9100)ITIME

            CLOSE(NCSTAT)

          ENDIF       

        ENDIF       

C       RESET STORAGE INDEX
        ITSTAT = 0
 
C       =======================================================================

C     STATISTICS MASTER SWITCH
      ENDIF

C     =========================================================================

C     RESULTS FOR VISUALISATION
C     =========================
      NTRESO = NTIME
      IRFLAG = 0
      IF(MOD(ITIME,NTRESO).EQ.0)THEN

C       PARALLEL TRANSFER
        CALL PARFER

C       TEMPERATURE AND PRESSURE FOR OUTPUT
        CALL TEMPER

C       RESULTS FILE NAME
        WRITE(PNPROC,'(I6.6)')IPROC
        WRITE(PNFLAG,'(I4.4)')IRFLAG
        FNRESO = 'reso'//PNPROC//PNFLAG//PNXRES

C       ADJUSTED INDEX LIMITS
        ISTALQ = ISTAL - 1
        IF(IXPROC.EQ.0)ISTALQ = ISTAL
        ISTOLQ = ISTOL + 1
        IF(IXPROC.EQ.NXPROC-1)ISTOLQ = ISTOL
        JSTALQ = JSTAL - 1
        IF(IYPROC.EQ.0)JSTALQ = JSTAL
        JSTOLQ = JSTOL + 1
        IF(IYPROC.EQ.NYPROC-1)JSTOLQ = JSTOL
        KSTALQ = KSTAL - 1
        IF(IZPROC.EQ.0)KSTALQ = KSTAL
        KSTOLQ = KSTOL + 1
        IF(IZPROC.EQ.NZPROC-1)KSTOLQ = KSTOL

C       GLOBAL COORDINATES
        IXOFST = 0
        DO IC = 0, IXPROC-1
          IXOFST = IXOFST + NPMAPX(IC)
        ENDDO
        DELTAG = REAL(NXGLBL-1)
        IF(DELTAG.GT.DELTOL)DELTAG = XGDLEN/DELTAG
        DO IC = ISTALQ,ISTOLQ
          IX = IC + IXOFST
          XCRD(IC) = REAL(IX-1)*DELTAG
        ENDDO
        IYOFST = 0
        DO JC = 0, IYPROC-1
          IYOFST = IYOFST + NPMAPY(JC)
        ENDDO
        DELTAG = REAL(NYGLBL-1)
        IF(DELTAG.GT.DELTOL)DELTAG = YGDLEN/DELTAG
        DO JC = JSTALQ,JSTOLQ
          IX = JC + IYOFST
          YCRD(JC) = REAL(IX-1)*DELTAG
        ENDDO
        IZOFST = 0
        DO KC = 0, IZPROC-1
          IZOFST = IZOFST + NPMAPZ(KC)
        ENDDO
        DELTAG = REAL(NZGLBL-1)
        IF(DELTAG.GT.DELTOL)DELTAG = ZGDLEN/DELTAG
        DO KC = KSTALQ,KSTOLQ
          IX = KC + IZOFST
          ZCRD(KC) = REAL(IX-1)*DELTAG
        ENDDO

C       USE THE DUMP FORMAT SWITCH
        IF(NDOFMT.EQ.0)THEN

C         UNFORMATTED DUMP OUTPUT
          OPEN(UNIT=NCRESO,FILE=FNRESO,FORM='UNFORMATTED')
          REWIND(NCRESO)
          WRITE(NCRESO)IPROC,NPROC
          WRITE(NCRESO)IXPROC,IYPROC,IZPROC,NXPROC,NYPROC,NZPROC
          WRITE(NCRESO)NXGLBL,NYGLBL,NZGLBL,NSPEC
          WRITE(NCRESO)IXOFST,IYOFST,IZOFST
          WRITE(NCRESO)ISTALQ,ISTOLQ,JSTALQ,JSTOLQ,KSTALQ,KSTOLQ
          WRITE(NCRESO)XCRD,YCRD,ZCRD
          WRITE(NCRESO)DRHS,URHS,VRHS,WRHS,ERHS,TRUN,PRUN,YRHS
          WRITE(NCRESO)ETIME,TSTEP,ERROLD,ERRLDR
          CLOSE(NCRESO)

        ELSE

C         FORMATTED DUMP OUTPUT
          OPEN(UNIT=NCRESO,FILE=FNRESO,FORM='FORMATTED')
          REWIND(NCRESO)
          WRITE(NCRESO,*)IPROC,NPROC
          WRITE(NCRESO,*)IXPROC,IYPROC,IZPROC,NXPROC,NYPROC,NZPROC
          WRITE(NCRESO,*)NXGLBL,NYGLBL,NZGLBL,NSPEC
          WRITE(NCRESO,*)IXOFST,IYOFST,IZOFST
          WRITE(NCRESO,*)ISTALQ,ISTOLQ,JSTALQ,JSTOLQ,KSTALQ,KSTOLQ
          DO KC = KSTALQ,KSTOLQ
            DO JC = JSTALQ,JSTOLQ
              DO IC = ISTALQ,ISTOLQ
                WRITE(NCRESO,*)XCRD(IC),YCRD(JC),ZCRD(KC),
     +                         DRHS(IC,JC,KC),
     +          URHS(IC,JC,KC),VRHS(IC,JC,KC),WRHS(IC,JC,KC),
     +                         ERHS(IC,JC,KC),
     +                         TRUN(IC,JC,KC),
     +                         PRUN(IC,JC,KC)-PREFGB,
     +                        (YRHS(IC,JC,KC,ISPEC),ISPEC=1,NSPEC)
              ENDDO
            ENDDO
          ENDDO
          WRITE(NCRESO,*)ETIME,TSTEP,ERROLD,ERRLDR
          CLOSE(NCRESO)

        ENDIF

      ENDIF

C     =========================================================================


      RETURN

9000  FORMAT(A)
9100  FORMAT('Time step number: ',I7)
9110  FORMAT('Elapsed time: ',1PE12.4,';',2X,'next time step:',1PE12.4)
9120  FORMAT('Dump completed: ',A)
9200  FORMAT(I5,/
     +       5X,6(1PE12.4)/
     +       5X,6(1PE12.4)/
     +       5X,6(1PE12.4)/
     +       5X,4(1PE12.4)/
     +       5X,3(1PE12.4)/
     +       5X,3(1PE12.4)/
     +       5X,3(1PE12.4)/
     +       5X,3(1PE12.4)/
     +       5X,3(1PE12.4)/
     +       5X,2(1PE12.4))
9300  FORMAT(2(1PE15.7))

      END
