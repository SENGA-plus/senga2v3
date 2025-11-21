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
C     26-MAR-2020:  RSC UPDATE NUMBER OF PROCESSORS
C     25-JUL-2023:  RSC MODIFIED FOR PARALLEL I/O USING HDF5
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     PROCESSES THE RESULTS
C
C     FILES: REPORT FILE       - UNIT NCREPT - NAME FNREPT  - FORMATTED
C            DUMP OUTPUT FILES - UNIT NCDMPO - NAMES FNDMPO - UNFORMATTED
C            STATISTICS FILE   - UNIT NCSTAT - NAME FNSTAT  - FORMATTED
C            RESULTS FILES     - UNIT NCRESO - NAME FNRESO  - FORMATTED
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      USE HDF5IO
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     LOCAL PARAMETERS
C     ================
      DOUBLE PRECISION DELTOL
      PARAMETER(DELTOL = 1.0D-8)

      DOUBLE PRECISION PREFER
      PARAMETER(PREFER = 1.0D5)

      CHARACTER*4 PNRESO
      PARAMETER(PNRESO = 'reso')
      CHARACTER*4 PNXRES
      PARAMETER(PNXRES = '.res')
      CHARACTER*3 PNXDH5
      PARAMETER(PNXDH5 = '.h5')
      CHARACTER*2 PNXRYF
      PARAMETER(PNXRYF = 'yf')

      INTEGER NCDIAG
      PARAMETER(NCDIAG = 11)
      INTEGER NCRESO
      PARAMETER(NCRESO = 12)


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION DELTAG,FORNOW
      INTEGER ISTALQ,ISTOLQ,JSTALQ,JSTOLQ,KSTALQ,KSTOLQ
      INTEGER ISPEC
      INTEGER IC,JC,KC
      INTEGER IXOFST,IYOFST,IZOFST,IX
      INTEGER IGOFST
      INTEGER IRFLAG,NTRESO
      CHARACTER*14 FNDIAG
      CHARACTER*18 FNRESO
      CHARACTER*4 PNFLAG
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

C       SET Y AND Z INDICES
C        JC = MAX(NYGLBL/2,1)
C        KC = MAX(NZGLBL/2,1)
        JC = 1
        KC = 1

        WRITE(PNPROC,'(I6.6)')IPROC

C       GLOBAL INDEXING
        DELTAG = XGDLEN/(REAL(NXGLBL-1))

        IGOFST = 0
        DO IC = 0, IXPROC-1
          IGOFST = IGOFST + NPMAPX(IC)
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
          IX = IGOFST + IC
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
          IX = IGOFST + IC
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
          IX = IGOFST + IC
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
          IX = IGOFST + IC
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
          IX = IGOFST + IC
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
            IX = IGOFST + IC
              FORNOW = YRUN(IC,JC,KC,ISPEC)/DRUN(IC,JC,KC)
              FORNOW = MAX(FORNOW,1.0D-30)
            WRITE(NCDIAG,9300)REAL(IX-1)*DELTAG,FORNOW
C     +                        YRUN(IC,JC,KC,ISPEC)/DRUN(IC,JC,KC)
          ENDDO
          WRITE(NCDIAG,*)
          CLOSE(NCDIAG)

        ENDDO

      ENDIF

C     ========================================================================= 

C     FULL DUMP OUTPUT 
C     ================
      IF(MOD(ITIME,NTDUMP).EQ.0)THEN

C       CARRY OUT A FULL DUMP
C       ---------------------
C       USING HDF5
        CALL WRITE_H5_DUMPFILE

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
      IF(IPROC.EQ.0)THEN
        WRITE(3,'(I7,1PE12.4,I5)')ITIME,TSTEP,INDERR
      ENDIF

C     ========================================================================= 

C     STATISTICS ON THE FLY
C     =====================

C     STATISTICS MASTER SWITCH
C     ------------------------
      IF(NTSTAT.GE.0)THEN

C     ========================================================================= 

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
 
C     =========================================================================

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

C       CONSTRUCT RESULTS OUTPUT FILENAME
C       FOR HDF5
        WRITE(PNFLAG,'(I4.4)')IRFLAG
        H5_FNRESO = PNRESO//PNFLAG//PNXDH5

C       CREATE A NEW RESULTS FILE
C       USING HDF5
        CALL CREATE_H5_RESFILE()

C       WRITE TO THE NEW RESULTS FILE
C       USING HDF5
        CALL WRITE_H5_RESFILE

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
