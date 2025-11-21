      PROGRAM PPRADN
 
C     *************************************************************************
C
C     PPRADN
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     07-AUG-2023:  CREATED
C      
C     DESCRIPTION
C     -----------
C     PREPROCESSES THERMAL RADIATION DATA FOR SENGA
C     USING A SPECIES FILE
C     AND A RADIATION DATA SOURCE FILE
C
C     *************************************************************************


C     PARAMETERS
C     ==========
      DOUBLE PRECISION ZERO, ONE
      PARAMETER(ZERO=0.0D0, ONE=1.0D0)
      INTEGER NCSPEC,NCRADN,NCREPT,NCOUTP
      PARAMETER(NCSPEC=1, NCRADN=2, NCREPT=6, NCOUTP=7)
      INTEGER NUMSTR,LENMAX,LENSMX
      PARAMETER(NUMSTR=12, LENMAX=50, LENSMX=16)
      INTEGER NSPCMX
      PARAMETER(NSPCMX=100)
      INTEGER NCOFMX
      PARAMETER(NCOFMX=6)
      INTEGER IENULL,IEINFO,IEWARN,IERROR,IESEVR,IEFATL
      PARAMETER(IENULL=0,
     +          IEINFO=1, IEWARN=2, IERROR=3, IESEVR=4, IEFATL=5)
      INTEGER ICHNUL,ICHSTR,ICHEND,ICHINT,ICHSNT,ICHRNO
      PARAMETER(ICHNUL=0,
     +          ICHSTR=1, ICHEND=2, ICHINT=3, ICHSNT=4, ICHRNO=5)
      CHARACTER*50 BLANKS
      PARAMETER(
     +   BLANKS='                                                  ')
      CHARACTER*22 FNRADN
      PARAMETER(FNRADN='radndata/radiation.dat')
      CHARACTER*8 FNSPEC,FNOUTP
      PARAMETER(FNSPEC='spec.spc',FNOUTP='radn.rad')
 

C     EXTERNAL FUNCTION
C     =================
      LOGICAL CHKSTR
      EXTERNAL CHKSTR


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION ACOFCP(NCOFMX,NSPCMX)
      INTEGER LENSYM(NSPCMX)
      INTEGER NUMSPC(NSPCMX)
      INTEGER LENSTR(NUMSTR)
      INTEGER ISPEC,NSPEC
      INTEGER NPARSE
      INTEGER ISTR,JSTR,ISTOTL
      INTEGER LENCHK
      INTEGER NRSPEC
      INTEGER IC
 
      CHARACTER*16 SPCSYM(NSPCMX)
      CHARACTER*80 ALINE
      CHARACTER*50 PARSTR(NUMSTR)
      CHARACTER*50 ERRSTR
      CHARACTER*16 SYMCHK
      CHARACTER*18 STR1
      CHARACTER*1  STR2

      LOGICAL FLSPEC(NSPCMX)
      LOGICAL VALIDS


C     BEGIN
C     =====

C     =========================================================================

C     ANNOUNCEMENT
C     ------------
      WRITE(NCREPT,*)'=============================================='
      WRITE(NCREPT,*)
      WRITE(NCREPT,*)'PPRADN: radiation data preprocessor for PPCHEM'
      WRITE(NCREPT,*)
      WRITE(NCREPT,*)'=============================================='
      WRITE(NCREPT,*)

C     =========================================================================

C     CHECK THE FILES
C     ---------------
      OPEN(UNIT=NCSPEC,FILE=FNSPEC,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1000)
      CLOSE(NCSPEC)

      OPEN(UNIT=NCRADN,FILE=FNRADN,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1010)
      CLOSE(NCRADN)

C     FILENAME ERROR HANDLER
      GOTO 1100
1000  WRITE(NCREPT,*)'Error opening species data file:'
      WRITE(NCREPT,*)FNSPEC
      WRITE(NCREPT,*)'- exiting from PPRADN'
      WRITE(NCREPT,*)
      STOP
1010  WRITE(NCREPT,*)'Error opening radiation data source file:'
      WRITE(NCREPT,*)FNRADN
      WRITE(NCREPT,*)'- exiting from PPRADN'
      WRITE(NCREPT,*)
      STOP
1100  CONTINUE
C     END OF FILENAME ERROR HANDLER

C     RADIATION DATA OUTPUT FILE
      OPEN(UNIT=NCOUTP,FILE=FNOUTP,STATUS='UNKNOWN',FORM='FORMATTED',
     +     ERR=1020)

C     FILENAME ERROR HANDLER
      GOTO 1300
1020  WRITE(NCREPT,*)'Error opening output file:'
      WRITE(NCREPT,*)FNOUTP
      WRITE(NCREPT,*)'- exiting from PPRADN'
      WRITE(NCREPT,*)
      STOP
1300  CONTINUE
C     END OF FILENAME ERROR HANDLER

C     HEADER
      WRITE(NCOUTP,*)'*****************************'
      WRITE(NCOUTP,*)'*                           *'
      WRITE(NCOUTP,*)'*  Output file from ppradn  *'
      WRITE(NCOUTP,*)'*                           *'
      WRITE(NCOUTP,*)'*****************************'

C     =========================================================================

C     READ THE SPECIES DATA FILE
C     --------------------------
      OPEN(UNIT=NCSPEC,FILE=FNSPEC,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1000)

C     FIVE LINES OF COMMENT ARE IGNORED
C     ---------------------------------
      READ(NCSPEC,'(A)',END=1200)ALINE
      READ(NCSPEC,'(A)',END=1200)ALINE
      READ(NCSPEC,'(A)',END=1200)ALINE
      READ(NCSPEC,'(A)',END=1200)ALINE
      READ(NCSPEC,'(A)',END=1200)ALINE

C     =========================================================================

C     READ THE SPECIES LIST
C     ---------------------
C     PREINITIALISE FIRST SYMBOL

C     READ AND IGNORE HEADER LINE
      READ(NCSPEC,'(A)',END=1200)ALINE
      WRITE(NCREPT,'(A)')ALINE

C     READ AND PARSE EACH LINE OF THE SPECIES LIST
      NSPEC = 0
      LENCHK = 0
2010  CONTINUE

C       INCREMENT SPECIES COUNTER AND CHECK
        NSPEC = NSPEC + 1
        IF(NSPEC.GT.NSPCMX)THEN
          ERRSTR = 'max no. of species exceeded'
          CALL ERHAND(ERRSTR,IEFATL)
        ENDIF

C       READ LINE AND INITIALISE PARSER
        READ(NCSPEC,'(A)',END=1200)ALINE
        NPARSE = LEN(ALINE)
        WRITE(NCREPT,'(A)')ALINE

        CALL PARSER(ALINE,NPARSE,NUMSTR,LENSTR,PARSTR,ISTR,ISTOTL)

C       CONDITION FOR END OF SPECIES LIST
        VALIDS = CHKSTR(PARSTR(1),LENSTR(1),ICHEND)

        IF(VALIDS)THEN

C         SPECIES LIST FINISHED
          NSPEC = NSPEC - 1

        ELSE

          IF(ISTOTL.EQ.0)THEN

            ERRSTR = 'blank line in species list'
            CALL ERHAND(ERRSTR,IEWARN)

          ELSE

C           CONVERT STRINGS TO SPECIES DATA

C           SPECIES NUMBER
C           CHECK FOR VALID NUMBERS
            DO JSTR = 1, LENSTR(1)
              IF((PARSTR(1)(JSTR:JSTR).LT.'0')
     +          .OR.(PARSTR(1)(JSTR:JSTR).GT.'9'))THEN
                ERRSTR = 'species number format incorrect'
                CALL ERHAND(ERRSTR,IEFATL)
              ENDIF
            ENDDO
            READ(PARSTR(1)(1:LENSTR(1)),*)ISPEC
            IF(ISPEC.NE.NSPEC)THEN
              ERRSTR = 'species number out of order'
              CALL ERHAND(ERRSTR,IEFATL)
            ENDIF
            NUMSPC(NSPEC) = ISPEC

C           SPECIES SYMBOL
            LENCHK = LENSTR(2)
            SYMCHK(1:LENCHK) = PARSTR(2)(1:LENCHK)

C           CHECK SPECIES SYMBOL DOES NOT END WITH "D" OR "E"
C           REQUIRED TO AVOID CONFLICT WITH RATE DATA FORMAT
            IF((SYMCHK(LENCHK:LENCHK).EQ.'D')
     +      .OR.(SYMCHK(LENCHK:LENCHK).EQ.'E'))THEN
              ERRSTR = 'species name cannot end with D or E'
              CALL ERHAND(ERRSTR,IEFATL)
            ENDIF

C           CHECK SPECIES SYMBOL IS NOT REPEATED
            ISPEC = 1
2030        CONTINUE
              IF(ISPEC.LT.NSPEC)THEN
              IF(SYMCHK(1:LENCHK).EQ.SPCSYM(ISPEC)(1:LENSYM(ISPEC)))THEN
                  ERRSTR = 'species symbol duplicated'
                  CALL ERHAND(ERRSTR,IEFATL)
                ELSE
                  ISPEC = ISPEC + 1
                  GOTO 2030
                ENDIF
              ELSE
                SPCSYM(NSPEC) = SYMCHK(1:LENCHK)
                LENSYM(NSPEC) = LENCHK
              ENDIF
C           END OF LOOP 2030

C           SET SPECIES FLAG
            FLSPEC(NSPEC) = .FALSE.

          ENDIF

C         READ ANOTHER LINE
          GOTO 2010

        ENDIF

C     END OF LOOP 2010

C     NSPEC NOW CONTAINS THE NUMBER OF SPECIES

C     =========================================================================

C     END-OF-FILE ERROR HANDLER
      GOTO 1210
1200  WRITE(NCREPT,*)'Error in species data file:'
      WRITE(NCREPT,*)FNSPEC
      WRITE(NCREPT,*)'Premature end of file'
      WRITE(NCREPT,*)'- exiting from PPRADN'
      WRITE(NCREPT,*)
      STOP
1210  CONTINUE
C     END OF END-OF-FILE ERROR HANDLER

C     =========================================================================

C     READ THE LAST LINE
C     ------------------
      READ(NCSPEC,'(A)')ALINE
      WRITE(NCREPT,*)
     
C     CLOSE THE SPECIES DATA FILE
C     ---------------------------
      CLOSE(NCSPEC)

C     =========================================================================

C     READ THE RADIATION DATA SOURCE FILE
C     -----------------------------------
      OPEN(UNIT=NCRADN,FILE=FNRADN,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1010)

C     =========================================================================

C     READ AND IGNORE THE HEADER
      READ(NCRADN,*)
      READ(NCRADN,*)
      READ(NCRADN,*)
      READ(NCRADN,*)
      READ(NCRADN,*)

C     =========================================================================

      NRSPEC = 0
3000  CONTINUE

C       READ A LINE
        READ(NCRADN,'(A)',END=3010)ALINE
        NPARSE = LEN(ALINE)

        CALL PARSER(ALINE,NPARSE,NUMSTR,LENSTR,PARSTR,ISTR,ISTOTL)

C       CHECK FOR END OF FILE
        VALIDS = CHKSTR(PARSTR(1),LENSTR(1),ICHEND)

        IF(VALIDS)THEN

C         LAST LINE
          WRITE(NCREPT,*)
          WRITE(NCREPT,*)'End of radiation data source file'
          WRITE(NCREPT,*)

        ELSE

C         ASSUME DATA LINE AND INTERPRET USING RADIATION FIXED FORMAT
          STR1 = ALINE(1:18)
          STR2 = ALINE(80:80)

C         CHECK LINE NUMBER
          IF(STR2.NE.'1')THEN
            ERRSTR = 'radiation data source format incorrect'
            CALL ERHAND(ERRSTR,IEFATL)
          ENDIF

C         GET SPECIES NAME FROM FIXED FORMAT DATA
          ISTR = 1
3110      CONTINUE
            IF(STR1(ISTR:ISTR).EQ.' ')THEN

C             STRING IS FINISHED
              LENCHK = ISTR - 1

            ELSE

C             STRING IS NOT FINISHED
              IF(ISTR.LT.LENSMX)THEN
                SYMCHK(ISTR:ISTR) = STR1(ISTR:ISTR)
                ISTR = ISTR + 1
                GOTO 3110
              ELSE
                ERRSTR = 'radiation data source format incorrect'
                CALL ERHAND(ERRSTR,IEFATL)
              ENDIF

            ENDIF

C         END OF LOOP 3110

C         COMPARE WITH SPECIES NAME FROM PARSER
          IF(SYMCHK(1:LENCHK).NE.PARSTR(1)(1:LENSTR(1)))THEN
            ERRSTR = 'radiation data source format incorrect'
            CALL ERHAND(ERRSTR,IEFATL)
          ENDIF

C         COMPARE WITH SPECIES LIST
          ISPEC = 1
3120      CONTINUE

            IF(SYMCHK(1:LENCHK).EQ.SPCSYM(ISPEC)(1:LENSYM(ISPEC)))THEN

C             SPECIES FOUND - READ AND PROCESS THE DATA
              WRITE(NCREPT,*)'Species found: ',SYMCHK(1:LENCHK)
              FLSPEC(ISPEC) = .TRUE.
              NRSPEC = NRSPEC + 1

C             SECOND LINE: NUMBER OF COEFFICIENTS
              READ(NCRADN,'(A)',END=3030)ALINE                 
              IF(ALINE(80:80).NE.'2')THEN
                ERRSTR = 'radiation data source format incorrect'
                CALL ERHAND(ERRSTR,IEFATL)
              ENDIF
              READ(ALINE,'(I5)')NCOFCP
              IF(NCOFCP.NE.6)THEN
                ERRSTR = 'radiation data source format incorrect'
                CALL ERHAND(ERRSTR,IEFATL)
              ENDIF

C             THIRD LINE: FIRST FIVE COEFFICIENTS
              READ(NCRADN,'(A)',END=3030)ALINE                 
              IF(ALINE(80:80).NE.'3')THEN
                ERRSTR = 'radiation data source format incorrect'
                CALL ERHAND(ERRSTR,IEFATL)
              ENDIF
              READ(ALINE,'(5(1PE15.8))')(ACOFCP(IC,ISPEC),IC=1,5)

C             FOURTH LINE: SIXTH COEFFICIENT
              READ(NCRADN,'(A)',END=3030)ALINE                 
              IF(ALINE(80:80).NE.'4')THEN
                ERRSTR = 'radiation data source format incorrect'
                CALL ERHAND(ERRSTR,IEFATL)
              ENDIF
              READ(ALINE,'(1PE15.8)')ACOFCP(6,ISPEC)

            ELSE

C             SPECIES NOT FOUND
              IF(ISPEC.LT.NSPEC)THEN

C               KEEP LOOKING
                ISPEC = ISPEC + 1
                GOTO 3120
 
              ELSE

C               SPECIES NOT FOUND - READ AND IGNORE THE DATA
                READ(NCRADN,'(A)')ALINE
                READ(NCRADN,'(A)')ALINE
                READ(NCRADN,'(A)')ALINE

              ENDIF

            ENDIF
C         END OF LOOP 3120

C         GO BACK AND READ ANOTHER FIRST LINE
          GOTO 3000

        ENDIF
C       LAST LINE

C     END OF LOOP 3000

C     END-OF-FILE CONDITION HANDLER
      GOTO 3020
3010  WRITE(NCREPT,*)'End of radiation data source file: ',FNRADN
3020  CONTINUE
C     END OF END-OF-FILE CONDITION HANDLER

C     END-OF-FILE ERROR HANDLER
      GOTO 3040
3030  WRITE(NCREPT,*)
     +     'Error: unexpected end of radiation data source file: ',
     +      FNRADN
      WRITE(NCREPT,*)'- exiting from PPRADN'
      WRITE(NCREPT,*)
      STOP
3040  CONTINUE
C     END OF END-OF-FILE ERROR HANDLER

C     =========================================================================

C     WRITE OUT THE RADIATION DATA
C     ----------------------------

C     SPECIES LIST
      WRITE(NCOUTP,*)'Species list:'
      WRITE(NCOUTP,'(I5)')NSPEC
      DO ISPEC = 1, NSPEC
        WRITE(NCOUTP,'(I5,3X,A)')ISPEC,SPCSYM(ISPEC)(1:LENSYM(ISPEC))
      ENDDO

C     RADIATION DATA
      WRITE(NCOUTP,*)'Planck mean absorption coefficient data'
      WRITE(NCOUTP,'(I5)')NRSPEC
      DO ISPEC = 1, NSPEC
        IF(FLSPEC(ISPEC))THEN
          WRITE(NCOUTP,'(2I5)')ISPEC,NCOFCP
          WRITE(NCOUTP,'(5(1PE15.7))')(ACOFCP(IC,ISPEC),IC=1,5)
          WRITE(NCOUTP,'(1PE15.7)')ACOFCP(6,ISPEC)
        ENDIF
      ENDDO

C     =========================================================================

C     CLOSE THE RADIATION DATA SOURCE FILE
C     ------------------------------------
      CLOSE(NCRADN)

C     CLOSE THE OUTPUT FILE
C     ---------------------
      WRITE(NCOUTP,*)'End of file'
      CLOSE(NCOUTP)

C     =========================================================================

      STOP
      END
