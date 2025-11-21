      SUBROUTINE FCHECK
 
C     *************************************************************************
C
C     FCHECK
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     23-SEP-2002:  CREATED
C     28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT
C      
C     DESCRIPTION
C     -----------
C     CHECKS MECHANISM AND SPECIES FILES FOR PPCHEM
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_chemin.h'
      INCLUDE 'com_ppccom.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      CHARACTER*50 ERRSTR


C     BEGIN
C     =====

C     =========================================================================

C     CHECK THE FILES
C     ---------------
C     RSC 28-JUL-2023 SIMPLIFIED FILE NAME FORMAT
      OPEN(UNIT=NCMECH,FILE=FNMECH,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1010)
      CLOSE(NCMECH)

      OPEN(UNIT=NCTHRM,FILE=FNTHRM,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1020)
      CLOSE(NCTHRM)

      OPEN(UNIT=NCOUTP,FILE=FNOUTP,STATUS='UNKNOWN',FORM='FORMATTED',
     +     ERR=1030)
      CLOSE(NCOUTP)

C     FILENAME ERROR HANDLER
      GOTO 1040
1010  ERRSTR = 'Error opening mechanism file:'
      CALL ERHAND(ERRSTR,IEFATL)
1020  ERRSTR = 'Error opening thermochemical data file:'
      CALL ERHAND(ERRSTR,IEFATL)
1030  ERRSTR = 'Error opening output file:'
      CALL ERHAND(ERRSTR,IEFATL)
1040  CONTINUE
C     END OF FILENAME ERROR HANDLER

C     =========================================================================
      

      RETURN
      END
