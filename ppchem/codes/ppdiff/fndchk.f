      SUBROUTINE FNDCHK
 
C     *************************************************************************
C
C     FNDCHK
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     23-SEP-2012:  CREATED
C     28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT
C      
C     DESCRIPTION
C     -----------
C     CHECKS FILES FOR PPDIFF
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_diffin.h'
      INCLUDE 'com_ppdcom.h'
C     -------------------------------------------------------------------------


C     BEGIN
C     =====

C     =========================================================================

C     GET THE FILENAMES AND CHECK THE FILES
C     -------------------------------------
      OPEN(UNIT=NCSPEC,FILE=FNSPEC,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1000)
      CLOSE(NCSPEC)

      OPEN(UNIT=NCTHMO,FILE=FNTHMO,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1010)
      CLOSE(NCTHMO)

      OPEN(UNIT=NCDIFF,FILE=FNDIFF,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1020)
      CLOSE(NCDIFF)

      OPEN(UNIT=NCCOLL,FILE=FNCOLL,STATUS='OLD',FORM='FORMATTED',
     +     ERR=1030)
      CLOSE(NCCOLL)

      OPEN(UNIT=NCOUTP,FILE=FNOUTP,STATUS='UNKNOWN',FORM='FORMATTED',
     +     ERR=1040)

C     FILENAME ERROR HANDLER
      GOTO 1100
1000  WRITE(NCREPT,*)'Error opening species data file:'
      WRITE(NCREPT,*)FNSPEC
      WRITE(NCREPT,*)'- exiting from PPDIFF'
      WRITE(NCREPT,*)
      STOP
1010  WRITE(NCREPT,*)'Error opening thermochemical data file:'
      WRITE(NCREPT,*)FNTHMO
      WRITE(NCREPT,*)'- exiting from PPDIFF'
      WRITE(NCREPT,*)
      STOP
1020  WRITE(NCREPT,*)'Error opening diffusion data file:'
      WRITE(NCREPT,*)FNDIFF
      WRITE(NCREPT,*)'- exiting from PPDIFF'
      WRITE(NCREPT,*)
      STOP
1030  WRITE(NCREPT,*)'Error opening collision integral data file:'
      WRITE(NCREPT,*)FNCOLL
      WRITE(NCREPT,*)'- exiting from PPDIFF'
      WRITE(NCREPT,*)
      STOP
1040  WRITE(NCREPT,*)'Error opening output file:'
      WRITE(NCREPT,*)FNOUTP
      WRITE(NCREPT,*)'- exiting from PPDIFF'
      WRITE(NCREPT,*)
      STOP
1100  CONTINUE
C     END OF FILENAME ERROR HANDLER

C     =========================================================================


      RETURN
      END
