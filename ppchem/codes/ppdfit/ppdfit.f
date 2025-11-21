      PROGRAM PPDFIT
 
C     *************************************************************************
C
C     PPDFIT
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     10-SEP-2020:  CREATED
C
C     DESCRIPTION
C     -----------
C     FILTERS THE MOLECULAR TRANSPORT DATA
C     FOR GREATER COMPUTATIONAL EFFICIENCY
C     IN SUBSEQUENT EVALUATION OF THE MIXTURE TRANSPORT COEFFICIENTS
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_ppdfit.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
C     NONE


C     BEGIN
C     =====

C     =========================================================================
 
C     ANNOUNCEMENT
C     ------------
      WRITE(NCREPT,*)'============================================='
      WRITE(NCREPT,*)
      WRITE(NCREPT,*)'PPDFIT: molecular data refitting preprocessor'
      WRITE(NCREPT,*)
      WRITE(NCREPT,*)'============================================='
      WRITE(NCREPT,*)

C     READ THE MOLECULAR TRANSPORT DATA
      CALL DIFDIN

C     FILTER THE MOLECULAR TRANSPORT DATA
      CALL DIFFIT 

C     OUTPUT THE MOLECULAR TRANSPORT DATA
      CALL DIFOUT

C     =========================================================================


      STOP
      END
