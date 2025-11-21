      PROGRAM PPFLTR
 
C     *************************************************************************
C
C     PPFLTR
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
C     NONE


C     BEGIN
C     =====

C     =========================================================================
 
C     ANNOUNCEMENT
C     ------------
      WRITE(NCREPT,*)'=========================================='
      WRITE(NCREPT,*)
      WRITE(NCREPT,*)'PPHFIT: thermo data refitting preprocessor'
      WRITE(NCREPT,*)
      WRITE(NCREPT,*)'=========================================='
      WRITE(NCREPT,*)

C     =========================================================================
 
C     INITIALISATION
C     ==============
C     READ THE THERMOCHEMICAL DATA
      CALL CHMFIN

C     FILTER THE THERMOCHEMICAL DATA
      CALL TREFIT 

C     OUTPUT THE THERMOCHEMICAL DATA
      CALL CHMOUT

C     =========================================================================


      STOP
      END
