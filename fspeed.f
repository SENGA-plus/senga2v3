      PROGRAM FSPEED
 
C     *************************************************************************
C
C     FSPEED
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     01-NOV-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     THIS PROGRAM COMPUTES LAMINAR BURNING VELOCITY
C
C     *************************************************************************


C     PARAMETERS
C     ==========
      DOUBLE PRECISION TRATIO
      PARAMETER(TRATIO = 9.375D-1)
      INTEGER NTMAX
      PARAMETER(NTMAX = 10000)


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TMSTEP(NTMAX),XLOCAT(NTMAX),UVELOC(NTMAX)
      DOUBLE PRECISION TMDIFF,XLDIFF
      INTEGER ITIME,NTIME


C     BEGIN
C     =====

C     =========================================================================
 
      ITIME = 0
1000  CONTINUE
        ITIME = ITIME + 1
        READ(5,*,END=1010)TMSTEP(ITIME),XLOCAT(ITIME),UVELOC(ITIME)
        GOTO 1000
C     END OF LOOP 1000
1010  NTIME = ITIME - 1
C      WRITE(6,*)NTIME
C      WRITE(6,*)XLOCAT(1),XLOCAT(NTIME)
C      WRITE(6,*)TMSTEP(1),TMSTEP(NTIME)
C      WRITE(6,*)UVELOC(1),UVELOC(NTIME)
 
      XLDIFF = XLOCAT(NTIME) - XLOCAT(1)
      TMDIFF = TMSTEP(NTIME) - TMSTEP(1)
C      XLDIFF = XLOCAT(NTIME) - XLOCAT(NTIME-1000)
C      TMDIFF = TMSTEP(NTIME) - TMSTEP(NTIME-1000)
C      WRITE(6,*)XLDIFF,TMDIFF
      XLDIFF = XLDIFF/TMDIFF
C      WRITE(6,*)XLDIFF
      
      WRITE(6,'("1.0",4X,1PE12.4)')UVELOC(NTIME)*TRATIO - XLDIFF

C     =========================================================================


      STOP
      END
