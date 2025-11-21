      SUBROUTINE BCINIT
 
C     *************************************************************************
C
C     BCINIT
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     26-MAR-2003:  CREATED
C     26-OCT-2008:  RSC/TDD BUG FIX BCTIXL
C     23-JAN-2015:  RSC BUG FIX WALL MASS FLUX BC
C     19-MAY-2015:  RSC UPDATE WALL DIFFUSIVE BC
C     18-SEP-2022:  RSC ADD NON-REFLECTING INLET BC No 4
C     06-OCT-2022:  RSC ADD BC EDGE AND CORNER TREATMENT
C     03-JUL-2023:  RSC ADD SIMPLIFIED WALL TREATMENT
C     07-JUL-2023:  RSC BUG FIX BC EDGE AND CORNER TREATMENT
C     26-JUL-2023:  RSC ADD ADIABATIC SLIP WALL/SYMMETRY CONDITION
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     CARRIES OUT INITIALISATION OF BOUNDARY CONDITIONS
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     BEGIN
C     =====

C     =========================================================================

C     APPLY GLOBAL BOUNDARY CONDITIONS TO LOCAL PROCESSOR
C     ===================================================

C     X-LEFT
      IF(IXPROC.EQ.0)THEN
        NSBCXL = NGBCXL
        NENDXL = NBOUND
        IF(NSBCXL.EQ.NSPERI)THEN
          NENDXL = NOBC
          IF(NXPROC.EQ.1)NENDXL = NPERI
        ENDIF
      ELSE
        NSBCXL = NSNULL
        NENDXL = NOBC
      ENDIF

C     X-RIGHT
      IF(IXPROC.EQ.NXPRM1)THEN
        NSBCXR = NGBCXR
        NENDXR = NBOUND
        IF(NSBCXR.EQ.NSPERI)THEN
          NENDXR = NOBC
          IF(NXPROC.EQ.1)NENDXR = NPERI
        ENDIF
      ELSE
        NSBCXR = NSNULL
        NENDXR = NOBC
      ENDIF

C     Y-LEFT
      IF(IYPROC.EQ.0)THEN
        NSBCYL = NGBCYL
        NENDYL = NBOUND
        IF(NSBCYL.EQ.NSPERI)THEN
          NENDYL = NOBC
          IF(NYPROC.EQ.1)NENDYL = NPERI
        ENDIF
      ELSE
        NSBCYL = NSNULL
        NENDYL = NOBC
      ENDIF

C     Y-RIGHT
      IF(IYPROC.EQ.NYPRM1)THEN
        NSBCYR = NGBCYR
        NENDYR = NBOUND
        IF(NSBCYR.EQ.NSPERI)THEN
          NENDYR = NOBC
          IF(NYPROC.EQ.1)NENDYR = NPERI
        ENDIF
      ELSE
        NSBCYR = NSNULL
        NENDYR = NOBC
      ENDIF

C     Z-LEFT
      IF(IZPROC.EQ.0)THEN
        NSBCZL = NGBCZL
        NENDZL = NBOUND
        IF(NSBCZL.EQ.NSPERI)THEN
          NENDZL = NOBC
          IF(NZPROC.EQ.1)NENDZL = NPERI
        ENDIF
      ELSE
        NSBCZL = NSNULL
        NENDZL = NOBC
      ENDIF

C     Z-RIGHT
      IF(IZPROC.EQ.NZPRM1)THEN
        NSBCZR = NGBCZR
        NENDZR = NBOUND
        IF(NSBCZR.EQ.NSPERI)THEN
          NENDZR = NOBC
          IF(NZPROC.EQ.1)NENDZR = NPERI
        ENDIF
      ELSE
        NSBCZR = NSNULL
        NENDZR = NOBC
      ENDIF

C     =========================================================================

C     INITIALISE PARALLEL TRANSFER BC FLAGS
C     =====================================
      PRGOXL = .FALSE.
      IF(NENDXL.EQ.NOBC)PRGOXL = .TRUE.
      PRGOXR = .FALSE.
      IF(NENDXR.EQ.NOBC)PRGOXR = .TRUE.
      PRGOYL = .FALSE.
      IF(NENDYL.EQ.NOBC)PRGOYL = .TRUE.
      PRGOYR = .FALSE.
      IF(NENDYR.EQ.NOBC)PRGOYR = .TRUE.
      PRGOZL = .FALSE.
      IF(NENDZL.EQ.NOBC)PRGOZL = .TRUE.
      PRGOZR = .FALSE.
      IF(NENDZR.EQ.NOBC)PRGOZR = .TRUE.

C     =========================================================================

C     INITIALISE BC FLAGS
C     ===================
C     FLAG = .TRUE. INDICATES THAT TERMS ARE TO BE SET TO ZERO ON THE BOUNDARY 
C     F--CNV CONVECTIVE TERMS
C     F--VSN NORMAL VISCOUS TERMS
C     F--VST TANGENTIAL VISCOUS TERMS
C     F--CON THERMAL CONDUCTION TERMS
C     F--ADB OTHER HEAT FLUX TERMS
C     F--DIF MASS DIFFUSION TERMS

      FXLCNV = .FALSE.
      FXLVSN = .FALSE.
      FXLVST = .FALSE.
      FXLCON = .FALSE.
      FXLADB = .FALSE.
      FXLDIF = .FALSE.
C     RSC 19-MAY-2015
      FXLDFW = .FALSE.
C     RSC 28-JUN-2015
      FXLCNW = .FALSE.
      FXLADW = .FALSE.

      FXRCNV = .FALSE.
      FXRVSN = .FALSE.
      FXRVST = .FALSE.
      FXRCON = .FALSE.
      FXRADB = .FALSE.
      FXRDIF = .FALSE.
C     RSC 19-MAY-2015
      FXRDFW = .FALSE.
C     RSC 28-JUN-2015
      FXRCNW = .FALSE.
      FXRADW = .FALSE.

      FYLCNV = .FALSE.
      FYLVSN = .FALSE.
      FYLVST = .FALSE.
      FYLCON = .FALSE.
      FYLADB = .FALSE.
      FYLDIF = .FALSE.
C     RSC 19-MAY-2015
      FYLDFW = .FALSE.
C     RSC 28-JUN-2015
      FYLCNW = .FALSE.
      FYLADW = .FALSE.

      FYRCNV = .FALSE.
      FYRVSN = .FALSE.
      FYRVST = .FALSE.
      FYRCON = .FALSE.
      FYRADB = .FALSE.
      FYRDIF = .FALSE.
C     RSC 19-MAY-2015
      FYRDFW = .FALSE.
C     RSC 28-JUN-2015
      FYRCNW = .FALSE.
      FYRADW = .FALSE.

      FZLCNV = .FALSE.
      FZLVSN = .FALSE.
      FZLVST = .FALSE.
      FZLCON = .FALSE.
      FZLADB = .FALSE.
      FZLDIF = .FALSE.
C     RSC 19-MAY-2015
      FZLDFW = .FALSE.
C     RSC 28-JUN-2015
      FZLCNW = .FALSE.
      FZLADW = .FALSE.

      FZRCNV = .FALSE.
      FZRVSN = .FALSE.
      FZRVST = .FALSE.
      FZRCON = .FALSE.
      FZRADB = .FALSE.
      FZRDIF = .FALSE.
C     RSC 19-MAY-2015
      FZRDFW = .FALSE.
C     RSC 28-JUN-2015
      FZRCNW = .FALSE.
      FZRADW = .FALSE.

C     =========================================================================

C     FLAGS FOR TURBULENT INFLOW VELOCITY FIELD
C     =========================================
      FXLTRB = .FALSE.
      FXRTRB = .FALSE.
      FYLTRB = .FALSE.
      FYRTRB = .FALSE.
      FZLTRB = .FALSE.
      FZRTRB = .FALSE.

C     =========================================================================

C     INITIALISE RK COUNTERS
C     ======================
      ISTALD = ISTAL
      ISTOLD = ISTOL
      JSTALD = JSTAL
      JSTOLD = JSTOL
      KSTALD = KSTAL
      KSTOLD = KSTOL

      ISTALU = ISTAL
      ISTOLU = ISTOL
      JSTALU = JSTAL
      JSTOLU = JSTOL
      KSTALU = KSTAL
      KSTOLU = KSTOL

      ISTALV = ISTAL
      ISTOLV = ISTOL
      JSTALV = JSTAL
      JSTOLV = JSTOL
      KSTALV = KSTAL
      KSTOLV = KSTOL

      ISTALW = ISTAL
      ISTOLW = ISTOL
      JSTALW = JSTAL
      JSTOLW = JSTOL
      KSTALW = KSTAL
      KSTOLW = KSTOL

      ISTALE = ISTAL
      ISTOLE = ISTOL
      JSTALE = JSTAL
      JSTOLE = JSTOL
      KSTALE = KSTAL
      KSTOLE = KSTOL

      ISTALY = ISTAL
      ISTOLY = ISTOL
      JSTALY = JSTAL
      JSTOLY = JSTOL
      KSTALY = KSTAL
      KSTOLY = KSTOL

      ISTALT = ISTAL-NHALOX
      ISTOLT = ISTOL+NHALOX
      JSTALT = JSTAL-NHALOY
      JSTOLT = JSTOL+NHALOY
      KSTALT = KSTAL-NHALOZ
      KSTOLT = KSTOL+NHALOZ

C     =========================================================================

C     SET BC FLAGS, RK COUNTERS AND PHYSICAL PARAMETERS
C     =================================================

C     =========================================================================

C     OUTFLOW BC No 1
C     ---------------
C     SUBSONIC NON-REFLECTING OUTFLOW
C     WITH OPTION TO SET PRESSURE AT INFINITY
C     EQUIVALENT TO NSCBC OUTFLOW 1
C     PARAMETERS: R1=P AT INFINITY, R2=COEFF, R3=MACH NO 
C     X-LEFT
      IF(NSBCXL.EQ.NSBCO1)THEN
        FXLCNV = .TRUE.
        FXLVST = .TRUE.
        FXLCON = .TRUE.
        FXLADB = .TRUE.
        FXLDIF = .TRUE.
C       RSC 19-MAY-2015
C       RSC 28-JUN-2015
C        FXLDFW = .TRUE.
        ISTALT = ISTAL
        COBCXL = RXLPRM(2)*(ONE-RXLPRM(3))/(TWO*XGDLEN)
        PINFXL = RXLPRM(1)
        ALPHXL = RXLPRM(4)

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCO1)THEN
        FXRCNV = .TRUE.
        FXRVST = .TRUE.
        FXRCON = .TRUE.
        FXRADB = .TRUE.
        FXRDIF = .TRUE.
C       RSC 19-MAY-2015
C       RSC 28-JUN-2015
C        FXRDFW = .TRUE.
        ISTOLT = ISTOL
        COBCXR = RXRPRM(2)*(ONE-RXRPRM(3))/(TWO*XGDLEN)
        PINFXR = RXRPRM(1)
        ALPHXR = RXRPRM(4)

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCO1)THEN
        FYLCNV = .TRUE.
        FYLVST = .TRUE.
        FYLCON = .TRUE.
        FYLADB = .TRUE.
        FYLDIF = .TRUE.
C       RSC 19-MAY-2015
C       RSC 28-JUN-2015
C        FYLDFW = .TRUE.
        JSTALT = JSTAL
        COBCYL = RYLPRM(2)*(ONE-RYLPRM(3))/(TWO*YGDLEN)
        PINFYL = RYLPRM(1)
        ALPHYL = RYLPRM(4)

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCO1)THEN
        FYRCNV = .TRUE.
        FYRVST = .TRUE.
        FYRCON = .TRUE.
        FYRADB = .TRUE.
        FYRDIF = .TRUE.
C       RSC 19-MAY-2015
C       RSC 28-JUN-2015
C        FYRDFW = .TRUE.
        JSTOLT = JSTOL
        COBCYR = RYRPRM(2)*(ONE-RYRPRM(3))/(TWO*YGDLEN)
        PINFYR = RYRPRM(1)
        ALPHYR = RYRPRM(4)

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCO1)THEN
        FZLCNV = .TRUE.
        FZLVST = .TRUE.
        FZLCON = .TRUE.
        FZLADB = .TRUE.
        FZLDIF = .TRUE.
C       RSC 19-MAY-2015
C       RSC 28-JUN-2015
C        FZLDFW = .TRUE.
        KSTALT = KSTAL
        COBCZL = RZLPRM(2)*(ONE-RZLPRM(3))/(TWO*ZGDLEN)
        PINFZL = RZLPRM(1)
        ALPHZL = RZLPRM(4)

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCO1)THEN
        FZRCNV = .TRUE.
        FZRVST = .TRUE.
        FZRCON = .TRUE.
        FZRADB = .TRUE.
        FZRDIF = .TRUE.
C       RSC 19-MAY-2015
C       RSC 28-JUN-2015
C        FZRDFW = .TRUE.
        KSTOLT = KSTOL
        COBCZR = RZRPRM(2)*(ONE-RZRPRM(3))/(TWO*ZGDLEN)
        PINFZR = RZRPRM(1)
        ALPHZR = RZRPRM(4)

      ENDIF

C     =========================================================================

C     INFLOW BC no 1
C     --------------
C     SUBSONIC NON-REFLECTING LAMINAR INFLOW
C     EQUIVALENT TO NSCBC INFLOW 4

C     X-LEFT
      IF(NSBCXL.EQ.NSBCI1)THEN
        FXLCNV = .TRUE.
        FXLVSN = .TRUE.
        ISTALT = ISTAL
        ALPHXL = RXLPRM(4)
      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCI1)THEN
        FXRCNV = .TRUE.
        FXRVSN = .TRUE.
        ISTOLT = ISTOL
        ALPHXR = RXRPRM(4)
      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCI1)THEN
        FYLCNV = .TRUE.
        FYLVSN = .TRUE.
        JSTALT = JSTAL
        ALPHYL = RYLPRM(4)
      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCI1)THEN
        FYRCNV = .TRUE.
        FYRVSN = .TRUE.
        JSTOLT = JSTOL
        ALPHYR = RYRPRM(4)
      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCI1)THEN
        FZLCNV = .TRUE.
        FZLVSN = .TRUE.
        KSTALT = KSTAL
        ALPHZL = RZLPRM(4)
      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCI1)THEN
        FZRCNV = .TRUE.
        FZRVSN = .TRUE.
        KSTOLT = KSTOL
        ALPHZR = RZRPRM(4)
      ENDIF

C     =========================================================================

C     INFLOW BC No 2
C     --------------
C     SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE
C     WITH OPTION FOR INFLOW TURBULENCE
C     EQUIVALENT TO NSCBC INFLOW 1
C     AS IMPLEMENTED BY SUTHERLAND+KENNEDY

C     X-LEFT

C     GLOBAL BC SUPPORT
C     TURBULENT INFLOW VELOCITY FIELD
      IF(NGBCXL.EQ.NSBCI2)THEN
        IF(NXLPRM(1).EQ.3)THEN
          FXLTRB = .TRUE.
          CALL BCTIXL
        ENDIF
      ENDIF

C     LOCAL BC SUPPORT
      IF(NSBCXL.EQ.NSBCI2)THEN

        FXLCNV = .TRUE.
        ISTALU = ISTAP1
        ISTALV = ISTAP1
        ISTALW = ISTAP1
        ISTALE = ISTAP1
        ISTALY = ISTAP1
        ISTALT = ISTAL
        FXLTRB = .FALSE.

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCI2)THEN

        FXRCNV = .TRUE.
        ISTOLU = ISTOM1
        ISTOLV = ISTOM1
        ISTOLW = ISTOM1
        ISTOLE = ISTOM1
        ISTOLY = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCI2)THEN

        FYLCNV = .TRUE.
        JSTALU = JSTAP1
        JSTALV = JSTAP1
        JSTALW = JSTAP1
        JSTALE = JSTAP1
        JSTALY = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCI2)THEN

        FYRCNV = .TRUE.
        JSTOLU = JSTOM1
        JSTOLV = JSTOM1
        JSTOLW = JSTOM1
        JSTOLE = JSTOM1
        JSTOLY = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCI2)THEN

        FZLCNV = .TRUE.
        KSTALU = KSTAP1
        KSTALV = KSTAP1
        KSTALW = KSTAP1
        KSTALE = KSTAP1
        KSTALY = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCI2)THEN

        FZRCNV = .TRUE.
        KSTOLU = KSTOM1
        KSTOLV = KSTOM1
        KSTOLW = KSTOM1
        KSTOLE = KSTOM1
        KSTOLY = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     RSC/TDD BUG FIX BCTIXL
CC     INITIALISE INLET TURBULENCE GENERATOR
C      IF(FXLTRB)CALL BCTIXL

C     =========================================================================

C     INFLOW BC No 3
C     --------------
C     SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY
C     WITH OPTION FOR INFLOW TURBULENCE
C     EQUIVALENT TO NSCBC INFLOW 2

C     X-LEFT

C     GLOBAL BC SUPPORT
C     X-LEFT TURBULENT INFLOW VELOCITY FIELD
      IF(NGBCXL.EQ.NSBCI3)THEN
        IF(NXLPRM(1).EQ.3)THEN
          FXLTRB = .TRUE.
          CALL BCTIXL
        ENDIF
      ENDIF

C     LOCAL BC SUPPORT
      IF(NSBCXL.EQ.NSBCI3)THEN

        FXLCNV = .TRUE.
        FXLVSN = .TRUE.
        ISTALD = ISTAP1
        ISTALU = ISTAP1
        ISTALV = ISTAP1
        ISTALW = ISTAP1
        ISTALY = ISTAP1
        ISTALT = ISTAL
        FXLTRB = .FALSE.

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCI3)THEN

        FXRCNV = .TRUE.
        FXRVSN = .TRUE.
        ISTOLD = ISTOM1
        ISTOLU = ISTOM1
        ISTOLV = ISTOM1
        ISTOLW = ISTOM1
        ISTOLY = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCI3)THEN

        FYLCNV = .TRUE.
        FYLVSN = .TRUE.
        JSTALD = JSTAP1
        JSTALU = JSTAP1
        JSTALV = JSTAP1
        JSTALW = JSTAP1
        JSTALY = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCI3)THEN

        FYRCNV = .TRUE.
        FYRVSN = .TRUE.
        JSTOLD = JSTOM1
        JSTOLU = JSTOM1
        JSTOLV = JSTOM1
        JSTOLW = JSTOM1
        JSTOLY = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCI3)THEN

        FZLCNV = .TRUE.
        FZLVSN = .TRUE.
        KSTALD = KSTAP1
        KSTALU = KSTAP1
        KSTALV = KSTAP1
        KSTALW = KSTAP1
        KSTALY = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCI3)THEN

        FZRCNV = .TRUE.
        FZRVSN = .TRUE.
        KSTOLD = KSTOM1
        KSTOLU = KSTOM1
        KSTOLV = KSTOM1
        KSTOLW = KSTOM1
        KSTOLY = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     =========================================================================

C     INFLOW BC no 4
C     --------------
C     SUBSONIC NON-REFLECTING INFLOW
C     WITH SPECIFIED INLET VELOCITY, TEMPERATURE AND MASS FRACTIONS
C     RSC 18-SEP-2022

C     X-LEFT

C     GLOBAL BC SUPPORT
C     X-LEFT TURBULENT INFLOW VELOCITY FIELD
      IF(NGBCXL.EQ.NSBCI4)THEN
        IF(NXLPRM(1).EQ.3)THEN
          FXLTRB = .TRUE.
          CALL BCTIXL
        ENDIF
      ENDIF

C     LOCAL BC SUPPORT
      IF(NSBCXL.EQ.NSBCI4)THEN

        FXLCNV = .TRUE.
        FXLVSN = .TRUE.
        ISTALT = ISTAL
        FXLTRB = .FALSE.
        CUBCXL = RXLPRC(1)*(ONE-RXLPRC(5))/(TWO*XGDLEN)
        CVBCXL = RXLPRC(3)/XGDLEN
        CWBCXL = RXLPRC(3)/XGDLEN
        CTBCXL = RXLPRC(2)/XGDLEN
        CYBCXL = RXLPRC(4)/XGDLEN
        ALPHXL = RXLPRC(6)

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCI4)THEN

        FXRCNV = .TRUE.
        FXRVSN = .TRUE.
        ISTOLT = ISTOL
        FXRTRB = .FALSE.
        CUBCXR = RXRPRC(1)*(ONE-RXRPRC(5))/(TWO*XGDLEN)
        CVBCXR = RXRPRC(3)/XGDLEN
        CWBCXR = RXRPRC(3)/XGDLEN
        CTBCXR = RXRPRC(2)/XGDLEN
        CYBCXR = RXRPRC(4)/XGDLEN
        ALPHXR = RXRPRC(6)

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCI4)THEN

        FYLCNV = .TRUE.
        FYLVSN = .TRUE.
        JSTALT = JSTAL
        FYLTRB = .FALSE.
        CUBCYL = RYLPRC(1)*(ONE-RYLPRC(5))/(TWO*YGDLEN)
        CVBCYL = RYLPRC(3)/YGDLEN
        CWBCYL = RYLPRC(3)/YGDLEN
        CTBCYL = RYLPRC(2)/YGDLEN
        CYBCYL = RYLPRC(4)/YGDLEN
        ALPHYL = RYLPRC(6)

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCI4)THEN

        FYRCNV = .TRUE.
        FYRVSN = .TRUE.
        JSTOLT = JSTOL
        FYRTRB = .FALSE.
        CUBCYR = RYRPRC(1)*(ONE-RYRPRC(5))/(TWO*YGDLEN)
        CVBCYR = RYRPRC(3)/YGDLEN
        CWBCYR = RYRPRC(3)/YGDLEN
        CTBCYR = RYRPRC(2)/YGDLEN
        CYBCYR = RYRPRC(4)/YGDLEN
        ALPHYR = RYRPRC(6)

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCI4)THEN

        FZLCNV = .TRUE.
        FZLVSN = .TRUE.
        KSTALT = KSTAL
        FZLTRB = .FALSE.
        CUBCZL = RZLPRC(1)*(ONE-RZLPRC(5))/(TWO*ZGDLEN)
        CVBCZL = RZLPRC(3)/ZGDLEN
        CWBCZL = RZLPRC(3)/ZGDLEN
        CTBCZL = RZLPRC(2)/ZGDLEN
        CYBCZL = RZLPRC(4)/ZGDLEN
        ALPHZL = RZLPRC(6)

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCI4)THEN

        FZRCNV = .TRUE.
        FZRVSN = .TRUE.
        KSTOLT = KSTOL
        FZRTRB = .FALSE.
        CUBCZR = RZRPRC(1)*(ONE-RZRPRC(5))/(TWO*ZGDLEN)
        CVBCZR = RZRPRC(3)/ZGDLEN
        CWBCZR = RZRPRC(3)/ZGDLEN
        CTBCZR = RZRPRC(2)/ZGDLEN
        CYBCZR = RZRPRC(4)/ZGDLEN
        ALPHZR = RZRPRC(6)

      ENDIF

C     =========================================================================

C     WALL BC No 1
C     ------------
C     NO-SLIP WALL - ADIABATIC

C     X-LEFT
      IF(NSBCXL.EQ.NSBCW1)THEN

        FXLCNV = .TRUE.
        FXLCON = .TRUE.
        FXLADB = .TRUE.
C       RSC 23-JAN-2015
        FXLDIF = .TRUE.
C       RSC 19-MAY-2015
        FXLCNW = .TRUE.
        FXLDFW = .TRUE.
        ISTOW  = ISTAP4
        ISTALU = ISTAP1
        ISTALV = ISTAP1
        ISTALW = ISTAP1
        ISTALT = ISTAL

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCW1)THEN

        FXRCNV = .TRUE.
        FXRCON = .TRUE.
        FXRADB = .TRUE.
C       RSC 23-JAN-2015
        FXRDIF = .TRUE.
C       RSC 19-MAY-2015
        FXRCNW = .TRUE.
        FXRDFW = .TRUE.
        ISTAW  = ISTOM4
        ISTOLU = ISTOM1
        ISTOLV = ISTOM1
        ISTOLW = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCW1)THEN

        FYLCNV = .TRUE.
        FYLCON = .TRUE.
        FYLADB = .TRUE.
C       RSC 23-JAN-2015
        FYLDIF = .TRUE.
C       RSC 19-MAY-2015
        FYLCNW = .TRUE.
        FYLDFW = .TRUE.
        JSTOW  = JSTAP4
        JSTALU = JSTAP1
        JSTALV = JSTAP1
        JSTALW = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCW1)THEN

        FYRCNV = .TRUE.
        FYRCON = .TRUE.
        FYRADB = .TRUE.
C       RSC 23-JAN-2015
        FYRDIF = .TRUE.
C       RSC 19-MAY-2015
        FYRCNW = .TRUE.
        FYRDFW = .TRUE.
        JSTAW  = JSTOM4
        JSTOLU = JSTOM1
        JSTOLV = JSTOM1
        JSTOLW = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCW1)THEN

        FZLCNV = .TRUE.
        FZLCON = .TRUE.
        FZLADB = .TRUE.
C       RSC 23-JAN-2015
        FZLDIF = .TRUE.
C       RSC 19-MAY-2015
        FZLCNW = .TRUE.
        FZLDFW = .TRUE.
        KSTOW  = KSTAP4
        KSTALU = KSTAP1
        KSTALV = KSTAP1
        KSTALW = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCW1)THEN

        FZRCNV = .TRUE.
        FZRCON = .TRUE.
        FZRADB = .TRUE.
C       RSC 23-JAN-2015
        FZRDIF = .TRUE.
C       RSC 19-MAY-2015
        FZRCNW = .TRUE.
        FZRDFW = .TRUE.
        KSTAW  = KSTOM4
        KSTOLU = KSTOM1
        KSTOLV = KSTOM1
        KSTOLW = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     =========================================================================

C     WALL BC No 2
C     ------------
C     NO-SLIP WALL - ISOTHERMAL

C     X-LEFT
      IF(NSBCXL.EQ.NSBCW2)THEN

        FXLCNV = .TRUE.
C       RSC 23-JAN-2015
        FXLDIF = .TRUE.
C       RSC 19-MAY-2015
        FXLADW = .TRUE.
        FXLDFW = .TRUE.
        ISTOW  = ISTAP4
        ISTALU = ISTAP1
        ISTALV = ISTAP1
        ISTALW = ISTAP1
        ISTALE = ISTAP1
        ISTALT = ISTAL

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCW2)THEN

        FXRCNV = .TRUE.
C       RSC 23-JAN-2015
        FXRDIF = .TRUE.
C       RSC 19-MAY-2015
        FXRADW = .TRUE.
        FXRDFW = .TRUE.
        ISTAW  = ISTOM4
        ISTOLU = ISTOM1
        ISTOLV = ISTOM1
        ISTOLW = ISTOM1
        ISTOLE = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCW2)THEN

        FYLCNV = .TRUE.
C       RSC 23-JAN-2015
        FYRDIF = .TRUE.
C       RSC 19-MAY-2015
        FYLADW = .TRUE.
        FYLDFW = .TRUE.
        JSTOW  = JSTAP4
        JSTALU = JSTAP1
        JSTALV = JSTAP1
        JSTALW = JSTAP1
        JSTALE = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCW2)THEN

        FYRCNV = .TRUE.
C       RSC 23-JAN-2015
        FYRDIF = .TRUE.
C       RSC 19-MAY-2015
        FYRADW = .TRUE.
        FYRDFW = .TRUE.
        JSTAW  = JSTOM4
        JSTOLU = JSTOM1
        JSTOLV = JSTOM1
        JSTOLW = JSTOM1
        JSTOLE = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCW2)THEN

        FZLCNV = .TRUE.
C       RSC 23-JAN-2015
        FZLDIF = .TRUE.
C       RSC 19-MAY-2015
        FZLADW = .TRUE.
        FZLDFW = .TRUE.
        KSTOW  = KSTAP4
        KSTALU = KSTAP1
        KSTALV = KSTAP1
        KSTALW = KSTAP1
        KSTALE = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCW2)THEN

        FZRCNV = .TRUE.
C       RSC 23-JAN-2015
        FZRDIF = .TRUE.
C       RSC 19-MAY-2015
        FZRADW = .TRUE.
        FZRDFW = .TRUE.
        KSTAW  = KSTOM4
        KSTOLU = KSTOM1
        KSTOLV = KSTOM1
        KSTOLW = KSTOM1
        KSTOLE = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     =========================================================================

C     WALL BC No 3
C     ------------
C     SIMPLIFIED NO-SLIP WALL - ADIABATIC
C     RSC 03-JUL-2023

C     X-LEFT
      IF(NSBCXL.EQ.NSBCW3)THEN

        FXLCNV = .TRUE.
        FXLCON = .TRUE.
        FXLADB = .TRUE.
        FXLDIF = .TRUE.
        FXLCNW = .TRUE.
        FXLDFW = .TRUE.
        ISTOW  = ISTAP4
        ISTALU = ISTAP1
        ISTALV = ISTAP1
        ISTALW = ISTAP1
        ISTALT = ISTAL

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCW3)THEN

        FXRCNV = .TRUE.
        FXRCON = .TRUE.
        FXRADB = .TRUE.
        FXRDIF = .TRUE.
        FXRCNW = .TRUE.
        FXRDFW = .TRUE.
        ISTAW  = ISTOM4
        ISTOLU = ISTOM1
        ISTOLV = ISTOM1
        ISTOLW = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCW3)THEN

        FYLCNV = .TRUE.
        FYLCON = .TRUE.
        FYLADB = .TRUE.
        FYLDIF = .TRUE.
        FYLCNW = .TRUE.
        FYLDFW = .TRUE.
        JSTOW  = JSTAP4
        JSTALU = JSTAP1
        JSTALV = JSTAP1
        JSTALW = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCW3)THEN

        FYRCNV = .TRUE.
        FYRCON = .TRUE.
        FYRADB = .TRUE.
        FYRDIF = .TRUE.
        FYRCNW = .TRUE.
        FYRDFW = .TRUE.
        JSTAW  = JSTOM4
        JSTOLU = JSTOM1
        JSTOLV = JSTOM1
        JSTOLW = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCW3)THEN

        FZLCNV = .TRUE.
        FZLCON = .TRUE.
        FZLADB = .TRUE.
        FZLDIF = .TRUE.
        FZLCNW = .TRUE.
        FZLDFW = .TRUE.
        KSTOW  = KSTAP4
        KSTALU = KSTAP1
        KSTALV = KSTAP1
        KSTALW = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCW3)THEN

        FZRCNV = .TRUE.
        FZRCON = .TRUE.
        FZRADB = .TRUE.
        FZRDIF = .TRUE.
        FZRCNW = .TRUE.
        FZRDFW = .TRUE.
        KSTAW  = KSTOM4
        KSTOLU = KSTOM1
        KSTOLV = KSTOM1
        KSTOLW = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     =========================================================================

C     WALL BC No 4
C     ------------
C     SIMPLIFIED NO-SLIP WALL - ISOTHERMAL
C     RSC 03-JUL-2023

C     X-LEFT
      IF(NSBCXL.EQ.NSBCW4)THEN

        FXLCNV = .TRUE.
        FXLDIF = .TRUE.
        FXLADW = .TRUE.
        FXLDFW = .TRUE.
        ISTOW  = ISTAP4
        ISTALU = ISTAP1
        ISTALV = ISTAP1
        ISTALW = ISTAP1
        ISTALE = ISTAP1
        ISTALT = ISTAL

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCW4)THEN

        FXRCNV = .TRUE.
        FXRDIF = .TRUE.
        FXRADW = .TRUE.
        FXRDFW = .TRUE.
        ISTAW  = ISTOM4
        ISTOLU = ISTOM1
        ISTOLV = ISTOM1
        ISTOLW = ISTOM1
        ISTOLE = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCW4)THEN

        FYLCNV = .TRUE.
        FYRDIF = .TRUE.
        FYLADW = .TRUE.
        FYLDFW = .TRUE.
        JSTOW  = JSTAP4
        JSTALU = JSTAP1
        JSTALV = JSTAP1
        JSTALW = JSTAP1
        JSTALE = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCW4)THEN

        FYRCNV = .TRUE.
        FYRDIF = .TRUE.
        FYRADW = .TRUE.
        FYRDFW = .TRUE.
        JSTAW  = JSTOM4
        JSTOLU = JSTOM1
        JSTOLV = JSTOM1
        JSTOLW = JSTOM1
        JSTOLE = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCW4)THEN

        FZLCNV = .TRUE.
        FZLDIF = .TRUE.
        FZLADW = .TRUE.
        FZLDFW = .TRUE.
        KSTOW  = KSTAP4
        KSTALU = KSTAP1
        KSTALV = KSTAP1
        KSTALW = KSTAP1
        KSTALE = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCW4)THEN

        FZRCNV = .TRUE.
        FZRDIF = .TRUE.
        FZRADW = .TRUE.
        FZRDFW = .TRUE.
        KSTAW  = KSTOM4
        KSTOLU = KSTOM1
        KSTOLV = KSTOM1
        KSTOLW = KSTOM1
        KSTOLE = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     =========================================================================

C     WALL BC No 5
C     ------------
C     ADIABATIC SLIP WALL/SYMMETRY CONDITION
C     RSC 26-JUL-2023

C     X-LEFT
      IF(NSBCXL.EQ.NSBCW5)THEN

        FXLCNV = .TRUE.
        FXLCON = .TRUE.
        FXLADB = .TRUE.
        FXLDIF = .TRUE.
        FXLCNW = .TRUE.
        FXLDFW = .TRUE.
        ISTOW  = ISTAP4
        ISTALU = ISTAP1
        ISTALT = ISTAL

      ENDIF

C     X-RIGHT
      IF(NSBCXR.EQ.NSBCW5)THEN

        FXRCNV = .TRUE.
        FXRCON = .TRUE.
        FXRADB = .TRUE.
        FXRDIF = .TRUE.
        FXRCNW = .TRUE.
        FXRDFW = .TRUE.
        ISTAW  = ISTOM4
        ISTOLU = ISTOM1
        ISTOLT = ISTOL

      ENDIF

C     Y-LEFT
      IF(NSBCYL.EQ.NSBCW5)THEN

        FYLCNV = .TRUE.
        FYLCON = .TRUE.
        FYLADB = .TRUE.
        FYLDIF = .TRUE.
        FYLCNW = .TRUE.
        FYLDFW = .TRUE.
        JSTOW  = JSTAP4
        JSTALV = JSTAP1
        JSTALT = JSTAL

      ENDIF

C     Y-RIGHT
      IF(NSBCYR.EQ.NSBCW5)THEN

        FYRCNV = .TRUE.
        FYRCON = .TRUE.
        FYRADB = .TRUE.
        FYRDIF = .TRUE.
        FYRCNW = .TRUE.
        FYRDFW = .TRUE.
        JSTAW  = JSTOM4
        JSTOLV = JSTOM1
        JSTOLT = JSTOL

      ENDIF

C     Z-LEFT
      IF(NSBCZL.EQ.NSBCW5)THEN

        FZLCNV = .TRUE.
        FZLCON = .TRUE.
        FZLADB = .TRUE.
        FZLDIF = .TRUE.
        FZLCNW = .TRUE.
        FZLDFW = .TRUE.
        KSTOW  = KSTAP4
        KSTALW = KSTAP1
        KSTALT = KSTAL

      ENDIF

C     Z-RIGHT
      IF(NSBCZR.EQ.NSBCW5)THEN

        FZRCNV = .TRUE.
        FZRCON = .TRUE.
        FZRADB = .TRUE.
        FZRDIF = .TRUE.
        FZRCNW = .TRUE.
        FZRDFW = .TRUE.
        KSTAW  = KSTOM4
        KSTOLW = KSTOM1
        KSTOLT = KSTOL

      ENDIF

C     =========================================================================

C     EDGE AND CORNER INDEXING
C     ------------------------
C     RSC 07-JUL-2023 BUG FIX

C     CORNERS
      IBCLLL = ISTAL
      JBCLLL = JSTAL
      KBCLLL = KSTAL

      IBCLLR = ISTAL
      JBCLLR = JSTAL
      KBCLLR = KSTOL

      IBCLRL = ISTAL
      JBCLRL = JSTOL
      KBCLRL = KSTAL

      IBCLRR = ISTAL
      JBCLRR = JSTOL
      KBCLRR = KSTOL

      IBCRLL = ISTOL
      JBCRLL = JSTAL
      KBCRLL = KSTAL

      IBCRLR = ISTOL
      JBCRLR = JSTAL
      KBCRLR = KSTOL

      IBCRRL = ISTOL
      JBCRRL = JSTOL
      KBCRRL = KSTAL

      IBCRRR = ISTOL
      JBCRRR = JSTOL
      KBCRRR = KSTOL

C     EDGES
      IBXLYL = ISTAL
      JBXLYL = JSTAL
      
      IBXLYR = ISTAL
      JBXLYR = JSTOL
      
      IBXRYL = ISTOL
      JBXRYL = JSTAL
      
      IBXRYR = ISTOL
      JBXRYR = JSTOL
      
      IBXLZL = ISTAL
      KBXLZL = KSTAL
      
      IBXLZR = ISTAL
      KBXLZR = KSTOL
      
      IBXRZL = ISTOL
      KBXRZL = KSTAL
      
      IBXRZR = ISTOL
      KBXRZR = KSTOL
      
      JBYLZL = JSTAL
      KBYLZL = KSTAL
      
      JBYLZR = JSTAL
      KBYLZR = KSTOL
      
      JBYRZL = JSTOL
      KBYRZL = KSTAL
      
      JBYRZR = JSTOL
      KBYRZR = KSTOL
      
C     =========================================================================


      RETURN
      END
