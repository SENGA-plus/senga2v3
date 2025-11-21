      SUBROUTINE BOUNDS 
 
C     *************************************************************************
C
C     BOUNDS
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     01-AUG-1996:  CREATED
C     13-JUL-2003:  RSC MODIFIED FOR SENGA2
C     08-AUG-2012:  RSC EVALUATE ALL SPECIES
C     26-OCT-2013:  RSC ACTIVATE ALL BCS ON ALL SIDES
C     18-SEP-2022:  RSC ADD NON-REFLECTING INLET BC No 4
C     18-SEP-2022:  RSC BC TRANSVERSE TERMS
C     05-OCT-2022:  RSC SPLIT INTO SEPARATE FACES
C     17-JUL-2023:  RSC BUG FIX BC EDGE AND CORNER TREATMENT
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     COMPUTES CHARACTERISTIC BOUNDARY CONDITIONS FOR ALL PDES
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

C     CORNERS
C     -------
      IF(FXLCNV.AND.FYLCNV.AND.FZLCNV)CALL BCNLLL
      IF(FXLCNV.AND.FYLCNV.AND.FZRCNV)CALL BCNLLR
      IF(FXLCNV.AND.FYRCNV.AND.FZLCNV)CALL BCNLRL
      IF(FXLCNV.AND.FYRCNV.AND.FZRCNV)CALL BCNLRR

      IF(FXRCNV.AND.FYLCNV.AND.FZLCNV)CALL BCNRLL
      IF(FXRCNV.AND.FYLCNV.AND.FZRCNV)CALL BCNRLR
      IF(FXRCNV.AND.FYRCNV.AND.FZLCNV)CALL BCNRRL
      IF(FXRCNV.AND.FYRCNV.AND.FZRCNV)CALL BCNRRR

C     =========================================================================

C     EDGES
C     -----
      IF(FXLCNV.AND.FYLCNV)CALL BCXLYL
      IF(FXLCNV.AND.FYRCNV)CALL BCXLYR
      IF(FXLCNV.AND.FZLCNV)CALL BCXLZL
      IF(FXLCNV.AND.FZRCNV)CALL BCXLZR

      IF(FXRCNV.AND.FYLCNV)CALL BCXRYL
      IF(FXRCNV.AND.FYRCNV)CALL BCXRYR
      IF(FXRCNV.AND.FZLCNV)CALL BCXRZL
      IF(FXRCNV.AND.FZRCNV)CALL BCXRZR

      IF(FYLCNV.AND.FZLCNV)CALL BCYLZL
      IF(FYLCNV.AND.FZRCNV)CALL BCYLZR
      IF(FYRCNV.AND.FZLCNV)CALL BCYRZL
      IF(FYRCNV.AND.FZRCNV)CALL BCYRZR

C     =========================================================================

C     FACES
C     -----
      IF(FXLCNV)CALL BOUNXL
      IF(FXRCNV)CALL BOUNXR
      IF(FYLCNV)CALL BOUNYL
      IF(FYRCNV)CALL BOUNYR
      IF(FZLCNV)CALL BOUNZL
      IF(FZRCNV)CALL BOUNZR

C     =========================================================================


      RETURN
      END
