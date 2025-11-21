      SUBROUTINE BOUNXR 
 
C     *************************************************************************
C
C     BOUNXR
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     05-OCT-2022:  CREATED
C     03-JUl-2023;  RSC ADD SIMPLIFIED WALL TREATMENT
C     07-JUL-2023:  RSC BUG FIX BC EDGE AND CORNER TREATMENT
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     COMPUTES CHARACTERISTIC BOUNDARY CONDITIONS FOR ALL PDES
C     X-DIRECTION RIGHT-HAND END
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     =========================================================================

C     STR ARRAYS CONTAIN STORED VALUES
C     STRUXR = PRIMITIVE U-VELOCITY COMPONENT
C     STRVXR = PRIMITIVE V-VELOCITY COMPONENT
C     STRWXR = PRIMITIVE W-VELOCITY COMPONENT
C     STRPXR = PRESSURE
C     STRDXR = DENSITY
C     STRTXR = TEMPERATURE
C     STREXR = INTERNAL ENERGY
C     STRGXR = MIXTURE CP
C     STRRXR = MIXTURE SPECIFIC GAS CONSTANT
C     STRYXR(ISPEC) = SPECIES MASS FRACTION
C     RATEXR(ISPEC) = SPECIES REACTION RATE
C     STRHXR(ISPEC) = SPECIES ENTHALPY

C     BC ARRAYS CONTAIN FIRST DERIVATIVES
C     BCUXXR = DUDX, BCUYXR = DUDY, BCUZXR = DUDZ
C     BCVXXR = DVDX, BCVYXR = DVDY, BCVZXR = DVDZ
C     BCWXXR = DWDX, BCWYXR = DWDY, BCWZXR = DWDZ
C     BCPXXR = DPDX, BCPYXR = DPDY, BCPZXR = DPDZ
C     BCTXXR = DTDX, BCTYXR = DTDY, BCTZXR = DTDZ
C     BCDXXR = DRHODX, BCDYXR = DRHODY, BCDZXR = DRHODZ
C     BCYXXR(ISPEC) = DUDX, BCYYXR(ISPEC) = DYDY, BCYZXR(ISPEC) = DYDZ

C     =========================================================================


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TRANT1
      DOUBLE PRECISION TRANTA,TRANTB,TRANTC
      DOUBLE PRECISION ALPHAT,OMALPH
      DOUBLE PRECISION FORNOW
      INTEGER JC,KC
      INTEGER ISPEC


C     BEGIN
C     =====

C     REDUCED SPECIES ENTHALPY
C     ------------------------
      DO ISPEC = 1,NSPEC

        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            STRHXR(JC,KC,ISPEC) = STRHXR(JC,KC,ISPEC)
     +       - STRGXR(JC,KC)*STRTXR(JC,KC)*RGSPEC(ISPEC)/STRRXR(JC,KC)

          ENDDO
        ENDDO

      ENDDO

C     REDUCED INTERNAL ENERGY
C     -----------------------
C     GAMMA, GAMMA-1, 1/(GAMMA-1)
      DO KC = KBXRZL,KBXRZR
        DO JC = JBXRYL,JBXRYR

          GAM1XR(JC,KC) = STRGXR(JC,KC) - STRRXR(JC,KC)
          STREXR(JC,KC) = STREXR(JC,KC) - GAM1XR(JC,KC)*STRTXR(JC,KC)

          GAM1XR(JC,KC) = STRRXR(JC,KC)/GAM1XR(JC,KC)
          OVGMXR(JC,KC) = ONE/GAM1XR(JC,KC)
          GAMMXR(JC,KC) = ONE + GAM1XR(JC,KC)

        ENDDO
      ENDDO

C     SPEED OF SOUND
C     --------------
      DO KC = KBXRZL,KBXRZR
        DO JC = JBXRYL,JBXRYR

          FORNOW = STRGXR(JC,KC)*GAM1XR(JC,KC)*STRTXR(JC,KC)
          ACOUXR(JC,KC) = SQRT(FORNOW)
          OVA2XR(JC,KC) = ONE/FORNOW

        ENDDO
      ENDDO

C     =========================================================================

C     OUTFLOW BOUNDARY CONDITIONS
C     ---------------------------

      IF(NSBCXR.EQ.NSBCO1)THEN

C       OUTFLOW BC No 1
C       SUBSONIC NON-REFLECTING OUTFLOW
C       WITH OPTION TO SET PRESSURE AT INFINITY

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SORPXR(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              SORPXR(JC,KC) = SORPXR(JC,KC)
     +      + STRHXR(JC,KC,ISPEC)*RATEXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SORPXR(JC,KC) = -SORPXR(JC,KC)*GAM1XR(JC,KC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHXR
        ALPHAT = ONE - OMALPH

C       SPECIFY L1X AS REQUIRED
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

C           OLD VALUE OF L1X
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = HALF*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                    *(BCPXXR(JC,KC)-FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRVXR(JC,KC)*BCPYXR(JC,KC)
     +             + STRWXR(JC,KC)*BCPZXR(JC,KC)
            TRANTB = BCVYXR(JC,KC) + BCWZXR(JC,KC)
            TRANTB = GAMMXR(JC,KC)*STRPXR(JC,KC)*TRANTB
            TRANTC = STRVXR(JC,KC)*BCUYXR(JC,KC)
     +             + STRWXR(JC,KC)*BCUZXR(JC,KC)
            TRANTC = STRDXR(JC,KC)*ACOUXR(JC,KC)*TRANTC
            TRANT1 = HALF*(TRANTA + TRANTB - TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L1X
            BCL1XR(JC,KC)= HALF*SORPXR(JC,KC)
     +                   + COBCXR*ACOUXR(JC,KC)*(STRPXR(JC,KC)-PINFXR)
     +                   - OMALPH*TRANT1
     +                   - BCL1XR(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)

            URHS(ISTOL,JC,KC) = URHS(ISTOL,JC,KC)
     +    - BCL1XR(JC,KC)*OVA2XR(JC,KC)*(STRUXR(JC,KC)-ACOUXR(JC,KC))

            VRHS(ISTOL,JC,KC) = VRHS(ISTOL,JC,KC)
     +                    - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRVXR(JC,KC)

            WRHS(ISTOL,JC,KC) = WRHS(ISTOL,JC,KC)
     +                    - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRWXR(JC,KC)

            ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +             - BCL1XR(JC,KC)*(OVA2XR(JC,KC)*STREXR(JC,KC)
     +                            - STRUXR(JC,KC)/ACOUXR(JC,KC)
     +                            + OVGMXR(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              YRHS(ISTOL,JC,KC,ISPEC) = YRHS(ISTOL,JC,KC,ISPEC)
     +               - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRYXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     INFLOW BOUNDARY CONDITIONS
C     --------------------------

      IF(NSBCXR.EQ.NSBCI1)THEN

C       INFLOW BC No 1
C       SUBSONIC NON-REFLECTING LAMINAR INFLOW

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SORPXR(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              SORPXR(JC,KC) = SORPXR(JC,KC)
     +      + STRHXR(JC,KC,ISPEC)*RATEXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SORPXR(JC,KC) = -SORPXR(JC,KC)*GAM1XR(JC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1X-L4X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = HALF*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                    *(BCPXXR(JC,KC)-FORNOW)
            BCL2XR(JC,KC) = STRUXR(JC,KC)
     +                    *(BCDXXR(JC,KC)-BCPXXR(JC,KC)*OVA2XR(JC,KC))
            BCL3XR(JC,KC) = STRUXR(JC,KC)*BCVXXR(JC,KC)
            BCL4XR(JC,KC) = STRUXR(JC,KC)*BCWXXR(JC,KC)

C           SUBTRACT FROM NEW VALUE OF L's (=0 FOR L2X-L4X)
C           L5X UNCHANGED
            BCL1XR(JC,KC) = HALF*SORPXR(JC,KC)
     +                    + COBCXR*ACOUXR(JC,KC)*(STRPXR(JC,KC)-PINFXR)
     +                    - BCL1XR(JC,KC)
            BCL2XR(JC,KC) = -BCL2XR(JC,KC)
            BCL3XR(JC,KC) = -BCL3XR(JC,KC)
            BCL4XR(JC,KC) = -BCL4XR(JC,KC)

          ENDDO
        ENDDO

C       LYX
        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

C             OLD VALUE OF L's
              BCLYXR(JC,KC,ISPEC) = STRUXR(JC,KC)*BCYXXR(JC,KC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's (=0 FOR LYX)
              BCLYXR(JC,KC,ISPEC) = RATEXR(JC,KC,ISPEC)/STRDXR(JC,KC)
     +                            - BCLYXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)
     +                        - BCL2XR(JC,KC)

            URHS(ISTOL,JC,KC) = URHS(ISTOL,JC,KC)
     +      - BCL1XR(JC,KC)*OVA2XR(JC,KC)*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                        - BCL2XR(JC,KC)*STRUXR(JC,KC)

            VRHS(ISTOL,JC,KC) = VRHS(ISTOL,JC,KC)
     +                    - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRVXR(JC,KC)
     +                        - BCL2XR(JC,KC)*STRVXR(JC,KC)
     +                        - BCL3XR(JC,KC)*STRDXR(JC,KC)

            WRHS(ISTOL,JC,KC) = WRHS(ISTOL,JC,KC)
     +                    - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRWXR(JC,KC)
     +                        - BCL2XR(JC,KC)*STRWXR(JC,KC)
     +                        - BCL4XR(JC,KC)*STRDXR(JC,KC)

            ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +                    - BCL1XR(JC,KC)*(OVA2XR(JC,KC)*STREXR(JC,KC)
     +                                   - STRUXR(JC,KC)/ACOUXR(JC,KC)
     +                                   + OVGMXR(JC,KC))
     +                    - BCL2XR(JC,KC)*STREXR(JC,KC)
     +                    - BCL3XR(JC,KC)*STRDXR(JC,KC)*STRVXR(JC,KC)
     +                    - BCL4XR(JC,KC)*STRDXR(JC,KC)*STRWXR(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              FORNOW = BCLYXR(JC,KC,ISPEC)*STRDXR(JC,KC)

              ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +                          - FORNOW*STRHXR(JC,KC,ISPEC)

              YRHS(ISTOL,JC,KC,ISPEC) = YRHS(ISTOL,JC,KC,ISPEC)
     + - (BCL2XR(JC,KC)+BCL1XR(JC,KC)*OVA2XR(JC,KC))*STRYXR(JC,KC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

      IF(NSBCXR.EQ.NSBCI2)THEN

C       INFLOW BOUNDARY CONDITION No 2
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE

C       VELOCITY, TEMPERATURE AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SYDTXR(JC,KC) = ZERO
            SORPXR(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              SYDTXR(JC,KC) = SYDTXR(JC,KC)
     +                      + DYDTXR(JC,KC,ISPEC)*RGSPEC(ISPEC)
              SORPXR(JC,KC) = SORPXR(JC,KC)
     +                      + STRHXR(JC,KC,ISPEC)*RATEXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SYDTXR(JC,KC) = SYDTXR(JC,KC)/STRRXR(JC,KC)
            SORPXR(JC,KC) = -SORPXR(JC,KC)*GAM1XR(JC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1X,L2X,L5X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = HALF*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)-FORNOW)
            BCL2XR(JC,KC) = STRUXR(JC,KC)
     +                     *(BCDXXR(JC,KC)-BCPXXR(JC,KC)*OVA2XR(JC,KC))
            BCL5XR(JC,KC) = HALF*(STRUXR(JC,KC)+ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5X UNCHANGED
            BCL1XR(JC,KC) = BCL5XR(JC,KC)
     +                    + STRDXR(JC,KC)*ACOUXR(JC,KC)*DUDTXR(JC,KC)
     +                    - BCL1XR(JC,KC)
            BCL2XR(JC,KC) = GAM1XR(JC,KC)*OVA2XR(JC,KC)
     +                     *(BCL1XR(JC,KC)+BCL5XR(JC,KC))
     +                    + STRDXR(JC,KC)*(DTDTXR(JC,KC)/STRTXR(JC,KC)
     +                                   - SORPXR(JC,KC)/STRPXR(JC,KC)
     +                                   + SYDTXR(JC,KC))
     +                    - BCL2XR(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL2XR(JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)

          ENDDO
        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCXR.EQ.NSBCI3)THEN

C       INFLOW BOUNDARY CONDITION No 3
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY

C       VELOCITY, DENSITY AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X-L5X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = HALF*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)-FORNOW)
            BCL2XR(JC,KC) = STRUXR(JC,KC)
     +                     *(BCDXXR(JC,KC)-BCPXXR(JC,KC)*OVA2XR(JC,KC))
            BCL3XR(JC,KC) = STRUXR(JC,KC)*BCVXXR(JC,KC)
            BCL4XR(JC,KC) = STRUXR(JC,KC)*BCWXXR(JC,KC)
            BCL5XR(JC,KC) = HALF*(STRUXR(JC,KC)+ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5X UNCHANGED
            FORNOW = BCL5XR(JC,KC)
     +             + STRDXR(JC,KC)*ACOUXR(JC,KC)*DUDTXR(JC,KC)
            BCL1XR(JC,KC) = FORNOW - BCL1XR(JC,KC)
            BCL2XR(JC,KC) = -DDDTXR(JC,KC)
     +                    - OVA2XR(JC,KC)*(BCL5XR(JC,KC)+FORNOW)
     +                    - BCL2XR(JC,KC)
            BCL3XR(JC,KC) = -DVDTXR(JC,KC) - BCL3XR(JC,KC)
            BCL4XR(JC,KC) = -DWDTXR(JC,KC) - BCL4XR(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +                - BCL1XR(JC,KC)*(OVA2XR(JC,KC)*STREXR(JC,KC)
     +                               - STRUXR(JC,KC)/ACOUXR(JC,KC)
     +                               + OVGMXR(JC,KC))
     +                - BCL2XR(JC,KC)*STREXR(JC,KC)
     +                - BCL3XR(JC,KC)*STRDXR(JC,KC)*STRVXR(JC,KC)
     +                - BCL4XR(JC,KC)*STRDXR(JC,KC)*STRWXR(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              BCLYXR(JC,KC,ISPEC) = RATEXR(JC,KC,ISPEC)/STRDXR(JC,KC)
     +                            - DYDTXR(JC,KC,ISPEC)
     +                            - STRUXR(JC,KC)*BCYXXR(JC,KC,ISPEC)

              ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +        - BCLYXR(JC,KC,ISPEC)*STRDXR(JC,KC)*STRHXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     WALL BOUNDARY CONDITIONS
C     ------------------------

      IF(NSBCXR.EQ.NSBCW1)THEN

C       WALL BOUNDARY CONDITION No 1
C       NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X,L3X-L5X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = HALF*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)-FORNOW)
            BCL3XR(JC,KC) = STRUXR(JC,KC)*BCVXXR(JC,KC)
            BCL4XR(JC,KC) = STRUXR(JC,KC)*BCWXXR(JC,KC)
            BCL5XR(JC,KC) = HALF*(STRUXR(JC,KC)+ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L2X,L5X UNCHANGED
            BCL1XR(JC,KC) = BCL5XR(JC,KC)
     +                    + STRDXR(JC,KC)*ACOUXR(JC,KC)*DUDTXR(JC,KC)
     +                    - BCL1XR(JC,KC)
            BCL3XR(JC,KC) = -DVDTXR(JC,KC) - BCL3XR(JC,KC)
            BCL4XR(JC,KC) = -DWDTXR(JC,KC) - BCL4XR(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)

            ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +                - BCL1XR(JC,KC)*(OVA2XR(JC,KC)*STREXR(JC,KC)
     +                               + STRUXR(JC,KC)/ACOUXR(JC,KC)
     +                               + OVGMXR(JC,KC))
     +                - BCL3XR(JC,KC)*STRDXR(JC,KC)*STRVXR(JC,KC)
     +                - BCL4XR(JC,KC)*STRDXR(JC,KC)*STRWXR(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              YRHS(ISTOL,JC,KC,ISPEC) = YRHS(ISTOL,JC,KC,ISPEC)
     +               - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRYXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCXR.EQ.NSBCW2)THEN

C       WALL BOUNDARY CONDITION No 2
C       NO-SLIP WALL - ISOTHERMAL

C       VELOCITY AND TEMPERATURE IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SORPXR(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              SORPXR(JC,KC) = SORPXR(JC,KC)
     +                      + STRHXR(JC,KC,ISPEC)*RATEXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            SORPXR(JC,KC) = -SORPXR(JC,KC)*GAM1XR(JC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1X-L5X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = HALF*(STRUXR(JC,KC)-ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)-FORNOW)
            BCL2XR(JC,KC) = STRUXR(JC,KC)
     +                     *(BCDXXR(JC,KC)-BCPXXR(JC,KC)*OVA2XR(JC,KC))
            BCL3XR(JC,KC) = STRUXR(JC,KC)*BCVXXR(JC,KC)
            BCL4XR(JC,KC) = STRUXR(JC,KC)*BCWXXR(JC,KC)
            BCL5XR(JC,KC) = HALF*(STRUXR(JC,KC)+ACOUXR(JC,KC))
     +                     *(BCPXXR(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5X UNCHANGED
            BCL1XR(JC,KC) = BCL5XR(JC,KC)
     +                    + STRDXR(JC,KC)*ACOUXR(JC,KC)*DUDTXR(JC,KC)
     +                    - BCL1XR(JC,KC)
            BCL3XR(JC,KC) = -DVDTXR(JC,KC) - BCL3XR(JC,KC)
            BCL4XR(JC,KC) = -DWDTXR(JC,KC) - BCL4XR(JC,KC)
            BCL2XR(JC,KC) = GAM1XR(JC,KC)*OVA2XR(JC,KC)
     +                     *(BCL1XR(JC,KC)+BCL5XR(JC,KC))
     +                    + STRDXR(JC,KC)*(DTDTXR(JC,KC)/STRTXR(JC,KC)
     +                                   - SORPXR(JC,KC)/STRPXR(JC,KC))
     +                    - BCL2XR(JC,KC)

          ENDDO
        ENDDO

C       LYX
        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

C             OLD VALUE OF LYX
              BCLYXR(JC,KC,ISPEC) = STRUXR(JC,KC)*BCLYXR(JC,KC,ISPEC)

C             UPDATE L2X
              BCL2XR(JC,KC) = BCL2XR(JC,KC)
     +                      + (RATEXR(JC,KC,ISPEC)
     +                      - STRDXR(JC,KC)*BCLYXR(JC,KC,ISPEC))
     +                       *RGSPEC(ISPEC)/STRRXR(JC,KC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)
     +                        - BCL2XR(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              YRHS(ISTOL,JC,KC,ISPEC) = YRHS(ISTOL,JC,KC,ISPEC)
     + - (BCL2XR(JC,KC)+BCL1XR(JC,KC)*OVA2XR(JC,KC))*STRYXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCXR.EQ.NSBCW3)THEN

C       WALL BOUNDARY CONDITION No 3
C       SIMPLIFIED NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X,L5X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = -HALF*ACOUXR(JC,KC)*(BCPXXR(JC,KC)-FORNOW)
            BCL5XR(JC,KC) =  HALF*ACOUXR(JC,KC)*(BCPXXR(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5X UNCHANGED
            BCL1XR(JC,KC) = BCL5XR(JC,KC) - BCL1XR(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)

            ERHS(ISTOL,JC,KC) = ERHS(ISTOL,JC,KC)
     +                - BCL1XR(JC,KC)*(OVA2XR(JC,KC)*STREXR(JC,KC)
     +                               + OVGMXR(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              YRHS(ISTOL,JC,KC,ISPEC) = YRHS(ISTOL,JC,KC,ISPEC)
     +               - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRYXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCXR.EQ.NSBCW4)THEN

C       WALL BOUNDARY CONDITION No 4
C       SIMPLIFIED NO-SLIP WALL - ISOTHERMAL

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       CONSTANT TEMPERATURE IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X,L5X
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDXR(JC,KC)*ACOUXR(JC,KC)*BCUXXR(JC,KC)
            BCL1XR(JC,KC) = -HALF*ACOUXR(JC,KC)*(BCPXXR(JC,KC)-FORNOW)
            BCL5XR(JC,KC) =  HALF*ACOUXR(JC,KC)*(BCPXXR(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5X UNCHANGED
            BCL1XR(JC,KC) = BCL5XR(JC,KC) - BCL1XR(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXRZL,KBXRZR
          DO JC = JBXRYL,JBXRYR

            DRHS(ISTOL,JC,KC) = DRHS(ISTOL,JC,KC)
     +                        - BCL1XR(JC,KC)*OVA2XR(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXRZL,KBXRZR
            DO JC = JBXRYL,JBXRYR

              YRHS(ISTOL,JC,KC,ISPEC) = YRHS(ISTOL,JC,KC,ISPEC)
     +               - BCL1XR(JC,KC)*OVA2XR(JC,KC)*STRYXR(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================


      RETURN
      END
