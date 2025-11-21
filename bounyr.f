      SUBROUTINE BOUNYR 
 
C     *************************************************************************
C
C     BOUNYR
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     05-OCT-2022:  CREATED
C     03-JUL-2023:  RSC ADD SIMPLIFIED WALL TREATMENT
C     07-JUL-2023:  RSC BUG FIX BC EDGE AND CORNER TREATMENT
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     COMPUTES CHARACTERISTIC BOUNDARY CONDITIONS FOR ALL PDES
C     Y-DIRECTION RIGHT-HAND END
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     =========================================================================

C     STR ARRAYS CONTAIN STORED VALUES
C     STRUYR = PRIMITIVE U-VELOCITY COMPONENT
C     STRVYR = PRIMITIVE V-VELOCITY COMPONENT
C     STRWYR = PRIMITIVE W-VELOCITY COMPONENT
C     STRPYR = PRESSURE
C     STRDYR = DENSITY
C     STRTYR = TEMPERATURE
C     STREYR = INTERNAL ENERGY
C     STRGYR = MIXTURE CP
C     STRRYR = MIXTURE SPECIFIC GAS CONSTANT
C     STRYYR(ISPEC) = SPECIES MASS FRACTION
C     RATEYR(ISPEC) = SPECIES REACTION RATE
C     STRHYR(ISPEC) = SPECIES ENTHALPY

C     BC ARRAYS CONTAIN FIRST DERIVATIVES
C     BCUXYR = DUDX, BCUYYR = DUDY, BCUZYR = DUDZ
C     BCVXYR = DVDX, BCVYYR = DVDY, BCVZYR = DVDZ
C     BCWXYR = DWDX, BCWYYR = DWDY, BCWZYR = DWDZ
C     BCPXYR = DPDX, BCPYYR = DPDY, BCPZYR = DPDZ
C     BCTXYR = DTDX, BCTYYR = DTDY, BCTZYR = DTDZ
C     BCDXYR = DRHODX, BCDYYR = DRHODY, BCDZYR = DRHODZ
C     BCYXYR(ISPEC) = DYDX, BCYYYR(ISPEC) = DYDY, BCYZYR(ISPEC) = DYDZ

C     =======================================================================


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TRANT1
      DOUBLE PRECISION TRANTA,TRANTB,TRANTC
      DOUBLE PRECISION ALPHAT,OMALPH
      DOUBLE PRECISION FORNOW
      INTEGER IC,KC
      INTEGER ISPEC


C     BEGIN
C     =====

C     REDUCED SPECIES ENTHALPY
C     ------------------------
      DO ISPEC = 1,NSPEC

        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            STRHYR(IC,KC,ISPEC) = STRHYR(IC,KC,ISPEC)
     +       - STRGYR(IC,KC)*STRTYR(IC,KC)*RGSPEC(ISPEC)/STRRYR(IC,KC)

          ENDDO
        ENDDO

      ENDDO

C     REDUCED INTERNAL ENERGY
C     -----------------------
C     GAMMA, GAMMA-1, 1/(GAMMA-1)
      DO KC = KBYRZL,KBYRZR
        DO IC = IBXLYR,IBXRYR

          GAM1YR(IC,KC) = STRGYR(IC,KC) - STRRYR(IC,KC)
          STREYR(IC,KC) = STREYR(IC,KC) - GAM1YR(IC,KC)*STRTYR(IC,KC)

          GAM1YR(IC,KC) = STRRYR(IC,KC)/GAM1YR(IC,KC)
          OVGMYR(IC,KC) = ONE/GAM1YR(IC,KC)
          GAMMYR(IC,KC) = ONE + GAM1YR(IC,KC)

        ENDDO
      ENDDO

C     SPEED OF SOUND
C     --------------
      DO KC = KBYRZL,KBYRZR
        DO IC = IBXLYR,IBXRYR

          FORNOW = STRGYR(IC,KC)*GAM1YR(IC,KC)*STRTYR(IC,KC)
          ACOUYR(IC,KC) = SQRT(FORNOW)
          OVA2YR(IC,KC) = ONE/FORNOW

        ENDDO
      ENDDO

C     =========================================================================

C     OUTFLOW BOUNDARY CONDITIONS
C     ---------------------------

      IF(NSBCYR.EQ.NSBCO1)THEN

C       OUTFLOW BC No 1
C       SUBSONIC NON-REFLECTING OUTFLOW
C       WITH OPTION TO SET PRESSURE AT INFINITY

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SORPYR(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              SORPYR(IC,KC) = SORPYR(IC,KC)
     +      + STRHYR(IC,KC,ISPEC)*RATEYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SORPYR(IC,KC) = -SORPYR(IC,KC)*GAM1YR(IC,KC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHYR
        ALPHAT = ONE - OMALPH

C       SPECIFY L1Y AS REQUIRED
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

C           OLD VALUE OF L1Y
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = HALF*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)-FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRUYR(IC,KC)*BCPXYR(IC,KC)
     +             + STRWYR(IC,KC)*BCPZYR(IC,KC)
            TRANTB = BCUXYR(IC,KC) + BCWZYR(IC,KC)
            TRANTB = GAMMYR(IC,KC)*STRPYR(IC,KC)*TRANTB
            TRANTC = STRUYR(IC,KC)*BCVXYR(IC,KC)
     +             + STRWYR(IC,KC)*BCVZYR(IC,KC)
            TRANTC = STRDYR(IC,KC)*ACOUYR(IC,KC)*TRANTC
            TRANT1 = HALF*(TRANTA + TRANTB - TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L1Y
            BCL1YR(IC,KC)= HALF*SORPYR(IC,KC)
     +                   + COBCYR*ACOUYR(IC,KC)*(STRPYR(IC,KC)-PINFYR)
     +                   - OMALPH*TRANT1
     +                   - BCL1YR(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)

            URHS(IC,JSTOL,KC) = URHS(IC,JSTOL,KC)
     +                 - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRUYR(IC,KC)

            VRHS(IC,JSTOL,KC) = VRHS(IC,JSTOL,KC)
     +    - BCL1YR(IC,KC)*OVA2YR(IC,KC)*(STRVYR(IC,KC)-ACOUYR(IC,KC))

            WRHS(IC,JSTOL,KC) = WRHS(IC,JSTOL,KC)
     +                 - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRWYR(IC,KC)

            ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +             - BCL1YR(IC,KC)*(OVA2YR(IC,KC)*STREYR(IC,KC)
     +                        - STRVYR(IC,KC)/ACOUYR(IC,KC)
     +                        + OVGMYR(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              YRHS(IC,JSTOL,KC,ISPEC) = YRHS(IC,JSTOL,KC,ISPEC)
     +               - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRYYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     INFLOW BOUNDARY CONDITIONS
C     --------------------------

      IF(NSBCYR.EQ.NSBCI1)THEN

C       INFLOW BC No 1
C       SUBSONIC NON-REFLECTING LAMINAR INFLOW

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SORPYR(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              SORPYR(IC,KC) = SORPYR(IC,KC)
     +      + STRHYR(IC,KC,ISPEC)*RATEYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SORPYR(IC,KC) = -SORPYR(IC,KC)*GAM1YR(IC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Y-L4Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = HALF*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)-FORNOW)
            BCL2YR(IC,KC) = STRVYR(IC,KC)
     +                     *(BCDYYR(IC,KC)-BCPYYR(IC,KC)*OVA2YR(IC,KC))
            BCL3YR(IC,KC) = STRVYR(IC,KC)*BCUYYR(IC,KC)
            BCL4YR(IC,KC) = STRVYR(IC,KC)*BCWYYR(IC,KC)

C           SUBTRACT FROM NEW VALUE OF L's (=0 FOR L2Y-L4Y)
C           L5Y UNCHANGED
            BCL1YR(IC,KC) = HALF*SORPYR(IC,KC)
     +                    + COBCYR*ACOUYR(IC,KC)*(STRPYR(IC,KC)-PINFYR)
     +                    - BCL1YR(IC,KC)
            BCL2YR(IC,KC) = -BCL2YR(IC,KC)
            BCL3YR(IC,KC) = -BCL3YR(IC,KC)
            BCL4YR(IC,KC) = -BCL4YR(IC,KC)

          ENDDO
        ENDDO

C       LYY
        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

C             OLD VALUE OF L's
              BCLYYR(IC,KC,ISPEC) = STRVYR(IC,KC)*BCYYYR(IC,KC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's (=0 FOR LYY)
              BCLYYR(IC,KC,ISPEC) = RATEYR(IC,KC,ISPEC)/STRDYR(IC,KC)
     +                            - BCLYYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)
     +                        - BCL2YR(IC,KC)

            URHS(IC,JSTOL,KC) = URHS(IC,JSTOL,KC)
     +                    - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRUYR(IC,KC)
     +                        - BCL2YR(IC,KC)*STRUYR(IC,KC)
     +                        - BCL3YR(IC,KC)*STRDYR(IC,KC)

            VRHS(IC,JSTOL,KC) = VRHS(IC,JSTOL,KC)
     +      - BCL1YR(IC,KC)*OVA2YR(IC,KC)*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                        - BCL2YR(IC,KC)*STRVYR(IC,KC)

            WRHS(IC,JSTOL,KC) = WRHS(IC,JSTOL,KC)
     +                    - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRWYR(IC,KC)
     +                        - BCL2YR(IC,KC)*STRWYR(IC,KC)
     +                        - BCL4YR(IC,KC)*STRDYR(IC,KC)

            ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +                    - BCL1YR(IC,KC)*(OVA2YR(IC,KC)*STREYR(IC,KC)
     +                                   + STRVYR(IC,KC)/ACOUYR(IC,KC)
     +                                   + OVGMYR(IC,KC))
     +                        - BCL2YR(IC,KC)*STREYR(IC,KC)
     +                    - BCL3YR(IC,KC)*STRDYR(IC,KC)*STRUYR(IC,KC)
     +                    - BCL4YR(IC,KC)*STRDYR(IC,KC)*STRWYR(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              FORNOW = BCLYYR(IC,KC,ISPEC)*STRDYR(IC,KC)

              ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +                          - FORNOW*STRHYR(IC,KC,ISPEC)

              YRHS(IC,JSTOL,KC,ISPEC) = YRHS(IC,JSTOL,KC,ISPEC)
     + - (BCL2YR(IC,KC)+BCL1YR(IC,KC)*OVA2YR(IC,KC))*STRYYR(IC,KC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

      IF(NSBCYR.EQ.NSBCI2)THEN

C       INFLOW BOUNDARY CONDITION No 2
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE

C       VELOCITY, TEMPERATURE AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SYDTYR(IC,KC) = ZERO
            SORPYR(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              SYDTYR(IC,KC) = SYDTYR(IC,KC)
     +                      + DYDTYR(IC,KC,ISPEC)*RGSPEC(ISPEC)
              SORPYR(IC,KC) = SORPYR(IC,KC)
     +                      + STRHYR(IC,KC,ISPEC)*RATEYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SYDTYR(IC,KC) = SYDTYR(IC,KC)/STRRYR(IC,KC)
            SORPYR(IC,KC) = -SORPYR(IC,KC)*GAM1YR(IC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Y,L2Y,L5Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = HALF*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)-FORNOW)
            BCL2YR(IC,KC) = STRVYR(IC,KC)
     +                     *(BCDYYR(IC,KC)-BCPYYR(IC,KC)*OVA2YR(IC,KC))
            BCL5YR(IC,KC) = HALF*(STRVYR(IC,KC)+ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Y UNCHANGED
            BCL1YR(IC,KC) = BCL5YR(IC,KC)
     +                    + STRDYR(IC,KC)*ACOUYR(IC,KC)*DVDTYR(IC,KC)
     +                    - BCL1YR(IC,KC)
            BCL2YR(IC,KC) = GAM1YR(IC,KC)*OVA2YR(IC,KC)
     +                     *(BCL1YR(IC,KC)+BCL5YR(IC,KC))
     +                    + STRDYR(IC,KC)*(DTDTYR(IC,KC)/STRTYR(IC,KC)
     +                    - SORPYR(IC,KC)/STRPYR(IC,KC)
     +                    + SYDTYR(IC,KC))
     +                    - BCL2YR(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)
     +                        - BCL2YR(IC,KC)

          ENDDO
        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCYR.EQ.NSBCI3)THEN

C       INFLOW BOUNDARY CONDITION No 3
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY

C       VELOCITY, DENSITY AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y-L5Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = HALF*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)-FORNOW)
            BCL2YR(IC,KC) = STRVYR(IC,KC)
     +                     *(BCDYYR(IC,KC)-BCPYYR(IC,KC)*OVA2YR(IC,KC))
            BCL3YR(IC,KC) = STRVYR(IC,KC)*BCUYYR(IC,KC)
            BCL4YR(IC,KC) = STRVYR(IC,KC)*BCWYYR(IC,KC)
            BCL5YR(IC,KC) = HALF*(STRVYR(IC,KC)+ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Y UNCHANGED
            FORNOW = BCL5YR(IC,KC)
     +             + STRDYR(IC,KC)*ACOUYR(IC,KC)*DVDTYR(IC,KC)
            BCL1YR(IC,KC) = FORNOW - BCL1YR(IC,KC)
            BCL2YR(IC,KC) = -DDDTYR(IC,KC)
     +                    - OVA2YR(IC,KC)*(BCL1YR(IC,KC)+FORNOW)
     +                    - BCL2YR(IC,KC)
            BCL3YR(IC,KC) = -DUDTYR(IC,KC) - BCL3YR(IC,KC)
            BCL4YR(IC,KC) = -DWDTYR(IC,KC) - BCL4YR(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +                - BCL1YR(IC,KC)*(OVA2YR(IC,KC)*STREYR(IC,KC)
     +                               + STRVYR(IC,KC)/ACOUYR(IC,KC)
     +                               + OVGMYR(IC,KC))
     +                        - BCL2YR(IC,KC)*STREYR(IC,KC)
     +                - BCL3YR(IC,KC)*STRDYR(IC,KC)*STRUYR(IC,KC)
     +                - BCL4YR(IC,KC)*STRDYR(IC,KC)*STRWYR(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              BCLYYR(IC,KC,ISPEC) = RATEYR(IC,KC,ISPEC)/STRDYR(IC,KC)
     +                            - DYDTYR(IC,KC,ISPEC)
     +                            - STRVYR(IC,KC)*BCYYYR(IC,KC,ISPEC)

              ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +        - BCLYYR(IC,KC,ISPEC)*STRDYR(IC,KC)*STRHYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     WALL BOUNDARY CONDITIONS
C     ------------------------

      IF(NSBCYR.EQ.NSBCW1)THEN

C       WALL BOUNDARY CONDITION No 1
C       NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y,L3Y-L5Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = HALF*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)-FORNOW)
            BCL3YR(IC,KC) = STRVYR(IC,KC)*BCUYYR(IC,KC)
            BCL4YR(IC,KC) = STRVYR(IC,KC)*BCWYYR(IC,KC)
            BCL5YR(IC,KC) = HALF*(STRVYR(IC,KC)+ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L2Y,L5Y UNCHANGED
            BCL1YR(IC,KC) = BCL5YR(IC,KC)
     +                    + STRDYR(IC,KC)*ACOUYR(IC,KC)*DVDTYR(IC,KC)
     +                    - BCL1YR(IC,KC)
            BCL3YR(IC,KC) = -DUDTYR(IC,KC) - BCL3YR(IC,KC)
            BCL4YR(IC,KC) = -DWDTYR(IC,KC) - BCL4YR(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)

            ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +                - BCL1YR(IC,KC)*(OVA2YR(IC,KC)*STREYR(IC,KC)
     +                               + STRVYR(IC,KC)/ACOUYR(IC,KC)
     +                               + OVGMYR(IC,KC))
     +                - BCL3YR(IC,KC)*STRDYR(IC,KC)*STRUYR(IC,KC)
     +                - BCL4YR(IC,KC)*STRDYR(IC,KC)*STRWYR(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              YRHS(IC,JSTOL,KC,ISPEC) = YRHS(IC,JSTOL,KC,ISPEC)
     +               - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRYYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCYR.EQ.NSBCW2)THEN

C       WALL BOUNDARY CONDITION No 2
C       NO-SLIP WALL - ISOTHERMAL

C       VELOCITY AND TEMPERATURE IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SORPYR(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              SORPYR(IC,KC) = SORPYR(IC,KC)
     +                      + STRHYR(IC,KC,ISPEC)*RATEYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            SORPYR(IC,KC) = -SORPYR(IC,KC)*GAM1YR(IC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Y-L5Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = HALF*(STRVYR(IC,KC)-ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)-FORNOW)
            BCL2YR(IC,KC) = STRVYR(IC,KC)
     +                     *(BCDYYR(IC,KC)-BCPYYR(IC,KC)*OVA2YR(IC,KC))
            BCL3YR(IC,KC) = STRVYR(IC,KC)*BCUYYR(IC,KC)
            BCL4YR(IC,KC) = STRVYR(IC,KC)*BCWYYR(IC,KC)
            BCL5YR(IC,KC) = HALF*(STRVYR(IC,KC)+ACOUYR(IC,KC))
     +                     *(BCPYYR(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Y UNCHANGED
            BCL1YR(IC,KC) = BCL5YR(IC,KC)
     +                    + STRDYR(IC,KC)*ACOUYR(IC,KC)*DVDTYR(IC,KC)
     +                    - BCL1YR(IC,KC)
            BCL3YR(IC,KC) = -DUDTYR(IC,KC) - BCL3YR(IC,KC)
            BCL4YR(IC,KC) = -DWDTYR(IC,KC) - BCL4YR(IC,KC)
            BCL2YR(IC,KC) = GAM1YR(IC,KC)*OVA2YR(IC,KC)
     +                     *(BCL1YR(IC,KC)+BCL5YR(IC,KC))
     +                    + STRDYR(IC,KC)*(DTDTYR(IC,KC)/STRTYR(IC,KC)
     +                    - SORPYR(IC,KC)/STRPYR(IC,KC))
     +                    - BCL2YR(IC,KC)

          ENDDO
        ENDDO

C       LYY
        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

C             OLD VALUE OF LYY
              BCLYYR(IC,KC,ISPEC) = STRVYR(IC,KC)*BCYYYR(IC,KC,ISPEC)

C             UPDATE L2Y
              BCL2YR(IC,KC) = BCL2YR(IC,KC)
     +                      + (RATEYR(IC,KC,ISPEC)
     +                       - STRDYR(IC,KC)*BCLYYR(IC,KC,ISPEC))
     +                        *RGSPEC(ISPEC)/STRRYR(IC,KC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)
     +                        - BCL2YR(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              YRHS(IC,JSTOL,KC,ISPEC) = YRHS(IC,JSTOL,KC,ISPEC)
     + - (BCL2YR(IC,KC)+BCL1YR(IC,KC)*OVA2YR(IC,KC))*STRYYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCYR.EQ.NSBCW3)THEN

C       WALL BOUNDARY CONDITION No 3
C       SIMPLIFIED NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y,L5Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = -HALF*ACOUYR(IC,KC)*(BCPYYR(IC,KC)-FORNOW)
            BCL5YR(IC,KC) =  HALF*ACOUYR(IC,KC)*(BCPYYR(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Y UNCHANGED
            BCL1YR(IC,KC) = BCL5YR(IC,KC) - BCL1YR(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)

            ERHS(IC,JSTOL,KC) = ERHS(IC,JSTOL,KC)
     +                - BCL1YR(IC,KC)*(OVA2YR(IC,KC)*STREYR(IC,KC)
     +                               + OVGMYR(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              YRHS(IC,JSTOL,KC,ISPEC) = YRHS(IC,JSTOL,KC,ISPEC)
     +               - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRYYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCYR.EQ.NSBCW4)THEN

C       WALL BOUNDARY CONDITION No 4
C       SIMPLIFIED NO-SLIP WALL - ISOTHERMAL

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       CONSTANT TEMPERATURE IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y,L5Y
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR
         
C           OLD VALUE OF L's
            FORNOW = STRDYR(IC,KC)*ACOUYR(IC,KC)*BCVYYR(IC,KC)
            BCL1YR(IC,KC) = -HALF*ACOUYR(IC,KC)*(BCPYYR(IC,KC)-FORNOW)
            BCL5YR(IC,KC) =  HALF*ACOUYR(IC,KC)*(BCPYYR(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Y UNCHANGED
            BCL1YR(IC,KC) = BCL5YR(IC,KC) - BCL1YR(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYRZL,KBYRZR
          DO IC = IBXLYR,IBXRYR

            DRHS(IC,JSTOL,KC) = DRHS(IC,JSTOL,KC)
     +                        - BCL1YR(IC,KC)*OVA2YR(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYRZL,KBYRZR
            DO IC = IBXLYR,IBXRYR

              YRHS(IC,JSTOL,KC,ISPEC) = YRHS(IC,JSTOL,KC,ISPEC)
     +               - BCL1YR(IC,KC)*OVA2YR(IC,KC)*STRYYR(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================


      RETURN
      END
