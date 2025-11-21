      SUBROUTINE BOUNYL 
 
C     *************************************************************************
C
C     BOUNYL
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
C     Y-DIRECTION LEFT-HAND END
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     =========================================================================

C     STR ARRAYS CONTAIN STORED VALUES
C     STRUYL = PRIMITIVE U-VELOCITY COMPONENT
C     STRVYL = PRIMITIVE V-VELOCITY COMPONENT
C     STRWYL = PRIMITIVE W-VELOCITY COMPONENT
C     STRPYL = PRESSURE
C     STRDYL = DENSITY
C     STRTYL = TEMPERATURE
C     STREYL = INTERNAL ENERGY
C     STRGYL = MIXTURE CP
C     STRRYL = MIXTURE SPECIFIC GAS CONSTANT
C     STRYYL(ISPEC) = SPECIES MASS FRACTION
C     RATEYL(ISPEC) = SPECIES REACTION RATE
C     STRHYL(ISPEC) = SPECIES ENTHALPY

C     BC ARRAYS CONTAIN FIRST DERIVATIVES
C     BCUXYL = DUDX, BCUYYL = DUDY, BCUZYL = DUDZ
C     BCVXYL = DVDX, BCVYYL = DVDY, BCVZYL = DVDZ
C     BCWXYL = DWDX, BCWYYL = DWDY, BCWZYL = DWDZ
C     BCPXYL = DPDX, BCPYYL = DPDY, BCPZYL = DPDZ
C     BCTXYL = DTDX, BCTYYL = DTDY, BCTZYL = DTDZ
C     BCDXYL = DRHODX, BCDYYL = DRHODY, BCDZYL = DRHODZ
C     BCYXYL(ISPEC) = DYDX, BCYYYL(ISPEC), = DYDY, BCYZYL(ISPEC) = DYDZ

C     =========================================================================


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TRANT5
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

        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            STRHYL(IC,KC,ISPEC) = STRHYL(IC,KC,ISPEC)
     +       - STRGYL(IC,KC)*STRTYL(IC,KC)*RGSPEC(ISPEC)/STRRYL(IC,KC)

          ENDDO
        ENDDO

      ENDDO

C     REDUCED INTERNAL ENERGY
C     -----------------------
C     GAMMA, GAMMA-1, 1/(GAMMA-1)
      DO KC = KBYLZL,KBYLZR
        DO IC = IBXLYL,IBXRYL

          GAM1YL(IC,KC) = STRGYL(IC,KC) - STRRYL(IC,KC)
          STREYL(IC,KC) = STREYL(IC,KC) - GAM1YL(IC,KC)*STRTYL(IC,KC)

          GAM1YL(IC,KC) = STRRYL(IC,KC)/GAM1YL(IC,KC)
          OVGMYL(IC,KC) = ONE/GAM1YL(IC,KC)
          GAMMYL(IC,KC) = ONE + GAM1YL(IC,KC)

        ENDDO
      ENDDO

C     SPEED OF SOUND
C     --------------
      DO KC = KBYLZL,KBYLZR
        DO IC = IBXLYL,IBXRYL

          FORNOW = STRGYL(IC,KC)*GAM1YL(IC,KC)*STRTYL(IC,KC)
          ACOUYL(IC,KC) = SQRT(FORNOW)
          OVA2YL(IC,KC) = ONE/FORNOW

        ENDDO
      ENDDO

C     =========================================================================

C     OUTFLOW BOUNDARY CONDITIONS
C     ---------------------------

      IF(NSBCYL.EQ.NSBCO1)THEN

C       OUTFLOW BC No 1
C       SUBSONIC NON-REFLECTING OUTFLOW
C       WITH OPTION TO SET PRESSURE AT INFINITY

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SORPYL(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1, NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              SORPYL(IC,KC) = SORPYL(IC,KC)
     +      + STRHYL(IC,KC,ISPEC)*RATEYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SORPYL(IC,KC) = -SORPYL(IC,KC)*GAM1YL(IC,KC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHYL
        ALPHAT = ONE - OMALPH

C       SPECIFY L5Y AS REQUIRED
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

C           OLD VALUE OF L5Y
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL5YL(IC,KC) = HALF*(STRVYL(IC,KC)+ACOUYL(IC,KC))
     +                     *(BCPYYL(IC,KC)+FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRUYL(IC,KC)*BCPXYL(IC,KC)
     +             + STRWYL(IC,KC)*BCPZYL(IC,KC)
            TRANTB = BCUXYL(IC,KC) + BCWZYL(IC,KC)
            TRANTB = GAMMYL(IC,KC)*STRPYL(IC,KC)*TRANTB
            TRANTC = STRUYL(IC,KC)*BCVXYL(IC,KC)
     +             + STRWYL(IC,KC)*BCVZYL(IC,KC)
            TRANTC = STRDYL(IC,KC)*ACOUYL(IC,KC)*TRANTC
            TRANT5 = HALF*(TRANTA + TRANTB + TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L5Y
            BCL5YL(IC,KC)= HALF*SORPYL(IC,KC)
     +                   + COBCYL*ACOUYL(IC,KC)*(STRPYL(IC,KC)-PINFYL)
     +                   - OMALPH*TRANT5
     +                   - BCL5YL(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

            URHS(IC,JSTAL,KC) = URHS(IC,JSTAL,KC)
     +                    - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRUYL(IC,KC)

            VRHS(IC,JSTAL,KC) = VRHS(IC,JSTAL,KC)
     +    - BCL5YL(IC,KC)*OVA2YL(IC,KC)*(STRVYL(IC,KC)+ACOUYL(IC,KC))

            WRHS(IC,JSTAL,KC) = WRHS(IC,JSTAL,KC)
     +                    - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRWYL(IC,KC)

            ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +             - BCL5YL(IC,KC)*(OVA2YL(IC,KC)*STREYL(IC,KC)
     +                            + STRVYL(IC,KC)/ACOUYL(IC,KC)
     +                            + OVGMYL(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              YRHS(IC,JSTAL,KC,ISPEC) = YRHS(IC,JSTAL,KC,ISPEC)
     +               - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRYYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     INFLOW BOUNDARY CONDITIONS
C     --------------------------

      IF(NSBCYL.EQ.NSBCI1)THEN

C       INFLOW BC No 1
C       SUBSONIC NON-REFLECTING LAMINAR INFLOW

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SORPYL(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              SORPYL(IC,KC) = SORPYL(IC,KC)
     +      + STRHYL(IC,KC,ISPEC)*RATEYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SORPYL(IC,KC) = -SORPYL(IC,KC)*GAM1YL(IC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L2Y-L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL2YL(IC,KC) = STRVYL(IC,KC)
     +                     *(BCDYYL(IC,KC)-BCPYYL(IC,KC)*OVA2YL(IC,KC))
            BCL3YL(IC,KC) = STRVYL(IC,KC)*BCUYYL(IC,KC)
            BCL4YL(IC,KC) = STRVYL(IC,KC)*BCWYYL(IC,KC)
            BCL5YL(IC,KC) = HALF*(STRVYL(IC,KC)+ACOUYL(IC,KC))
     +                     *(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's (=0 FOR L2Y-L4Y)
C           L1Y UNCHANGED
            BCL2YL(IC,KC) = -BCL2YL(IC,KC)
            BCL3YL(IC,KC) = -BCL3YL(IC,KC)
            BCL4YL(IC,KC) = -BCL4YL(IC,KC)
            BCL5YL(IC,KC) = HALF*SORPYL(IC,KC)
     +                    + COBCYL*ACOUYL(IC,KC)*(STRPYL(IC,KC)-PINFYL)
     +                    - BCL5YL(IC,KC)

          ENDDO
        ENDDO

C       LYY
        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

C             OLD VALUE OF L's
              BCLYYL(IC,KC,ISPEC) = STRVYL(IC,KC)*BCYYYL(IC,KC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's (=0 FOR LYY)
              BCLYYL(IC,KC,ISPEC) = RATEYL(IC,KC,ISPEC)/STRDYL(IC,KC)
     +                            - BCLYYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

            URHS(IC,JSTAL,KC) = URHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)*STRUYL(IC,KC)
     +                        - BCL3YL(IC,KC)*STRDYL(IC,KC)
     +                    - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRUYL(IC,KC)

            VRHS(IC,JSTAL,KC) = VRHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)*STRVYL(IC,KC)
     +      - BCL5YL(IC,KC)*OVA2YL(IC,KC)*(STRVYL(IC,KC)+ACOUYL(IC,KC))

            WRHS(IC,JSTAL,KC) = WRHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)*STRWYL(IC,KC)
     +                        - BCL4YL(IC,KC)*STRDYL(IC,KC)
     +                    - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRWYL(IC,KC)

            ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)*STREYL(IC,KC)
     +                    - BCL3YL(IC,KC)*STRDYL(IC,KC)*STRUYL(IC,KC)
     +                    - BCL4YL(IC,KC)*STRDYL(IC,KC)*STRWYL(IC,KC)
     +                    - BCL5YL(IC,KC)*(OVA2YL(IC,KC)*STREYL(IC,KC)
     +                                   + STRVYL(IC,KC)/ACOUYL(IC,KC)
     +                                   + OVGMYL(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              FORNOW = BCLYYL(IC,KC,ISPEC)*STRDYL(IC,KC)

              ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +                          - FORNOW*STRHYL(IC,KC,ISPEC)

              YRHS(IC,JSTAL,KC,ISPEC) = YRHS(IC,JSTAL,KC,ISPEC)
     + - (BCL2YL(IC,KC)+BCL5YL(IC,KC)*OVA2YL(IC,KC))*STRYYL(IC,KC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

      IF(NSBCYL.EQ.NSBCI2)THEN

C       INFLOW BOUNDARY CONDITION No 2
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE

C       VELOCITY, TEMPERATURE AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SYDTYL(IC,KC) = ZERO
            SORPYL(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              SYDTYL(IC,KC) = SYDTYL(IC,KC)
     +                      + DYDTYL(IC,KC,ISPEC)*RGSPEC(ISPEC)
              SORPYL(IC,KC) = SORPYL(IC,KC)
     +                      + STRHYL(IC,KC,ISPEC)*RATEYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SYDTYL(IC,KC) = SYDTYL(IC,KC)/STRRYL(IC,KC)
            SORPYL(IC,KC) = -SORPYL(IC,KC)*GAM1YL(IC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Y,L2Y,L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL
         
C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL1YL(IC,KC) = HALF*(STRVYL(IC,KC)-ACOUYL(IC,KC))
     +                          *(BCPYYL(IC,KC)-FORNOW)
            BCL2YL(IC,KC) = STRVYL(IC,KC)
     +                     *(BCDYYL(IC,KC)-BCPYYL(IC,KC)*OVA2YL(IC,KC))
            BCL5YL(IC,KC) = HALF*(STRVYL(IC,KC)+ACOUYL(IC,KC))
     +                          *(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            BCL5YL(IC,KC) = BCL1YL(IC,KC)
     +                    - STRDYL(IC,KC)*ACOUYL(IC,KC)*DVDTYL(IC,KC)
     +                    - BCL5YL(IC,KC)
            BCL2YL(IC,KC) = GAM1YL(IC,KC)*OVA2YL(IC,KC)
     +                     *(BCL1YL(IC,KC)+BCL5YL(IC,KC))
     +                    + STRDYL(IC,KC)*(DTDTYL(IC,KC)/STRTYL(IC,KC)
     +                                   - SORPYL(IC,KC)/STRPYL(IC,KC)
     +                                   + SYDTYL(IC,KC))
     +                    - BCL2YL(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

          ENDDO
        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCYL.EQ.NSBCI3)THEN

C       INFLOW BOUNDARY CONDITION No 3
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY

C       VELOCITY, DENSITY AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y-L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL
         
C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL1YL(IC,KC) = HALF*(STRVYL(IC,KC)-ACOUYL(IC,KC))
     +                     *(BCPYYL(IC,KC)-FORNOW)
            BCL2YL(IC,KC) = STRVYL(IC,KC)
     +                     *(BCDYYL(IC,KC)-BCPYYL(IC,KC)*OVA2YL(IC,KC))
            BCL3YL(IC,KC) = STRVYL(IC,KC)*BCUYYL(IC,KC)
            BCL4YL(IC,KC) = STRVYL(IC,KC)*BCWYYL(IC,KC)
            BCL5YL(IC,KC) = HALF*(STRVYL(IC,KC)+ACOUYL(IC,KC))
     +                     *(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            FORNOW = BCL1YL(IC,KC)
     +             - STRDYL(IC,KC)*ACOUYL(IC,KC)*DVDTYL(IC,KC)
            BCL2YL(IC,KC) = -DDDTYL(IC,KC)
     +                    - OVA2YL(IC,KC)*(BCL1YL(IC,KC)+FORNOW)
     +                    - BCL2YL(IC,KC)
            BCL3YL(IC,KC) = -DUDTYL(IC,KC) - BCL3YL(IC,KC)
            BCL4YL(IC,KC) = -DWDTYL(IC,KC) - BCL4YL(IC,KC)
            BCL5YL(IC,KC) = FORNOW - BCL5YL(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)*STREYL(IC,KC)
     +                - BCL3YL(IC,KC)*STRDYL(IC,KC)*STRUYL(IC,KC)
     +                - BCL4YL(IC,KC)*STRDYL(IC,KC)*STRWYL(IC,KC)
     +                - BCL5YL(IC,KC)*(OVA2YL(IC,KC)*STREYL(IC,KC)
     +                               + STRVYL(IC,KC)/ACOUYL(IC,KC)
     +                               + OVGMYL(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              BCLYYL(IC,KC,ISPEC) = RATEYL(IC,KC,ISPEC)/STRDYL(IC,KC)
     +                            - DYDTYL(IC,KC,ISPEC)
     +                            - STRVYL(IC,KC)*BCYYYL(IC,KC,ISPEC)

              ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +        - BCLYYL(IC,KC,ISPEC)*STRDYL(IC,KC)*STRHYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     WALL BOUNDARY CONDITIONS
C     ------------------------

      IF(NSBCYL.EQ.NSBCW1)THEN

C       WALL BOUNDARY CONDITION No 1
C       NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y,L3Y-L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL
         
C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL1YL(IC,KC) = HALF*(STRVYL(IC,KC)-ACOUYL(IC,KC))
     +                          *(BCPYYL(IC,KC)-FORNOW)
            BCL3YL(IC,KC) = STRVYL(IC,KC)*BCUYYL(IC,KC)
            BCL4YL(IC,KC) = STRVYL(IC,KC)*BCWYYL(IC,KC)
            BCL5YL(IC,KC) = HALF*(STRVYL(IC,KC)+ACOUYL(IC,KC))
     +                          *(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y,L2Y UNCHANGED
            BCL3YL(IC,KC) = -DUDTYL(IC,KC) - BCL3YL(IC,KC)
            BCL4YL(IC,KC) = -DWDTYL(IC,KC) - BCL4YL(IC,KC)
            BCL5YL(IC,KC) = BCL1YL(IC,KC)
     +                    - STRDYL(IC,KC)*ACOUYL(IC,KC)*DVDTYL(IC,KC)
     +                    - BCL5YL(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

            ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +                - BCL3YL(IC,KC)*STRDYL(IC,KC)*STRUYL(IC,KC)
     +                - BCL4YL(IC,KC)*STRDYL(IC,KC)*STRWYL(IC,KC)
     +                - BCL5YL(IC,KC)*(OVA2YL(IC,KC)*STREYL(IC,KC)
     +                               + STRVYL(IC,KC)/ACOUYL(IC,KC)
     +                               + OVGMYL(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              YRHS(IC,JSTAL,KC,ISPEC) = YRHS(IC,JSTAL,KC,ISPEC)
     +               - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRYYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  


C     =========================================================================

      IF(NSBCYL.EQ.NSBCW2)THEN

C       WALL BOUNDARY CONDITION No 2
C       NO-SLIP WALL - ISOTHERMAL

C       VELOCITY AND TEMPERATURE IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SORPYL(IC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              SORPYL(IC,KC) = SORPYL(IC,KC)
     +                      + STRHYL(IC,KC,ISPEC)*RATEYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            SORPYL(IC,KC) = -SORPYL(IC,KC)*GAM1YL(IC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Y-L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL
         
C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL1YL(IC,KC) = HALF*(STRVYL(IC,KC)-ACOUYL(IC,KC))
     +                     *(BCPYYL(IC,KC)-FORNOW)
            BCL2YL(IC,KC) = STRVYL(IC,KC)
     +                     *(BCDYYL(IC,KC)-BCPYYL(IC,KC)*OVA2YL(IC,KC))
            BCL3YL(IC,KC) = STRVYL(IC,KC)*BCUYYL(IC,KC)
            BCL4YL(IC,KC) = STRVYL(IC,KC)*BCWYYL(IC,KC)
            BCL5YL(IC,KC) = HALF*(STRVYL(IC,KC)+ACOUYL(IC,KC))
     +                     *(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            BCL3YL(IC,KC) = -DUDTYL(IC,KC) - BCL3YL(IC,KC)
            BCL4YL(IC,KC) = -DWDTYL(IC,KC) - BCL4YL(IC,KC)
            BCL5YL(IC,KC) = BCL1YL(IC,KC)
     +                    - STRDYL(IC,KC)*ACOUYL(IC,KC)*DVDTYL(IC,KC)
     +                    - BCL5YL(IC,KC)
            BCL2YL(IC,KC) = GAM1YL(IC,KC)*OVA2YL(IC,KC)
     +                     *(BCL1YL(IC,KC)+BCL5YL(IC,KC))
     +                    + STRDYL(IC,KC)*(DTDTYL(IC,KC)/STRTYL(IC,KC)
     +                                   - SORPYL(IC,KC)/STRPYL(IC,KC))
     +                    - BCL2YL(IC,KC)

          ENDDO
        ENDDO

C       LYY
        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

C             OLD VALUE OF LYY
              BCLYYL(IC,KC,ISPEC) = STRVYL(IC,KC)*BCLYYL(IC,KC,ISPEC)

C             UPDATE L2Y
              BCL2YL(IC,KC) = BCL2YL(IC,KC)
     +                      + (RATEYL(IC,KC,ISPEC)
     +                       - STRDYL(IC,KC)*BCLYYL(IC,KC,ISPEC))
     +                        *RGSPEC(ISPEC)/STRRYL(IC,KC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL2YL(IC,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              YRHS(IC,JSTAL,KC,ISPEC) = YRHS(IC,JSTAL,KC,ISPEC)
     + - (BCL2YL(IC,KC)+BCL5YL(IC,KC)*OVA2YL(IC,KC))*STRYYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCYL.EQ.NSBCW3)THEN

C       WALL BOUNDARY CONDITION No 3
C       SIMPLIFIED NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y,L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL
         
C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL1YL(IC,KC) = -HALF*ACOUYL(IC,KC)*(BCPYYL(IC,KC)-FORNOW)
            BCL5YL(IC,KC) =  HALF*ACOUYL(IC,KC)*(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            BCL5YL(IC,KC) = BCL1YL(IC,KC) - BCL5YL(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

            ERHS(IC,JSTAL,KC) = ERHS(IC,JSTAL,KC)
     +                - BCL5YL(IC,KC)*(OVA2YL(IC,KC)*STREYL(IC,KC)
     +                               + OVGMYL(IC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              YRHS(IC,JSTAL,KC,ISPEC) = YRHS(IC,JSTAL,KC,ISPEC)
     +               - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRYYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCYL.EQ.NSBCW4)THEN

C       WALL BOUNDARY CONDITION No 4
C       SIMPLIFIED NO-SLIP WALL - ISOTHERMAL

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       CONSTANT TEMPERATURE IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Y,L5Y
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL
         
C           OLD VALUE OF L's
            FORNOW = STRDYL(IC,KC)*ACOUYL(IC,KC)*BCVYYL(IC,KC)
            BCL1YL(IC,KC) = -HALF*ACOUYL(IC,KC)*(BCPYYL(IC,KC)-FORNOW)
            BCL5YL(IC,KC) =  HALF*ACOUYL(IC,KC)*(BCPYYL(IC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            BCL5YL(IC,KC) = BCL1YL(IC,KC) - BCL5YL(IC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBYLZL,KBYLZR
          DO IC = IBXLYL,IBXRYL

            DRHS(IC,JSTAL,KC) = DRHS(IC,JSTAL,KC)
     +                        - BCL5YL(IC,KC)*OVA2YL(IC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBYLZL,KBYLZR
            DO IC = IBXLYL,IBXRYL

              YRHS(IC,JSTAL,KC,ISPEC) = YRHS(IC,JSTAL,KC,ISPEC)
     +               - BCL5YL(IC,KC)*OVA2YL(IC,KC)*STRYYL(IC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================


      RETURN
      END
