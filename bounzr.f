      SUBROUTINE BOUNZR 
 
C     *************************************************************************
C
C     BOUNZR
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
C     Z-DIRECTION RIGHT-HAND END
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     =========================================================================

C     STR ARRAYS CONTAIN STORED VALUES
C     STRUZR = PRIMITIVE U-VELOCITY COMPONENT
C     STRVZR = PRIMITIVE V-VELOCITY COMPONENT
C     STRWZR = PRIMITIVE W-VELOCITY COMPONENT
C     STRPZR = PRESSURE
C     STRDZR = DENSITY
C     STRTZR = TEMPERATURE
C     STREZR = INTERNAL ENERGY
C     STRGZR = MIXTURE CP
C     STRRZR = MIXTURE SPECIFIC GAS CONSTANT
C     STRYZR(ISPEC) = SPECIES MASS FRACTION
C     RATEZR(ISPEC) = SPECIES REACTION RATE
C     STRHZR(ISPEC) = SPECIES ENTHALPY

C     BC ARRAYS CONTAIN FIRST DERIVATIVES
C     BCUXZR = DUDX, BCUYZR = DUDY, BCUZZR = DUDZ
C     BCVXZR = DVDX, BCVYZR = DVDY, BCVZZR = DVDZ
C     BCWXZR = DWDX, BCWYZR = DWDY, BCWZZR = DWDZ
C     BCPXZR = DPDX, BCPYZR = DPDY, BCPZZR = DPDZ
C     BCTXZR = DTDX, BCTYZR = DTDY, BCTZZR = DTDZ
C     BCDXZR = DRHODX, BCDYZR = DRHODY, BCDZZR = DRHODZ
C     BCYXZR(ISPEC) = DYDX, BCYYZR(ISPEC) = DYDY, BCYZZR(ISPEC) = DYDZ

C     =========================================================================


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TRANT1
      DOUBLE PRECISION TRANTA,TRANTB,TRANTC
      DOUBLE PRECISION ALPHAT,OMALPH
      DOUBLE PRECISION FORNOW
      INTEGER IC,JC
      INTEGER ISPEC


C     BEGIN
C     =====

C     REDUCED SPECIES ENTHALPY
C     ------------------------
      DO ISPEC = 1,NSPEC

        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            STRHZR(IC,JC,ISPEC) = STRHZR(IC,JC,ISPEC)
     +       - STRGZR(IC,JC)*STRTZR(IC,JC)*RGSPEC(ISPEC)/STRRZR(IC,JC)

          ENDDO
        ENDDO

      ENDDO

C     REDUCED INTERNAL ENERGY
C     -----------------------
C     GAMMA, GAMMA-1, 1/(GAMMA-1)
      DO JC = JBYLZR,JBYRZR
        DO IC = IBXLZR,IBXRZR

          GAM1ZR(IC,JC) = STRGZR(IC,JC) - STRRZR(IC,JC)
          STREZR(IC,JC) = STREZR(IC,JC) - GAM1ZR(IC,JC)*STRTZR(IC,JC)

          GAM1ZR(IC,JC) = STRRZR(IC,JC)/GAM1ZR(IC,JC)
          OVGMZR(IC,JC) = ONE/GAM1ZR(IC,JC)
          GAMMZR(IC,JC) = ONE + GAM1ZR(IC,JC)

        ENDDO
      ENDDO

C     SPEED OF SOUND
C     --------------
      DO JC = JBYLZR,JBYRZR
        DO IC = IBXLZR,IBXRZR

          FORNOW = STRGZR(IC,JC)*GAM1ZR(IC,JC)*STRTZR(IC,JC)
          ACOUZR(IC,JC) = SQRT(FORNOW)
          OVA2ZR(IC,JC) = ONE/FORNOW

        ENDDO
      ENDDO

C     =========================================================================

C     OUTFLOW BOUNDARY CONDITIONS
C     ---------------------------

      IF(NSBCZR.EQ.NSBCO1)THEN

C       OUTFLOW BC No 1
C       SUBSONIC NON-REFLECTING OUTFLOW
C       WITH OPTION TO SET PRESSURE AT INFINITY

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SORPZR(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              SORPZR(IC,JC) = SORPZR(IC,JC)
     +      + STRHZR(IC,JC,ISPEC)*RATEZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SORPZR(IC,JC) = -SORPZR(IC,JC)*GAM1ZR(IC,JC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHZR
        ALPHAT = ONE - OMALPH

C       SPECIFY L1Z AS REQUIRED
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

C           OLD VALUE OF L1Z
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = HALF*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)-FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRUZR(IC,JC)*BCPXZR(IC,JC)
     +             + STRVZR(IC,JC)*BCPYZR(IC,JC)
            TRANTB = BCUXZR(IC,JC) + BCVYZR(IC,JC)
            TRANTB = GAMMZR(IC,JC)*STRPZR(IC,JC)*TRANTB
            TRANTC = STRUZR(IC,JC)*BCWXZR(IC,JC)
     +             + STRVZR(IC,JC)*BCWYZR(IC,JC)
            TRANTC = STRDZR(IC,JC)*ACOUZR(IC,JC)*TRANTC
            TRANT1 = HALF*(TRANTA + TRANTB - TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L1Z
            BCL1ZR(IC,JC)= HALF*SORPZR(IC,JC)
     +                   + COBCZR*ACOUZR(IC,JC)*(STRPZR(IC,JC)-PINFZR)
     +                   - OMALPH*TRANT1
     +                   - BCL1ZR(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)

            URHS(IC,JC,KSTOL) = URHS(IC,JC,KSTOL)
     +                    - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRUZR(IC,JC)

            VRHS(IC,JC,KSTOL) = VRHS(IC,JC,KSTOL)
     +                    - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRVZR(IC,JC)

            WRHS(IC,JC,KSTOL) = WRHS(IC,JC,KSTOL)
     +    - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*(STRWZR(IC,JC)-ACOUZR(IC,JC))

            ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +             - BCL1ZR(IC,JC)*(OVA2ZR(IC,JC)*STREZR(IC,JC)
     +                            - STRWZR(IC,JC)/ACOUZR(IC,JC)
     +                            + OVGMZR(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              YRHS(IC,JC,KSTOL,ISPEC) = YRHS(IC,JC,KSTOL,ISPEC)
     +               - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRYZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     INFLOW BOUNDARY CONDITIONS
C     --------------------------

      IF(NSBCZR.EQ.NSBCI1)THEN

C       INFLOW BC No 1
C       SUBSONIC NON-REFLECTING LAMINAR INFLOW

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SORPZR(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              SORPZR(IC,JC) = SORPZR(IC,JC)
     +      + STRHZR(IC,JC,ISPEC)*RATEZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SORPZR(IC,JC) = -SORPZR(IC,JC)*GAM1ZR(IC,JC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Y-L4Y
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = HALF*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)-FORNOW)
            BCL2ZR(IC,JC) = STRWZR(IC,JC)
     +                     *(BCDZZR(IC,JC)-BCPZZR(IC,JC)*OVA2ZR(IC,JC))
            BCL3ZR(IC,JC) = STRWZR(IC,JC)*BCUZZR(IC,JC)
            BCL4ZR(IC,JC) = STRWZR(IC,JC)*BCVZZR(IC,JC)

C           SUBTRACT FROM NEW VALUE OF L's (=0 FOR L2Z-L4Z)
C           L5Z UNCHANGED
            BCL1ZR(IC,JC) = HALF*SORPZR(IC,JC)
     +                    + COBCZR*ACOUZR(IC,JC)*(STRPZR(IC,JC)-PINFZR)
     +                    - BCL1ZR(IC,JC)
            BCL2ZR(IC,JC) = -BCL2ZR(IC,JC)
            BCL3ZR(IC,JC) = -BCL3ZR(IC,JC)
            BCL4ZR(IC,JC) = -BCL4ZR(IC,JC)

          ENDDO
        ENDDO

C       LYZ
        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

C             OLD VALUE OF L's
              BCLYZR(IC,JC,ISPEC) = STRWZR(IC,JC)*BCYZZR(IC,JC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's (=0 FOR LYZ)
              BCLYZR(IC,JC,ISPEC) = RATEZR(IC,JC,ISPEC)/STRDZR(IC,JC)
     +                            - BCLYZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)
     +                        - BCL2ZR(IC,JC)

            URHS(IC,JC,KSTOL) = URHS(IC,JC,KSTOL)
     +                    - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRUZR(IC,JC)
     +                        - BCL2ZR(IC,JC)*STRUZR(IC,JC)
     +                        - BCL3ZR(IC,JC)*STRDZR(IC,JC)

            VRHS(IC,JC,KSTOL) = VRHS(IC,JC,KSTOL)
     +                    - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRVZR(IC,JC)
     +                        - BCL2ZR(IC,JC)*STRVZR(IC,JC)
     +                        - BCL4ZR(IC,JC)*STRDZR(IC,JC)

            WRHS(IC,JC,KSTOL) = WRHS(IC,JC,KSTOL)
     +      - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                        - BCL2ZR(IC,JC)*STRWZR(IC,JC)

            ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +                    - BCL1ZR(IC,JC)*(OVA2ZR(IC,JC)*STREZR(IC,JC)
     +                                   + STRWZR(IC,JC)/ACOUZR(IC,JC)
     +                                   + OVGMZR(IC,JC))
     +                        - BCL2ZR(IC,JC)*STREZR(IC,JC)
     +                    - BCL3ZR(IC,JC)*STRDZR(IC,JC)*STRUZR(IC,JC)
     +                    - BCL4ZR(IC,JC)*STRDZR(IC,JC)*STRVZR(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              FORNOW = BCLYZR(IC,JC,ISPEC)*STRDZR(IC,JC)

              ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +                          - FORNOW*STRHZR(IC,JC,ISPEC)

              YRHS(IC,JC,KSTOL,ISPEC) = YRHS(IC,JC,KSTOL,ISPEC)
     + - (BCL2ZR(IC,JC)+BCL5ZR(IC,JC)*OVA2ZR(IC,JC))*STRYZR(IC,JC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

      IF(NSBCZR.EQ.NSBCI2)THEN

C       INFLOW BOUNDARY CONDITION No 2
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE

C       VELOCITY, TEMPERATURE AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SYDTZR(IC,JC) = ZERO
            SORPZR(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              SYDTZR(IC,JC) = SYDTZR(IC,JC)
     +                      + DYDTZR(IC,JC,ISPEC)*RGSPEC(ISPEC)
              SORPZR(IC,JC) = SORPZR(IC,JC)
     +                      + STRHZR(IC,JC,ISPEC)*RATEZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SYDTZR(IC,JC) = SYDTZR(IC,JC)/STRRZR(IC,JC)
            SORPZR(IC,JC) = -SORPZR(IC,JC)*GAM1ZR(IC,JC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Z,L2Z,L5Z
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR
         
C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = HALF*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)-FORNOW)
            BCL2ZR(IC,JC) = STRWZR(IC,JC)
     +                     *(BCDZZR(IC,JC)-BCPZZR(IC,JC)*OVA2ZR(IC,JC))
            BCL5ZR(IC,JC) = HALF*(STRWZR(IC,JC)+ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Z UNCHANGED
            BCL1ZR(IC,JC) = BCL5ZR(IC,JC)
     +                    + STRDZR(IC,JC)*ACOUZR(IC,JC)*DWDTZR(IC,JC)
     +                    - BCL1ZR(IC,JC)
            BCL2ZR(IC,JC) = GAM1ZR(IC,JC)*OVA2ZR(IC,JC)
     +                     *(BCL1ZR(IC,JC)+BCL5ZR(IC,JC))
     +                    + STRDZR(IC,JC)*(DTDTZR(IC,JC)/STRTZR(IC,JC)
     +                                   - SORPZR(IC,JC)/STRPZR(IC,JC)
     +                                   + SYDTZR(IC,JC))
     +                    - BCL2ZR(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)
     +                        - BCL2ZR(IC,JC)

          ENDDO
        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCZR.EQ.NSBCI3)THEN

C       INFLOW BOUNDARY CONDITION No 3
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY

C       VELOCITY, DENSITY AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z-L5Z
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR
         
C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = HALF*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)-FORNOW)
            BCL2ZR(IC,JC) = STRWZR(IC,JC)
     +                     *(BCDZZR(IC,JC)-BCPZZR(IC,JC)*OVA2ZR(IC,JC))
            BCL3ZR(IC,JC) = STRWZR(IC,JC)*BCUZZR(IC,JC)
            BCL4ZR(IC,JC) = STRWZR(IC,JC)*BCVZZR(IC,JC)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Z UNCHANGED
            FORNOW = BCL5ZR(IC,JC)
     +             + STRDZR(IC,JC)*ACOUZR(IC,JC)*DWDTZR(IC,JC)
            BCL1ZR(IC,JC) = FORNOW - BCL1ZR(IC,JC)
            BCL2ZR(IC,JC) = -DDDTZR(IC,JC)
     +                    - OVA2ZR(IC,JC)*(BCL1ZR(IC,JC)+FORNOW)
     +                    - BCL2ZR(IC,JC)
            BCL3ZR(IC,JC) = -DUDTZR(IC,JC) - BCL3ZR(IC,JC)
            BCL4ZR(IC,JC) = -DVDTZR(IC,JC) - BCL4ZR(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +                - BCL1ZR(IC,JC)*(OVA2ZR(IC,JC)*STREZR(IC,JC)
     +                               + STRWZR(IC,JC)/ACOUZR(IC,JC)
     +                               + OVGMZR(IC,JC))
     +                        - BCL2ZR(IC,JC)*STREZR(IC,JC)
     +                - BCL3ZR(IC,JC)*STRDZR(IC,JC)*STRUZR(IC,JC)
     +                - BCL4ZR(IC,JC)*STRDZR(IC,JC)*STRVZR(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              BCLYZR(IC,JC,ISPEC) = RATEZR(IC,JC,ISPEC)/STRDZR(IC,JC)
     +                            - DYDTZR(IC,JC,ISPEC)
     +                            - STRWZR(IC,JC)*BCYZZR(IC,JC,ISPEC)

              ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +        - BCLYZR(IC,JC,ISPEC)*STRDZR(IC,JC)*STRHZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     WALL BOUNDARY CONDITIONS
C     ------------------------

      IF(NSBCZR.EQ.NSBCW1)THEN

C       WALL BOUNDARY CONDITION No 1
C       NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z,L3Z-L5Z
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR
         
C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = HALF*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)-FORNOW)
            BCL3ZR(IC,JC) = STRWZR(IC,JC)*BCUZZR(IC,JC)
            BCL4ZR(IC,JC) = STRWZR(IC,JC)*BCVZZR(IC,JC)
            BCL5ZR(IC,JC) = HALF*(STRWZR(IC,JC)+ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L2Z,L5Z UNCHANGED
            BCL1ZR(IC,JC) = BCL5ZR(IC,JC)
     +                    + STRDZR(IC,JC)*ACOUZR(IC,JC)*DWDTZR(IC,JC)
     +                    - BCL1ZR(IC,JC)
            BCL3ZR(IC,JC) = -DUDTZR(IC,JC) - BCL3ZR(IC,JC)
            BCL4ZR(IC,JC) = -DVDTZR(IC,JC) - BCL4ZR(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)

            ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +                - BCL1ZR(IC,JC)*(OVA2ZR(IC,JC)*STREZR(IC,JC)
     +                               + STRWZR(IC,JC)/ACOUZR(IC,JC)
     +                               + OVGMZR(IC,JC))
     +                - BCL3ZR(IC,JC)*STRDZR(IC,JC)*STRUZR(IC,JC)
     +                - BCL4ZR(IC,JC)*STRDZR(IC,JC)*STRVZR(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              YRHS(IC,JC,KSTOL,ISPEC) = YRHS(IC,JC,KSTOL,ISPEC)
     +               - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRYZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCZR.EQ.NSBCW2)THEN

C       WALL BOUNDARY CONDITION No 2
C       NO-SLIP WALL - ISOTHERMAL

C       VELOCITY AND TEMPERATURE IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SORPZR(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              SORPZR(IC,JC) = SORPZR(IC,JC)
     +                      + STRHZR(IC,JC,ISPEC)*RATEZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            SORPZR(IC,JC) = -SORPZR(IC,JC)*GAM1ZR(IC,JC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Z-L5Z
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR
         
C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = HALF*(STRWZR(IC,JC)-ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)-FORNOW)
            BCL2ZR(IC,JC) = STRWZR(IC,JC)
     +                     *(BCDZZR(IC,JC)-BCPZZR(IC,JC)*OVA2ZR(IC,JC))
            BCL3ZR(IC,JC) = STRWZR(IC,JC)*BCUZZR(IC,JC)
            BCL4ZR(IC,JC) = STRWZR(IC,JC)*BCVZZR(IC,JC)
            BCL5ZR(IC,JC) = HALF*(STRWZR(IC,JC)+ACOUZR(IC,JC))
     +                     *(BCPZZR(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Z UNCHANGED
            BCL1ZR(IC,JC) = BCL5ZR(IC,JC)
     +                    + STRDZR(IC,JC)*ACOUZR(IC,JC)*DWDTZR(IC,JC)
     +                    - BCL1ZR(IC,JC)
            BCL3ZR(IC,JC) = -DUDTZR(IC,JC) - BCL3ZR(IC,JC)
            BCL4ZR(IC,JC) = -DVDTZR(IC,JC) - BCL4ZR(IC,JC)
            BCL2ZR(IC,JC) = GAM1ZR(IC,JC)*OVA2ZR(IC,JC)
     +                     *(BCL1ZR(IC,JC)+BCL5ZR(IC,JC))
     +                    + STRDZR(IC,JC)*(DTDTZR(IC,JC)/STRTZR(IC,JC)
     +                    - SORPZR(IC,JC)/STRPZR(IC,JC))
     +                    - BCL2ZR(IC,JC)

          ENDDO
        ENDDO

C       LYZ
        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

C             OLD VALUE OF LYZ
              BCLYZR(IC,JC,ISPEC) = STRWZR(IC,JC)*BCYZZR(IC,JC,ISPEC)

C             UPDATE L2Z
              BCL2ZR(IC,JC) = BCL2ZR(IC,JC)
     +                      + (RATEZR(IC,JC,ISPEC)
     +                       - STRDZR(IC,JC)*BCLYZR(IC,JC,ISPEC))
     +                        *RGSPEC(ISPEC)/STRRZR(IC,JC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)
     +                        - BCL2ZR(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              YRHS(IC,JC,KSTOL,ISPEC) = YRHS(IC,JC,KSTOL,ISPEC)
     + - (BCL2ZR(IC,JC)+BCL1ZR(IC,JC)*OVA2ZR(IC,JC))*STRYZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCZR.EQ.NSBCW3)THEN

C       WALL BOUNDARY CONDITION No 3
C       SIMPLIFIED NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z,L5Z
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR
         
C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = -HALF*ACOUZR(IC,JC)*(BCPZZR(IC,JC)-FORNOW)
            BCL5ZR(IC,JC) =  HALF*ACOUZR(IC,JC)*(BCPZZR(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Z UNCHANGED
            BCL1ZR(IC,JC) = BCL5ZR(IC,JC) - BCL1ZR(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)

            ERHS(IC,JC,KSTOL) = ERHS(IC,JC,KSTOL)
     +                - BCL1ZR(IC,JC)*(OVA2ZR(IC,JC)*STREZR(IC,JC)
     +                               + OVGMZR(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              YRHS(IC,JC,KSTOL,ISPEC) = YRHS(IC,JC,KSTOL,ISPEC)
     +               - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRYZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCZR.EQ.NSBCW4)THEN

C       WALL BOUNDARY CONDITION No 4
C       SIMPLIFIED NO-SLIP WALL - ISOTHERMAL

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       CONSTANT TEMPERATURE IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z,L5Z
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR
         
C           OLD VALUE OF L's
            FORNOW = STRDZR(IC,JC)*ACOUZR(IC,JC)*BCWZZR(IC,JC)
            BCL1ZR(IC,JC) = -HALF*ACOUZR(IC,JC)*(BCPZZR(IC,JC)-FORNOW)
            BCL5ZR(IC,JC) =  HALF*ACOUZR(IC,JC)*(BCPZZR(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L5Z UNCHANGED
            BCL1ZR(IC,JC) = BCL5ZR(IC,JC) - BCL1ZR(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZR,JBYRZR
          DO IC = IBXLZR,IBXRZR

            DRHS(IC,JC,KSTOL) = DRHS(IC,JC,KSTOL)
     +                        - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZR,JBYRZR
            DO IC = IBXLZR,IBXRZR

              YRHS(IC,JC,KSTOL,ISPEC) = YRHS(IC,JC,KSTOL,ISPEC)
     +               - BCL1ZR(IC,JC)*OVA2ZR(IC,JC)*STRYZR(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================


      RETURN
      END
