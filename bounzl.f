      SUBROUTINE BOUNZL 
 
C     *************************************************************************
C
C     BOUNZL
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
C     Z-DIRECTION LEFT-HAND END
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     =========================================================================

C     STR ARRAYS CONTAIN STORED VALUES
C     STRUZL = PRIMITIVE U-VELOCITY COMPONENT
C     STRVZL = PRIMITIVE V-VELOCITY COMPONENT
C     STRWZL = PRIMITIVE W-VELOCITY COMPONENT
C     STRPZL = PRESSURE
C     STRDZL = DENSITY
C     STRTZL = TEMPERATURE
C     STREZL = INTERNAL ENERGY
C     STRGZL = MIXTURE CP
C     STRRZL = MIXTURE SPECIFIC GAS CONSTANT
C     STRYZL(ISPEC) = SPECIES MASS FRACTION
C     RATEZL(ISPEC) = SPECIES REACTION RATE
C     STRHZL(ISPEC) = SPECIES ENTHALPY

C     BC ARRAYS CONTAIN FIRST DERIVATIVES
C     BCUXZL = DUDX, BCUYZL = DUDY, BCUZZL = DUDZ
C     BCVXZL = DVDX, BCVYZL = DVDY, BCVZZL = DVDZ
C     BCWXZL = DWDX, BCWYZL = DWDY, BCWZZL = DWDZ
C     BCPXZL = DPDX, BCPYZL = DPDY, BCPZZL = DPDZ
C     BCTXZL = DTDX, BCTYZL = DTDY, BCTZZL = DTDZ
C     BCDXZL = DRHODX, BCDYZL = DRHODY, BCDZZL = DRHODZ
C     BCYXZL(ISPEC) = DYDX, BCYYZL(ISPEC) = DYDY, BCYZZL(ISPEC) = DYDZ

C     =========================================================================


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TRANT5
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

        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            STRHZL(IC,JC,ISPEC) = STRHZL(IC,JC,ISPEC)
     +       - STRGZL(IC,JC)*STRTZL(IC,JC)*RGSPEC(ISPEC)/STRRZL(IC,JC)

          ENDDO
        ENDDO

      ENDDO

C     REDUCED INTERNAL ENERGY
C     -----------------------
C     GAMMA, GAMMA-1, 1/(GAMMA-1)
      DO JC = JBYLZL,JBYRZL
        DO IC = IBXLZL,IBXRZL

          GAM1ZL(IC,JC) = STRGZL(IC,JC) - STRRZL(IC,JC)
          STREZL(IC,JC) = STREZL(IC,JC) - GAM1ZL(IC,JC)*STRTZL(IC,JC)

          GAM1ZL(IC,JC) = STRRZL(IC,JC)/GAM1ZL(IC,JC)
          OVGMZL(IC,JC) = ONE/GAM1ZL(IC,JC)
          GAMMZL(IC,JC) = ONE + GAM1ZL(IC,JC)

        ENDDO
      ENDDO

C     SPEED OF SOUND
C     --------------
      DO JC = JBYLZL,JBYRZL
        DO IC = IBXLZL,IBXRZL

          FORNOW = STRGZL(IC,JC)*GAM1ZL(IC,JC)*STRTZL(IC,JC)
          ACOUZL(IC,JC) = SQRT(FORNOW)
          OVA2ZL(IC,JC) = ONE/FORNOW

        ENDDO
      ENDDO

C     =========================================================================

C     OUTFLOW BOUNDARY CONDITIONS
C     ---------------------------

      IF(NSBCZL.EQ.NSBCO1)THEN

C       OUTFLOW BC No 1
C       SUBSONIC NON-REFLECTING OUTFLOW
C       WITH OPTION TO SET PRESSURE AT INFINITY

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SORPZL(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              SORPZL(IC,JC) = SORPZL(IC,JC)
     +      + STRHZL(IC,JC,ISPEC)*RATEZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SORPZL(IC,JC) = -SORPZL(IC,JC)*GAM1ZL(IC,JC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHZL
        ALPHAT = ONE - OMALPH

C       SPECIFY L5Z AS REQUIRED
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

C           OLD VALUE OF L5Z
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL5ZL(IC,JC) = HALF*(STRWZL(IC,JC)+ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)+FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRUZL(IC,JC)*BCPXZL(IC,JC)
     +             + STRVZL(IC,JC)*BCPYZL(IC,JC)
            TRANTB = BCUXZL(IC,JC) + BCVYZL(IC,JC)
            TRANTB = GAMMZL(IC,JC)*STRPZL(IC,JC)*TRANTB
            TRANTC = STRUZL(IC,JC)*BCWXZL(IC,JC)
     +             + STRVZL(IC,JC)*BCWYZL(IC,JC)
            TRANTC = STRDZL(IC,JC)*ACOUZL(IC,JC)*TRANTC
            TRANT5 = HALF*(TRANTA + TRANTB + TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L5Z
            BCL5ZL(IC,JC)= HALF*SORPZL(IC,JC)
     +                   + COBCZL*ACOUZL(IC,JC)*(STRPZL(IC,JC)-PINFZL)
     +                   - OMALPH*TRANT5
     +                   - BCL5ZL(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

            URHS(IC,JC,KSTAL) = URHS(IC,JC,KSTAL)
     +                    - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRUZL(IC,JC)

            VRHS(IC,JC,KSTAL) = VRHS(IC,JC,KSTAL)
     +                    - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRVZL(IC,JC)

            WRHS(IC,JC,KSTAL) = WRHS(IC,JC,KSTAL)
     +    - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*(STRWZL(IC,JC)+ACOUZL(IC,JC))

            ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +             - BCL5ZL(IC,JC)*(OVA2ZL(IC,JC)*STREZL(IC,JC)
     +                            + STRWZL(IC,JC)/ACOUZL(IC,JC)
     +                            + OVGMZL(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              YRHS(IC,JC,KSTAL,ISPEC) = YRHS(IC,JC,KSTAL,ISPEC)
     +               - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRYZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     INFLOW BOUNDARY CONDITIONS
C     --------------------------

      IF(NSBCZL.EQ.NSBCI1)THEN

C       INFLOW BC No 1
C       SUBSONIC NON-REFLECTING LAMINAR INFLOW

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SORPZL(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              SORPZL(IC,JC) = SORPZL(IC,JC)
     +      + STRHZL(IC,JC,ISPEC)*RATEZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SORPZL(IC,JC) = -SORPZL(IC,JC)*GAM1ZL(IC,JC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L2Z-L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL2ZL(IC,JC) = STRWZL(IC,JC)
     +                     *(BCPZZL(IC,JC)-BCL5ZL(IC,JC)*OVA2ZL(IC,JC))
            BCL3ZL(IC,JC) = STRWZL(IC,JC)*BCUZZL(IC,JC)
            BCL4ZL(IC,JC) = STRWZL(IC,JC)*BCVZZL(IC,JC)
            BCL5ZL(IC,JC) = HALF*(STRWZL(IC,JC)+ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's (=0 FOR L2Z-L4Z)
C           L1Z UNCHANGED
            BCL2ZL(IC,JC) = -BCL2ZL(IC,JC)
            BCL3ZL(IC,JC) = -BCL3ZL(IC,JC)
            BCL4ZL(IC,JC) = -BCL4ZL(IC,JC)
            BCL5ZL(IC,JC) = HALF*SORPZL(IC,JC)
     +                    + COBCZL*ACOUZL(IC,JC)*(STRPZL(IC,JC)-PINFZL)
     +                    - BCL5ZL(IC,JC)

          ENDDO
        ENDDO

C       LYZ
        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

C             OLD VALUE OF L's
              BCLYZL(IC,JC,ISPEC) = STRWZL(IC,JC)*BCYZZL(IC,JC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's (=0 FOR LYZ)
              BCLYZL(IC,JC,ISPEC) = RATEZL(IC,JC,ISPEC)/STRDZL(IC,JC)
     +                            - BCLYZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

            URHS(IC,JC,KSTAL) = URHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)*STRUZL(IC,JC)
     +                        - BCL3ZL(IC,JC)*STRDZL(IC,JC)
     +                    - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRUZL(IC,JC)

            VRHS(IC,JC,KSTAL) = VRHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)*STRVZL(IC,JC)
     +                        - BCL4ZL(IC,JC)*STRDZL(IC,JC)
     +                    - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRVZL(IC,JC)

            WRHS(IC,JC,KSTAL) = WRHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)*STRWZL(IC,JC)
     +      - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*(STRWZL(IC,JC)+ACOUZL(IC,JC))

            ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)*STREZL(IC,JC)
     +                    - BCL3ZL(IC,JC)*STRDZL(IC,JC)*STRUZL(IC,JC)
     +                    - BCL4ZL(IC,JC)*STRDZL(IC,JC)*STRVZL(IC,JC)
     +                    - BCL5ZL(IC,JC)*(OVA2ZL(IC,JC)*STREZL(IC,JC)
     +                                   + STRWZL(IC,JC)/ACOUZL(IC,JC)
     +                                   + OVGMZL(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              FORNOW = BCLYZL(IC,JC,ISPEC)*STRDZL(IC,JC)

              ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +                          - FORNOW*STRHZL(IC,JC,ISPEC)

              YRHS(IC,JC,KSTAL,ISPEC) = YRHS(IC,JC,KSTAL,ISPEC)
     + - (BCL2ZL(IC,JC)+BCL5ZL(IC,JC)*OVA2ZL(IC,JC))*STRYZL(IC,JC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

      IF(NSBCZL.EQ.NSBCI2)THEN

C       INFLOW BOUNDARY CONDITION No 2
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE

C       VELOCITY, TEMPERATURE AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SYDTZL(IC,JC) = ZERO
            SORPZL(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              SYDTZL(IC,JC) = SYDTZL(IC,JC)
     +                      + DYDTZL(IC,JC,ISPEC)*RGSPEC(ISPEC)
              SORPZL(IC,JC) = SORPZL(IC,JC)
     +                      + STRHZL(IC,JC,ISPEC)*RATEZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SYDTZL(IC,JC) = SYDTZL(IC,JC)/STRRZL(IC,JC)
            SORPZL(IC,JC) = -SORPZL(IC,JC)*GAM1ZL(IC,JC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Z,L2Z,L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL
         
C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL1ZL(IC,JC) = HALF*(STRWZL(IC,JC)-ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)-FORNOW)
            BCL2ZL(IC,JC) = STRWZL(IC,JC)
     +                     *(BCDZZL(IC,JC)-BCPZZL(IC,JC)*OVA2ZL(IC,JC))
            BCL5ZL(IC,JC) = HALF*(STRWZL(IC,JC)+ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Z UNCHANGED
            BCL5ZL(IC,JC) = BCL1ZL(IC,JC)
     +                    - STRDZL(IC,JC)*ACOUZL(IC,JC)*DWDTZL(IC,JC)
     +                    - BCL5ZL(IC,JC)
            BCL2ZL(IC,JC) = GAM1ZL(IC,JC)*OVA2ZL(IC,JC)
     +                     *(BCL1ZL(IC,JC)+BCL5ZL(IC,JC))
     +                    + STRDZL(IC,JC)*(DTDTZL(IC,JC)/STRTZL(IC,JC)
     +                                   - SORPZL(IC,JC)/STRPZL(IC,JC)
     +                                   + SYDTZL(IC,JC))
     +                    - BCL2ZL(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

          ENDDO
        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCZL.EQ.NSBCI3)THEN

C       INFLOW BOUNDARY CONDITION No 3
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY

C       VELOCITY, DENSITY AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z-L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL
         
C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL1ZL(IC,JC) = HALF*(STRWZL(IC,JC)-ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)-FORNOW)
            BCL2ZL(IC,JC) = STRWZL(IC,JC)
     +                     *(BCDZZL(IC,JC)-BCPZZL(IC,JC)*OVA2ZL(IC,JC))
            BCL3ZL(IC,JC) = STRWZL(IC,JC)*BCUZZL(IC,JC)
            BCL4ZL(IC,JC) = STRWZL(IC,JC)*BCVZZL(IC,JC)
            BCL5ZL(IC,JC) = HALF*(STRWZL(IC,JC)+ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Z UNCHANGED
            FORNOW = BCL1ZL(IC,JC)
     +             - STRDZL(IC,JC)*ACOUZL(IC,JC)*DWDTZL(IC,JC)
            BCL2ZL(IC,JC) = -DDDTZL(IC,JC)
     +                    - OVA2ZL(IC,JC)*(BCL1ZL(IC,JC)+FORNOW)
     +                    - BCL2ZL(IC,JC)
            BCL3ZL(IC,JC) = -DUDTZL(IC,JC) - BCL3ZL(IC,JC)
            BCL4ZL(IC,JC) = -DVDTZL(IC,JC) - BCL4ZL(IC,JC)
            BCL5ZL(IC,JC) = FORNOW - BCL5ZL(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)*STREZL(IC,JC)
     +                - BCL3ZL(IC,JC)*STRDZL(IC,JC)*STRUZL(IC,JC)
     +                - BCL4ZL(IC,JC)*STRDZL(IC,JC)*STRVZL(IC,JC)
     +                - BCL5ZL(IC,JC)*(OVA2ZL(IC,JC)*STREZL(IC,JC)
     +                               + STRWZL(IC,JC)/ACOUZL(IC,JC)
     +                               + OVGMZL(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              BCLYZL(IC,JC,ISPEC) = RATEZL(IC,JC,ISPEC)/STRDZL(IC,JC)
     +                            - DYDTZL(IC,JC,ISPEC)
     +                            - STRWZL(IC,JC)*BCYZZL(IC,JC,ISPEC)

              ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +        - BCLYZL(IC,JC,ISPEC)*STRDZL(IC,JC)*STRHZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     WALL BOUNDARY CONDITIONS
C     ------------------------

      IF(NSBCZL.EQ.NSBCW1)THEN

C       WALL BOUNDARY CONDITION No 1
C       NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z,L3Z-L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL
         
C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL1ZL(IC,JC) = HALF*(STRWZL(IC,JC)-ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)-FORNOW)
            BCL3ZL(IC,JC) = STRWZL(IC,JC)*BCUZZL(IC,JC)
            BCL4ZL(IC,JC) = STRWZL(IC,JC)*BCVZZL(IC,JC)
            BCL5ZL(IC,JC) = HALF*(STRWZL(IC,JC)+ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Z,L2Z UNCHANGED
            BCL3ZL(IC,JC) = -DUDTZL(IC,JC) - BCL3ZL(IC,JC)
            BCL4ZL(IC,JC) = -DVDTZL(IC,JC) - BCL4ZL(IC,JC)
            BCL5ZL(IC,JC) = BCL1ZL(IC,JC)
     +                    - STRDZL(IC,JC)*ACOUZL(IC,JC)*DWDTZL(IC,JC)
     +                    - BCL5ZL(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

            ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +                - BCL3ZL(IC,JC)*STRDZL(IC,JC)*STRUZL(IC,JC)
     +                - BCL4ZL(IC,JC)*STRDZL(IC,JC)*STRVZL(IC,JC)
     +                - BCL5ZL(IC,JC)*(OVA2ZL(IC,JC)*STREZL(IC,JC)
     +                               + STRWZL(IC,JC)/ACOUZL(IC,JC)
     +                               + OVGMZL(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              YRHS(IC,JC,KSTAL,ISPEC) = YRHS(IC,JC,KSTAL,ISPEC)
     +               - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRYZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCZL.EQ.NSBCW2)THEN

C       WALL BOUNDARY CONDITION No 2
C       NO-SLIP WALL - ISOTHERMAL

C       VELOCITY AND TEMPERATURE IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SORPZL(IC,JC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              SORPZL(IC,JC) = SORPZL(IC,JC)
     +                      + STRHZL(IC,JC,ISPEC)*RATEZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            SORPZL(IC,JC) = -SORPZL(IC,JC)*GAM1ZL(IC,JC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1Z-L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL
         
C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL1ZL(IC,JC) = HALF*(STRWZL(IC,JC)-ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)-FORNOW)
            BCL2ZL(IC,JC) = STRWZL(IC,JC)
     +                     *(BCDZZL(IC,JC)-BCPZZL(IC,JC)*OVA2ZL(IC,JC))
            BCL3ZL(IC,JC) = STRWZL(IC,JC)*BCUZZL(IC,JC)
            BCL4ZL(IC,JC) = STRWZL(IC,JC)*BCVZZL(IC,JC)
            BCL5ZL(IC,JC) = HALF*(STRWZL(IC,JC)+ACOUZL(IC,JC))
     +                     *(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            BCL3ZL(IC,JC) = -DUDTZL(IC,JC) - BCL3ZL(IC,JC)
            BCL4ZL(IC,JC) = -DVDTZL(IC,JC) - BCL4ZL(IC,JC)
            BCL5ZL(IC,JC) = BCL1ZL(IC,JC)
     +                    - STRDZL(IC,JC)*ACOUZL(IC,JC)*DWDTZL(IC,JC)
     +                    - BCL5ZL(IC,JC)
            BCL2ZL(IC,JC) = GAM1ZL(IC,JC)*OVA2ZL(IC,JC)
     +                     *(BCL1ZL(IC,JC)+BCL5ZL(IC,JC))
     +                    + STRDZL(IC,JC)*(DTDTZL(IC,JC)/STRTZL(IC,JC)
     +                    - SORPZL(IC,JC)/STRPZL(IC,JC))
     +                    - BCL2ZL(IC,JC)

          ENDDO
        ENDDO

C       LYZ
        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

C             OLD VALUE OF LYZ
              BCLYZL(IC,JC,ISPEC) = STRWZL(IC,JC)*BCYZZL(IC,JC,ISPEC)

C             UPDATE L2Z
              BCL2ZL(IC,JC) = BCL2ZL(IC,JC)
     +                      + (RATEZL(IC,JC,ISPEC)
     +                       - STRDZL(IC,JC)*BCLYZL(IC,JC,ISPEC))
     +                        *RGSPEC(ISPEC)/STRRZL(IC,JC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL2ZL(IC,JC)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              YRHS(IC,JC,KSTAL,ISPEC) = YRHS(IC,JC,KSTAL,ISPEC)
     + - (BCL2ZL(IC,JC)+BCL5ZL(IC,JC)*OVA2ZL(IC,JC))*STRYZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCZL.EQ.NSBCW3)THEN

C       WALL BOUNDARY CONDITION No 3
C       SIMPLIFIED NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z,L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL
         
C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL1ZL(IC,JC) = -HALF*ACOUZL(IC,JC)*(BCPZZL(IC,JC)-FORNOW)
            BCL5ZL(IC,JC) =  HALF*ACOUZL(IC,JC)*(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Z UNCHANGED
            BCL5ZL(IC,JC) = BCL1ZL(IC,JC) - BCL5ZL(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

            ERHS(IC,JC,KSTAL) = ERHS(IC,JC,KSTAL)
     +                - BCL5ZL(IC,JC)*(OVA2ZL(IC,JC)*STREZL(IC,JC)
     +                               + OVGMZL(IC,JC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              YRHS(IC,JC,KSTAL,ISPEC) = YRHS(IC,JC,KSTAL,ISPEC)
     +               - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRYZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCZL.EQ.NSBCW4)THEN

C       WALL BOUNDARY CONDITION No 4
C       SIMPLIFIED NO-SLIP WALL - ISOTHERMAL

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       CONSTANT TEMPERATURE IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1Z,L5Z
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL
         
C           OLD VALUE OF L's
            FORNOW = STRDZL(IC,JC)*ACOUZL(IC,JC)*BCWZZL(IC,JC)
            BCL1ZL(IC,JC) = -HALF*ACOUZL(IC,JC)*(BCPZZL(IC,JC)-FORNOW)
            BCL5ZL(IC,JC) =  HALF*ACOUZL(IC,JC)*(BCPZZL(IC,JC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1Y UNCHANGED
            BCL5ZL(IC,JC) = BCL1ZL(IC,JC) - BCL5ZL(IC,JC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO JC = JBYLZL,JBYRZL
          DO IC = IBXLZL,IBXRZL

            DRHS(IC,JC,KSTAL) = DRHS(IC,JC,KSTAL)
     +                        - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO JC = JBYLZL,JBYRZL
            DO IC = IBXLZL,IBXRZL

              YRHS(IC,JC,KSTAL,ISPEC) = YRHS(IC,JC,KSTAL,ISPEC)
     +               - BCL5ZL(IC,JC)*OVA2ZL(IC,JC)*STRYZL(IC,JC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================


      RETURN
      END
