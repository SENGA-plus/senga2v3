      SUBROUTINE BOUNXL 
 
C     *************************************************************************
C
C     BOUNXL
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
C     X-DIRECTION LEFT-HAND END
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
C     -------------------------------------------------------------------------


C     =========================================================================

C     STR ARRAYS CONTAIN STORED VALUES
C     STRUXL = PRIMITIVE U-VELOCITY COMPONENT
C     STRVXL = PRIMITIVE V-VELOCITY COMPONENT
C     STRWXL = PRIMITIVE W-VELOCITY COMPONENT
C     STRPXL = PRESSURE
C     STRDXL = DENSITY
C     STRTXL = TEMPERATURE
C     STREXL = INTERNAL ENERGY
C     STRGXL = MIXTURE CP
C     STRRXL = MIXTURE SPECIFIC GAS CONSTANT
C     STRYXL(ISPEC) = SPECIES MASS FRACTION
C     RATEXL(ISPEC) = SPECIES REACTION RATE
C     STRHXL(ISPEC) = SPECIES ENTHALPY

C     BC ARRAYS CONTAIN FIRST DERIVATIVES
C     BCUXXL = DUDX, BCUYXL = DUDY, BCUZXL = DUDZ
C     BCVXXL = DVDX, BCVYXL = DVDY, BCVZXL = DVDZ
C     BCWXXL = DWDX, BCWYXL = DWDY, BCWZXL = DWDZ
C     BCPXXL = DPDX, BCPYXL = DPDY, BCPZXL = DPDZ
C     BCTXXL = DTDX, BCTYXL = DTDY, BCTZXL = DTDZ
C     BCDXXL = DRHODX, BCDYXL = DRHODY, BCDZXL = DRHODZ
C     BCYXXL(ISPEC) = DYDX, BCYYXL(ISPEC) = DYDY, BCYZXL(ISPEC) = DYDZ

C     =========================================================================


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION TRANT2,TRANT3,TRANT4,TRANT5
      DOUBLE PRECISION TRANTA,TRANTB,TRANTC,TRANTD,TRANTY
      DOUBLE PRECISION ALPHAT,OMALPH
      DOUBLE PRECISION FORNOW
      INTEGER JC,KC
      INTEGER ISPEC


C     BEGIN
C     =====

C     REDUCED SPECIES ENTHALPY
C     ------------------------
      DO ISPEC = 1,NSPEC

        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            STRHXL(JC,KC,ISPEC) = STRHXL(JC,KC,ISPEC)
     +       - STRGXL(JC,KC)*STRTXL(JC,KC)*RGSPEC(ISPEC)/STRRXL(JC,KC)

          ENDDO
        ENDDO

      ENDDO

C     REDUCED INTERNAL ENERGY
C     -----------------------
C     GAMMA, GAMMA-1, 1/(GAMMA-1)
      DO KC = KBXLZL,KBXLZR
        DO JC = JBXLYL,JBXLYR

          GAM1XL(JC,KC) = STRGXL(JC,KC) - STRRXL(JC,KC)
          STREXL(JC,KC) = STREXL(JC,KC) - GAM1XL(JC,KC)*STRTXL(JC,KC)

          GAM1XL(JC,KC) = STRRXL(JC,KC)/GAM1XL(JC,KC)
          OVGMXL(JC,KC) = ONE/GAM1XL(JC,KC)
          GAMMXL(JC,KC) = ONE + GAM1XL(JC,KC)

        ENDDO
      ENDDO

C     SPEED OF SOUND
C     --------------
      DO KC = KBXLZL,KBXLZR
        DO JC = JBXLYL,JBXLYR

          FORNOW = STRGXL(JC,KC)*GAM1XL(JC,KC)*STRTXL(JC,KC)
          ACOUXL(JC,KC) = SQRT(FORNOW)
          OVA2XL(JC,KC) = ONE/FORNOW

        ENDDO
      ENDDO

C     =========================================================================

C     OUTFLOW BOUNDARY CONDITIONS
C     ---------------------------

      IF(NSBCXL.EQ.NSBCO1)THEN

C       OUTFLOW BC No 1
C       SUBSONIC NON-REFLECTING OUTFLOW
C       WITH OPTION TO SET PRESSURE AT INFINITY

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SORPXL(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              SORPXL(JC,KC) = SORPXL(JC,KC)
     +      + STRHXL(JC,KC,ISPEC)*RATEXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SORPXL(JC,KC) = -SORPXL(JC,KC)*GAM1XL(JC,KC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHXL
        ALPHAT = ONE - OMALPH

C       SPECIFY L5X AS REQUIRED
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

C           OLD VALUE OF L5X
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL5XL(JC,KC) = HALF*(STRUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRVXL(JC,KC)*BCPYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCPZXL(JC,KC)
            TRANTB = BCVYXL(JC,KC) + BCWZXL(JC,KC)
            TRANTB = GAMMXL(JC,KC)*STRPXL(JC,KC)*TRANTB
            TRANTC = STRVXL(JC,KC)*BCUYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCUZXL(JC,KC)
            TRANTC = STRDXL(JC,KC)*ACOUXL(JC,KC)*TRANTC
            TRANT5 = HALF*(TRANTA + TRANTB + TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L5X
            BCL5XL(JC,KC)= HALF*SORPXL(JC,KC)
     +                   + COBCXL*ACOUXL(JC,KC)*(STRPXL(JC,KC)-PINFXL)
     +                   - OMALPH*TRANT5
     +                   - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

            URHS(ISTAL,JC,KC) = URHS(ISTAL,JC,KC)
     +    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*(STRUXL(JC,KC)+ACOUXL(JC,KC))

            VRHS(ISTAL,JC,KC) = VRHS(ISTAL,JC,KC)
     +                    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRVXL(JC,KC)

            WRHS(ISTAL,JC,KC) = WRHS(ISTAL,JC,KC)
     +                    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRWXL(JC,KC)

            ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +             - BCL5XL(JC,KC)*(OVA2XL(JC,KC)*STREXL(JC,KC)
     +                            + STRUXL(JC,KC)/ACOUXL(JC,KC)
     +                            + OVGMXL(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     +               - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     INFLOW BOUNDARY CONDITIONS
C     --------------------------

      IF(NSBCXL.EQ.NSBCI1)THEN

C       INFLOW BC No 1
C       SUBSONIC NON-REFLECTING LAMINAR INFLOW

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SORPXL(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              SORPXL(JC,KC) = SORPXL(JC,KC)
     +      + STRHXL(JC,KC,ISPEC)*RATEXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SORPXL(JC,KC) = -SORPXL(JC,KC)*GAM1XL(JC,KC)

          ENDDO
        ENDDO

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHXL
        ALPHAT = ONE - OMALPH

C       SPECIFY L's AS REQUIRED
C       L2X-L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL2XL(JC,KC) = STRUXL(JC,KC)
     +                     *(BCDXXL(JC,KC)-BCPXXL(JC,KC)*OVA2XL(JC,KC))
            BCL3XL(JC,KC) = STRUXL(JC,KC)*BCVXXL(JC,KC)
            BCL4XL(JC,KC) = STRUXL(JC,KC)*BCWXXL(JC,KC)
            BCL5XL(JC,KC) = HALF*(STRUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRVXL(JC,KC)*BCPYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCPZXL(JC,KC)
            TRANTB = BCVYXL(JC,KC) + BCWZXL(JC,KC)
            TRANTB = GAMMXL(JC,KC)*STRPXL(JC,KC)*TRANTB
            TRANTC = STRVXL(JC,KC)*BCUYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCUZXL(JC,KC)
            TRANTC = STRDXL(JC,KC)*ACOUXL(JC,KC)*TRANTC
            TRANTD = STRVXL(JC,KC)*BCDYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCDZXL(JC,KC)
            TRANT3 = STRVXL(JC,KC)*BCVYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCVZXL(JC,KC)
     +             + BCPYXL(JC,KC)/STRDXL(JC,KC)
            TRANT4 = STRVXL(JC,KC)*BCWYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCWZXL(JC,KC)
     +             + BCPZXL(JC,KC)/STRDXL(JC,KC)
            TRANT2 = TRANTD - OVA2XL(JC,KC)*TRANTA
            TRANT5 = HALF*(TRANTA + TRANTB + TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L's (=0 FOR L2X-L4X)
C           L1X UNCHANGED
            BCL2XL(JC,KC) = -OMALPH*TRANT2 - BCL2XL(JC,KC)
            BCL3XL(JC,KC) = -OMALPH*TRANT3 - BCL3XL(JC,KC)
            BCL4XL(JC,KC) = -OMALPH*TRANT4 - BCL4XL(JC,KC)
            BCL5XL(JC,KC) = HALF*SORPXL(JC,KC)
     +                    + COBCXL*ACOUXL(JC,KC)*(STRPXL(JC,KC)-PINFXL)
     +                    - OMALPH*TRANT5
     +                    - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       LYX
        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

C             OLD VALUE OF L's
              BCLYXL(JC,KC,ISPEC) = STRUXL(JC,KC)*BCYXXL(JC,KC,ISPEC)

C             TRANSVERSE TERMS
              TRANTY = STRVXL(JC,KC)*BCYYXL(JC,KC,ISPEC)
     +               + STRWXL(JC,KC)*BCYZXL(JC,KC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's (=0 FOR LYX)
              BCLYXL(JC,KC,ISPEC) = RATEXL(JC,KC,ISPEC)/STRDXL(JC,KC)
     +                            - OMALPH*TRANTY
     +                            - BCLYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

            URHS(ISTAL,JC,KC) = URHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STRUXL(JC,KC)
     +    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*(STRUXL(JC,KC)+ACOUXL(JC,KC))

            VRHS(ISTAL,JC,KC) = VRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STRVXL(JC,KC)
     +                        - BCL3XL(JC,KC)*STRDXL(JC,KC)
     +                    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRVXL(JC,KC)

            WRHS(ISTAL,JC,KC) = WRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STRWXL(JC,KC)
     +                        - BCL4XL(JC,KC)*STRDXL(JC,KC)
     +                    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRWXL(JC,KC)

            ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STREXL(JC,KC)
     +                    - BCL3XL(JC,KC)*STRDXL(JC,KC)*STRVXL(JC,KC)
     +                    - BCL4XL(JC,KC)*STRDXL(JC,KC)*STRWXL(JC,KC)
     +                    - BCL5XL(JC,KC)*(OVA2XL(JC,KC)*STREXL(JC,KC)
     +                                   + STRUXL(JC,KC)/ACOUXL(JC,KC)
     +                                   + OVGMXL(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              FORNOW = BCLYXL(JC,KC,ISPEC)*STRDXL(JC,KC)

              ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                          - FORNOW*STRHXL(JC,KC,ISPEC)

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     + - (BCL2XL(JC,KC)+BCL5XL(JC,KC)*OVA2XL(JC,KC))*STRYXL(JC,KC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

      IF(NSBCXL.EQ.NSBCI2)THEN

C       INFLOW BOUNDARY CONDITION No 2
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED TEMPERATURE

C       VELOCITY, TEMPERATURE AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SYDTXL(JC,KC) = ZERO
            SORPXL(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              SYDTXL(JC,KC) = SYDTXL(JC,KC)
     +                      + DYDTXL(JC,KC,ISPEC)*RGSPEC(ISPEC)
              SORPXL(JC,KC) = SORPXL(JC,KC)
     +                      + STRHXL(JC,KC,ISPEC)*RATEXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SYDTXL(JC,KC) = SYDTXL(JC,KC)/STRRXL(JC,KC)
            SORPXL(JC,KC) = -SORPXL(JC,KC)*GAM1XL(JC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1X,L2X,L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR
           
C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL1XL(JC,KC) = HALF*(STRUXL(JC,KC)-ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)-FORNOW)
            BCL2XL(JC,KC) = STRUXL(JC,KC)
     +                     *(BCDXXL(JC,KC)-BCPXXL(JC,KC)*OVA2XL(JC,KC))
            BCL5XL(JC,KC) = HALF*(STRUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1X UNCHANGED
            BCL5XL(JC,KC) = BCL1XL(JC,KC)
     +                    - STRDXL(JC,KC)*ACOUXL(JC,KC)*DUDTXL(JC,KC)
     +                    - BCL5XL(JC,KC)
            BCL2XL(JC,KC) = GAM1XL(JC,KC)*OVA2XL(JC,KC)
     +                     *(BCL1XL(JC,KC)+BCL5XL(JC,KC))
     +                    + STRDXL(JC,KC)*(DTDTXL(JC,KC)/STRTXL(JC,KC)
     +                                   - SORPXL(JC,KC)/STRPXL(JC,KC)
     +                                   + SYDTXL(JC,KC))
     +                    - BCL2XL(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

          ENDDO
        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCXL.EQ.NSBCI3)THEN

C       INFLOW BOUNDARY CONDITION No 3
C       SUBSONIC REFLECTING INFLOW WITH SPECIFIED DENSITY

C       VELOCITY, DENSITY AND MASS FRACTIONS IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X-L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR
           
C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL1XL(JC,KC) = HALF*(STRUXL(JC,KC)-ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)-FORNOW)
            BCL2XL(JC,KC) = STRUXL(JC,KC)
     +                     *(BCDXXL(JC,KC)-BCPXXL(JC,KC)*OVA2XL(JC,KC))
            BCL3XL(JC,KC) = STRUXL(JC,KC)*BCVXXL(JC,KC)
            BCL4XL(JC,KC) = STRUXL(JC,KC)*BCWXXL(JC,KC)
            BCL5XL(JC,KC) = HALF*(STRUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1X UNCHANGED
            FORNOW = BCL1XL(JC,KC)
     +             - STRDXL(JC,KC)*ACOUXL(JC,KC)*DUDTXL(JC,KC)
            BCL2XL(JC,KC) = -DDDTXL(JC,KC)
     +                    - OVA2XL(JC,KC)*(BCL1XL(JC,KC)+FORNOW)
     +                    - BCL2XL(JC,KC)
            BCL3XL(JC,KC) = -DVDTXL(JC,KC) - BCL3XL(JC,KC)
            BCL4XL(JC,KC) = -DWDTXL(JC,KC) - BCL4XL(JC,KC)
            BCL5XL(JC,KC) = FORNOW - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STREXL(JC,KC)
     +                - BCL3XL(JC,KC)*STRDXL(JC,KC)*STRVXL(JC,KC)
     +                - BCL4XL(JC,KC)*STRDXL(JC,KC)*STRWXL(JC,KC)
     +                - BCL5XL(JC,KC)*(OVA2XL(JC,KC)*STREXL(JC,KC)
     +                               + STRUXL(JC,KC)/ACOUXL(JC,KC)
     +                               + OVGMXL(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              BCLYXL(JC,KC,ISPEC) = RATEXL(JC,KC,ISPEC)/STRDXL(JC,KC)
     +                            - DYDTXL(JC,KC,ISPEC)
     +                            - STRUXL(JC,KC)*BCYXXL(JC,KC,ISPEC)

              ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +        - BCLYXL(JC,KC,ISPEC)*STRDXL(JC,KC)*STRHXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCXL.EQ.NSBCI4)THEN

C       INFLOW BC No 4
C       SUBSONIC NON-REFLECTING INFLOW
C       WITH SPECIFIED INLET VELOCITY,TEMPERATURE AND MASS FRACTIONS
C       CHEMISTRY TERMS NOT REQUIRED FOR THIS BC

C       SAVE BOUNDARY VELOCITY COMPONENTS AND TEMPERATURE
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            STLUXL(JC,KC) = STRUXL(JC,KC)
            STLVXL(JC,KC) = STRVXL(JC,KC)
            STLWXL(JC,KC) = STRWXL(JC,KC)
            STLTXL(JC,KC) = STRTXL(JC,KC)

          ENDDO
        ENDDO

C       SAVE BOUNDARY MASS FRACTIONS
        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              STLYXL(JC,KC,ISPEC) = STRYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       SET VELOCITY COMPONENTS
        CALL BCUTXL

C       SET REQUIRED TEMPERATURE
        CALL BCTTXL

C       SET MASS FRACTIONS
        CALL BCYTXL

C       RSC 18-SEP-2022 TRANSVERSE TERMS
C       DAMPING PARAMETER
        OMALPH = ALPHXL
        ALPHAT = ONE - OMALPH

C       SPECIFY L's AS REQUIRED
C       L2X-L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL2XL(JC,KC) = STLUXL(JC,KC)
     +                     *(BCDXXL(JC,KC)-BCPXXL(JC,KC)*OVA2XL(JC,KC))
            BCL3XL(JC,KC) = STLUXL(JC,KC)*BCVXXL(JC,KC)
            BCL4XL(JC,KC) = STLUXL(JC,KC)*BCWXXL(JC,KC)
            BCL5XL(JC,KC) = HALF*(STLUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           TRANSVERSE TERMS
            TRANTA = STRVXL(JC,KC)*BCPYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCPZXL(JC,KC)
            TRANTB = BCVYXL(JC,KC) + BCWZXL(JC,KC)
            TRANTB = GAMMXL(JC,KC)*STRPXL(JC,KC)*TRANTB
            TRANTC = STRVXL(JC,KC)*BCUYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCUZXL(JC,KC)
            TRANTC = STRDXL(JC,KC)*ACOUXL(JC,KC)*TRANTC
            TRANTD = STRVXL(JC,KC)*BCDYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCDZXL(JC,KC)
            TRANT3 = STRVXL(JC,KC)*BCVYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCVZXL(JC,KC)
     +             + BCPYXL(JC,KC)/STRDXL(JC,KC)
            TRANT4 = STRVXL(JC,KC)*BCWYXL(JC,KC)
     +             + STRWXL(JC,KC)*BCWZXL(JC,KC)
     +             + BCPZXL(JC,KC)/STRDXL(JC,KC)
            TRANT2 = TRANTD - OVA2XL(JC,KC)*TRANTA 
            TRANT5 = HALF*(TRANTA + TRANTB + TRANTC) 

C           SUBTRACT FROM NEW VALUE OF L's
            FORNOW = CTBCXL*STRDXL(JC,KC)*STRRXL(JC,KC)/ACOUXL(JC,KC)
            BCL2XL(JC,KC) = FORNOW*(STLTXL(JC,KC) - STRTXL(JC,KC))
     +                    - OMALPH*TRANT2
     +                    - BCL2XL(JC,KC)
            FORNOW = CVBCXL*ACOUXL(JC,KC)
            BCL3XL(JC,KC) = FORNOW*(STLVXL(JC,KC) - STRVXL(JC,KC))
     +                    - OMALPH*TRANT3
     +                    - BCL3XL(JC,KC)
            FORNOW = CWBCXL*ACOUXL(JC,KC)
            BCL4XL(JC,KC) = FORNOW*(STLWXL(JC,KC) - STRWXL(JC,KC))
     +                    - OMALPH*TRANT4
     +                    - BCL4XL(JC,KC)
            FORNOW = CUBCXL*STRDXL(JC,KC)*ACOUXL(JC,KC)*ACOUXL(JC,KC)
            BCL5XL(JC,KC) = FORNOW*(STLUXL(JC,KC) - STRUXL(JC,KC))
     +                    - OMALPH*TRANT5
     +                    - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       LYX
        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

C             OLD VALUE OF L's
              BCLYXL(JC,KC,ISPEC) = STLUXL(JC,KC)*BCYXXL(JC,KC,ISPEC)

C             TRANSVERSE TERMS
              TRANTY = STLVXL(JC,KC)*BCYYXL(JC,KC,ISPEC)
     +               + STLWXL(JC,KC)*BCYZXL(JC,KC,ISPEC)

C             SUBTRACT FROM NEW VALUE OF L's
              FORNOW = CYBCXL*ACOUXL(JC,KC)
              BCLYXL(JC,KC,ISPEC) = FORNOW*(STLYXL(JC,KC,ISPEC)
     +                                    - STRYXL(JC,KC,ISPEC))
     +                            - OMALPH*TRANTY
     +                            - BCLYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

            URHS(ISTAL,JC,KC) = URHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STLUXL(JC,KC)
     +    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*(STLUXL(JC,KC)+ACOUXL(JC,KC))

            VRHS(ISTAL,JC,KC) = VRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STLVXL(JC,KC)
     +                        - BCL3XL(JC,KC)*STRDXL(JC,KC)
     +                    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STLVXL(JC,KC)

            WRHS(ISTAL,JC,KC) = WRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STLWXL(JC,KC)
     +                        - BCL4XL(JC,KC)*STRDXL(JC,KC)
     +                    - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STLWXL(JC,KC)

            ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)*STREXL(JC,KC)
     +                    - BCL3XL(JC,KC)*STRDXL(JC,KC)*STLVXL(JC,KC)
     +                    - BCL4XL(JC,KC)*STRDXL(JC,KC)*STLWXL(JC,KC)
     +                    - BCL5XL(JC,KC)*(OVA2XL(JC,KC)*STREXL(JC,KC)
     +                                   + STLUXL(JC,KC)/ACOUXL(JC,KC)
     +                                   + OVGMXL(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              FORNOW = BCLYXL(JC,KC,ISPEC)*STRDXL(JC,KC)

              ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                          - FORNOW*STRHXL(JC,KC,ISPEC)

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     + - (BCL2XL(JC,KC)+BCL5XL(JC,KC)*OVA2XL(JC,KC))*STLYXL(JC,KC,ISPEC)
     +                                - FORNOW

            ENDDO
          ENDDO

        ENDDO

      ENDIF

C     =========================================================================

C     WALL BOUNDARY CONDITIONS
C     ------------------------

      IF(NSBCXL.EQ.NSBCW1)THEN

C       WALL BOUNDARY CONDITION No 1
C       NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS IMPOSED
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X,L3X-L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR
           
C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL1XL(JC,KC) = HALF*(STRUXL(JC,KC)-ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)-FORNOW)
            BCL3XL(JC,KC) = STRUXL(JC,KC)*BCVXXL(JC,KC)
            BCL4XL(JC,KC) = STRUXL(JC,KC)*BCWXXL(JC,KC)
            BCL5XL(JC,KC) = HALF*(STRUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1X,L2X UNCHANGED
            BCL3XL(JC,KC) = -DVDTXL(JC,KC) - BCL3XL(JC,KC)
            BCL4XL(JC,KC) = -DWDTXL(JC,KC) - BCL4XL(JC,KC)
            BCL5XL(JC,KC) = BCL1XL(JC,KC)
     +                    - STRDXL(JC,KC)*ACOUXL(JC,KC)*DUDTXL(JC,KC)
     +                    - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

            ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                - BCL3XL(JC,KC)*STRDXL(JC,KC)*STRVXL(JC,KC)
     +                - BCL4XL(JC,KC)*STRDXL(JC,KC)*STRWXL(JC,KC)
     +                - BCL5XL(JC,KC)*(OVA2XL(JC,KC)*STREXL(JC,KC)
     +                               + STRUXL(JC,KC)/ACOUXL(JC,KC)
     +                               + OVGMXL(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     +               - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

      IF(NSBCXL.EQ.NSBCW2)THEN

C       WALL BOUNDARY CONDITION No 2
C       NO-SLIP WALL - ISOTHERMAL

C       VELOCITY AND TEMPERATURE IMPOSED
C       AS FUNCTIONS OF TIME
C       VALUES AND TIME DERIVATIVES OF PRIMITIVE VARIABLES
C       SET IN SUBROUTINE BOUNDT

C       PRECOMPUTE CHEMISTRY TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SORPXL(JC,KC) = ZERO

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              SORPXL(JC,KC) = SORPXL(JC,KC)
     +                      + STRHXL(JC,KC,ISPEC)*RATEXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            SORPXL(JC,KC) = -SORPXL(JC,KC)*GAM1XL(JC,KC)

          ENDDO
        ENDDO

C       SPECIFY L's AS REQUIRED
C       L1X-L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR
           
C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL1XL(JC,KC) = HALF*(STRUXL(JC,KC)-ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)-FORNOW)
            BCL2XL(JC,KC) = STRUXL(JC,KC)
     +                     *(BCDXXL(JC,KC)-BCPXXL(JC,KC)*OVA2XL(JC,KC))
            BCL3XL(JC,KC) = STRUXL(JC,KC)*BCVXXL(JC,KC)
            BCL4XL(JC,KC) = STRUXL(JC,KC)*BCWXXL(JC,KC)
            BCL5XL(JC,KC) = HALF*(STRUXL(JC,KC)+ACOUXL(JC,KC))
     +                     *(BCPXXL(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1X UNCHANGED
            BCL3XL(JC,KC) = -DVDTXL(JC,KC) - BCL3XL(JC,KC)
            BCL4XL(JC,KC) = -DWDTXL(JC,KC) - BCL4XL(JC,KC)
            BCL5XL(JC,KC) = BCL1XL(JC,KC)
     +                    - STRDXL(JC,KC)*ACOUXL(JC,KC)*DUDTXL(JC,KC)
     +                    - BCL5XL(JC,KC)
            BCL2XL(JC,KC) = GAM1XL(JC,KC)*OVA2XL(JC,KC)
     +                     *(BCL1XL(JC,KC)+BCL5XL(JC,KC))
     +                    + STRDXL(JC,KC)*(DTDTXL(JC,KC)/STRTXL(JC,KC)
     +                                   - SORPXL(JC,KC)/STRPXL(JC,KC))
     +                    - BCL2XL(JC,KC)

          ENDDO
        ENDDO

C       LYX
        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

C             OLD VALUE OF LYX
              BCLYXL(JC,KC,ISPEC) = STRUXL(JC,KC)*BCLYXL(JC,KC,ISPEC)

C             UPDATE L2X
              BCL2XL(JC,KC) = BCL2XL(JC,KC)
     +                      + (RATEXL(JC,KC,ISPEC)
     +                       - STRDXL(JC,KC)*BCLYXL(JC,KC,ISPEC))
     +                        *RGSPEC(ISPEC)/STRRXL(JC,KC)

            ENDDO
          ENDDO

        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL2XL(JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     + - (BCL2XL(JC,KC)+BCL5XL(JC,KC)*OVA2XL(JC,KC))*STRYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCXL.EQ.NSBCW3)THEN

C       WALL BOUNDARY CONDITION No 3
C       SIMPLIFIED NO-SLIP WALL - ADIABATIC

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X,L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR
           
C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL1XL(JC,KC) = -HALF*ACOUXL(JC,KC)*(BCPXXL(JC,KC)-FORNOW)
            BCL5XL(JC,KC) =  HALF*ACOUXL(JC,KC)*(BCPXXL(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1X UNCHANGED
            BCL5XL(JC,KC) = BCL1XL(JC,KC) - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

            ERHS(ISTAL,JC,KC) = ERHS(ISTAL,JC,KC)
     +                - BCL5XL(JC,KC)*(OVA2XL(JC,KC)*STREXL(JC,KC)
     +                               + OVGMXL(JC,KC))

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     +               - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================

C     RSC 03-JUL-2023 ADD SIMPLIFIED WALL TREATMENT
      IF(NSBCXL.EQ.NSBCW4)THEN

C       WALL BOUNDARY CONDITION No 4
C       SIMPLIFIED NO-SLIP WALL - ISOTHERMAL

C       ALL VELOCITY COMPONENTS SET TO ZERO
C       CONSTANT TEMPERATURE IMPOSED
C       IN SUBROUTINE BOUNDT

C       SPECIFY L's AS REQUIRED
C       L1X,L5X
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR
           
C           OLD VALUE OF L's
            FORNOW = STRDXL(JC,KC)*ACOUXL(JC,KC)*BCUXXL(JC,KC)
            BCL1XL(JC,KC) = -HALF*ACOUXL(JC,KC)*(BCPXXL(JC,KC)-FORNOW)
            BCL5XL(JC,KC) =  HALF*ACOUXL(JC,KC)*(BCPXXL(JC,KC)+FORNOW)

C           SUBTRACT FROM NEW VALUE OF L's
C           L1X UNCHANGED
            BCL5XL(JC,KC) = BCL1XL(JC,KC) - BCL5XL(JC,KC)

          ENDDO
        ENDDO

C       ADD TO CONSERVATIVE SOURCE TERMS
        DO KC = KBXLZL,KBXLZR
          DO JC = JBXLYL,JBXLYR

            DRHS(ISTAL,JC,KC) = DRHS(ISTAL,JC,KC)
     +                        - BCL5XL(JC,KC)*OVA2XL(JC,KC)

          ENDDO
        ENDDO

        DO ISPEC = 1,NSPEC

          DO KC = KBXLZL,KBXLZR
            DO JC = JBXLYL,JBXLYR

              YRHS(ISTAL,JC,KC,ISPEC) = YRHS(ISTAL,JC,KC,ISPEC)
     +               - BCL5XL(JC,KC)*OVA2XL(JC,KC)*STRYXL(JC,KC,ISPEC)

            ENDDO
          ENDDO

        ENDDO

      ENDIF  

C     =========================================================================


      RETURN
      END
