      SUBROUTINE DIFDIN 
 
C     *************************************************************************
C
C     DIFDIN
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     10-SEP-2020:  CREATED
C      
C     DESCRIPTION
C     -----------
C     READS DATA FOR MOLECULAR TRANSPORT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_ppdfit.h'
C     -------------------------------------------------------------------------


C     PARAMETERS
C     ==========
      DOUBLE PRECISION WMLTOL
      PARAMETER(WMLTOL = 1.0D-3)
      DOUBLE PRECISION EIGHT
      PARAMETER(EIGHT = 8.0D0)


C     LOCAL DATA
C     ==========
      INTEGER ISPEC,JSPEC,KSPEC,LSPEC,JCOEFF
 

C     BEGIN
C     =====

C     =========================================================================

C     READ THE MOLECULAR TRANSPORT DATA FILE
C     --------------------------------------
      OPEN(UNIT=NCDIFF,FILE=FNDIFF,STATUS='OLD',FORM='FORMATTED')

C     ---------------------------------------------------------------------

C     READ AND IGNORE THE HEADER
      READ(NCDIFF,*)
      READ(NCDIFF,*)
      READ(NCDIFF,*)
      READ(NCDIFF,*)
      READ(NCDIFF,*)

C     ---------------------------------------------------------------------

C     READ SPECIES LIST AND CHECK AGAINST CHEMICAL DATA
      READ(NCDIFF,*)
      READ(NCDIFF,'(I5)')NSPEC
      DO JSPEC = 1, NSPEC
        READ(NCDIFF,'(I5,3X,A)')ISPEC,SPCDIF(ISPEC)
      ENDDO

C     MOLECULAR TRANSPORT DATA
      READ(NCDIFF,*)
      READ(NCDIFF,*)PDIFGB,TDIFGB

      READ(NCDIFF,*)
      DO JSPEC = 1,NSPEC
        READ(NCDIFF,*)ISPEC,NCOVIS
        IF(ISPEC.NE.JSPEC)THEN
          WRITE(6,*)'PPDFIT: viscosity data: species ID mismatch'
          WRITE(6,*)'        expected:',JSPEC,';  actual',ISPEC
        ENDIF
        READ(NCDIFF,*)
     +      (VISCCO(JCOEFF,JSPEC),JCOEFF=1,NCOVIS)
      ENDDO

      READ(NCDIFF,*)
      DO JSPEC = 1,NSPEC
        READ(NCDIFF,*)ISPEC,NCOCON
        IF(ISPEC.NE.JSPEC)THEN
          WRITE(6,*)'PPDFIT: conductivity data: species ID mismatch'
          WRITE(6,*)'        expected:',JSPEC,';  actual',ISPEC
        ENDIF
        READ(NCDIFF,*)
     +      (CONDCO(JCOEFF,JSPEC),JCOEFF=1,NCOCON)
      ENDDO

      READ(NCDIFF,*)
      DO JSPEC = 1,NSPEC
        READ(NCDIFF,*)ISPEC,NCODIF
        IF(ISPEC.NE.JSPEC)THEN
          WRITE(6,*)'PPDFIT: diffusivity data: species ID mismatch'
          WRITE(6,*)'(alpha) expected:',JSPEC,';  actual',ISPEC
        ENDIF
        DO KSPEC = 1,JSPEC
          READ(NCDIFF,*)LSPEC,
     +        (DIFFCO(JCOEFF,KSPEC,JSPEC),JCOEFF=1,NCODIF)
          IF(LSPEC.NE.KSPEC)THEN
            WRITE(6,*)'PPDFIT: diffusivity data: species ID mismatch'
            WRITE(6,*)'(beta)  expected:',KSPEC,';  actual',LSPEC
          ENDIF
        ENDDO
      ENDDO

      READ(NCDIFF,*)
      DO JSPEC = 1,NSPEC
        READ(NCDIFF,*)ISPEC,NCOTDR
        IF(ISPEC.NE.JSPEC)THEN
          WRITE(6,*)'PPDFIT: TDR data: species ID mismatch'
          WRITE(6,*)'(alpha) expected:',JSPEC,';  actual',ISPEC
        ENDIF
        DO KSPEC = 1,JSPEC-1
          READ(NCDIFF,*)LSPEC,
     +        (TDRCCO(JCOEFF,KSPEC,JSPEC),JCOEFF=1,NCOTDR)
          IF(LSPEC.NE.KSPEC)THEN
            WRITE(6,*)'PPDFIT: TDR data: species ID mismatch'
            WRITE(6,*)'(beta)  expected:',KSPEC,';  actual',LSPEC
          ENDIF
        ENDDO
      ENDDO

C     ---------------------------------------------------------------------

C     READ END-OF-FILE LINE
      READ(NCDIFF,*)
      CLOSE(NCDIFF)

C     =========================================================================

C     DERIVED DATA
      NCOVM1 = NCOVIS - 1
      NCOCM1 = NCOCON - 1
      NCODM1 = NCODIF - 1
      NCOTM1 = NCOTDR - 1

C     =========================================================================


      RETURN
      END
