      SUBROUTINE DIFOUT 
 
C     *************************************************************************
C
C     DIFOUT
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
C     OUTPUTS FILTERED DATA FOR MOLECULAR TRANSPORT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_ppdfit.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      INTEGER JSPEC,KSPEC,JCOEFF      


C     BEGIN
C     =====

C     =========================================================================

C     WRITE THE MOLECULAR TRANSPORT DATA FILE
C     ---------------------------------------
      OPEN(UNIT=NCOUTP,FILE=FNOUTP,STATUS='UNKNOWN',FORM='FORMATTED')

C     =========================================================================

C     WRITE THE HEADER
      WRITE(NCOUTP,*)"***********************************"
      WRITE(NCOUTP,*)"*                                 *" 
      WRITE(NCOUTP,*)"* mol trans data file (refitted)  *"
      WRITE(NCOUTP,*)"*                                 *"
      WRITE(NCOUTP,*)"***********************************"

C     -------------------------------------------------------------------------

C     SPECIES LIST
      WRITE(NCOUTP,*)"Species list:"
      WRITE(NCOUTP,'(I5)')NSPEC
      DO JSPEC = 1, NSPEC
        WRITE(NCOUTP,'(I5,3X,A10)')JSPEC,SPCDIF(JSPEC)
      ENDDO

C     -------------------------------------------------------------------------

C     REFERENCE DATA
      WRITE(NCOUTP,*)'Molecular transport reference data:'
      WRITE(NCOUTP,'(2(1PE12.4))')PDIFGB,TDIFGB

C     -------------------------------------------------------------------------

      WRITE(NCOUTP,*)'Viscosity'
      DO JSPEC = 1,NSPEC
        WRITE(NCOUTP,'(2I5)')JSPEC,NCOVIS
        WRITE(NCOUTP,'(5(1PE15.7))')
     +       (VISCCO(JCOEFF,JSPEC),JCOEFF=1,NCOVIS)
      ENDDO

C     -------------------------------------------------------------------------

      WRITE(NCOUTP,*)'Thermal conductivity'
      DO JSPEC = 1,NSPEC
        WRITE(NCOUTP,'(2I5)')JSPEC,NCOCON
        WRITE(NCOUTP,'(5(1PE15.7))')
     +       (CONDCO(JCOEFF,JSPEC),JCOEFF=1,NCOCON)
      ENDDO

C     -------------------------------------------------------------------------

      WRITE(NCOUTP,*)'Binary diffusion coefficient'
      DO JSPEC = 1,NSPEC
        WRITE(NCOUTP,'(2I5)')JSPEC,NCODIF
        DO KSPEC = 1,JSPEC
          WRITE(NCOUTP,'(I5,5(1PE15.7))')KSPEC,
     +         (DIFFCO(JCOEFF,KSPEC,JSPEC),JCOEFF=1,NCODIF)
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

      WRITE(NCOUTP,*)'Thermal diffusion ratio'
      DO JSPEC = 1,NSPEC
        WRITE(NCOUTP,'(2I5)')JSPEC,NCOTDR
        DO KSPEC = 1,JSPEC-1
          WRITE(NCOUTP,'(I5,5(1PE15.7))')KSPEC,
     +         (TDRCCO(JCOEFF,KSPEC,JSPEC),JCOEFF=1,NCOTDR)
        ENDDO
      ENDDO

C     =========================================================================

C     WRITE END-OF-FILE LINE
      WRITE(NCOUTP,*)"End of file"
      CLOSE(NCOUTP)

C     ==========================================================================


      RETURN
      END
