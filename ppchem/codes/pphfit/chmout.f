      SUBROUTINE CHMOUT 
 
C     *************************************************************************
C
C     CHMOUT
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     28-MAR-2017:  CREATED
C     28-JUL-2023:  RSC UPDATE TROE STEP RATE DATA
C     28-JUL-2023:  RSC INTRODUCE OTHER STEP RATE DATA
C      
C     DESCRIPTION
C     -----------
C     OUTPUTS FILTERED DATA FOR MULTI-SPECIES MULTI-STEP CHEMISTRY
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_pphfit.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      INTEGER ISPEC,ISTEP,IBODY,ILIND,ITROE,ISRIF,IOTHR
      INTEGER ITINT,ICP
      

C     BEGIN
C     =====

C     =========================================================================

C     GLOBAL DATA
C     -----------
C     NSPEC total no of species
C     NSTEP total no of steps
C     NBODY total no of third bodies
C     NGIBB total no of Gibbs steps
C     NLIND total no of Lindemann steps
C     NTROE total no of Troe steps
C     NSRIF total no of SRI steps
C     NSPCMX max no of species
C     NSTPMX max no of steps
C     NSSMAX max length of step species-list
C     NRSMAX max length of step reactant- and product-lists
C     NBDYMX max no of third bodies
C     NLLMAX max no of Lindemann steps
C     RPARAM(1,NSTPMX) pre-exponential factor ln(A)
C     RPARAM(2,NSTPMX) temperature exponent n
C     RPARAM(3,NSTPMX) activation energy E/R0
C     NSSPEC(NSSMAX,NSTPMX) is the step species-list
C     NRSPEC(NRSMAX,NSTPMX) is the step reactant-list
C     NPSPEC(NRSMAX,NSTPMX) is the step product-list
C     NRCPEC(NRSMAX,NSTPMX) is the step coefficient reactant-list
C     NPCPEC(NRSMAX,NSTPMX) is the step coefficient product-list
C     NSSLEN(NSTPMX) contains the length of the species-list for each step
C     NRSLEN(NSTPMX) contains the length of the reactant-list for each step
C     NPSLEN(NSTPMX) contains the length of the product-list for each step
C     NRCLEN(NSTPMX) contains the length of the reactant coefficient-list for
C                    each step
C     NPCLEN(NSTPMX) contains the length of the reactant coefficient-list for
C                    each step
C     WMOLAR(NSPCMX) molar mass of species
C     OVWMOL(NSPCMX) reciprocal of molar mass of species
C     DIFFMU(NSSMAX,NSTPMX) is the species delta-mu for each step
C     DIFFMW(NSSMAX,NSTPMX) is the species delta-mu (times molar mass)
C                           for each step
C     CRSPEC(NSSMAX,NSTPMX) is the reactant stoichiometric coefficient-list
C                           for each step
C     CPSPEC(NSSMAX,NSTPMX) is the product stoichiometric coefficient-list
C                           for each step
C     MBLIST(NSTPMX) contains 0 if no third body in a step
C                    else contains the index number of the third body
C     MGLIST(NSTPMX) contains 0 if no Gibbs function evaluation in a step
C                    else contains the index number of the Gibbs step
C     MLLIST(NSTPMX) contains 0 if no Lindemann rate in a step
C                    else contains the index number of the Lindemann step
C     MTLIST(NSTPMX) contains 0 if no Troe form rate in a step
C                    else contains the index number of the Troe form step
C     MSLIST(NSTPMX) contains 0 if no SRI form rate in a step
C                    else contains the index number of the SRI form step
C     EFFY3B(NSPCMX,NBDYMX) contains the third-body efficiencies
C     RCLIND(1,MLLIST(NSTPMX)) Lindemann rate pre-exponential factor ln(A)
C     RCLIND(2,MLLIST(NSTPMX)) Lindemann rate temperature exponent n
C     RCLIND(3,MLLIST(NSTPMX)) Lindemann rate activation energy E/R0
C     RCLIND(4,MLLIST(NSTPMX)) Lindemann rate broadening factor
C     RCTROE(1,MTLIST(NSTPMX)) Troe form rate pre-exponential factor ln(A)
C     RCTROE(2,MTLIST(NSTPMX)) Troe form rate temperature exponent n
C     RCTROE(3,MTLIST(NSTPMX)) Troe form rate activation energy E/R0
C     RCTROE(4,MTLIST(NSTPMX)) Troe form rate temperature parameter no 1*
C     RCTROE(5,MTLIST(NSTPMX)) Troe form rate temperature parameter no 2*
C     RCTROE(6,MTLIST(NSTPMX)) Troe form rate temperature parameter no 3*
C     RCTROE(7,MTLIST(NSTPMX)) Troe form rate temperature term const no 1
C     RCTROE(8,MTLIST(NSTPMX)) Troe form rate temperature term const no 2
C     RCTROE(9,MTLIST(NSTPMX)) Troe form rate temperature term const no 3
C     RCTROE(10,MTLIST(NSTPMX)) Troe form rate c-const no 1
C     RCTROE(11,MTLIST(NSTPMX)) Troe form rate c-const no 2
C     RCTROE(12,MTLIST(NSTPMX)) Troe form rate n-const no 1
C     RCTROE(13,MTLIST(NSTPMX)) Troe form rate n-const no 2
C     RCTROE(14,MTLIST(NSTPMX)) Troe form rate d-const
C     RCSRIF(1,MSLIST(NSTPMX)) SRI form rate pre-exponential factor ln(A)
C     RCSRIF(2,MSLIST(NSTPMX)) SRI form rate temperature exponent n
C     RCSRIF(3,MSLIST(NSTPMX)) SRI form rate activation energy E/R0
C     RCSRIF(4,MSLIST(NSTPMX)) SRI form rate parameter a
C     RCSRIF(5,MSLIST(NSTPMX)) SRI form rate parameter b
C     RCSRIF(6,MSLIST(NSTPMX)) SRI form rate parameter c
C     RCSRIF(7,MSLIST(NSTPMX)) SRI form rate parameter d
C     RCSRIF(8,MSLIST(NSTPMX)) SRI form rate parameter e
C     RCOTHR(1,MOLIST(NSTPMX)) Other form rate pre-exponential factor ln(A)
C     RCOTHR(2,MOLIST(NSTPMX)) Other form rate temperature exponent n
C     RCOTHR(3,MOLIST(NSTPMX)) Other form rate activation energy E/R0

C     =========================================================================

C     WRITE THE THERMOCHEMICAL DATA FILE
C     ----------------------------------
C     -------------------------------------------------------------------------
      OPEN(UNIT=NCCOUT,FILE=FNCOUT,STATUS='UNKNOWN',FORM='FORMATTED')

C     -------------------------------------------------------------------------

C     WRITE THE HEADER
      WRITE(NCCOUT,*)"******************************"
      WRITE(NCCOUT,*)"*                            *" 
      WRITE(NCCOUT,*)"*  chem data file for 1step  *"
      WRITE(NCCOUT,*)"*  single T interval         *" 
      WRITE(NCCOUT,*)"******************************"

C     -------------------------------------------------------------------------

C     SPECIES LIST
      WRITE(NCCOUT,*)"Species list:"
      WRITE(NCCOUT,'(I5)')NSPEC
      DO ISPEC = 1, NSPEC
        WRITE(NCCOUT,'(I5,3X,A10)')ISPEC,SPCSYM(ISPEC)
      ENDDO

C     SPECIES DATA
      WRITE(NCCOUT,*)"Species data:"
      WRITE(NCCOUT,'(1PE12.4)')PREFGB
      DO ISPEC = 1,NSPEC
        WRITE(NCCOUT,'(I5,1PE12.4)')ISPEC,WMOLAR(ISPEC)
        WRITE(NCCOUT,'(1PE12.4)')CLEWIS(ISPEC)
        WRITE(NCCOUT,'(I5)')NFTINT(ISPEC)
        DO ITINT = 1,NFTINT(ISPEC)
          WRITE(NCCOUT,'(2(1PE12.4),I5)')TFNTLO(ITINT,ISPEC),
     +                  TFNTHI(ITINT,ISPEC),NFITCP(ITINT,ISPEC)
          DO ICP = 1,NFITCP(ITINT,ISPEC)
            WRITE(NCCOUT,'(1PE15.7)')AFITCP(ICP,ITINT,ISPEC)
          ENDDO
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

C     STEP RATE DATA
      WRITE(NCCOUT,*)"Step rate data:"
      WRITE(NCCOUT,'(I5)')NSTEP
      DO ISTEP = 1, NSTEP
      WRITE(NCCOUT,'(I5,3(1PE12.4))')ISTEP,(RPARAM(ICP,ISTEP),ICP=1,3)
      ENDDO

C     -------------------------------------------------------------------------

C     STEP SPECIES-LIST
      WRITE(NCCOUT,*)"Step species-list:"
      DO ISTEP = 1,NSTEP
        WRITE(NCCOUT,'(2I5)')ISTEP,NSSLEN(ISTEP)
        DO ISPEC = 1, NSSLEN(ISTEP)
          WRITE(NCCOUT,'(2I5,I8)')ISTEP,ISPEC,NSSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP REACTANT-LIST
      WRITE(NCCOUT,*)"Step reactant-list:"
      DO ISTEP = 1,NSTEP
        WRITE(NCCOUT,'(2I5)')ISTEP,NRSLEN(ISTEP)
        DO ISPEC = 1, NRSLEN(ISTEP)
          WRITE(NCCOUT,'(2I5,I8)')ISTEP,ISPEC,NRSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP PRODUCT-LIST
      WRITE(NCCOUT,*)"Step product-list:"
      DO ISTEP = 1,NSTEP
        WRITE(NCCOUT,'(2I5)')ISTEP,NPSLEN(ISTEP)
        DO ISPEC = 1, NPSLEN(ISTEP)
          WRITE(NCCOUT,'(2I5,I8)')ISTEP,ISPEC,NPSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP REACTANT COEFFICIENT-LIST
      WRITE(NCCOUT,*)"Step reactant coefficient-list:"
      DO ISTEP = 1,NSTEP
        WRITE(NCCOUT,'(2I5)')ISTEP,NRCLEN(ISTEP)
        DO ISPEC = 1, NRCLEN(ISTEP)
          WRITE(NCCOUT,'(2I5,I8,1PE12.4)')ISTEP,ISPEC,
     +                    NRCPEC(ISPEC,ISTEP),CRSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP PRODUCT COEFFICIENT-LIST
      WRITE(NCCOUT,*)"Step product coefficient-list:"
      DO ISTEP = 1,NSTEP
        WRITE(NCCOUT,'(2I5)')ISTEP,NPCLEN(ISTEP)
        DO ISPEC = 1, NPCLEN(ISTEP)
          WRITE(NCCOUT,'(2I5,I8,1PE12.4)')ISTEP,ISPEC,
     +                    NPCPEC(ISPEC,ISTEP),CPSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     SPECIES DELTA-LIST
      WRITE(NCCOUT,*)"Species delta-list:"
      DO ISTEP = 1,NSTEP
        DO ISPEC = 1,NSSLEN(ISTEP)
          WRITE(NCCOUT,'(2I5,F5.1)')ISTEP,ISPEC,DIFFMU(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

C     THIRD-BODY LIST
      WRITE(NCCOUT,*)"Third-body list:"
      WRITE(NCCOUT,'(I5)')NBODY
      DO IBODY = 1, NBODY
        WRITE(NCCOUT,'(I5,3X,A)')IBODY,BDYSYM(IBODY)
      ENDDO

C     THIRD-BODY STEP-LIST
      WRITE(NCCOUT,*)"Third-body step list:"
      IF(NBODY.GT.0)THEN
        DO ISTEP = 1, NSTEP
          WRITE(NCCOUT,'(I5,I8)')ISTEP,MBLIST(ISTEP)
        ENDDO
      ENDIF

C     THIRD-BODY EFFICIENCIES
      WRITE(NCCOUT,*)"Third-body efficiencies:"
      DO IBODY = 1,NBODY
        DO ISPEC = 1,NSPEC
          WRITE(NCCOUT,'(2I5,1PE12.4)')IBODY,ISPEC,EFFY3B(ISPEC,IBODY)
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

C     GIBBS STEP-LIST
      WRITE(NCCOUT,*)"Gibbs step-list:"
      WRITE(NCCOUT,'(I5)')NGIBB
      IF(NGIBB.GT.0)THEN
        DO ISTEP = 1, NSTEP
          WRITE(NCCOUT,'(I5,I8)')ISTEP,MGLIST(ISTEP)
        ENDDO
      ENDIF

C     -------------------------------------------------------------------------

C     LINDEMANN STEP-LIST
      WRITE(NCCOUT,*)"Lindemann step-list:"
      WRITE(NCCOUT,'(I5)')NLIND
      IF(NLIND.GT.0)THEN
        DO ISTEP = 1, NSTEP
          WRITE(NCCOUT,'(I5,I8)')ISTEP,MLLIST(ISTEP)
        ENDDO
      ENDIF

C     LINDEMANN STEP RATE DATA
      WRITE(NCCOUT,*)"Lindemann step rate data:"
      DO ILIND = 1, NLIND
        WRITE(NCCOUT,'(I5,4(1PE12.4))')ILIND,(RCLIND(ICP,ILIND),ICP=1,4)
      ENDDO

C     -------------------------------------------------------------------------

C     TROE FORM STEP-LIST
      WRITE(NCCOUT,*)"Troe step-list:"
      WRITE(NCCOUT,'(I5)')NTROE
      IF(NTROE.GT.0)THEN
        DO ISTEP = 1, NSTEP
          WRITE(NCCOUT,'(I5,I8)')ISTEP,MTLIST(ISTEP)
        ENDDO
      ENDIF

C     TROE FORM STEP RATE DATA
C     RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
      WRITE(NCCOUT,*)"Troe step rate data:"
      DO ITROE = 1, NTROE
      WRITE(NCCOUT,'(I5,6(1PE12.4))')ITROE,(RCTROE(ICP,ITROE),ICP=1,6)
      WRITE(NCCOUT,'(I5,3F12.4,5F7.3)')ITROE,
     +                      (RCTROE(ICP,ITROE),ICP=7,14)
      ENDDO

C     -------------------------------------------------------------------------

C     SRI FORM STEP-LIST
      WRITE(NCCOUT,*)"SRI step-list:"
      WRITE(NCCOUT,'(I5)')NSRIF
      IF(NSRIF.GT.0)THEN
        DO ISTEP = 1, NSTEP
          WRITE(NCCOUT,'(I5,I8)')ISTEP,MSLIST(ISTEP)
        ENDDO
      ENDIF

C     SRI FORM STEP RATE DATA
      WRITE(NCCOUT,*)"SRI step rate data:"
      DO ISRIF = 1, NSRIF
        WRITE(NCCOUT,'(I5,3(1PE12.4))')ISRIF,(RCSRIF(ICP,ISRIF),ICP=1,3)
        WRITE(NCCOUT,'(I5,5(1PE12.4))')ISRIF,(RCSRIF(ICP,ISRIF),ICP=4,8)
      ENDDO

C     -------------------------------------------------------------------------

C     RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
C     OTHER FORM STEP-LIST
      WRITE(NCCOUT,*)"Other step-list:"
      WRITE(NCCOUT,'(I5)')NOTHR
      IF(NOTHR.GT.0)THEN
        DO ISTEP = 1, NSTEP
          WRITE(NCCOUT,'(I5,I8)')ISTEP,MOLIST(ISTEP)
        ENDDO
      ENDIF

C     OTHER FORM STEP RATE DATA
      WRITE(NCCOUT,*)"Other step rate data:"
      DO IOTHR = 1, NOTHR
        WRITE(NCCOUT,'(I5,3(1PE12.4))')IOTHR,(RCOTHR(ICP,IOTHR),ICP=1,3)
      ENDDO

C     -------------------------------------------------------------------------

C     WRITE END-OF-FILE LINE
      WRITE(NCCOUT,*)"End of file"
      CLOSE(NCCOUT)

C     ==========================================================================


      RETURN
      END
