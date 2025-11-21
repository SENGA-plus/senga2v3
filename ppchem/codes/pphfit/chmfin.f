      SUBROUTINE CHMFIN 
 
C     *************************************************************************
C
C     CHMFIN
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
C     READS DATA FOR MULTI-SPECIES MULTI-STEP CHEMISTRY
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_pphfit.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION GIBLET
      INTEGER ISPEC,ISTEP,IBODY,ILIND,ITROE,ISRIF,IOTHR
      INTEGER JSPEC,JSTEP,JBODY,JLIND,JTROE,JSRIF,JOTHR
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

C     READ THE CHEMICAL DATA FILE
C     ---------------------------
C     -------------------------------------------------------------------------
      OPEN(UNIT=NCCHEM,FILE=FNCHEM,STATUS='OLD',FORM='FORMATTED')

C     -------------------------------------------------------------------------

C     READ AND IGNORE THE HEADER
      READ(NCCHEM,*)
      READ(NCCHEM,*)
      READ(NCCHEM,*)
      READ(NCCHEM,*)
      READ(NCCHEM,*)

C     -------------------------------------------------------------------------

C     SPECIES LIST
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NSPEC
      DO JSPEC = 1, NSPEC
        READ(NCCHEM,'(I5,3X,A)')ISPEC,SPCSYM(ISPEC)
      ENDDO

C     SPECIES DATA
      READ(NCCHEM,*)
      READ(NCCHEM,*)PREFGB
      DO JSPEC = 1,NSPEC
        READ(NCCHEM,'(I5,1PE12.4)')ISPEC,WMOLAR(ISPEC)
        READ(NCCHEM,'(1PE12.4)')CLEWIS(ISPEC)
        READ(NCCHEM,'(I5)')NTINT(ISPEC)
        DO ITINT = 1,NTINT(ISPEC)
          READ(NCCHEM,'(2(1PE12.4),I5)')TINTLO(ITINT,ISPEC),
     +                  TINTHI(ITINT,ISPEC),NCOFCP(ITINT,ISPEC)
          DO ICP = 1,NCOFCP(ITINT,ISPEC)
            READ(NCCHEM,'(1PE15.7)')AMOLCP(ICP,ITINT,ISPEC)
          ENDDO
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

C     STEP RATE DATA
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NSTEP
      DO JSTEP = 1, NSTEP
      READ(NCCHEM,'(I5,3(1PE12.4))')ISTEP,(RPARAM(ICP,ISTEP),ICP=1,3)
      ENDDO

C     -------------------------------------------------------------------------

C     STEP SPECIES-LIST
      READ(NCCHEM,*)
      DO JSTEP = 1,NSTEP
        READ(NCCHEM,'(2I5)')ISTEP,NSSLEN(ISTEP)
        DO JSPEC = 1, NSSLEN(ISTEP)
          READ(NCCHEM,'(2I5,I8)')ISTEP,ISPEC,NSSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP REACTANT-LIST
      READ(NCCHEM,*)
      DO JSTEP = 1,NSTEP
        READ(NCCHEM,'(2I5)')ISTEP,NRSLEN(ISTEP)
        DO JSPEC = 1, NRSLEN(ISTEP)
          READ(NCCHEM,'(2I5,I8)')ISTEP,ISPEC,NRSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP PRODUCT-LIST
      READ(NCCHEM,*)
      DO JSTEP = 1,NSTEP
        READ(NCCHEM,'(2I5)')ISTEP,NPSLEN(ISTEP)
        DO JSPEC = 1, NPSLEN(ISTEP)
          READ(NCCHEM,'(2I5,I8)')ISTEP,ISPEC,NPSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP REACTANT COEFFICIENT-LIST
      READ(NCCHEM,*)
      DO JSTEP = 1,NSTEP
        READ(NCCHEM,'(2I5)')ISTEP,NRCLEN(ISTEP)
        DO JSPEC = 1, NRCLEN(ISTEP)
          READ(NCCHEM,'(2I5,I8,1PE12.4)')ISTEP,ISPEC,
     +                    NRCPEC(ISPEC,ISTEP),CRSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     STEP PRODUCT COEFFICIENT-LIST
      READ(NCCHEM,*)
      DO JSTEP = 1,NSTEP
        READ(NCCHEM,'(2I5)')ISTEP,NPCLEN(ISTEP)
        DO JSPEC = 1, NPCLEN(ISTEP)
          READ(NCCHEM,'(2I5,I8,1PE12.4)')ISTEP,ISPEC,
     +                    NPCPEC(ISPEC,ISTEP),CPSPEC(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     SPECIES DELTA-LIST
      READ(NCCHEM,*)
      DO JSTEP = 1,NSTEP
        DO JSPEC = 1,NSSLEN(JSTEP)
          READ(NCCHEM,'(2I5,F5.1)')ISTEP,ISPEC,DIFFMU(ISPEC,ISTEP)
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

C     THIRD-BODY LIST
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NBODY
      DO JBODY = 1, NBODY
        READ(NCCHEM,'(I5,3X,A)')IBODY,BDYSYM(IBODY)
      ENDDO

C     THIRD-BODY STEP-LIST
      READ(NCCHEM,*)
      IF(NBODY.GT.0)THEN
        DO JSTEP = 1, NSTEP
          READ(NCCHEM,'(I5,I8)')ISTEP,MBLIST(ISTEP)
        ENDDO
      ENDIF

C     THIRD-BODY EFFICIENCIES
      READ(NCCHEM,*)
      DO JBODY = 1,NBODY
        DO JSPEC = 1,NSPEC
          READ(NCCHEM,'(2I5,1PE12.4)')IBODY,ISPEC,EFFY3B(ISPEC,IBODY)
        ENDDO
      ENDDO

C     -------------------------------------------------------------------------

C     GIBBS STEP-LIST
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NGIBB
      IF(NGIBB.GT.0)THEN
        DO JSTEP = 1, NSTEP
          READ(NCCHEM,'(I5,I8)')ISTEP,MGLIST(ISTEP)
        ENDDO
      ENDIF

C     -------------------------------------------------------------------------

C     LINDEMANN STEP-LIST
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NLIND
      IF(NLIND.GT.0)THEN
        DO JSTEP = 1, NSTEP
          READ(NCCHEM,'(I5,I8)')ISTEP,MLLIST(ISTEP)
        ENDDO
      ENDIF

C     LINDEMANN STEP RATE DATA
      READ(NCCHEM,*)
      DO JLIND = 1, NLIND
        READ(NCCHEM,'(I5,4(1PE12.4))')ILIND,(RCLIND(ICP,ILIND),ICP=1,4)
      ENDDO

C     -------------------------------------------------------------------------

C     TROE FORM STEP-LIST
C     RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NTROE
      IF(NTROE.GT.0)THEN
        DO JSTEP = 1, NSTEP
          READ(NCCHEM,'(I5,I8)')ISTEP,MTLIST(ISTEP)
        ENDDO
      ENDIF

C     TROE FORM STEP RATE DATA
      READ(NCCHEM,*)
      DO JTROE = 1, NTROE
        READ(NCCHEM,'(I5,6(1PE12.4))')ITROE,(RCTROE(ICP,ITROE),ICP=1,6)
      READ(NCCHEM,'(I5,3F12.4,5F7.3)')ITROE,(RCTROE(ICP,ITROE),ICP=7,14)
      ENDDO

C     -------------------------------------------------------------------------

C     SRI FORM STEP-LIST
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NSRIF
      IF(NSRIF.GT.0)THEN
        DO JSTEP = 1, NSTEP
          READ(NCCHEM,'(I5,I8)')ISTEP,MSLIST(ISTEP)
        ENDDO
      ENDIF

C     SRI FORM STEP RATE DATA
      READ(NCCHEM,*)
      DO JSRIF = 1, NSRIF
        READ(NCCHEM,'(I5,3(1PE12.4))')ISRIF,(RCSRIF(ICP,ISRIF),ICP=1,3)
        READ(NCCHEM,'(I5,5(1PE12.4))')ISRIF,(RCSRIF(ICP,ISRIF),ICP=4,8)
      ENDDO

C     -------------------------------------------------------------------------

C     RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
C     OTHER FORM STEP-LIST
      READ(NCCHEM,*)
      READ(NCCHEM,'(I5)')NOTHR
      IF(NOTHR.GT.0)THEN
        DO JSTEP = 1, NSTEP
          READ(NCCHEM,'(I5,I8)')ISTEP,MOLIST(ISTEP)
        ENDDO
      ENDIF

C     OTHER FORM STEP RATE DATA
      READ(NCCHEM,*)
      DO JOTHR = 1, NOTHR
        READ(NCCHEM,'(I5,3(1PE12.4))')IOTHR,(RCOTHR(ICP,IOTHR),ICP=1,3)
      ENDDO

C     -------------------------------------------------------------------------

C     READ END-OF-FILE LINE
      READ(NCCHEM,*)
      CLOSE(NCCHEM)

C     ==========================================================================

C     NUMBER OF CP POLYNOMIAL COEFFICIENTS
C     NUMBER OF CP POLYNOMIAL COEFFICIENTS MINUS ONE
C     INDEX NUMBERS OF ENTHALPY AND ENTROPY COEFFICIENTS
      DO ISPEC = 1,NSPEC
        DO ITINT = 1,NTINT(ISPEC)
          NCPOLY(ITINT,ISPEC) = NCOFCP(ITINT,ISPEC)-2
          NCPOM1(ITINT,ISPEC) = NCPOLY(ITINT,ISPEC)-1
          NCENTH(ITINT,ISPEC) = NCOFCP(ITINT,ISPEC)-1
          NCENPY(ITINT,ISPEC) = NCOFCP(ITINT,ISPEC)
        ENDDO
      ENDDO

C     ==========================================================================

C     SPECIFIC HEAT CAPACITY CP PER UNIT MASS
      DO ISPEC = 1,NSPEC
        OVWMOL(ISPEC) = ONE/WMOLAR(ISPEC)
        DO ITINT = 1,NTINT(ISPEC)
          DO ICP = 1,NCOFCP(ITINT,ISPEC)
            AMASCP(ICP,ITINT,ISPEC)
     +      = AMOLCP(ICP,ITINT,ISPEC)*RGUNIV*OVWMOL(ISPEC)
          ENDDO
        ENDDO
      ENDDO

C     COEFFICIENTS FOR ENTHALPY PER UNIT MASS
      DO ISPEC = 1,NSPEC
        DO ITINT = 1,NTINT(ISPEC)
          AMASCH(1,ITINT,ISPEC) = AMASCP(1,ITINT,ISPEC)
          DO ICP = 2,NCPOLY(ITINT,ISPEC)
            AMASCH(ICP,ITINT,ISPEC) = AMASCP(ICP,ITINT,ISPEC)/REAL(ICP)
          ENDDO
          AMASCH(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
     +    = AMASCP(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
          AMASCH(NCENPY(ITINT,ISPEC),ITINT,ISPEC) = ZERO
        ENDDO
      ENDDO

C     COEFFICIENTS FOR ENTROPY PER UNIT MASS
      DO ISPEC = 1,NSPEC
        DO ITINT = 1,NTINT(ISPEC)
          AMASCS(1,ITINT,ISPEC) = AMASCP(1,ITINT,ISPEC)
          DO ICP = 2,NCPOLY(ITINT,ISPEC)
            AMASCS(ICP,ITINT,ISPEC) = AMASCP(ICP,ITINT,ISPEC)
     +                               /REAL(ICP-1)
          ENDDO
          AMASCS(NCENTH(ITINT,ISPEC),ITINT,ISPEC) = ZERO
          AMASCS(NCENPY(ITINT,ISPEC),ITINT,ISPEC)
     +    = AMASCP(NCENPY(ITINT,ISPEC),ITINT,ISPEC)
        ENDDO
      ENDDO

C     COEFFICIENTS FOR GIBBS FUNCTION PER MOLE
C     ACTUALLY GIBBS/(R^0 T) WITH PRESSURE TERM
      GIBLET = LOG(PREFGB/RGUNIV)
      DO ISPEC = 1,NSPEC
        DO ITINT = 1,NTINT(ISPEC)
          AMOLGB(1,ITINT,ISPEC)= AMOLCP(NCENPY(ITINT,ISPEC),ITINT,ISPEC)
     +                         - AMOLCP(1,ITINT,ISPEC)
     +                         + GIBLET
          DO ICP = 2,NCPOLY(ITINT,ISPEC)
            AMOLGB(ICP,ITINT,ISPEC) = AMOLCP(ICP,ITINT,ISPEC)
     +                               /REAL(ICP*(ICP-1))
          ENDDO
          AMOLGB(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
     +         = AMOLCP(NCENTH(ITINT,ISPEC),ITINT,ISPEC)
          AMOLGB(NCENPY(ITINT,ISPEC),ITINT,ISPEC)
     +         = AMOLCP(1,ITINT,ISPEC) - ONE
        ENDDO
      ENDDO

CC     SPECIFIC HEAT CAPACITY CP PER MOLE
C      DO ISPEC = 1,NSPEC
C        DO ITINT = 1,NTINT(ISPEC)
C          DO ICP = 1,NCOFCP(ITINT,ISPEC)
C            AMOLCP(ICP,ITINT,ISPEC) = AMOLCP(ICP,ITINT,ISPEC)*RGUNIV
C          ENDDO
C        ENDDO
C      ENDDO

C     ==========================================================================


      RETURN
      END
