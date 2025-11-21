      PROGRAM S2MORF


C     *************************************************************************
C
C     s2MORF
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     02-FEB-2022:  CREATED
C
C     DESCRIPTION
C     -----------
C     DIRECT NUMERICAL SIMULATION CODE SENGA2
C     MORPHING TOOL
C     CONVERTS A PARALLEL DECOMPOSITION OF THE COMPUTATIONAL DOMAIN
C     INTO A DIFFERENT PARALLEL DECOMPOSITION OF THE SAME DOMAIN
C
C     *************************************************************************


C     PARAMETERS
C     ==========
      INTEGER NXSIZO,NYSIZO,NZSIZO
      PARAMETER(NXSIZO = 64, NYSIZO = 64, NZSIZO = 64)
      INTEGER NXSIZI,NYSIZI,NZSIZI
      PARAMETER(NXSIZI = 64, NYSIZI = 64, NZSIZI = 64)
      INTEGER NSPCMX
      PARAMETER(NSPCMX = 16)

      INTEGER NXPMAX,NYPMAX,NZPMAX
      PARAMETER(NXPMAX = 4, NYPMAX = 4,NZPMAX = 4)

      INTEGER NCDMPI,NCDMPO
      PARAMETER(NCDMPI = 1, NCDMPO = 7)

      CHARACTER*4 PNDMPI,PNDMPO,PNXDAT
      PARAMETER(PNDMPI = 'dmpi', PNDMPO = 'dmpo', PNXDAT = '.dat')


C     GLOBAL DATA
C     ===========


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION YRUNO(NXSIZO,NYSIZO,NZSIZO,NSPCMX)
      DOUBLE PRECISION YRUNI(NXSIZI,NYSIZI,NZSIZI,NSPCMX)
      DOUBLE PRECISION DRUNO(NXSIZO,NYSIZO,NZSIZO)
      DOUBLE PRECISION URUNO(NXSIZO,NYSIZO,NZSIZO)
      DOUBLE PRECISION VRUNO(NXSIZO,NYSIZO,NZSIZO)
      DOUBLE PRECISION WRUNO(NXSIZO,NYSIZO,NZSIZO)
      DOUBLE PRECISION ERUNO(NXSIZO,NYSIZO,NZSIZO)
      DOUBLE PRECISION DRUNI(NXSIZI,NYSIZI,NZSIZI)
      DOUBLE PRECISION URUNI(NXSIZI,NYSIZI,NZSIZI)
      DOUBLE PRECISION VRUNI(NXSIZI,NYSIZI,NZSIZI)
      DOUBLE PRECISION WRUNI(NXSIZI,NYSIZI,NZSIZI)
      DOUBLE PRECISION ERUNI(NXSIZI,NYSIZI,NZSIZI)
      DOUBLE PRECISION ETIME,TSTEP,ERROLD,ERRLDR
      INTEGER NXNODI(NXPMAX),NYNODI(NYPMAX),NZNODI(NZPMAX)
      INTEGER NXNODO(NXPMAX),NYNODO(NYPMAX),NZNODO(NZPMAX)
      INTEGER NXGILO(NXPMAX),NYGILO(NYPMAX),NZGILO(NZPMAX)
      INTEGER NXGIHI(NXPMAX),NYGIHI(NYPMAX),NZGIHI(NZPMAX)
      INTEGER NXGOLO(NXPMAX),NYGOLO(NYPMAX),NZGOLO(NZPMAX)
      INTEGER NXGOHI(NXPMAX),NYGOHI(NYPMAX),NZGOHI(NZPMAX)
      INTEGER NXGLBL,NYGLBL,NZGLBL,NSPEC
      INTEGER NXNODE,NYNODE,NZNODE
      INTEGER NXPRCI,NYPRCI,NZPRCI
      INTEGER NXPRMI,NYPRMI,NZPRMI
      INTEGER NXPRCO,NYPRCO,NZPRCO
      INTEGER NXPRMO,NYPRMO,NZPRMO
      INTEGER NXNDIV,NYNDIV,NZNDIV
      INTEGER NXNREM,NYNREM,NZNREM
      INTEGER IXPRCI,IYPRCI,IZPRCI
      INTEGER IXPRMI,IYPRMI,IZPRMI,IPROMI
      INTEGER IXPRCO,IYPRCO,IZPRCO
      INTEGER IXPRMO,IYPRMO,IZPRMO,IPROMO
      INTEGER NXPILO,NYPILO,NZPILO,NXPIHI,NYPIHI,NZPIHI
      INTEGER IXGOLO,IYGOLO,IZGOLO,IXGOHI,IYGOHI,IZGOHI
      INTEGER NDFMTI,NDFMTO
      INTEGER IFLAGI,IFLAGO
      INTEGER IC,JC,KC,ICI,JCI,KCI,ICO,JCO,KCO,ISPEC
      CHARACTER*80 FNDMPI,FNDMPO
      CHARACTER*6 FNPROC
      CHARACTER*1 FNFLAG


C     BEGIN
C     =====

C     =========================================================================
 
C     INITIALISATION
C     ==============

C     READ THE MORPHER DATA FILE
C     FIRST FIVE LINES ARE A HEADER
      READ(5,*)
      READ(5,*)
      READ(5,*)
      READ(5,*)
      READ(5,*)
C     READ THE MORPHER DATA
      READ(5,*)
      READ(5,*)NXPRCI,NYPRCI,NZPRCI
      READ(5,*)
      READ(5,*)NXPRCO,NYPRCO,NZPRCO
      READ(5,*)
      READ(5,*)NDFMTI,NDFMTO

C     ECHO THE MORPHER DATA
      WRITE(6,*)'s2morf'
      WRITE(6,*)
      WRITE(6,*)'No of processors x,y,z; input'
      WRITE(6,*)NXPRCI,NYPRCI,NZPRCI
      WRITE(6,*)'No of processors x,y,z; output'
      WRITE(6,*)
      WRITE(6,*)NXPRCO,NYPRCO,NZPRCO
      WRITE(6,*)'Data file formats: input, output'
      WRITE(6,*)NDFMTI,NDFMTO
      WRITE(6,*)

C     NO OF PROCESSORS MINUS ONE
      NXPRMI = NXPRCI - 1
      NYPRMI = NYPRCI - 1
      NZPRMI = NZPRCI - 1
      NXPRMO = NXPRCO - 1
      NYPRMO = NYPRCO - 1
      NZPRMO = NZPRCO - 1

C     SET THE INPUT FLAG
      IFLAGI = 0
      WRITE(FNFLAG,'(I1)')IFLAGI

C     SET THE OUTPUT FLAG
      IFLAGO = 0

C     =========================================================================
 
C     READ THE INPUT FILES TO GET GLOBAL SIZES
C     ====================
      NXGLBL = 0
      NYGLBL = 0
      NZGLBL = 0

C     X-DIRECTION
      IYPRMI = 0
      IZPRMI = 0
      DO IXPRMI = 0, NXPRMI

C       INPUT PROCESSOR ID
        IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C       BUILD THE FILENAME
        WRITE(FNPROC,'(I6.6)')IPROMI
        FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
        WRITE(6,'(A)')FNDMPI

C       CHECK INPUT FORMAT
        IF(NDFMTI.EQ.0)THEN

C         UNFORMATTED DUMP INPUT
          OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',FORM='UNFORMATTED')
          REWIND(NCDMPI)
          READ(NCDMPI)NXNODE,NYNODE,NZNODE,NSPEC
          CLOSE(NCDMPI)

        ELSE

C         FORMATTED DUMP INPUT
          OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',FORM='FORMATTED')
          REWIND(NCDMPI)
          READ(NCDMPI,*)NXNODE,NYNODE,NZNODE,NSPEC
          CLOSE(NCDMPI)

        ENDIF
C       CHECK INPUT FORMAT

        IXPRCI = IXPRMI + 1
        NXNODI(IXPRCI) = NXNODE
        NXGLBL = NXGLBL + NXNODE
  
      ENDDO

C     -------------------------------------------------------------------------

C     Y-DIRECTION
      IXPRMI = 0
      IZPRMI = 0
      DO IYPRMI = 0, NYPRMI

C       INPUT PROCESSOR ID
        IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C       BUILD THE FILENAME
        WRITE(FNPROC,'(I6.6)')IPROMI
        FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
        WRITE(6,'(A)')FNDMPI

C       CHECK INPUT FORMAT
        IF(NDFMTI.EQ.0)THEN

C         UNFORMATTED DUMP INPUT
          OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',FORM='UNFORMATTED')
          REWIND(NCDMPI)
          READ(NCDMPI)NXNODE,NYNODE,NZNODE,NSPEC
          CLOSE(NCDMPI)

        ELSE

C         FORMATTED DUMP INPUT
          OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',FORM='FORMATTED')
          REWIND(NCDMPI)
          READ(NCDMPI,*)NXNODE,NYNODE,NZNODE,NSPEC
          CLOSE(NCDMPI)

        ENDIF
C       CHECK INPUT FORMAT

        IYPRCI = IYPRMI + 1
        NYNODI(IYPRCI) = NYNODE
        NYGLBL = NYGLBL + NYNODE
  
      ENDDO

C     -------------------------------------------------------------------------

C     Z-DIRECTION
      IXPRMI = 0
      IYPRMI = 0
      DO IZPRMI = 0, NZPRMI

C       INPUT PROCESSOR ID
        IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C       BUILD THE FILENAME
        WRITE(FNPROC,'(I6.6)')IPROMI
        FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
        WRITE(6,'(A)')FNDMPI

C       CHECK INPUT FORMAT
        IF(NDFMTI.EQ.0)THEN

C         UNFORMATTED DUMP INPUT
          OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',FORM='UNFORMATTED')
          REWIND(NCDMPI)
          READ(NCDMPI)NXNODE,NYNODE,NZNODE,NSPEC
          CLOSE(NCDMPI)

        ELSE

C         FORMATTED DUMP INPUT
          OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',FORM='FORMATTED')
          REWIND(NCDMPI)
          READ(NCDMPI,*)NXNODE,NYNODE,NZNODE,NSPEC
          CLOSE(NCDMPI)

        ENDIF
C       CHECK INPUT FORMAT

        IZPRCI = IZPRMI + 1
        NZNODI(IZPRCI) = NZNODE
        NZGLBL = NZGLBL + NZNODE
  
      ENDDO

C     REPORT
      WRITE(6,*)'Global domain sizes, x,y,z input allocation'
      WRITE(6,'(3I8)')NXGLBL,NYGLBL,NZGLBL
      WRITE(6,'(4I8)')(NXNODI(IXPRCI),IXPRCI = 1,NXPRCI)
      WRITE(6,'(4I8)')(NYNODI(IYPRCI),IYPRCI = 1,NYPRCI)
      WRITE(6,'(4I8)')(NZNODI(IZPRCI),IZPRCI = 1,NZPRCI)
      WRITE(6,*)

C     =========================================================================

C     INDEXING FOR THE INPUT FILES
C     ============================
      NXGILO(1) = 1
      DO IXPRCI = 2,NXPRCI
        IXPRMI = IXPRCI - 1
        NXGILO(IXPRCI) = NXNODI(IXPRMI) + NXGILO(IXPRMI) 
      ENDDO
      NXGIHI(1) = NXNODI(1)
      DO IXPRCI = 2,NXPRCI
        IXPRMI = IXPRCI - 1
        NXGIHI(IXPRCI) = NXNODI(IXPRCI) + NXGIHI(IXPRMI) 
      ENDDO

      NYGILO(1) = 1
      DO IYPRCI = 2,NYPRCI
        IYPRMI = IYPRCI - 1
        NYGILO(IYPRCI) = NYNODI(IYPRMI) + NYGILO(IYPRMI) 
      ENDDO
      NYGIHI(1) = NYNODI(1)
      DO IYPRCI = 2,NYPRCI
        IYPRMI = IYPRCI - 1
        NYGIHI(IYPRCI) = NYNODI(IYPRCI) + NYGIHI(IYPRMI) 
      ENDDO

      NZGILO(1) = 1
      DO IZPRCI = 2,NZPRCI
        IZPRMI = IZPRCI - 1
        NZGILO(IZPRCI) = NZNODI(IZPRMI) + NZGILO(IZPRMI) 
      ENDDO
      NZGIHI(1) = NZNODI(1)
      DO IZPRCI = 2,NZPRCI
        IZPRMI = IZPRCI - 1
        NZGIHI(IZPRCI) = NZNODI(IZPRCI) + NZGIHI(IZPRMI) 
      ENDDO

C     REPORT
      WRITE(6,*)'x,y,z input lo-hi global coords'
      WRITE(6,'(4I8)')(NXGILO(IXPRCI),IXPRCI = 1,NXPRCI)
      WRITE(6,'(4I8)')(NXGIHI(IXPRCI),IXPRCI = 1,NXPRCI)
      WRITE(6,'(4I8)')(NYGILO(IYPRCI),IYPRCI = 1,NYPRCI)
      WRITE(6,'(4I8)')(NYGIHI(IYPRCI),IYPRCI = 1,NYPRCI)
      WRITE(6,'(4I8)')(NZGILO(IZPRCI),IZPRCI = 1,NZPRCI)
      WRITE(6,'(4I8)')(NZGIHI(IZPRCI),IZPRCI = 1,NZPRCI)
      WRITE(6,*)

C     =========================================================================

C     INDEXING FOR THE OUTPUT FILES
C     =============================
      NXNDIV = NXGLBL/NXPRCO
      NXNREM = NXGLBL - NXPRCO*NXNDIV
      DO IXPRCO = 1,NXPRMO
        NXNODO(IXPRCO) = NXNDIV
      ENDDO
      NXNODO(NXPRCO) = NXNDIV + NXNREM

      NYNDIV = NYGLBL/NYPRCO
      NYNREM = NYGLBL - NYPRCO*NYNDIV
      DO IYPRCO = 1,NYPRMO
        NYNODO(IYPRCO) = NYNDIV
      ENDDO
      NYNODO(NYPRCO) = NYNDIV + NYNREM

      NZNDIV = NZGLBL/NZPRCO
      NZNREM = NZGLBL - NZPRCO*NZNDIV
      DO IZPRCO = 1,NZPRMO
        NZNODO(IZPRCO) = NZNDIV
      ENDDO
      NZNODO(NZPRCO) = NZNDIV + NZNREM

C     REPORT
      WRITE(6,*)'Global domain sizes, x,y,z output allocation'
      WRITE(6,'(3I8)')NXGLBL,NYGLBL,NZGLBL
      WRITE(6,'(4I8)')(NXNODO(IXPRCO),IXPRCO = 1,NXPRCO)
      WRITE(6,'(4I8)')(NYNODO(IYPRCO),IYPRCO = 1,NYPRCO)
      WRITE(6,'(4I8)')(NZNODO(IZPRCO),IZPRCO = 1,NZPRCO)
      WRITE(6,*)

      NXGOLO(1) = 1
      DO IXPRCO = 2,NXPRCO
        IXPRMO = IXPRCO - 1
        NXGOLO(IXPRCO) = NXNODO(IXPRMO) + NXGOLO(IXPRMO) 
      ENDDO
      NXGOHI(1) = NXNODO(1)
      DO IXPRCO = 2,NXPRCO
        IXPRMO = IXPRCO - 1
        NXGOHI(IXPRCO) = NXNODO(IXPRCO) + NXGOHI(IXPRMO) 
      ENDDO

      NYGOLO(1) = 1
      DO IYPRCO = 2,NYPRCO
        IYPRMO = IYPRCO - 1
        NYGOLO(IYPRCO) = NYNODO(IYPRMO) + NYGOLO(IYPRMO) 
      ENDDO
      NYGOHI(1) = NYNODO(1)
      DO IYPRCO = 2,NYPRCO
        IYPRMO = IYPRCO - 1
        NYGOHI(IYPRCO) = NYNODO(IYPRCO) + NYGOHI(IYPRMO) 
      ENDDO

      NZGOLO(1) = 1
      DO IZPRCO = 2,NZPRCO
        IZPRMO = IZPRCO - 1
        NZGOLO(IZPRCO) = NZNODO(IZPRMO) + NZGOLO(IZPRMO) 
      ENDDO
      NZGOHI(1) = NZNODO(1)
      DO IZPRCO = 2,NZPRCO
        IZPRMO = IZPRCO - 1
        NZGOHI(IZPRCO) = NZNODO(IZPRCO) + NZGOHI(IZPRMO) 
      ENDDO

C     REPORT
      WRITE(6,*)'x,y,z output lo-hi global coords'
      WRITE(6,'(4I8)')(NXGOLO(IXPRCO),IXPRCO = 1,NXPRCO)
      WRITE(6,'(4I8)')(NXGOHI(IXPRCO),IXPRCO = 1,NXPRCO)
      WRITE(6,'(4I8)')(NYGOLO(IYPRCO),IYPRCO = 1,NYPRCO)
      WRITE(6,'(4I8)')(NYGOHI(IYPRCO),IYPRCO = 1,NYPRCO)
      WRITE(6,'(4I8)')(NZGOLO(IZPRCO),IZPRCO = 1,NZPRCO)
      WRITE(6,'(4I8)')(NZGOHI(IZPRCO),IZPRCO = 1,NZPRCO)
      WRITE(6,*)

C     =========================================================================

C     RUN THROUGH THE OUTPUT FILES
C     ============================
      DO IZPRMO = 0,NZPRMO
        DO IYPRMO = 0,NYPRMO
          DO IXPRMO = 0,NXPRMO

C           IDENTIFY REQUIRED INPUT FILES
            IXPRCO = IXPRMO + 1
            IYPRCO = IYPRMO + 1
            IZPRCO = IZPRMO + 1
            IXGOLO = NXGOLO(IXPRCO)
            IXGOHI = NXGOHI(IXPRCO)
            IYGOLO = NYGOLO(IYPRCO)
            IYGOHI = NYGOHI(IYPRCO)
            IZGOLO = NZGOLO(IZPRCO)
            IZGOHI = NZGOHI(IZPRCO)

            NXPILO = 1
1010        CONTINUE
              IF(IXGOLO.GT.NXGIHI(NXPILO))THEN
                NXPILO = NXPILO + 1
                IF(NXPILO.LT.NXPRCI)GOTO 1010
              ENDIF
C           END OF LOOP 1010
            NXPIHI = 1
1020        CONTINUE
              IF(IXGOHI.GT.NXGIHI(NXPIHI))THEN
                NXPIHI = NXPIHI + 1
                IF(NXPIHI.LT.NXPRCI)GOTO 1020
              ENDIF
C           END OF LOOP 1020

            NYPILO = 1
1030        CONTINUE
              IF(IYGOLO.GT.NYGIHI(NYPILO))THEN
                NYPILO = NYPILO + 1
                IF(NYPILO.LT.NYPRCI)GOTO 1030
              ENDIF
C           END OF LOOP 1030
            NYPIHI = 1
1040        CONTINUE
              IF(IYGOHI.GT.NYGIHI(NYPIHI))THEN
                NYPIHI = NYPIHI + 1
                IF(NYPIHI.LT.NYPRCI)GOTO 1040
              ENDIF
C           END OF LOOP 1040

            NZPILO = 1
1050        CONTINUE
              IF(IZGOLO.GT.NZGIHI(NZPILO))THEN
                NZPILO = NZPILO + 1
                IF(NZPILO.LT.NZPRCI)GOTO 1050
              ENDIF
C           END OF LOOP 1050
            NZPIHI = 1
1060        CONTINUE
              IF(IZGOHI.GT.NZGIHI(NZPIHI))THEN
                NZPIHI = NZPIHI + 1
                IF(NZPIHI.LT.NZPRCI)GOTO 1060
              ENDIF
C           END OF LOOP 1060

C           REPORT
            WRITE(6,'(3I5)')IXPRMO,IYPRMO,IZPRMO
            WRITE(6,'(3I6)')IXGOLO,NXPILO,NXPIHI
            WRITE(6,'(3I6)')IYGOLO,NYPILO,NYPIHI
            WRITE(6,'(3I6)')IZGOLO,NZPILO,NZPIHI
            WRITE(6,*)

C           OUTPUT PROCESSOR ID
            IPROMO = IXPRMO + NXPRCO*(IYPRMO + NYPRCO*IZPRMO)

C           BUILD THE OUTPUT FILENAME
            WRITE(FNPROC,'(I6.6)')IPROMO
            FNDMPO = PNDMPO//FNPROC//FNFLAG//PNXDAT
            WRITE(6,'(A)')FNDMPO

C           ===================================================================

C           CHECK OUTPUT FORMAT
C           ===================
            IF(NDFMTO.EQ.0)THEN

C             =================================================================

C             UNFORMATTED DUMP OUTPUT

C             =================================================================

C             CHECK INPUT FORMAT
C             ==================
              IF(NDFMTI.EQ.0)THEN

C               UNFORMATTED DUMP INPUT
C               ======================

C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                DO IZPRCI = NZPILO,NZPIHI
                  DO IYPRCI = NYPILO,NYPIHI
                    DO IXPRCI = NXPILO,NXPIHI

                      IXPRMI = IXPRCI - 1
                      IYPRMI = IYPRCI - 1
                      IZPRMI = IZPRCI - 1

C                     INPUT PROCESSOR ID
                      IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C                     BUILD THE INPUT FILENAME
                      WRITE(FNPROC,'(I6.6)')IPROMI
                      FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
                      WRITE(6,'(A)')FNDMPI

C                     UNFORMATTED DUMP INPUT
                      OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',
     +                     FORM='UNFORMATTED')
                      REWIND(NCDMPI)
                      READ(NCDMPI)NXNODE,NYNODE,NZNODE,NSPEC,
     +                            DRUNI,URUNI,VRUNI,WRUNI,ERUNI,YRUNI,
     +                            ETIME,TSTEP,ERROLD,ERRLDR
                      CLOSE(NCDMPI)

C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
                      IXGOLO = MAX(NXGOLO(IXPRCO),NXGILO(IXPRCI))
                      IXGOHI = MIN(NXGOHI(IXPRCO),NXGIHI(IXPRCI))
                      IYGOLO = MAX(NYGOLO(IYPRCO),NYGILO(IYPRCI))
                      IYGOHI = MIN(NYGOHI(IYPRCO),NYGIHI(IYPRCI))
                      IZGOLO = MAX(NZGOLO(IZPRCO),NZGILO(IZPRCI))
                      IZGOHI = MIN(NZGOHI(IZPRCO),NZGIHI(IZPRCI))
                      DO KC = IZGOLO,IZGOHI
                        DO JC = IYGOLO,IYGOHI
                          DO IC = IXGOLO,IXGOHI

                            KCI = KC - NZGILO(IZPRCI) + 1
                            JCI = JC - NYGILO(IYPRCI) + 1
                            ICI = IC - NXGILO(IXPRCI) + 1
  
                            KCO = KC - NZGOLO(IZPRCO) + 1
                            JCO = JC - NYGOLO(IYPRCO) + 1
                            ICO = IC - NXGOLO(IXPRCO) + 1
  
                            DRUNO(ICO,JCO,KCO) = DRUNI(ICI,JCI,KCI)
                            URUNO(ICO,JCO,KCO) = URUNI(ICI,JCI,KCI)
                            VRUNO(ICO,JCO,KCO) = VRUNI(ICI,JCI,KCI)
                            WRUNO(ICO,JCO,KCO) = WRUNI(ICI,JCI,KCI)
                            ERUNO(ICO,JCO,KCO) = ERUNI(ICI,JCI,KCI)
                            DO ISPEC = 1, NSPEC
                              YRUNO(ICO,JCO,KCO,ISPEC)
     +                                   = YRUNI(ICI,JCI,KCI,ISPEC)
                            ENDDO

                          ENDDO
                        ENDDO
                      ENDDO
C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
  
                    ENDDO
                  ENDDO
                ENDDO
C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                
              ELSE

C               FORMATTED DUMP INPUT
C               ====================

C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                DO IZPRCI = NZPILO,NZPIHI
                  DO IYPRCI = NYPILO,NYPIHI
                    DO IXPRCI = NXPILO,NXPIHI

                      IXPRMI = IXPRCI - 1
                      IYPRMI = IYPRCI - 1
                      IZPRMI = IZPRCI - 1

C                     INPUT PROCESSOR ID
                      IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C                     BUILD THE INPUT FILENAME
                      WRITE(FNPROC,'(I6.6)')IPROMI
                      FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
                      WRITE(6,'(A)')FNDMPI

C                     FORMATTED DUMP INPUT
                      OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',
     +                     FORM='FORMATTED')
                      REWIND(NCDMPI)
                      READ(NCDMPI,*)NXNODE,NYNODE,NZNODE,NSPEC
                      DO KC = 1,NZNODE
                        DO JC = 1,NYNODE
                          DO IC = 1,NXNODE
                            READ(NCDMPI,*)DRUNI(IC,JC,KC),
     +                  URUNI(IC,JC,KC),VRUNI(IC,JC,KC),WRUNI(IC,JC,KC),
     +                         ERUNI(IC,JC,KC),
     +                        (YRUNI(IC,JC,KC,ISPEC),ISPEC=1,NSPEC)
                          ENDDO
                        ENDDO
                      ENDDO
                      READ(NCDMPI,*)ETIME,TSTEP,ERROLD,ERRLDR
                      CLOSE(NCDMPI)

C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
                      IXGOLO = MAX(NXGOLO(IXPRCO),NXGILO(IXPRCI))
                      IXGOHI = MIN(NXGOHI(IXPRCO),NXGIHI(IXPRCI))
                      IYGOLO = MAX(NYGOLO(IYPRCO),NYGILO(IYPRCI))
                      IYGOHI = MIN(NYGOHI(IYPRCO),NYGIHI(IYPRCI))
                      IZGOLO = MAX(NZGOLO(IZPRCO),NZGILO(IZPRCI))
                      IZGOHI = MIN(NZGOHI(IZPRCO),NZGIHI(IZPRCI))
                      DO KC = IZGOLO,IZGOHI
                        DO JC = IYGOLO,IYGOHI
                          DO IC = IXGOLO,IXGOHI

                            KCI = KC - NZGILO(IZPRCI) + 1
                            JCI = JC - NYGILO(IYPRCI) + 1
                            ICI = IC - NXGILO(IXPRCI) + 1
  
                            KCO = KC - NZGOLO(IZPRCO) + 1
                            JCO = JC - NYGOLO(IYPRCO) + 1
                            ICO = IC - NXGOLO(IXPRCO) + 1
  
                            DRUNO(ICO,JCO,KCO) = DRUNI(ICI,JCI,KCI)
                            URUNO(ICO,JCO,KCO) = URUNI(ICI,JCI,KCI)
                            VRUNO(ICO,JCO,KCO) = VRUNI(ICI,JCI,KCI)
                            WRUNO(ICO,JCO,KCO) = WRUNI(ICI,JCI,KCI)
                            ERUNO(ICO,JCO,KCO) = ERUNI(ICI,JCI,KCI)
                            DO ISPEC = 1, NSPEC
                              YRUNO(ICO,JCO,KCO,ISPEC)
     +                                   = YRUNI(ICI,JCI,KCI,ISPEC)
                            ENDDO

                          ENDDO
                        ENDDO
                      ENDDO
C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
  
                    ENDDO
                  ENDDO
                ENDDO
C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                
              ENDIF
C             CHECK INPUT FORMAT

C             =================================================================

C             UNFORMATTED DUMP OUTPUT
C             =======================

C             OPEN OUTPUT FILE AND WRITE THE HEADER
              OPEN(UNIT=NCDMPO,FILE=FNDMPO,STATUS='UNKNOWN',
     +             FORM='UNFORMATTED')
              REWIND(NCDMPO)
              WRITE(NCDMPO)NXNODO(IXPRCO),NYNODO(IYPRCO),NZNODO(IZPRCO),
     +                     NSPEC,
     +                     DRUNO,URUNO,VRUNO,WRUNO,ERUNO,YRUNO,
     +                     ETIME,TSTEP,ERROLD,ERRLDR
              CLOSE(NCDMPO)

C             =================================================================

            ELSE

C             =================================================================

C             FORMATTED DUMP OUTPUT

C             =================================================================

C             DIAGNOSTICS
              WRITE(6,*)'Formatted dump output'

C             CHECK INPUT FORMAT
C             ==================
              IF(NDFMTI.EQ.0)THEN

C               UNFORMATTED DUMP INPUT
C               ======================

C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                DO IZPRCI = NZPILO,NZPIHI
                  DO IYPRCI = NYPILO,NYPIHI
                    DO IXPRCI = NXPILO,NXPIHI

                      IXPRMI = IXPRCI - 1
                      IYPRMI = IYPRCI - 1
                      IZPRMI = IZPRCI - 1

C                     INPUT PROCESSOR ID
                      IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C                     BUILD THE INPUT FILENAME
                      WRITE(FNPROC,'(I6.6)')IPROMI
                      FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
                      WRITE(6,'(A)')FNDMPI

C                     UNFORMATTED DUMP INPUT
                      OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',
     +                     FORM='UNFORMATTED')
                      REWIND(NCDMPI)
                      READ(NCDMPI)NXNODE,NYNODE,NZNODE,NSPEC,
     +                            DRUNI,URUNI,VRUNI,WRUNI,ERUNI,YRUNI,
     +                            ETIME,TSTEP,ERROLD,ERRLDR
                      CLOSE(NCDMPI)

C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
                      IXGOLO = MAX(NXGOLO(IXPRCO),NXGILO(IXPRCI))
                      IXGOHI = MIN(NXGOHI(IXPRCO),NXGIHI(IXPRCI))
                      IYGOLO = MAX(NYGOLO(IYPRCO),NYGILO(IYPRCI))
                      IYGOHI = MIN(NYGOHI(IYPRCO),NYGIHI(IYPRCI))
                      IZGOLO = MAX(NZGOLO(IZPRCO),NZGILO(IZPRCI))
                      IZGOHI = MIN(NZGOHI(IZPRCO),NZGIHI(IZPRCI))
                      DO KC = IZGOLO,IZGOHI
                        DO JC = IYGOLO,IYGOHI
                          DO IC = IXGOLO,IXGOHI

                            KCI = KC - NZGILO(IZPRCI) + 1
                            JCI = JC - NYGILO(IYPRCI) + 1
                            ICI = IC - NXGILO(IXPRCI) + 1
  
                            KCO = KC - NZGOLO(IZPRCO) + 1
                            JCO = JC - NYGOLO(IYPRCO) + 1
                            ICO = IC - NXGOLO(IXPRCO) + 1
  
                            DRUNO(ICO,JCO,KCO) = DRUNI(ICI,JCI,KCI)
                            URUNO(ICO,JCO,KCO) = URUNI(ICI,JCI,KCI)
                            VRUNO(ICO,JCO,KCO) = VRUNI(ICI,JCI,KCI)
                            WRUNO(ICO,JCO,KCO) = WRUNI(ICI,JCI,KCI)
                            ERUNO(ICO,JCO,KCO) = ERUNI(ICI,JCI,KCI)
                            DO ISPEC = 1, NSPEC
                              YRUNO(ICO,JCO,KCO,ISPEC)
     +                                   = YRUNI(ICI,JCI,KCI,ISPEC)
                            ENDDO

                          ENDDO
                        ENDDO
                      ENDDO
C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
  
                    ENDDO
                  ENDDO
                ENDDO
C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                
              ELSE

C               FORMATTED DUMP INPUT
C               ====================

C               DIAGNOSTICS
                WRITE(6,*)'Formatted dump input'

C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                DO IZPRCI = NZPILO,NZPIHI
                  DO IYPRCI = NYPILO,NYPIHI
                    DO IXPRCI = NXPILO,NXPIHI

                      IXPRMI = IXPRCI - 1
                      IYPRMI = IYPRCI - 1
                      IZPRMI = IZPRCI - 1

C                     INPUT PROCESSOR ID
                      IPROMI = IXPRMI + NXPRCI*(IYPRMI + NYPRCI*IZPRMI)

C                     BUILD THE INPUT FILENAME
                      WRITE(FNPROC,'(I6.6)')IPROMI
                      FNDMPI = PNDMPI//FNPROC//FNFLAG//PNXDAT
                      WRITE(6,'(A)')FNDMPI

C                     FORMATTED DUMP INPUT
                      OPEN(UNIT=NCDMPI,FILE=FNDMPI,STATUS='OLD',
     +                     FORM='FORMATTED')
                      REWIND(NCDMPI)
                      READ(NCDMPI,*)NXNODE,NYNODE,NZNODE,NSPEC
                      DO KC = 1,NZNODE
                        DO JC = 1,NYNODE
                          DO IC = 1,NXNODE
                            READ(NCDMPI,*)DRUNI(IC,JC,KC),
     +                  URUNI(IC,JC,KC),VRUNI(IC,JC,KC),WRUNI(IC,JC,KC),
     +                         ERUNI(IC,JC,KC),
     +                        (YRUNI(IC,JC,KC,ISPEC),ISPEC=1,NSPEC)
                          ENDDO
                        ENDDO
                      ENDDO
                      READ(NCDMPI,*)ETIME,TSTEP,ERROLD,ERRLDR
                      CLOSE(NCDMPI)

C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
                      IXGOLO = MAX(NXGOLO(IXPRCO),NXGILO(IXPRCI))
                      IXGOHI = MIN(NXGOHI(IXPRCO),NXGIHI(IXPRCI))
                      IYGOLO = MAX(NYGOLO(IYPRCO),NYGILO(IYPRCI))
                      IYGOHI = MIN(NYGOHI(IYPRCO),NYGIHI(IYPRCI))
                      IZGOLO = MAX(NZGOLO(IZPRCO),NZGILO(IZPRCI))
                      IZGOHI = MIN(NZGOHI(IZPRCO),NZGIHI(IZPRCI))

C                     DIAGNOSTICS
                      WRITE(6,'(6I7)')IXGOLO,IXGOHI,IYGOLO,IYGOHI,
     +                                IZGOLO,IZGOHI

                      DO KC = IZGOLO,IZGOHI
                        DO JC = IYGOLO,IYGOHI
                          DO IC = IXGOLO,IXGOHI

                            KCI = KC - NZGILO(IZPRCI) + 1
                            JCI = JC - NYGILO(IYPRCI) + 1
                            ICI = IC - NXGILO(IXPRCI) + 1
  
                            KCO = KC - NZGOLO(IZPRCO) + 1
                            JCO = JC - NYGOLO(IYPRCO) + 1
                            ICO = IC - NXGOLO(IXPRCO) + 1
  
                            DRUNO(ICO,JCO,KCO) = DRUNI(ICI,JCI,KCI)
                            URUNO(ICO,JCO,KCO) = URUNI(ICI,JCI,KCI)
                            VRUNO(ICO,JCO,KCO) = VRUNI(ICI,JCI,KCI)
                            WRUNO(ICO,JCO,KCO) = WRUNI(ICI,JCI,KCI)
                            ERUNO(ICO,JCO,KCO) = ERUNI(ICI,JCI,KCI)
                            DO ISPEC = 1, NSPEC
                              YRUNO(ICO,JCO,KCO,ISPEC)
     +                                   = YRUNI(ICI,JCI,KCI,ISPEC)
                            ENDDO

                          ENDDO
                        ENDDO
                      ENDDO
C                     TRANSFER THE INPUT DATA FROM THIS INPUT FILE
  
                    ENDDO
                  ENDDO
                ENDDO
C               RUN THROUGH THE INPUT FILES REQUIRED FOR THIS OUTPUT FILE
                
              ENDIF
C             CHECK INPUT FORMAT

C             =================================================================

C             FORMATTED DUMP OUTPUT
C             =====================

C             OPEN OUTPUT FILE AND WRITE THE HEADER
              OPEN(UNIT=NCDMPO,FILE=FNDMPO,STATUS='UNKNOWN',
     +             FORM='FORMATTED')
              REWIND(NCDMPO)
              WRITE(NCDMPO,*)NXNODO(IXPRCO),NYNODO(IYPRCO),
     +                       NZNODO(IZPRCO),NSPEC
              DO KC = 1,NZNODO(IZPRCO)
                DO JC = 1,NYNODO(IYPRCO)
                  DO IC = 1,NXNODO(IXPRCO)
                    WRITE(NCDMPO,*)DRUNO(IC,JC,KC),
     +          URUNO(IC,JC,KC),VRUNO(IC,JC,KC),WRUNO(IC,JC,KC),
     +                          ERUNO(IC,JC,KC),
     +                         (YRUNO(IC,JC,KC,ISPEC),ISPEC=1,NSPEC)
                  ENDDO
                ENDDO
              ENDDO
              WRITE(NCDMPO,*)ETIME,TSTEP,ERROLD,ERRLDR
              CLOSE(NCDMPO)

C             =================================================================

            ENDIF
C           CHECK OUTPUT FORMAT

C           ===================================================================

          ENDDO
        ENDDO
      ENDDO
C     RUN THROUGH THE OUTPUT FILES

C     =========================================================================


      STOP
      END
