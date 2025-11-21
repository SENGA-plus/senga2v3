      PROGRAM TOVIEW

C     *************************************************************************
C
C     TOVIEW
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-MAR-2020:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     POSTPROCESSES THE RESULTS
C     FOR INPUT TO PARAVIEW
C
C     FILES: RESULTS INPUT FILES     - UNIT NCRESO - NAMES FNRESO - UNFORMATTED
C            PARAVIEW OUTPUT FILES   - UNIT NCVIEW - NAMES FNVIEW - FORMATTED
C            PARAVIEW PARALLEL FILE  - UNIT NCVIEW - NAMES FNPVUE - FORMATTED
C            CONTROL FILE (OPTIONAL) - UNIT NCCONT - NAME  FNCONT - FORMATTED
C
C     *************************************************************************


C     PARAMETERS
C     ==========
C     NUMERICAL PARAMETERS
      DOUBLE PRECISION ZERO,ONE,TWO,HALF
      PARAMETER(ZERO = 0.0D0, ONE = 1.0D0, TWO = 2.0D0, HALF = 5.0D-1)
      INTEGER IONE
      PARAMETER(IONE = 1)

C     MAX NO OF CELLS,LEVELS,COMPONENTS,SPECIES
      INTEGER NXBIGL,NXBIGR,NYBIGL,NYBIGR,NZBIGL,NZBIGR
      PARAMETER(NXBIGL = -4, NYBIGL = -4, NZBIGL = -4)
      PARAMETER(NXBIGR = 132, NYBIGR = 132, NZBIGR = 132)
      INTEGER NXSIZE,NYSIZE,NZSIZE
      PARAMETER(NXSIZE = 128, NYSIZE = 128, NZSIZE = 128)
      INTEGER NCMPMX,NSPCMX
      PARAMETER(NCMPMX = 3, NSPCMX = 2)

C     RSC 29-APR-2014 MULTID
      DOUBLE PRECISION CELTOL
      PARAMETER(CELTOL = 1.0D-10)

C     FILTER TOLERANCES
      DOUBLE PRECISION DTOL,UTOL,ETOL,TTOL,PTOL,YTOL
      PARAMETER(DTOL = 1.0D-6, UTOL = 1.0D-6, ETOL = 1.0D-6)
      PARAMETER(TTOL = 1.0D-6, PTOL = 1.0D-6, YTOL = 1.0D-10)

C     FILENAME COMPONENTS
      CHARACTER*8 PNCONT
      CHARACTER*4 PNRESO,PNVIEW
      CHARACTER*4 PNXDAT,PNXRES,PNXVTU
      CHARACTER*5 PNPVUE,PNPVTU
      PARAMETER(PNCONT = 'contview')
      PARAMETER(PNRESO = 'reso', PNVIEW = 'view')
      PARAMETER(PNXDAT = '.dat', PNXRES = '.res')
      PARAMETER(PNXVTU = '.vtr', PNPVUE = 'pview',PNPVTU = '.pvtr')

      INTEGER LPCONT,LPRESO,LPVIEW,LPXDAT,LPXRES,LPXVTU,LPPVUE,LPPVTU
      PARAMETER(LPCONT = 8, LPRESO = 4, LPVIEW = 4)
      PARAMETER(LPXDAT = 4, LPXRES = 4)
      PARAMETER(LPXVTU = 4, LPPVUE = 5, LPPVTU = 5)

C     OUTPUT FILE LINE LENGTH
      INTEGER LENLIN
      PARAMETER(LENLIN = 79)


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION
     +  YRHS(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR,NSPCMX)
      DOUBLE PRECISION URHS(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION VRHS(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION WRHS(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION DRHS(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION ERHS(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION TRUN(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION PRUN(NXBIGL:NXBIGR,NYBIGL:NYBIGR,NZBIGL:NZBIGR)
      DOUBLE PRECISION XCRD(NXBIGL:NXBIGR)
      DOUBLE PRECISION YCRD(NYBIGL:NYBIGR)
      DOUBLE PRECISION ZCRD(NZBIGL:NZBIGR)
      DOUBLE PRECISION ETIME,TSTEP,ERROLD,ERRLDR

      INTEGER NXNODE,NYNODE,NZNODE
      INTEGER IRPROC,NRPROC
      INTEGER IXPROC,IYPROC,IZPROC,NXPROC,NYPROC,NZPROC
      INTEGER NXGLBL,NYGLBL,NZGLBL,NSPEC
      INTEGER IXOFST,IYOFST,IZOFST
      INTEGER ISTALP,ISTOLP,JSTALP,JSTOLP,KSTALP,KSTOLP
      INTEGER ISTALG,ISTOLG,JSTALG,JSTOLG,KSTALG,KSTOLG
      INTEGER JSPEC
      INTEGER NCCONT,NCRESO,NCVIEW,NCPVUE
      INTEGER LNCONT,LNRESO,LNVIEW,LNPVUE
      INTEGER IPROC,NRPRM1,NXPRM1,NYPRM1,NZPRM1
      INTEGER NRIFMT,IRFLAG
      INTEGER IC,JC,KC
      CHARACTER*30 SPECNM(NSPCMX),SPECPM(NSPCMX)
      CHARACTER*30 SPECSC(NSPCMX),SPECPC(NSPCMX)
      CHARACTER*80 FNCONT,FNRESO,FNVIEW,FNPVUE
      CHARACTER*6 PNPROC
      CHARACTER*4 PNFLAG
      CHARACTER*2 PNSPEC
      LOGICAL FXCONT

C     =========================================================================

C     SET PARAMETERS AND CONSTANTS
C     ============================
      NCRESO = 1
      NCCONT = 2
      NCPVUE = 7
      NCVIEW = 8

C     -------------------------------------------------------------------------

C     BUILD THE FILENAME FOR THE CONTROL FILE
      FNCONT = PNCONT//PNXDAT
      LNCONT = LPCONT + LPXDAT

C     =========================================================================

C     CONTROL PARAMETERS
C     ==================
      NRIFMT = 1
      IRFLAG = 0

C     -------------------------------------------------------------------------

C     CHECK FOR EXISTENCE OF CONTROL FILE
      INQUIRE(FILE=FNCONT,EXIST=FXCONT)
      IF(FXCONT)THEN

C       CONTROL FILE EXISTS
        OPEN(UNIT=NCCONT,FILE=FNCONT,STATUS='OLD',FORM='FORMATTED')

C       READ AND IGNORE THE HEADER
        READ(NCCONT,*)
        READ(NCCONT,*)
        READ(NCCONT,*)
        READ(NCCONT,*)
        READ(NCCONT,*)

C       CONTROL PARAMETERS
C       --------------
C       INPUT FORMAT
        READ(NCCONT,*)
        READ(NCCONT,*)NRIFMT
        READ(NCCONT,*)

C       RESULTS INPUT FILE ID FLAG
        READ(NCCONT,*)
        READ(NCCONT,*)IRFLAG

        CLOSE(NCCONT)

      ENDIF
C     CHECK FOR EXISTENCE

C     =========================================================================

C     READ THE DUMP FILES
C     ===================

C     FIRST ONE FROM LOWEST RANKED PROCESSOR
      IPROC = 0
      NRPRM1 = IPROC

      IXOFST = 0
      IYOFST = 0
      IZOFST = 0

1000  CONTINUE

C       DUMP INPUT FILENAME
        WRITE(PNPROC,'(I6.6)')IPROC
        WRITE(PNFLAG,'(I4.4)')IRFLAG
        FNRESO = PNRESO//PNPROC//PNFLAG//PNXRES
        LNRESO = LPRESO + 6 + 4 + LPXRES

C       -----------------------------------------------------------------------

C       SELECT DUMP FORMAT
        IF(NRIFMT.EQ.0)THEN

C         ---------------------------------------------------------------------

C         UNFORMATTED DUMP INPUT

C         READ THE DATA FROM DUMP INPUT FILE 1
C         NOTE THAT STRNxx ARRAYS CONTAIN CELL-CENTRE COORDINATES
C         NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
          OPEN(UNIT=NCRESO,FILE=FNRESO,STATUS='OLD',FORM='UNFORMATTED')
          REWIND(NCRESO)

          READ(NCRESO)IRPROC,NRPROC
          READ(NCRESO)IXPROC,IYPROC,IZPROC,NXPROC,NYPROC,NZPROC
          READ(NCRESO)NXGLBL,NYGLBL,NZGLBL,NSPEC
          READ(NCRESO)IXOFST,IYOFST,IZOFST
          READ(NCRESO)ISTALP,ISTOLP,JSTALP,JSTOLP,KSTALP,KSTOLP
          READ(NCRESO)XCRD,YCRD,ZCRD
          READ(NCRESO)DRHS,URHS,VRHS,WRHS,ERHS,TRUN,PRUN,YRHS
          READ(NCRESO)ETIME,TSTEP,ERROLD,ERRLDR

          CLOSE(NCRESO)

C         ---------------------------------------------------------------------

        ELSE

C         ---------------------------------------------------------------------

C         FORMATTED DUMP INPUT

C         READ THE DATA FROM DUMP INPUT FILE 1
C         NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
          OPEN(UNIT=NCRESO,FILE=FNRESO,STATUS='OLD',FORM='FORMATTED')
          REWIND(NCRESO)

          READ(NCRESO,*)IRPROC,NRPROC
          READ(NCRESO,*)IXPROC,IYPROC,IZPROC,NXPROC,NYPROC,NZPROC
          READ(NCRESO,*)NXGLBL,NYGLBL,NZGLBL,NSPEC
          READ(NCRESO,*)IXOFST,IYOFST,IZOFST
          READ(NCRESO,*)ISTALP,ISTOLP,JSTALP,JSTOLP,KSTALP,KSTOLP
          DO KC = KSTALP, KSTOLP
            DO JC = JSTALP, JSTOLP
              DO IC = ISTALP, ISTOLP
                READ(NCRESO,*)
     +            XCRD(IC),YCRD(JC),ZCRD(KC),
     +            DRHS(IC,JC,KC),
     +            URHS(IC,JC,KC),VRHS(IC,JC,KC),WRHS(IC,JC,KC),
     +            ERHS(IC,JC,KC),TRUN(IC,JC,KC),PRUN(IC,JC,KC),
     +           (YRHS(IC,JC,KC,JSPEC),JSPEC=1,NSPEC)
              ENDDO
            ENDDO
          ENDDO
          READ(NCRESO,*)ETIME,TSTEP,ERROLD,ERRLDR

          CLOSE(NCRESO)

C         ---------------------------------------------------------------------

        ENDIF

C       =======================================================================

C       NUMBER OF PROCESSORS (MINUS ONE)
        NRPRM1 = NRPROC - 1
        NXPRM1 = NXPROC - 1
        NYPRM1 = NYPROC - 1
        NZPRM1 = NZPROC - 1

C       =======================================================================

C       CHECK FOR FIRST PASS
        IF(IPROC.EQ.0)THEN

C         ---------------------------------------------------------------------

C         ACTIONS ON FIRST PASS
C         ---------------------

C         SPECIES STRINGS
          DO JSPEC = 1, NSPEC
            WRITE(PNSPEC,'(I2.2)')JSPEC
            SPECSC(JSPEC) = '         Scalars="Species'//PNSPEC//'"'
            SPECPC(JSPEC) = '      Scalars="Species'//PNSPEC//'"'
            SPECNM(JSPEC) = '           Name="Species'//PNSPEC//'"'
            SPECPM(JSPEC) = '        Name="Species'//PNSPEC//'"'
          ENDDO

C         BUILD THE FILENAME FOR THE PARALLEL FILE
          FNPVUE = PNPVUE//PNFLAG//PNPVTU
          LNPVUE = LPPVUE + 4 + LPPVTU

C         WRITE THE HEADER TO THE PARALLEL FILE
          OPEN(UNIT=NCPVUE,FILE=FNPVUE,STATUS='NEW',FORM='FORMATTED')
          WRITE(NCPVUE,'(A)')'<VTKFile type="PRectilinearGrid">'
          WRITE(NCPVUE,'(A,6I9,A)')
     +    '  <PRectilinearGrid WholeExtent="',
     +        IONE,NXGLBL,IONE,NYGLBL,IONE,NZGLBL,'"'
          WRITE(NCPVUE,'(A,I9,A)')'                   GhostLevel="0">'

C         WRITE THE FILE INFORMATION TO THE PARALLEL FILE
          WRITE(NCPVUE,*)'   <PPointData'
          WRITE(NCPVUE,*)'     Vectors="Velocity"'
          WRITE(NCPVUE,*)'     Scalars="Density"'
          WRITE(NCPVUE,*)'   >'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       NumberOfComponents="3"'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       Name="Velocity"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       Name="Density"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       Name="Energy"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       Name="Temperature"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       Name="Pressure"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          DO JSPEC = 1, NSPEC
            WRITE(NCPVUE,*)'     <PDataArray'
            WRITE(NCPVUE,*)'       type="Float32"'
            WRITE(NCPVUE,'(A)')SPECPM(JSPEC)
            WRITE(NCPVUE,*)'       format="ascii"'
            WRITE(NCPVUE,*)'     >'
            WRITE(NCPVUE,*)'     </PDataArray>'
          ENDDO
          WRITE(NCPVUE,*)'   </PPointData>'
          WRITE(NCPVUE,*)'   <PCoordinates>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'     <PDataArray'
          WRITE(NCPVUE,*)'       type="Float32"'
          WRITE(NCPVUE,*)'       format="ascii"'
          WRITE(NCPVUE,*)'     >'
          WRITE(NCPVUE,*)'     </PDataArray>'
          WRITE(NCPVUE,*)'   </PCoordinates>'

C         ---------------------------------------------------------------------

        ENDIF
C       FIRST PASS

C       =======================================================================

C       ACTIONS ON ALL PASSES
C       ---------------------

C       BUILD THE FILENAME FOR THE VIEW FILE
        FNVIEW = PNVIEW//PNPROC//PNFLAG//PNXVTU
        LNVIEW = LPVIEW + 6 + 4 + LPXVTU

C       LOCAL DOMAIN SIZE
        NXNODE = ISTOLP - ISTALP + 1
        NYNODE = JSTOLP - JSTALP + 1
        NZNODE = KSTOLP - KSTALP + 1

C       GLOBAL INDEX LIMITS
        ISTALG = ISTALP + IXOFST
        ISTOLG = ISTOLP + IXOFST
        JSTALG = JSTALP + IYOFST
        JSTOLG = JSTOLP + IYOFST
        KSTALG = KSTALP + IZOFST
        KSTOLG = KSTOLP + IZOFST

C       WRITE THE FILENAME TO THE PARALLEL FILE
        WRITE(NCPVUE,'(A,6I9,A)')
     +  '    <Piece Extent="',
     +        ISTALG,ISTOLG,JSTALG,JSTOLG,KSTALG,KSTOLG,'"'
         WRITE(NCPVUE,'(A)')
     +  '           Source="'//FNVIEW(1:LNVIEW)//'"/>'

C       CONVERT TO PRIMITIVE VARIABLES
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
            DO IC = ISTALP, ISTOLP
              URHS(IC,JC,KC) = URHS(IC,JC,KC)/DRHS(IC,JC,KC)
              VRHS(IC,JC,KC) = VRHS(IC,JC,KC)/DRHS(IC,JC,KC)
              WRHS(IC,JC,KC) = WRHS(IC,JC,KC)/DRHS(IC,JC,KC)
              ERHS(IC,JC,KC) = ERHS(IC,JC,KC)/DRHS(IC,JC,KC)
              DO JSPEC = 1, NSPEC
              YRHS(IC,JC,KC,JSPEC) = YRHS(IC,JC,KC,JSPEC)/DRHS(IC,JC,KC)
              ENDDO
            ENDDO
          ENDDO
        ENDDO

C       FILTER THE QUANTITIES
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
            DO IC = ISTALP, ISTOLP
              IF(ABS(URHS(IC,JC,KC)).LT.UTOL)URHS(IC,JC,KC) = ZERO
              IF(ABS(VRHS(IC,JC,KC)).LT.UTOL)VRHS(IC,JC,KC) = ZERO
              IF(ABS(WRHS(IC,JC,KC)).LT.UTOL)WRHS(IC,JC,KC) = ZERO
              IF(ABS(PRUN(IC,JC,KC)).LT.PTOL)PRUN(IC,JC,KC) = ZERO
              DO JSPEC = 1, NSPEC
        IF(ABS(YRHS(IC,JC,KC,JSPEC)).LT.YTOL)YRHS(IC,JC,KC,JSPEC) = ZERO
              ENDDO
            ENDDO
          ENDDO
        ENDDO

C       WRITE THE VIEW FILE
        OPEN(UNIT=NCVIEW,FILE=FNVIEW,STATUS='NEW',FORM='FORMATTED')
        WRITE(NCVIEW,*)'<VTKFile type="RectilinearGrid">'
        WRITE(NCVIEW,'(A,6I9,A)')
     +  '  <RectilinearGrid WholeExtent="',
     +        ISTALG,ISTOLG,JSTALG,JSTOLG,KSTALG,KSTOLG,
     +  '">'
        WRITE(NCVIEW,'(A,6I9,A)')
     +  '    <Piece Extent="',
     +        ISTALG,ISTOLG,JSTALG,JSTOLG,KSTALG,KSTOLG,
     +  '">'
        WRITE(NCVIEW,*)'      <PointData'
        WRITE(NCVIEW,*)'        Vectors="Velocity"'
        WRITE(NCVIEW,*)'        Scalars="Density"'
        WRITE(NCVIEW,*)'      >'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          NumberOfComponents="3"'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          Name="Velocity"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
            DO IC = ISTALP, ISTOLP
              WRITE(NCVIEW,'(3(1PE12.4))')
     +          URHS(IC,JC,KC),VRHS(IC,JC,KC),WRHS(IC,JC,KC)
            ENDDO
          ENDDO
        ENDDO
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          Name="Density"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
          WRITE(NCVIEW,'(9(1PE12.4))')(DRHS(IC,JC,KC),IC=ISTALP,ISTOLP)
          ENDDO
        ENDDO
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          Name="Energy"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
          WRITE(NCVIEW,'(9(1PE12.4))')(ERHS(IC,JC,KC),IC=ISTALP,ISTOLP)
          ENDDO
        ENDDO
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          Name="Temperature"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
          WRITE(NCVIEW,'(9(1PE12.4))')(TRUN(IC,JC,KC),IC=ISTALP,ISTOLP)
          ENDDO
        ENDDO
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          Name="Pressure"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        DO KC = KSTALP, KSTOLP
          DO JC = JSTALP, JSTOLP
          WRITE(NCVIEW,'(9(1PE12.4))')(PRUN(IC,JC,KC),IC=ISTALP,ISTOLP)
          ENDDO
        ENDDO
        WRITE(NCVIEW,*)'        </DataArray>'
        DO JSPEC = 1, NSPEC
          WRITE(NCVIEW,*)'        <DataArray'
          WRITE(NCVIEW,*)'          type="Float32"'
          WRITE(NCVIEW,'(A)')SPECNM(JSPEC)
          WRITE(NCVIEW,*)'          format="ascii"'
          WRITE(NCVIEW,*)'        >'
          DO KC = KSTALP, KSTOLP
            DO JC = JSTALP, JSTOLP
              WRITE(NCVIEW,'(9(1PE12.4))')
     +          (YRHS(IC,JC,KC,JSPEC),IC=ISTALP,ISTOLP)
            ENDDO
          ENDDO
          WRITE(NCVIEW,*)'        </DataArray>'
        ENDDO
        WRITE(NCVIEW,*)'      </PointData>'
        WRITE(NCVIEW,*)'      <Coordinates>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        WRITE(NCVIEW,'(9(1PE12.4))')(XCRD(IC),IC=ISTALP,ISTOLP)
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        WRITE(NCVIEW,'(9(1PE12.4))')(YCRD(JC),JC=JSTALP,JSTOLP)
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'        <DataArray'
        WRITE(NCVIEW,*)'          type="Float32"'
        WRITE(NCVIEW,*)'          format="ascii"'
        WRITE(NCVIEW,*)'        >'
        WRITE(NCVIEW,'(9(1PE12.4))')(ZCRD(KC),KC=KSTALP,KSTOLP)
        WRITE(NCVIEW,*)'        </DataArray>'
        WRITE(NCVIEW,*)'      </Coordinates>'
        WRITE(NCVIEW,*)'    </Piece>'
        WRITE(NCVIEW,*)'  </RectilinearGrid>'
        WRITE(NCVIEW,*)'</VTKFile>'

        CLOSE(NCVIEW)

C       =======================================================================

C       CHECK FOR LAST PASS
        IF(IPROC.LT.NRPRM1)THEN

C         ---------------------------------------------------------------------

          IPROC = IPROC + 1
          IF(IXPROC.LE.NXPRM1)THEN
            IXOFST = IXOFST + NXNODE
          ELSE
            IXOFST = 0
            IF(IYPROC.LE.NYPRM1)THEN
              IYOFST = IYOFST + NYNODE
            ELSE
              IYOFST = 0
              IF(IZPROC.LE.NZPRM1)THEN
                IZOFST = IZOFST + NZNODE
              ELSE
                IZOFST = 0
              ENDIF
            ENDIF
          ENDIF
          GOTO 1000

C         ---------------------------------------------------------------------

        ELSE

C         ---------------------------------------------------------------------

C         ACTIONS ON LAST PASS
C         --------------------

C         WRITE THE FOOTER TO THE PARALLEL FILE
          WRITE(NCPVUE,'(A)')'  </PRectilinearGrid>'
          WRITE(NCPVUE,'(A)')'</VTKFile>'

          CLOSE(NCPVUE)

C         ---------------------------------------------------------------------

        ENDIF
C       LAST PASS

C       =======================================================================

C     END OF LOOP 1000

C     =========================================================================

      STOP
      END
