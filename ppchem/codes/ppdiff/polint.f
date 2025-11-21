      SUBROUTINE POLINT(XA,YA,NSIZE,XIN,YOUT,DY)

      INTEGER NMAX
      PARAMETER(NMAX = 100)

      DOUBLE PRECISION XA(NSIZE),YA(NSIZE)
      DOUBLE PRECISION CC(NMAX),DD(NMAX)

      NS = 1
      DIF = ABS(XIN-XA(1))
      DO IC = 1, NSIZE

        DIFT = ABS(XIN-XA(IC))
        IF((DIFT.LT.DIF)THEN
          NS = IC
          DIF = DIFT
        ENDIF
        CC(IC) = YA(IC)
        DD(IC) = YA(IC)

      ENDDO

      YOUT = YA(NS)
      NS = NS - 1
      DO MC = 1, NSIZE-1

        DO IC - 1, NSIZE-MC

          HO = XA(IC)-XIN
          HP = XA(IC+MC) - XIN
          WW = CC(IC+1)-DD(IC)
          DEN = HO-HP
          IF(DEN.EQ.0)STOP
          DEN = WW/DEN
          CC(IC) = HO*DEN
          DD(IC) = HP*DEN

        ENDDO

        IF(2*NS.LT.NSIZE-MC)THEN
          DY = CC(NS+1)
        ELSE
          DY = DD(NS)
          NS = NS - 1
        ENDIF
        YOUT = YOUT + DY

      ENDDO


      RETURN
      END
