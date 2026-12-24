C     SCATTER.F -- scatter plot with markers and annotations,
C     demonstrating PGPT (Hershey markers), PGPTXT and PGTBOX.
C
C     Usage: example_f_scatter [device]     (default /ps)
C
      PROGRAM SCATTER
      INTEGER N, I
      PARAMETER (N = 40)
      REAL X(N), Y(N)
      REAL SX, SY, R
      CHARACTER*32 TEXT
      CHARACTER*128 DEVICE
      INTEGER L

C     Deterministic pseudo-random numbers (linear congruential).

      IF (IARGC() .GE. 1) THEN
         CALL GETARG(1, DEVICE)
      ELSE
         DEVICE = '/ps'
      END IF
      IF (PGOPEN(DEVICE) .LE. 0) THEN
         WRITE (*,*) 'scatter: cannot open device ', DEVICE
         STOP 1
      END IF

C     Generate points in [0,10) x [0,10).
      SX = 1.0
      DO 10 I = 1, N
         SX = MOD(SX * 1103515.0 + 12345.0, 16777216.0)
         X(I) = 10.0 * SX / 16777216.0
         SY = MOD((SX + 7919.0) * 1299689.0 + 54321.0, 16777216.0)
         Y(I) = 10.0 * SY / 16777216.0
 10   CONTINUE

      CALL PGENV(0.0, 10.0, 0.0, 10.0, 0, 0)
      CALL PGLAB('x', 'y', 'Scatter plot with Hershey markers')

C     Two groups with different symbols and colours.
      CALL PGSCI(2)
      CALL PGPT(N/2, X, Y, 17)          ! filled circles
      CALL PGSCI(4)
      CALL PGPT(N-N/2, X(N/2+1), Y(N/2+1), 2)  ! plus signs

C     Annotate one point.
      CALL PGSCI(1)
      CALL PGMOVE(X(1), Y(1))
      CALL PGDRAW(X(1) + 1.5, Y(1) + 1.5)
      WRITE (TEXT, '(A,F5.2,A,F5.2,A)') 'first point (',
     :       X(1), ', ', Y(1), ')'
      L = 32
   20 IF (L.GT.1 .AND. TEXT(L:L).EQ.' ') THEN
         L = L - 1
         GOTO 20
      END IF
      CALL PGPTXT(X(1) + 1.6, Y(1) + 1.6, 0.0, 0.0, TEXT(1:L))

      CALL PGCLOS
      END
