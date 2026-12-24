C     LINE_PLOT.F -- same sine curve as the C example, written in
C     Fortran and linked against the C11 library through its Fortran
C     ABI (no source changes are needed for existing programs).
C
C     Usage: example_f_line_plot [device]     (default /ps)
C
      PROGRAM LINE_PLOT
      INTEGER NPTS, I
      PARAMETER (NPTS = 101)
      REAL X(NPTS), Y(NPTS), TWOPI
      CHARACTER*128 DEVICE
      PARAMETER (TWOPI = 6.28318531)

C     Read the device name from the command line.
      IF (IARGC() .GE. 1) THEN
         CALL GETARG(1, DEVICE)
      ELSE
         DEVICE = '/ps'
      END IF

      IF (PGOPEN(DEVICE) .LE. 0) THEN
         WRITE (*,*) 'line_plot: cannot open device ', DEVICE
         STOP 1
      END IF

      CALL PGPAP(6.0, 1.0)
      CALL PGENV(0.0, TWOPI, -1.2, 1.2, 0, 0)
      CALL PGLAB('x', 'sin(x)', 'PGPLOT C11 rewrite: Fortran example')

      DO 10 I = 1, NPTS
         X(I) = TWOPI * REAL(I-1) / REAL(NPTS-1)
         Y(I) = SIN(X(I))
 10   CONTINUE

      CALL PGSCI(2)
      CALL PGSLW(2)
      CALL PGLINE(NPTS, X, Y)

      CALL PGSCI(3)
      CALL PGSLS(2)
      CALL PGMOVE(0.0, 0.0)
      CALL PGDRAW(TWOPI, 0.0)
      CALL PGSCI(1)

      CALL PGCLOS
      END
