=== Performance Comparison (Single System) ===
Size    Gauss NoPivot   Gauss WithPivot         LU Decomp       LU Solve
----    -------------   ----------------        ----------      --------
100     0.0027621       0.004095                0.0046898       9.84e-05
200     0.0224133       0.0210251               0.0311601       0.0003933
500     0.286186        0.336379                0.541677        0.0015792


=== Multiple Right-Hand Sides ===
Matrix size: 500
k       Gauss total     LU total        LU speedup
=== Multiple Right-Hand Sides ===

Matrix size: 500
k       Gauss total     LU total        LU speedup
1       0.339617        0.525744        0.645973
10      3.18074         0.503291                6.31989
50      16.2726         0.6056          26.8701
100     32.8655         2.05214         16.0153


=== Hilbert Matrix (Accuracy) ===
n       Method          Relative Error          Residual Norm
-       ------          --------------          -------------
5       No pivot        1.55305e-12             1.11022e-16
5       With pivot      1.55305e-12             1.11022e-16
10      No pivot        0.000223773             2.93737e-16
10      With pivot      0.000223773             2.93737e-16
Error: zero pivot
Error: zero pivot