#############################################################################
##
#W  standard/elements/nonnegativeqmat.tst
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##

gap> NonNegativeQMat([[0,0,1,0],[2,0,0,3],[0,4,0,0],[4,0,0,-16]]);
Error, The argument must be a square matrix with all non-negative rational entries
gap> NonNegativeQMat([[0,0,1,0],[2,0,3],[0,4,0,0],[4,0,0]]);      
Error, The argument must be a square matrix with all non-negative rational entries
gap> NonNegativeQMat([]);     
Error, the argument must be a non-empty list of homogeneous lists
gap> M := NonNegativeQMat([[0,0,1,0],[2,0,0,3],[0,4,0,0],[4,0,0,6]]);
Matrix(IsNonNegativeQMat, [[0, 0, 1, 0], [2, 0, 0, 3], 
  [0, 4, 0, 0], [4, 0, 0, 6]])
gap> N := NonNegativeQMat([[3,2,1,0],[2,9,0,3],[10,4,2/17,0],[42/89,0,0,6]]);
Matrix(IsNonNegativeQMat, [[3, 2, 1, 0], [2, 9, 0, 3], [10, 4, 2/17, 0], [42/89, 0, 0, 6]])
gap> M * N;
Matrix(IsNonNegativeQMat, [[10, 4, 2/17, 0], [660/89, 4, 2, 18], [8, 36, 0, 12], [1320/89, 8, 4, 36]
   ])
gap> I := NonNegativeQMatInverse(M);
Matrix(IsNonNegativeQMat, [[0, 2/65, 0, 4/65], [0, 0, 1/4, 0], [1, 0, 0, 0], [0, 3/65, 0, 6/65]])
gap> I * M * I = I and M * I * M = M;
true
gap> NonNegativeQMatInverse(N);
fail