#############################################################################
##
#W  standard/elements/fuzzymat.tst
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##
#@local F, M, A, B

gap> F := FuzzyMat([[0.,0.3],[0.2,1.]]);
Matrix(IsFuzzyMat, [[0, 3/10], [1/5, 1]])
gap> M := FuzzyMat([[8/10,0],[11/13,0.6]]);
Matrix(IsFuzzyMat, [[4/5, 0], [11/13, 3/5]])
gap> F + M;
Matrix(IsFuzzyMat, [[4/5, 3/10], [11/13, 1]])
gap> M * F;
Matrix(IsFuzzyMat, [[0, 3/10], [1/5, 3/5]])
gap> LeftResidual(F,M);
Matrix(IsFuzzyMat, [[0, 0], [1, 3/5]])
gap> RightResidual(F,M);
Matrix(IsFuzzyMat, [[1, 1], [11/13, 0]])
gap> FuzzyMatInverse(F);
fail
gap> FuzzyMatInverse(M);
fail
gap> A := FuzzyMat([[0.5,0.8,0.2],[0.5,0.8,0.2],[0.3,0.3,0.7]]);
Matrix(IsFuzzyMat, [[1/2, 4/5, 1/5], [1/2, 4/5, 1/5], [3/10, 3/10, 7/10]])
gap> B := FuzzyMatInverse(A);
Matrix(IsFuzzyMat, [[4/5, 4/5, 1/5], [4/5, 4/5, 1/5], [3/10, 3/10, 7/10]])
gap> (B * A * B = B) and (A * B * A = A);
true
gap> FuzzyMat(11);
Error, the argument is not a non-empty list of homogeneous lists
gap> A + M;
Error, Matrices must be of the same dimensions
gap> LeftResidual(A,M);
Error, the matrices must be of the same dimensions
gap> FuzzyMat([[0,1,0],[0,0.2,9/37]]);
Error, only square matrices are implemented
gap> FuzzyMat([[3,0],[0.5,11/57]]);
Error, values need to lie in [0, 1]