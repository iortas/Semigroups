#############################################################################
##
#W  elements/fuzzymat.gi
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##

# Fuzzy matrices can be thought of as the corresponding construction to boolean
# matrices in fuzzy logic. Fuzzy logic itself is an extension of standard logic
# that allows an infinite range of truth values between false (0) and true (1);
# Fuzzy logic is of both theoretical ineterested and of practical use, as it is
# now widely used in statistical and computing applications (mostly through
# fuzzy  matrices themselves) but the initial interested and the main
# theoretical developments come from a logical standpoint.
# The basic operation in fuzzy logic are a+b = min(a,b) and a*b = max(a,b) which
# are linearly extended to fuzzy matrices in the natural way. Other operations
# are often defined in varying ways, in particular is of interest to the
# following implementation the operation a->b (denoted a --- b in the
# documnetation) which can be defined in multiple ways and which allows to
# define left and right residuals on Fuzzy matrices, this operations are
# defined in the documentaion for the LeftResidual and RightResidual
# respectively. Even though there are different possible definitions the
# validity of the method implement for inverses here does not depend on the
# choice of -> taken so we use (as noted in the documentation) the easiest to
# compute. This is the definition used in the Godel Structure i.e. define 
# a -> b = 1 if a<=b  a -> b = b otherwise. 
# No consider A, B, C fuzzy matrices.
# If we denote A\C to be the right residual of C by A and C/B to be the
# left residual of C by B the formula for a pseudo-inverse of A (in fact the
# greatest pseudo-inverse of A) is A\A/A (noting these are associative).
# Consequently to get a semigroup inverse of A (in fact the greatest semigroup
# inverse of A) one can take (A\A/A)A(A\A/A).
# The functions below do this and to do so develop multiplication, addition and
# both left and right residuation on the newly defined objects.
# For the used results the reference is 
# "The existence of generalized inverses of fuzzy matrices"
# (Miroslav Ćirić and Jelena Ignjatović)
# https://doi.org/10.1007/978-3-030-01632-6_2

InstallMethod(SEMIGROUPS_TypeViewStringOfMatrixOverSemiring,
"for a fuzzy matrix",
[IsFuzzyMat], x -> "Fuzzy");

InstallMethod(SEMIGROUPS_FilterOfMatrixOverSemiring,
"for a fuzzy matrix",
[IsFuzzyMat], x -> IsFuzzyMat);

InstallMethod(SEMIGROUPS_TypeOfMatrixOverSemiringCons,
"for IsFuzzyMat",
[IsFuzzyMat], x -> FuzzyMatType);

InstallGlobalFunction(FuzzyMat,
function(mat)
local i, j, x,  L;
    if (not IsList(mat)) or IsEmpty(mat)
          or not ForAll(mat, IsList) then
        ErrorNoReturn("the argument is not a non-empty list ",
                      "of homogeneous lists");
    fi;
    L := Length(mat);
    if not ForAll(mat, row -> Length(row) = L) then
        ErrorNoReturn("only square matrices are implemented");
    elif Length(mat) = 1 then
        x := mat[1][1];
        if IsInt(x) or IsFloat(x) or IsRat(x) then
            x := Rat(x);
            if x >= 0 and x <= 1 then
                return MatrixNC(FuzzyMatType, [[x]]);
            return ErrorNoReturn("values need to lie in [0, 1]");
            fi;
        return ErrorNoReturn("The Entries must be floats in [0, 1], 0 or 1");
        fi;
    fi;
    for i in [1 .. L] do
        for j in [1 .. L] do
            x := Rat(mat[i][j]);
            if x >= 0 and x <= 1 then
                mat[i, j] := x;
            else 
                return ErrorNoReturn("values need to lie in [0, 1]");
            fi;
        od;
    od;
    return MatrixNC(FuzzyMatType, mat);
end);

InstallMethod(\*, "for fuzzy matrices", [IsFuzzyMat, IsFuzzyMat],
function(F, G)
local row, col, Res, entry, L, i, j, k, BT, newvec, A, B;
    A := AsList(F);
    B := AsList(G);
    L := Length(A);
    if L <> Length(B) then
        return ErrorNoReturn("The matrices must be of the same dimensions");
    fi;
    BT := TransposedMat(B);
    Res := NullMat(L, L);
    for i in [1 .. L] do
        row := A[i];
        if Maximum(row) > 1 or Maximum(row) < 0 then
            return Error("First matrix is not Fuzzy");
            fi;
        for j in [1 .. L] do
            col := BT[j];
            if Maximum(col) > 1 or Maximum(col) < 0 then
                return Error("Second matrix is not Fuzzy");
            fi;
            newvec := NullMat(1, L)[1];
            for k in [1 .. L] do
                newvec[k] := Minimum(row[k], col[k]);
            od;
            Res[i, j] := Maximum(newvec);
        od;
    od;
    return FuzzyMat(Res);
end);

InstallMethod(\+, "for fuzzy matrices", [IsFuzzyMat, IsFuzzyMat],
function(F, G)
local L, Res, i, j, a, b, A, B;
    A := AsList(F);
    B := AsList(G);
    L := Length(A);
    if L <> Length(B) then
        ErrorNoReturn("Matrices must be of the same dimensions");
    fi;
    Res := NullMat(L, L);
    for i in [1 .. L] do
        for j in [1 .. L] do
            a := A[i, j];
            b := B[i, j];
            if a > 1 or a < 0 then
                return Error("First matrix is not Fuzzy");
            elif b > 1 or b < 0 then
                return Error("Second matrix is not Fuzzy");
            fi;
            Res[i, j] := Maximum(a, b);
        od;
    od;
    return FuzzyMat(Res);
end);

InstallMethod(LeftResidual, "for fuzzy matrices", [IsFuzzyMat, IsFuzzyMat],
function(F, G)
    local Res, L, i ,j, row, s, A, B;
    A := AsList(F);
    B := AsList(G);
    L := Length(A);
    if L <> Length(B) then
        return Error("the matrices must be of the same dimensions");
    fi;
    Res := NullMat(L, L);
    for i in [1 .. L] do
        for j in [1 .. L] do
            row := NullMat(1, L)[1];
            for s in [1 .. L] do
                a := A[j,s];
                b := B[i,s];
                if a <= b then
                    row[s] := 1;
                else
                    row[s] := b;
                fi;
            od;
            Res[i, j] := Minimum(row);
        od;
    od;
    return FuzzyMat(Res);
end);

InstallMethod(RightResidual, "for fuzzy matrices", [IsFuzzyMat, IsFuzzyMat],
function(F, G)
local Res, L, i, j, row, s, A, B;
    A := AsList(F);
    B := AsList(G);
    L := Length(A);
    if L <> Length(B) then
        return Error("the matrices must be of the same dimensions");
    fi;
    Res := NullMat(L, L);
    for i in [1 .. L] do
        for j in [1 .. L] do
            row := NullMat(1, L)[1];
            for s in [1 .. L] do
                a := A[s, i];
                b := B[s, j];
                if a <= b then
                    row[s] := 1;
                else
                    row[s] := b;
                fi;
            od;
            Res[i, j] := Minimum(row);
        od;
    od;
    return FuzzyMat(Res);
end);

InstallMethod(FuzzyMatPseudoInverse, "for a fuzzy matrix", [IsFuzzyMat],
function(F)
local B, C;
    A := AsList(F);
    B := LeftResidual(F, F);
    C := RightResidual(F, B);
    if F * C * F = F then
        return C;
    else
        return fail;
    fi;
end);

InstallMethod(FuzzyMatInverse, "for a fuzzy matrix", [IsFuzzyMat],
function(F)
local B, C, A;
    A := AsList(F);
    B := LeftResidual(F, F);
    C := RightResidual(F, B);
    if F * C * F = F then
        return C * F * C;
    else
        return fail;
    fi;
end);