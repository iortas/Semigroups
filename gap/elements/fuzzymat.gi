#############################################################################
##
#W  elements/fuzzymat.gi
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##

# reference: https://www.researchgate.net/publication/308200335_The_existence_
# of_generalized_inverses_of_fuzzy_matrices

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