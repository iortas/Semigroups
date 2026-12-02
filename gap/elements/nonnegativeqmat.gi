#############################################################################
##
#W  elements/nonnegativeqmat.gi
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##

# Explanation for the inverse method:
# the method works as follows: it takes a matrix M and switches the columns and
# rows to make it into a new matrix N that has blocks along the main diagonal
# each of rank one and with no zero entries. For example it would start by 
# switching the rows of [[0,1],[1,0]] to get to [[1,0],[0,1]]. It checks at
# any point this is not possible the function stops and returns fail if so.
# Once the matrix with blocks along the main diagonal N is attained for each 
# block B one takes the transpose divided by the sum of the squares of all
# the entries of B. for example for [[1,2],[3,6]] it would take [[1,3],[2,6]]
# divided by 50. This new block, C, is the semigroup inverse of B so the matrix 
# with these blocks on the main diagonal, call it I, is the semigroup inverse 
# of N. Thereforen if we apply all the switches we applied to the rows of M to
# the columns of I and all the switches we applied to the columns of M to the
# rows of I, both in the reversed order to how they were applied to M, we get
# from I a new matrix J that is the semigroup inverse of M.
# For this last passage we use that if N = PMQ with PQ=1 then IPMQI = PMQ
# so JMJ = (QIP)M(QIP) = Q(IPMQI)P = QPMQP = M. The passage about Blocks
# is too computational to write in comments but isn't hard to prove. The
# converse, that is showing that is this method doesnt work M will not have a
# semigroup inverse, is of course much harder, so see the following reference:
# THE GENERALIZED INVERSE OF A NONNEGATIVE MATRIX
# (R. J. PLEMMONS AND R. E. CLINE)
# https://doi.org/10.1090/S0002-9939-1972-0285541-5

InstallMethod(SEMIGROUPS_TypeViewStringOfMatrixOverSemiring,
"for a non negative rational matrix",
[IsNonNegativeQMat], x -> "NonNegativeQ");

InstallMethod(SEMIGROUPS_FilterOfMatrixOverSemiring,
"for a non negative rational matrix",
[IsNonNegativeQMat], x -> IsNonNegativeQMat);

InstallMethod(SEMIGROUPS_TypeOfMatrixOverSemiringCons,
"for IsNonNegativeQMat",
[IsNonNegativeQMat], x -> NonNegativeQMatType);

InstallGlobalFunction(NonNegativeQMat,
function(mat)
    local row, L; 
    if (not IsList(mat)) or IsEmpty(mat) 
       or not ForAll(mat, IsHomogeneousList) then
        ErrorNoReturn("the argument must be a non-empty list ",
                             "of homogeneous lists");
    fi;
    L := Length(mat);
    if not IsRat(mat[1][1]) then
        ErrorNoReturn("the argument must be a matrix of ",
                             "rational numbers");
    elif not ForAll(mat, row -> Length(row) = L and Minimum(row)>=0) then
        ErrorNoReturn("The argument must be a square matrix ",
                             "with all non-negative rational entries");
    fi;
    return MatrixNC(NonNegativeQMatType, mat);
end);

InstallMethod(\*, "for non negative rational matrices",
[IsNonNegativeQMat, IsNonNegativeQMat],
function(F, G);
    return MatrixNC(NonNegativeQMatType, AsList(F)*AsList(G));
end);

InstallMethod(NonNegativeQMatInverse, "for a non negative rational matrix",
[IsNonNegativeQMat],
function(F)
    local Block1, Block2, BlockCoefficient, NonNegativeInverse;

    Block1 := function(A, CallIndex)
        local row, column, counter1, counter2, i, j, L, RowTransformations,
            ColumnTransformations, Block;
        L := Length(A);
        row := A[1];
        counter1 := 1;
        RowTransformations := [];
        ColumnTransformations := [];

        if L = 1 then
            if row[1] = 0 then
                return fail;
            else
                return row[1];
            fi;
        fi;

        for i in [1 .. L] do
            if not (row[i]=0) then
                if not (i = counter1) then
                    A := 
                    TransposedMat(Permuted(TransposedMat(A), (counter1, i)));
                    row := A[1];
                    Add(RowTransformations, 
                       (CallIndex + counter1, CallIndex + i));
                fi;
                counter1 := counter1 + 1;
            fi;
        od;

        counter2 := 1;
        column := TransposedMat(A)[1];
        for i in [1 .. L] do
            if not (column[i]=0) then
                if not(i = counter2) then
                    A := Permuted(A,(counter2,i));
                    column := TransposedMat(A)[1];
                    Add(ColumnTransformations, 
                        (CallIndex + counter2, CallIndex + i));
                fi;
                counter2 := counter2 +1;
            fi;
        od;

        if counter1 <> counter2 then
            return fail;
        elif Minimum(Flat(A{[1 .. (counter1-1)]}
                           {[1 .. (counter1-1)]})) <= 0 then
            return fail;
        fi;
        Block := A{[1 .. (counter1-1)]}{[1 .. (counter1-1)]};

        return [Block, counter1-1, 
                A{[counter1 .. L]}{[counter1 .. L]}, RowTransformations,
                ColumnTransformations];
    end;

    Block2 := function(B)
        local M, N, L, count, NewM, Res, totalcount, BlockSizes, 
              RowTransformations, ColumnTransformations, a;
        BlockSizes := [];
        RowTransformations := [];
        ColumnTransformations := [];
        M := AsList(B);
        L := Length(M);
        N := NullMat(L,L);
        NewM := M;
        totalcount := 1;
        while L > 1 do 
            Res := Block1(NewM, totalcount-1);
            if Res = fail then
                return fail;
            fi;
            count := Res[2];
            Add(BlockSizes, count);
            N{[totalcount .. (totalcount+count-1)]}
            {[totalcount .. (totalcount+count-1)]} := Res[1];
            NewM := Res[3];
            totalcount := totalcount + count;
            L := Length(NewM);
            Add(RowTransformations, Res[4]);
            Add(ColumnTransformations, Res[5]);
        od;
        if L = 1 then
            a := Block1(NewM, L-1);
            if a = fail then 
                return fail;
            else 
                N[Length(M)][Length(M)] := a;
            fi;
        fi;
        return [N, BlockSizes, RowTransformations, ColumnTransformations];
    end;

    BlockCoefficient := function(B)
        local i, j, alpha, L;
        L := Length(B);
        alpha := 0;
        for i in [1 .. L] do
            for j in [1 .. L] do
                alpha := alpha + ((B[i][j]) ^ 2);
            od;
        od;
        return alpha;
    end;

    NonNegativeInverse := function(B)
        local Res, BlockedMat, BlockSizes, RowTransformations, ColumnTransformations,
            i, L, NewMat, index, alpha, trans, ThisBlock, row;
        for row in B do
            if Maximum(Flat(row)) = 0 then
                return fail;
            fi;
        od;
        
        Res := Block2(B);
        if Res = fail then
            return fail;
        fi;
        BlockedMat := Res[1];
        BlockSizes := Res[2];
        L := Length(BlockedMat);
        if Sum(Flat(BlockSizes)) < L then
            Add(BlockSizes, 1);
        fi;
        RowTransformations := Reversed(Flat(Res[3]));
        ColumnTransformations := Reversed(Flat(Res[4]));
        NewMat := NullMat(L,L);
        index := 1;

        for i in BlockSizes do
            ThisBlock := BlockedMat{[index .. (index + i-1)]}
                                {[index .. (index + i-1)]};
            if RankMat(ThisBlock) <> 1 then
                return fail;
            fi;
            alpha := BlockCoefficient(ThisBlock);
            NewMat{[index .. (index + i-1)]}{[index .. (index + i-1)]} := 
                (alpha ^ - 1) * TransposedMat(ThisBlock);
            index := index + i;
        od;

        if not IsEmpty(RowTransformations) then
            for trans in RowTransformations do
                NewMat := Permuted(NewMat, trans);
            od;
        fi;
        if not IsEmpty(ColumnTransformations) then
            for trans in ColumnTransformations do
                NewMat := 
                    TransposedMat(Permuted(TransposedMat(NewMat), trans));
            od;
        fi;

        return NonNegativeQMat(NewMat);
    end;

    return NonNegativeInverse(F);
end);