#############################################################################
##
#W  elements/fuzzymat.gd
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##

#############################################################################
## Specializations of declarations for MatrixOverSemiring
#############################################################################

DeclareCategory("IsFuzzyMat", IsMatrixOverSemiring and
                                IsPlistMatrixOverSemiringPositionalRep and 
                                IsAdditiveElement);

DeclareCategoryCollections("IsFuzzyMat");
DeclareCategoryCollections("IsFuzzyMatCollection");

BindGlobal("FuzzyMatType",
           NewType(NewFamily("FuzzyMatFamily",
                             IsFuzzyMat,
                             CanEasilySortElements,
                             CanEasilySortElements),
                   IsFuzzyMat));

DeclareGlobalFunction("FuzzyMat");

#############################################################################

DeclareOperation("RightResidual", [IsFuzzyMat, IsFuzzyMat]);

DeclareOperation("FuzzyMatPseudoInverse", [IsFuzzyMat]);

DeclareOperation("FuzzyMatInverse", [IsFuzzyMat]);