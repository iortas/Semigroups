#############################################################################
##
#W  elements/nonnegativeqmat.gd
#Y  Copyright (C) 2026                                  Rocco Giacomelli
##
##  Licensing information can be found in the README file of this package.
##
#############################################################################
##

DeclareCategory("IsNonNegativeQMat", IsMatrixOverSemiring and
                                IsPlistMatrixOverSemiringPositionalRep);

DeclareCategoryCollections("IsNonNegativeQMat");
DeclareCategoryCollections("IsNonNegativeQMatCollection");

BindGlobal("NonNegativeQMatType",
           NewType(NewFamily("NonNegativeQMatFamily",
                             IsNonNegativeQMat,
                             CanEasilySortElements,
                             CanEasilySortElements),
                   IsNonNegativeQMat));

DeclareGlobalFunction("NonNegativeQMat");

DeclareOperation("NonNegativeQMatInverse", [IsNonNegativeQMat]);