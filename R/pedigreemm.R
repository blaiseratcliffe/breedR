## Relationship matrices from a pedigree
##
## Copied from pedigreemm 0.3-5 (R/pedigree.R): the coercion of a pedigree to
## T^-1 (setAs("pedigree", "sparseMatrix")), relfactor() (square case only),
## getA() and getAInv().
## Copyright (C) Douglas Bates and Ana Ines Vazquez, authors of
## pedigreemm (GPL (>= 2)); included here under the GPL-3.
##
## The change that matters is as(., "CsparseMatrix") in place of
## as(., "dtCMatrix"), a coercion that Matrix deprecated in 1.5-0 and may
## remove; it gives the identical dtCMatrix. Otherwise only the names, and
## methods:: on new() and is(), differ from pedigreemm's code. The copy
## exists because pedigreemm still makes that coercion
## (https://github.com/anainesvs/pedigreemm/issues/2) and can be dropped,
## going back to pedigreemm::getA() and pedigreemm::getAInv(), once a fixed
## pedigreemm is released (#175).
##
## The results are identical to pedigreemm's: values, class, dimnames, order.

## T^-1, unit lower triangular, where A = T D T'
pedigree_Tinv <- function(ped) {
  sire <- ped@sire
  n <- length(sire)
  animal <- seq_along(sire)
  j <- c(sire, ped@dam)
  ind <- !is.na(j)
  as(methods::new("dtTMatrix", i = rep.int(animal, 2)[ind] - 1L,
                  j = j[ind] - 1L, x = rep.int(-0.5, sum(ind)),
                  Dim = c(n, n), Dimnames = list(ped@label, NULL),
                  uplo = "L", diag = "U"),
     "CsparseMatrix")
}

## Right Cholesky factor of A for the whole pedigree: pedigreemm::relfactor(ped)
pedigree_relfactor <- function(ped) {
  stopifnot(methods::is(ped, "pedigree"))
  Diagonal(x = sqrt(pedigreemm::Dmat(ped))) %*% solve(t(pedigree_Tinv(ped)))
}

## Additive relationship matrix: pedigreemm::getA(ped)
pedigree_getA <- function(ped) {
  stopifnot(methods::is(ped, "pedigree"))
  aMx <- crossprod(pedigree_relfactor(ped))
  dimnames(aMx)[[1]] <- dimnames(aMx)[[2]] <- ped@label
  aMx
}

## Inverse of the additive relationship matrix: pedigreemm::getAInv(ped)
pedigree_getAInv <- function(ped) {
  stopifnot(methods::is(ped, "pedigree"))
  T_Inv <- pedigree_Tinv(ped)
  D_Inv <- diag(1/pedigreemm::Dmat(ped))
  aiMx <- t(T_Inv) %*% D_Inv %*% T_Inv
  dimnames(aiMx)[[1]] <- dimnames(aiMx)[[2]] <- ped@label
  aiMx
}
