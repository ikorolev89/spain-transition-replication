# Shared constructions for fitting two histories and predicting all three.
# Load scpi_validation_helpers.R first. No output directories or cached inputs.
pair_sets <- list(all_three=c("lnGDP_pc","lnGDP_pw","lnLP"),
  pc_pw=c("lnGDP_pc","lnGDP_pw"),pc_lp=c("lnGDP_pc","lnLP"),
  pw_lp=c("lnGDP_pw","lnLP"))
pair_H <- rbind(lnGDP_pc=c(1,1),lnGDP_pw=c(0,1),lnLP=c(1,0))
colnames(pair_H) <- c("lnLP","lnGDP_pw")

pair_precise_est <- function(dd,V) {
  ns <- asNamespace("scpi"); est <- get("scest",ns); env <- new.env(parent=ns)
  env$b.est <- get("b.est",ns)
  txt <- paste(deparse(body(env$b.est),width.cutoff=500L),collapse="\n")
  needle <- "num_iter = 100000L, verbose = FALSE"
  stopifnot(grepl(needle,txt,fixed=TRUE))
  body(env$b.est) <- parse(text=gsub(needle,
    "num_iter = 100000L, verbose = FALSE, tol_gap_abs = 1e-12, tol_gap_rel = 1e-12, tol_feas = 1e-12",
    txt,fixed=TRUE))[[1L]]
  environment(est) <- env
  est(dd,w.constr=list(name="simplex"),V.mat=V)
}

pair_fit <- function(dat,included,canonical=TRUE) {
  fs <- if (canonical) c("lnLP","lnGDP_pw") else included
  dd <- scpi::scdata(dat$df,id.var="countrycode",time.var="year",outcome.var=fs[1],
    period.pre=dat$pre,period.post=dat$post,unit.tr="ESP",unit.co=dat$donors,
    features=fs,cov.adj=setNames(rep(list("constant"),length(fs)),fs),verbose=FALSE)
  actual_fs <- unique(vapply(strsplit(rownames(dd$A),"\\."),`[`,"",2L))
  if (canonical) {
    H <- pair_H[included,actual_fs,drop=FALSE]
    W <- crossprod(H,diag(1/dat$scales[included]^2)%*%H)
    V <- kronecker(W,diag(length(dat$pre)))
  } else {
    row_fs <- vapply(strsplit(rownames(dd$A),"\\."),`[`,"",2L)
    V <- diag(1/dat$scales[row_fs]^2)
  }
  normalizer <- mean(diag(V))
  f <- pair_precise_est(dd,V/normalizer)
  f$pair <- list(included=included,canonical=canonical,normalizer=normalizer)
  f
}

