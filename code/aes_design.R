# Rebuild the donor sets, country assignments and objective checks from PWT.
source("code/unit_conformal_helpers.R")
source("code/scpi_validation_helpers.R")
dest <- "output/aes_revision"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) write.csv(x, file.path(dest, name), row.names = FALSE)
years <- 1955:2000
pre <- as.character(1955:1975)
outcomes <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
pwt <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
regional <- unique(unlist(lapply(c("western_europe", "latam", "east_asia"),
  function(region) read.csv(paste0("data/country_codes_",region,".csv"))[[3]])))
baseline <- raw_oecd()
oecd <- baseline$donors
d <- subset(pwt, countrycode %in% union(oecd, regional) & year %in% years,
            select = c(countrycode, country, year, rgdpna, emp, pop))
d <- d[order(d$countrycode, d$year), ]
d$lnGDP_pc <- log(d$rgdpna / d$pop)
d$lnGDP_pw <- log(d$rgdpna / d$emp)
d$lnLP <- log(d$emp / d$pop)
valid <- vapply(split(d, d$countrycode), function(x)
  identical(as.integer(x$year), years) && all(is.finite(as.matrix(x[outcomes]))), logical(1))
units <- names(valid)[valid]
stopifnot(all(c("ESP",oecd,"GRC","PRT") %in% units))
expanded <- setdiff(intersect(regional, units), c("ESP","GRC","PRT","VEN"))
stopifnot(length(oecd)==23L, length(expanded)==35L, length(intersect(oecd, expanded))==18L)
pools <- list(oecd=oecd, regional_complete_plus_east_asia=sort(expanded),
              oecd_plus_greece=sort(c(oecd,"GRC")), oecd_plus_portugal=sort(c(oecd,"PRT")))
d <- d[d$countrycode %in% units, ]
panels <- lapply(d[outcomes], function(x)
  matrix(x, nrow=length(units), byrow=TRUE, dimnames=list(units, as.character(years))))
stopifnot(max(abs(panels[[1]]-panels[[2]]-panels[[3]])) < 1e-12)
lookup <- setNames(d$country[match(units, d$countrycode)], units)
get_fit <- function(held, donors) fit_unit_scm(panels, held, sort(donors), pre)
path_rows <- function(fit, pool, scenario="spain_included", estimator="common") {
  do.call(rbind, lapply(outcomes, function(k) {
    gap <- fit$residual[,k]
    data.frame(pool, scenario, unit=fit$held, estimator, outcome=k, year=years,
               actual_log=panels[[k]][fit$held, ], synthetic_log=fit$prediction[,k],
               gap_log=gap, gap_percent=100*expm1(gap), row.names=NULL)
  }))
}
fits <- lapply(pools, function(donors) get_fit("ESP",donors))
roster <- do.call(rbind,lapply(names(fits), function(pool) {
  w <- fits[[pool]]$weights
  data.frame(pool,code=names(w),country=unname(lookup[names(w)]),weight=as.numeric(w))
}))
save_csv(roster,"donor_roster.csv")
paths <- do.call(rbind, lapply(names(fits), function(pool) path_rows(fits[[pool]],pool)))
save_csv(paths,"alternative_paths.csv")
active <- names(which(fits$oecd$weights > 1e-6))
omissions <- do.call(rbind, lapply(active, function(j) {
  z <- path_rows(get_fit("ESP",setdiff(oecd,j)),"oecd")
  z$omitted_code <- j
  z
}))
save_csv(omissions,"omission_paths.csv")

# Include Spain's actual fit in both rankings. For the second ranking only,
# predictions of the other countries exclude Spain from their donor sets.
countries <- sort(c("ESP",oecd))
placebos <- lapply(c("spain_included","spain_excluded"), function(scenario) {
  do.call(rbind,lapply(countries, function(u) {
    donors <- setdiff(countries,u)
    if (scenario=="spain_excluded" && u!="ESP") donors <- setdiff(donors,"ESP")
    f <- if (u=="ESP") fits$oecd else get_fit(u,donors)
    path_rows(f,"oecd",scenario)
  }))
})
# Fit conventional single-outcome controls independently with the Table 2 solver.
dat <- validation_data(baseline,1955:1975,1976:2000)
single <- validation_templates(dat)
single_paths <- do.call(rbind,lapply(outcomes,function(k) {
  f <- single[[paste0("separate_",k)]]
  y <- panels[[k]]["ESP",]
  p <- as.numeric(prediction_design(f,dat,k,years) %*% f$est.results$b) + dat$reference[k]
  data.frame(pool="oecd",scenario="spain_included",unit="ESP",estimator="separate",
             outcome=k,year=years,actual_log=y,synthetic_log=p,gap_log=y-p,
             gap_percent=100*expm1(y-p),row.names=NULL)
}))
save_csv(rbind(do.call(rbind,placebos),single_paths),"country_paths.csv")

# Compare the loss that squares a within-year average with equation (3.1).
# The two MSPE normalizations use identical residuals for each fitted model.
fit_statistics <- function(pool) {
  fit <- fits[[pool]]
  ids <- c("ESP",fit$donors)
  levels <- lapply(panels, function(x) x[ids,pre])
  z <- Map(function(x,s) (x-rowMeans(x))/s,levels,fit$scales)
  index <- Reduce("+",z)/length(z)
  A <- t(index[-1, ,drop=FALSE])
  n <- length(fit$donors)
  qp <- osqp::osqp(P=Matrix::forceSymmetric(Matrix::Matrix(crossprod(A),sparse=TRUE)),
    q=-as.numeric(crossprod(A,index[1,])), A=Matrix::Matrix(rbind(1,diag(n)),sparse=TRUE),
    l=c(1,rep(0,n)), u=c(1,rep(1,n)),
    pars=osqp::osqpSettings(verbose=FALSE, eps_abs=1e-10, eps_rel=1e-10,
      max_iter=200000L, polishing=TRUE))
  sol <- qp@Solve()
  stopifnot(sol$info$status_val==1L,min(sol$x)>-1e-7,abs(sum(sol$x)-1)<1e-7)
  metrics <- function(method,w) {
    g <- vapply(z,function(x) x[1,] - as.numeric(crossprod(w,x[-1,])),numeric(length(pre)))
    raw <- sweep(g,2,fit$scales,"*")
    if (method=="concat") stopifnot(max(abs(raw-fit$residual[pre,])) < 1e-8)
    scaled <- sweep(raw,2,vapply(levels,sd,numeric(1)),"/")
    data.frame(pool,method,averaged_composite_pre_rmspe=sqrt(mean(rowMeans(g)^2)),
      concatenated_joint_pre_rmspe=sqrt(mean(g^2)),objective_mspe=mean(g^2),
      placebo_mspe=mean(scaled^2),placebo_rmspe=sqrt(mean(scaled^2)))
  }
  rbind(metrics("concat",fit$weights),metrics("avg",sol$x))
}
stats <- do.call(rbind,lapply(names(pools)[1:2],fit_statistics))
save_csv(stats,"objective_fit.csv")
print(stats,digits=6)
