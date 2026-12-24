# Cross-check the files used in the manuscript. Run after aes_revision_exhibits.R.
source("code/scpi_oecd_helpers.R")
load_scpi_library()
dest <- "output/aes_revision"
read_result <- function(name) read.csv(file.path(dest,paste0(name,".csv")))
near <- function(x,y,tol=1e-7) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x-y)),max(abs(x-y))<tol)
}
report <- character()
passed <- function(s) {
  report <<- c(report,paste("PASS",s))
  message(tail(report,1))
}
dec <- read_result("scpi_decades")
ann <- read_result("scpi_annual")
conf <- read_result("conformal_decades")
pools <- read_result("donor_pool_decade_intervals")
ex <- read_result("expanded_draw_checks")
extra <- read_result("added_donor_intervals")
stopifnot(nrow(extra)==12, setequal(extra$pool,c("oecd_plus_greece","oecd_plus_portugal")),
          all(xtabs(~pool+outcome+period,extra)==1L),
          all(extra$failed_draw_share==0), all(extra$halves_match_zero),
          all(extra$scpi_lower_pct < extra$gap_pct & extra$gap_pct < extra$scpi_upper_pct))
weights <- read_result("scpi_weights")
stopifnot(nrow(dec)==36, nrow(ann)==150, nrow(ex)==6, nrow(conf)==6, nrow(pools)==12,
          all(xtabs(~ estimator+outcome+year,ann)==1),
          all(xtabs(~ pool+outcome+period,pools)==1),
          all(c(ann$failed_draw_share,dec$failed_draw_share,ex$failed_draw_share)==0),
          all(dec$both_halves_agree_on_zero), all(ex$halves_match_zero),
          all(dec$lower<dec$estimate & dec$estimate<dec$upper),
          all(ann$lower_log<ann$estimate_log & ann$estimate_log<ann$upper_log),
          all(weights$weight>=-1e-8),nrow(weights)==8*23,
          all(abs(aggregate(weight~start+model,weights,sum)$weight-1)<1e-8))
near(dec$estimate_pct,100*expm1(dec$estimate))
near(dec$future_error_scale,dec$pre_rmspe*sqrt((1976-dec$start)/(1976-dec$start-dec$active_donors)))
passed("150 annual and 54 decade targets for the main fits and design checks. No failed extrema. Both 2,000-draw halves agree on zero for each decade target.")
passed("Eight OECD weight vectors satisfy the simplex. Reported future scales use each fit's active donor count.")

# Use the second solver's annual paths to check the fitted gaps in each pool.
other <- subset(read_result("alternative_paths"),year>=1976 & year<=1995)
other$period <- ifelse(other$year<=1985,"1976-1985","1986-1995")
pool_cols <- c("pool","period","outcome","gap_pct")
paired <- merge(rbind(pools[pool_cols],extra[pool_cols]),aggregate(gap_log~pool+period+outcome,other,mean))
stopifnot(nrow(paired)==24)
near(log1p(paired$gap_pct/100),paired$gap_log)
emp <- subset(pools,outcome=="lnLP")
gdp <- subset(pools,outcome!="lnLP")
stopifnot(all(gdp$scpi_lower_pct<0 & gdp$scpi_upper_pct>0),
          all(gdp$conformal_lower_pct<0 & gdp$conformal_upper_pct>0),
          all((emp$scpi_upper_pct<0)==(emp$period=="1976-1985" | emp$pool!="oecd")),
          all((emp$conformal_upper_pct<0)==(emp$period=="1976-1985")))
near(subset(conf,outcome=="lnLP")$p_zero,c(1,2)/24)
passed("Both solvers agree in all 24 donor pool comparisons. Employment and GDP interval signs and conformal ranks match the text.")

paths <- subset(read_result("country_paths"),scenario=="spain_included" & unit=="ESP")
cmp <- merge(ann,paths,by=c("estimator","outcome","year"))
stopifnot(nrow(cmp)==150)
near(cmp$estimate_log,cmp$gap_log)
identity_error <- function(x) with(x,gap_log[outcome=="lnGDP_pc"]-
    gap_log[outcome=="lnGDP_pw"]-gap_log[outcome=="lnLP"])
s <- subset(paths,estimator=="common")
near(identity_error(s[order(s$year),]),rep(0,46))
dc <- read_result("decomposition")
bench <- subset(dc,period!="1976-1986")
r <- merge(bench,transform(subset(dec,start==1955 & (model=="common"|startsWith(model,"separate_"))),
           estimator=ifelse(model=="common","common","separate")),by=c("estimator","period","outcome"))
stopifnot(nrow(r)==12)
near(r$log_points,100*r$estimate,1e-5)
near(r$geometric_pct,r$estimate_pct,1e-5)
d <- subset(bench,estimator=="separate")
d$gap_log <- d$log_points
near(identity_error(d[order(d$period),]),c(1.55,4.04),.005)
e <- subset(dc,estimator=="common" & outcome=="lnLP")
near(e$geometric_pct[match(c("1976-1985","1986-1995","1976-1986"),e$period)],c(-14.58,-14.12,-15.14),.005)
near(e$arithmetic_pct[e$period=="1976-1985"],-14.36,.005)
passed("Common gaps add in every year. Separate discrepancies, geometric and arithmetic comparisons and the old endpoint agree.")

# Reconstruct Section 3.2 from the 483 country-demeaned donor observations.
sc <- oecd_scpi_data()$scales[c("lnGDP_pc","lnGDP_pw","lnLP")]
near(sc,c(.23138,.23271,.03824),5e-6)
q <- 1/sc^2
coefs <- c(q[1]+q[2],q[1]+q[3],2*q[1])
near(coefs,c(37.15,702.53,37.36),.005)
near(q[3]/q[2],37.0,.05)
near(coefs[2]/coefs[1],18.9,.05)
pre <- xtabs(gap_log~year+outcome,subset(s,year<1976))[,names(sc)]
near(mean(sweep(pre,2,sc,"/")^2),.02809495,1e-7)
near(mean(pre[as.character(1971:1975),"lnGDP_pw"])*100,.34,.005)
near(100*pre["1975","lnGDP_pw"],3.46,.005)
post <- xtabs(gap_log~year+outcome,subset(s,year %in% 1976:1985))[,names(sc)]
near(100*(colMeans(post)-pre["1975",]),c(-11,3.81,-14.81),.005)
passed("Baseline scales, penalty ratios with and without GDP per capita and changes in all three gaps from 1975 match Sections 3.2 and 4.2.")

epa <- read_result("spanish_employment/annual")
esens <- read_result("spanish_employment/sensitivity")
stopifnot(identical(epa$year,1974:1985),all(epa[epa$year==1975,2:4]==100))
growth <- vapply(epa[c("pwt_index","epa16_index","epa14_index")],
                 function(v) 100*diff(v)/head(v,-1),numeric(nrow(epa)-1L))
years <- epa$year[-1]
g <- growth[years %in% 1976:1979,]
near(range(-growth[years==1975,]),c(1.4,1.6),.05)
near(range(g[,2:3]-g[,"pwt_index"]),c(.8,1.5),.05)
passed("The three 1975 declines and all eight survey-minus-PWT growth comparisons for 1976-1979 agree with Section 4.2.")
e10 <- subset(epa,year>=1976)
near(e10$pwt_log_points,100*post[,"lnLP"])
near(e10$epa16_growth_log_points,100*(post[,"lnLP"]+log(e10$epa16_index/e10$pwt_index)))
near(e10$epa14_growth_log_points,100*(post[,"lnLP"]+log(e10$epa14_index/e10$pwt_index)))
near(e10$remove_step_log_points,100*(post[,"lnLP"]-post["1976","lnLP"]+pre["1975","lnLP"]))
near(100*expm1(colMeans(e10[,5:8])/100),esens$gap_1976_1985_pct)
near(esens$gap_1976_1985_pct,c(-14.58,-11.36,-12.39,-12.36),.005)
passed("Both Spanish survey growth series and the permanent step sensitivity use the fixed baseline path.")

# On the log scale, the implied prediction bounds must be identical across
# measurement scenarios. Check the translated endpoints in the reported units.
stopifnot(identical(esens$scenario,c("pwt","epa16_growth","epa14_growth","remove_step")))
sc_lp <- subset(dec,start==1955 & model=="common" & outcome=="lnLP" & period=="1976-1985")
cf_lp <- subset(conf,method=="full_conformal" & outcome=="lnLP" & target=="1976-1985")
base_test <- subset(read_result("pool_start_holdout_paths"),pool=="oecd" &
                    train_start==1955 & estimator=="common" & outcome=="lnLP")
stopifnot(nrow(sc_lp)==1,nrow(cf_lp)==1,nrow(base_test)==5)
delta <- colMeans(e10[,5:8])-mean(e10$pwt_log_points)
near(esens$shift_log_points,delta)
for (method in c("scpi","conformal")) {
  fit_bounds <- if (method=="scpi") sc_lp else cf_lp
  for (side in c("lower","upper")) {
    endpoint <- log1p(esens[[paste0(method,"_",side,"_pct")]]/100)
    near(endpoint-colMeans(e10[,5:8])/100,rep(fit_bounds[[side]]-fit_bounds$estimate,4))
  }
}
near(esens$scpi_distance_to_zero_log_points,-100*log1p(esens$scpi_upper_pct/100))
near(esens$scpi_distance_to_zero_log_points,c(5.65,1.95,3.12,3.09),.005)
near(esens$scpi_distance_in_holdout_rmspe,
     esens$scpi_distance_to_zero_log_points/(100*sqrt(mean(base_test$gap_log^2))))
near(unlist(esens[2,c("scpi_lower_pct","scpi_upper_pct","conformal_lower_pct","conformal_upper_pct")]),
     c(-16.9,-1.9,-21.0,-.6),.05)
stopifnot(all(esens$scpi_upper_pct<0),all(esens$conformal_upper_pct<0))
passed("Survey growth substitutions preserve the counterfactual bounds and reproduce the intervals and projection error thresholds.")

omitted <- subset(read_result("omission_paths"),year %in% 1976:1985)
stopifnot(setequal(omitted$omitted_code,c("FRA","JPN","ITA")),
          all(xtabs(~outcome+omitted_code,omitted)==10))
omitted_pct <- 100*expm1(with(omitted,tapply(gap_log,list(outcome,omitted_code),mean)))
near(range(omitted_pct["lnGDP_pc",]),c(-9.7,-6.1),.05)
near(range(omitted_pct["lnGDP_pw",]),c(7.6,13.0),.05)
near(range(omitted_pct["lnLP",]),c(-16.9,-14.5),.05)
passed("The first-decade ranges for all three donor omissions agree with Appendix A.1.")

age <- read_result("age_annual")
age75 <- read_result("age_comparison")
near(age$log_lp,age$log_share+age$log_employment_per_working_age)
near(age$log_lp,100*subset(s,outcome=="lnLP")$gap_log,1e-5)
near(age$log_share,100*log(age$share_15_64/age$synthetic_share_15_64))
near(100*age$share_15_64[match(c(1975,1985),age$year)],c(62.37,64.89),.005)
near(mean(age$log_share[age$year %in% 1971:1975]),-2.50,.005)
for (i in seq_len(nrow(age75))) {
  x <- age[[age75$component[i]]]
  near(c(x[age$year==1975],mean(x[age$year %in% 1976:1985]),mean(x[age$year %in% 1986:1995])),
       unlist(age75[i,c("year_1975","pre_accession","membership")]))
}
near(age75$change_from_1975,age75$pre_accession-age75$year_1975)
near(age75$change_from_1975[age75$component=="log_share"],.00319,.00001)
passed("Demographic identity, annual shares and the change from 1975 reproduce the age decomposition.")

# Independent calculation using country means and Table 1 weights.
labor <- read.csv("data/aes_unemployment_changes.csv")
oecd <- read_result("unemployment/summary")
lw <- subset(weights,start==1955 & model=="common" & weight>1e-6)
contrast <- c(ESP=1,setNames(-lw$weight,lw$donor))
ratios <- c("lfs_e_w","lfs_e_lf","lfs_lf_w","lfs_one_minus_u_over_lf")
stopifnot(all(xtabs(~countrycode+year,labor)==1),setequal(labor$countrycode,names(contrast)),
          setequal(labor$year,1975:1985),all(labor[labor$year==1975,ratios]==0))
weighted <- colSums(labor[ratios]*contrast[labor$countrycode])/10
near(weighted,oecd$mean_1976_1985_minus_1975[match(ratios,oecd$measure)])
near(weighted,c(-12.84,-6.43,-6.41,-6.69),.005)
near(weighted[1],sum(weighted[2:3]))
near(oecd$mean_1976_1985_minus_1975[oecd$measure=="baseline_e_w"],
     age75$change_from_1975[age75$component=="log_employment_per_working_age"])
passed("The OECD labor force split since 1975 and the comparison using reported unemployment reproduce Section 4.3.")

# Reconstruct the entries in Table A.3 from the underlying annual series.
read_age <- function(name) read_result(file.path("four_outcome", name))
a_path <- read_age("annual")
a_test <- read_age("holdout")
a_fit <- read_age("prediction_errors")
a_gap <- read_age("decades")
a_w <- read_age("weights")
a_dec <- read_age("decomposition_log_points")
a_sim <- read_age("scpi_diagnostics")
stopifnot(nrow(a_path)==460, nrow(a_test)==50, nrow(a_fit)==10, nrow(a_dec)==8,
          nrow(a_gap)==20, nrow(a_w)==46, nrow(a_sim)==16,
          all(a_sim$sims==4000), all(a_sim$seed==20261116), all(a_sim$halves_agree_on_zero),
          max(a_sim$weight_error)<1e-6, max(a_sim$estimate_error)<1e-7)
for (model_id in c("baseline","four_outcome")) {
  aw <- subset(a_w,spec==model_id)
  aa <- subset(a_path,spec==model_id)
  ah <- subset(a_test,spec==model_id)
  ae <- subset(a_fit,spec==model_id)
  matched <- c("lnGDP_pc","lnGDP_pw",if(model_id=="baseline") "lnLP" else c("lnLW","lnShare"))
  stopifnot(min(aw[3:4])>=0, setequal(ae$outcome[ae$matched],matched))
  near(colSums(aw[3:4]), c(1,1))
  for (z in list(aa,ah)) {
    stopifnot(all(xtabs(~year+outcome,z)==1), all(z$matched==(z$outcome %in% matched)))
    near(z$gap_log_points,100*log(z$actual/z$synthetic))
    gap <- xtabs(gap_log_points~year+outcome,z)
    near(gap[,"lnLP"],gap[,"lnLW"]+gap[,"lnShare"])
    near(gap[,"lnGDP_pc"],gap[,"lnGDP_pw"]+gap[,"lnLP"])
  }
  scores <- function(z) sqrt(tapply(z$gap_log_points^2,z$outcome,mean))[ae$outcome]
  near(ae$holdout_rmspe,scores(ah))
  near(ae$training_rmspe,scores(subset(aa,year<=1975)))
  q <- xtabs(gap_log_points~year+outcome,aa)[,c("lnGDP_pc","lnGDP_pw","lnLP","lnLW","lnShare")]
  means <- rbind(q["1975",],colMeans(q[as.character(1976:1985),]),colMeans(q[as.character(1986:1995),]))
  means <- rbind(means,means[2,]-means[1,])
  dd <- subset(a_dec,spec==model_id)
  dd <- dd[match(c("1975","1976-1985","1986-1995","1976-1985 minus 1975"),dd$period),]
  near(as.matrix(dd[,c("pc","pw","lp","lw","age")]),as.matrix(means))
  near(dd$age_fraction_of_lp,dd$age/dd$lp)
  for (i in 2:3) {
    z <- subset(a_gap,spec==model_id & period==dd$period[i])
    near(z$gap_log_points,means[i,z$outcome])
    near(z$gap_pct,100*expm1(z$gap_log_points/100))
  }
  if (model_id=="baseline") {
    near(q[,"lnShare"],age$log_share)
    stopifnot(all(ah$gap_log_points[ah$outcome=="lnShare"]<0),
              all(ah$gap_log_points[ah$outcome=="lnLW"]>0))
    old <- merge(subset(a_gap,spec==model_id),subset(dec,start==1955 & model=="common"),
                 by=c("period","outcome"))
    stopifnot(nrow(old)==6)
    near(old$gap_pct,old$estimate_pct)
    near(old$scpi_lower_pct,old$lower_pct,.001)
    near(old$scpi_upper_pct,old$upper_pct,.001)
  } else {
    near(100*dd$age_fraction_of_lp[c(2,4)],c(12.2,9.9),.05)
    near(dd$age[c(1,2,4)],c(-.58,-2.29,-1.71),.005)
    near(dd$lp[4],-17.31,.005)
    near(dd$pc[1],9.52,.005)
    near(100*expm1(c(dd$pc[2],dd$pw[2])/100),c(-2.3,17.8),.05)
    near(c(dd$pc[4],dd$pw[4]),c(-11.85,5.47),.005)
    four <- subset(a_gap,spec==model_id)
    emp <- four$outcome %in% c("lnLP","lnLW")
    stopifnot(all(four$scpi_lower_pct<0), all(four$conformal_lower_pct<0),
              all((four$scpi_upper_pct<0)==emp), all((four$conformal_upper_pct<0)==emp))
    lp <- subset(four,outcome=="lnLP")
    lp <- lp[order(lp$period),]
    near(lp$gap_pct,c(-17.1,-18.3),.05)
    near(c(lp$scpi_lower_pct,lp$scpi_upper_pct),c(-24.5,-26.7,-5.1,-.9),.05)
    near(c(lp$conformal_lower_pct,lp$conformal_upper_pct),c(-26.9,-32.4,-5.9,-1.4),.05)
  }
}
passed("Table A.3 and Figure A.1 inputs satisfy both accounting identities. Recomputed RMSEs, age contributions and interval comparisons agree.")

sens <- read_result("employment_sensitivity")
b <- subset(dec,start==1955 & model=="common" & outcome=="lnLP")
inc <- b$future_error_scale*(sqrt(1/.025)-sqrt(2*log(80)))
near(log1p(sens$chebyshev_lower_pct/100),b$lower-inc)
near(log1p(sens$chebyshev_upper_pct/100),b$upper+inc)
near(sens$bias_to_include_zero_log_points,100*pmin(0,b$upper))
near(sens$bias_to_include_zero_log_points,c(-5.65,0),.005)
near(100*sens$future_error_scale[1]*c(1,sens$scale_factor_to_include_zero[1]),c(.79,2.70),.005)
near(c(sens$chebyshev_lower_pct,sens$chebyshev_upper_pct),c(-22,-22.5,-2.9,3.4),.05)
passed("Bias shifts and Chebyshev half-widths reproduce Appendix B.1 without altering coefficient uncertainty.")

fit <- subset(read_result("objective_fit"),method=="concat")
near(fit$objective_mspe,fit$concatenated_joint_pre_rmspe^2)
near(fit$placebo_mspe,fit$placebo_rmspe^2)
near(fit$placebo_mspe,c(.003226,.001439),5e-7)
near(fit$objective_mspe,c(.0281,.0277),5e-5)
ranked <- read_result("placebo_decades")
emp_ranks <- subset(ranked,outcome=="lnLP")
stopifnot(nrow(ranked)==16,all(ranked$n==24),nrow(emp_ranks)==4,
          all(emp_ranks$signed_rank==1 & emp_ranks$ratio_rank==2))
near(subset(ranked,outcome=="joint")$pre_mspe,rep(fit$placebo_mspe[1],4))
# Table C.1 reports only the outcomes with signed ranks.
rank_table <- readLines(file.path(dest,"placebo_ranks.tex"))
rank_rows <- rank_table[(match("\\midrule",rank_table)+1L):(match("\\bottomrule",rank_table)-1L)]
stopifnot(identical(sub(" &.*","",rank_rows),c("GDP per capita","GDP per worker","Employment ($L/P$)")))
passed("Table C.1 reports three outcome rows. The joint diagnostic remains in placebo_decades.csv.")
held <- read_result("pool_start_holdout")
cols <- c("gdp_pc_rms_100log","gdp_pw_rms_100log","employment_rms_100log")
stopifnot(nrow(held)==8,sum(held[held$estimator=="common",cols]<held[held$estimator=="separate",cols])==11)
near(min(held$joint_rms),.241,.0005)
near(subset(held,estimator=="common" & train_start==1955 & pool=="oecd")$joint_rms,.266,.0005)
near(unlist(subset(held,estimator=="common" & train_start==1955 & n_donors==35)[cols]),
     c(1.67,1.88,.86),.005)
passed("Both normalizations, ranks with and without Spain, and all eight holdout specifications agree with the paper.")

# Appendix A.2 compares the fixed 1970 fit with annual one-year-ahead predictions.
h <- read_result("start_year_holdout_paths")
stopifnot(nrow(h)==60L, all(xtabs(~start+exercise+year+outcome,h)==1L),
          all(h$train_end==ifelse(h$exercise=="fixed",1970,h$year-1)))
near(h$gap_log,h$actual_log-h$synthetic_log)
near(h$gap_log_points,100*h$gap_log)
hs <- merge(read_result("start_year_holdout"),
            aggregate(gap_log_points~start+exercise+outcome,h,function(x) sqrt(mean(x^2))))
stopifnot(nrow(hs)==12L)
near(hs$rms_100log,hs$gap_log_points)
rms <- xtabs(rms_100log~start+outcome+exercise,hs)
stopifnot(all(rms[,,"rolling"]>rms[,,"fixed"]))
lp <- subset(h,start==1955 & outcome=="lnLP")
pp <- xtabs(employment_gap_pp~year+exercise,lp)
near(pp[as.character(base_test$year),"fixed"],base_test$employment_gap_pp)
errors <- xtabs(gap_log_points~year+exercise,lp)
stopifnot(all(abs(errors[as.character(1972:1974),"rolling"])<abs(errors[as.character(1972:1974),"fixed"])))
near(errors["1975",c("fixed","rolling")],c(-.66,-1.45),.005)
near(pp["1975",c("fixed","rolling")],c(-.26,-.57),.005)
passed("Annual signed errors reproduce the out-of-sample RMSEs for fixed and rolling fits and the 1975 employment shortfalls in Appendix A.2.")

g <- read_result("annual_gaps")
levels_annual <- read_result("annual_levels")
stopifnot(nrow(g)==276, all(is.na(g$lower)==(g$year<=1975)),all(is.na(g$upper)==(g$year<=1975)),
          nrow(levels_annual)==414,nrow(read_result("pretreatment_errors"))==126)
gp <- subset(g,estimator=="common" & outcome=="lnLP")
near(gp$gap[match(c(1976,1980,1985),gp$year)],c(-1.4,-6,-8.6),.05)
lp85 <- subset(levels_annual,year==1985 & panel=="Employment-to-population ratio (%)")
v85 <- lp85$value[match(c("Observed Spain","Common weights","Separate weights"),lp85$series)]
near(v85,c(30.64,39.25,39.53),.005)
g85 <- subset(g,year==1985 & outcome=="lnLP")
near(v85[1]-v85[2:3],g85$gap[match(c("common","separate"),g85$estimator)])
passed("The 1985 employment levels reproduce both gaps before rounding.")
files <- c("annual_levels.pdf","annual_gaps.pdf","pretreatment_errors.pdf",
           "main_table.tex","donor_weights.tex","design_checks.tex","pool_start_holdout.tex",
           "inference_check.tex","placebo_ranks.tex",
           "four_outcome/comparison.tex","four_outcome/annual_gaps.pdf")
stopifnot(all(file.size(file.path(dest,files))>0))
# Check every printed interval against the unrounded data, including the
# conversion of country-level conformal bounds to log points in Table A.3.
check_bounds <- function(file, lower, upper) {
  lines <- readLines(file.path(dest,file))
  displayed <- unlist(regmatches(lines,gregexpr("\\[-?[0-9]+\\.[0-9]+,-?[0-9]+\\.[0-9]+\\]",lines)))
  expected <- sprintf("[%.1f,%.1f]",lower,upper)
  stopifnot(identical(sort(displayed),sort(expected)))
}
main <- subset(dec,start==1955 & (model=="common" | startsWith(model,"separate_")))
design <- subset(dec,!startsWith(model,"separate_"))
baseline <- subset(main,model=="common")
expanded <- read_result("expanded_intervals")
# Independently check the six ranges in Table A.1 against the unrounded gaps.
gaps <- rbind(design[c("period","outcome","estimate_pct")],
              data.frame(period=expanded$period, outcome=expanded$outcome, estimate_pct=expanded$gap_pct),
              data.frame(period=extra$period, outcome=extra$outcome, estimate_pct=extra$gap_pct))
stopifnot(all(xtabs(~outcome+period,gaps)==8L))
spreads <- with(gaps,tapply(estimate_pct,list(outcome,period),function(x) max(x)-min(x)))
spreads <- spreads[c("lnGDP_pc","lnGDP_pw","lnLP"),c("1976-1985","1986-1995")]
printed <- grep("^Range \\(pp\\)",readLines(file.path(dest,"design_checks.tex")),value=TRUE)
stopifnot(length(printed)==1L, all(spreads[,1]<3), all(spreads[,2]>2*spreads[,1]))
near(as.numeric(regmatches(printed,gregexpr("[0-9]+\\.[0-9]+",printed))[[1]]),
     round(as.vector(spreads),1))
passed("All six ranges in Table A.1 reproduce the spread across eight specifications before rounding.")
check_bounds("main_table.tex", main$lower_pct, main$upper_pct)
check_bounds("design_checks.tex",
             c(design$lower_pct,expanded$scpi_lower_pct,extra$scpi_lower_pct),
             c(design$upper_pct,expanded$scpi_upper_pct,extra$scpi_upper_pct))
check_bounds("four_outcome/comparison.tex",100*log1p(a_gap$conformal_lower_pct/100),
             100*log1p(a_gap$conformal_upper_pct/100))
check_bounds("inference_check.tex",c(baseline$lower_pct,conf$lower_pct),
             c(baseline$upper_pct,conf$upper_pct))
passed("All 92 printed interval pairs in Tables 2, A.1, A.3 and B.1 agree with the underlying results.")
passed("All seven tables, four figures and annual plotting series are present. Figure 3 bands begin in 1976.")
packages <- c("scpi","clarabel","CVXR","osqp","Matrix","readxl","dplyr","tidyr","ggplot2","scales")
versions <- vapply(packages,function(p)as.character(packageVersion(p)),character(1))
writeLines(c(R.version.string, R.version$platform, paste(names(versions),versions)),file.path(dest,"session_info.txt"))
writeLines(c(report,"These checks concern reproduction and numerical consistency. They do not establish statistical coverage."),
           file.path(dest,"verification.txt"))
