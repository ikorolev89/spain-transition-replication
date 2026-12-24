# From the project root, supply the downloaded FEDEA ZIP or its national XLS.
# Rscript --vanilla code/plot_spanish_employment.R /path/to/eee2015-07_DATOS.zip
# Source: https://www.fedea.net/docs/eee2015-07_DATOS.zip
# Methods: https://documentos.fedea.net/pubs/eee/eee2015-07.pdf
# PWT 11.0: https://doi.org/10.34894/FABVLR (Data, ESP, emp in millions).
# The short AES sensitivity check uses the same series but indexes them to 1975.
# Here the levels are in millions throughout, with no adjustment to base years.
library(grid)
out <- "output/diagnostics/spanish_employment"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
f <- function(s) file.path(out, paste0("employment_1964_2014.", s))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply just the FEDEA zip or xls path.")
if (length(args) == 1L) {
  path <- args[1]
  if (grepl("[.]zip$", path, ignore.case = TRUE)) {
    path <- unzip(path, files = "datos para colgar/NacDat_EPA_v20_64_14.xls",
                  exdir = tempdir(), junkpaths = TRUE)
  }
  stopifnot(length(path) == 1L, file.exists(path),
            tools::md5sum(path) == "9ca6e2eaf0dae7309ece2a4dd7667dc1")
  # FEDEA linked counts, in thousands. Row 6 years, 9 age 16+, 16 age 14+.
  x <- as.matrix(readxl::read_xls(path, sheet = "2. serie final enlazada",
    range = "C6:BA16", col_names = FALSE, .name_repair = "minimal"))
  year <- as.integer(x[1, ])
  stopifnot(identical(unname(year), 1964:2014), all(is.finite(x[c(4,11), ])),
            all(x[4, ] > 0), all(x[11, ] >= x[4, ]))
  # The auxiliary row for 14–15 is blank in some later years. Neither total
  # is missing. Check both the auxiliary counts and the published totals.
  have <- !is.na(x[10, ])
  stopifnot(max(abs(x[11, have] - x[4, have] - x[10, have])) < 1e-8,
            all((x[4, ] == x[11, ]) == (year >= 1984)))
  p <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
  es <- subset(p, countrycode == "ESP" & is.finite(emp), c(year, emp))
  stopifnot(!anyDuplicated(es$year), all(year %in% es$year))
  d <- data.frame(year, pwt = es$emp[match(year, es$year)],
                  epa14 = x[11, ] / 1000, epa16 = x[4, ] / 1000, row.names = NULL)
} else {
  if (!file.exists(f("csv"))) stop("Supply the original FEDEA archive or workbook.")
  d <- read.csv(f("csv"))[,c("year","pwt","epa14","epa16")]
}
series <- c("pwt","epa14","epa16")
stopifnot(identical(d$year,1964:2014), all(is.finite(as.matrix(d))),
          all(d[series] > 0), all((d$epa14 == d$epa16) == (d$year >= 1984)))
for (k in series) {
  v <- d[[k]]
  d[[paste0(k, "_growth_pct")]] <- c(NA_real_, 100*(v[-1]/head(v,-1)-1))
}
for (k in series[-1]) d[[paste0("pwt_above_", k, "_pct")]] <- 100*(d$pwt/d[[k]]-1)
short <- "output/aes_revision/spanish_employment/annual.csv"
if (file.exists(short)) {
  check <- read.csv(short)
  for (k in series) {
    idx <- 100*d[[k]]/d[[k]][d$year == 1975]
    stopifnot(max(abs(idx[match(check$year,d$year)] - check[[paste0(k,"_index")]])) < 1e-8)
  }
}
if (length(args)) write.csv(d, f("csv"), row.names = FALSE, na = "")

# A fixed-size layout for the downloadable figure. All lines join annual data.
ink <- "#182B3D"
secondary <- "#485C6C"
guide <- "#DCE3E7"
cols <- c(pwt = "#204D89", epa14 = "#008575", epa16 = "#CA5721")
styles <- c(pwt = "solid", epa14 = "solid", epa16 = "32")
widths <- c(pwt = 2.7, epa14 = 2.5, epa16 = 2.5)
txt <- function(x, y, s, size, col = ink, align = "left", font = "plain") {
  grid.text(s, x, y, just = c(align,"centre"),
            gp = gpar(fontfamily = "Helvetica", fontsize = size, fontface = font, col = col))
}
seg <- function(x1, y1, x2, y2, col = guide, w = 1, style = 1) {
  grid.lines(c(x1,x2),c(y1,y2),gp = gpar(col=col,lwd=w,lty=style,lineend="butt"))
}
panel <- function(box, yrs, lim, ticks, xt, growth = FALSE, detail = FALSE) {
  pushViewport(viewport(x=box[1], y=box[2], width=box[3], height=box[4],
                        just=c("left","bottom")))
  xx <- function(x) (x-min(yrs))/diff(range(yrs))
  yy <- function(y) (y-lim[1])/diff(lim)
  ix <- match(yrs,d$year)
  if (detail) {
    grid.rect(xx(1976), .5, width=xx(1976.5)-xx(1975.5), height=1,
              gp=gpar(fill="#F0F2F4",col=NA))
  }
  for (v in ticks) {
    seg(0,yy(v),1,yy(v),if (v==0) "#96A5B0" else guide,if (v==0) 1.1 else .8)
    lab <- if (growth) paste0(if(v>0) "+" else "",v,"%") else format(v,trim=TRUE)
    txt(-.012/box[3],yy(v),lab,10,secondary,"right")
  }
  for (v in xt) {
    seg(xx(v),0,xx(v),-.006/box[4],"#A7B4BE",.9)
    txt(xx(v),-.024/box[4],v,10,if(v==1976) ink else secondary,"centre",
        if(v==1976) "bold" else "plain")
  }
  seg(xx(1976),0,xx(1976),1,"#647988",1.25,"43")
  if (!detail) txt(xx(1976)+.009,.969,"1976",11,secondary,"left","bold")
  for (k in series) {
    u <- if (growth) paste0(k,"_growth_pct") else k
    xp <- xx(yrs)
    yp <- yy(d[[u]][ix])
    stopifnot(all(is.finite(yp)),all(yp>=0 & yp<=1))
    grid.lines(xp,yp,gp=gpar(col=cols[k],lwd=widths[k],lty=styles[k],
                              linejoin="round",lineend="butt"))
    if (detail) {
      grid.points(unit(xp,"npc"),unit(yp,"npc"),pch=c(pwt=16,epa14=15,epa16=17)[[k]],
                  size=unit(2.4,"mm"),gp=gpar(col=cols[k]))
    }
  }
  popViewport()
}
draw <- function() {
  grid.newpage()
  txt(.032,.961,"Employment in Spain, 1964-2014",21,ink,font="bold")
  labs <- c("Penn World Table 11.0", "de la Fuente, ages 14+", "de la Fuente, ages 16+")
  for (j in seq_along(series)) {
    k <- series[j]
    x0 <- c(.034,.300,.570)[j]
    seg(x0,.906,x0+.043,.906,cols[k],widths[k],styles[k])
    txt(x0+.054,.906,labs[j],11)
  }
  txt(.032,.848,"Employment in millions",13,ink,font="bold")
  panel(c(.073,.498,.895,.316),1964:2014,c(10.8,22),seq(12,22,2),
        c(1964,1970,1976,1980,1985,1990,1995,2000,2005,2010,2014))
  txt(.032,.398,"Employment in millions, 1970-1984",12.5,ink,font="bold")
  txt(.530,.398,"Annual change, 1970-1984",12.5,ink,font="bold")
  panel(c(.073,.138,.39,.223),1970:1984,c(11.35,14.4),seq(11.5,14,.5),seq(1970,1984,2),detail=TRUE)
  panel(c(.578,.138,.39,.223),1970:1984,c(-3.2,3.2),seq(-3,3),seq(1970,1984,2),TRUE,TRUE)
  seg(.032,.076,.975,.076,guide)
  txt(.032,.048,"The two survey counts coincide from 1984 onward. Annual changes are measured from the previous year.",10,secondary)
  txt(.032,.021,"Sources: Penn World Table 11.0 (emp) and de la Fuente (2015), linked Spanish Labour Force Survey (EPA), FEDEA.",9.5,secondary)
}
pdf(f("pdf"),width=11.3,height=8.5,useDingbats=FALSE,
    title="Employment in Spain, 1964-2014",family="Helvetica")
draw()
invisible(dev.off())
if (nzchar(Sys.which("pdftoppm"))) {
  stopifnot(system2("pdftoppm",c("-png","-singlefile","-scale-to","2000",f("pdf"),
                              file.path(out,"employment_1964_2014")))==0)
}
print(round(d[d$year %in% 1974:1980,],4),row.names=FALSE)
