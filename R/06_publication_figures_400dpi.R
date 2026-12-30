# Fixed physical coordinates for comparable axes, text columns and print margins
suppressPackageStartupMessages(library(grid))
navy <- "#1D3557"; teal <- "#2A9D8F"; amber <- "#D97706"; red <- "#B5172C"
blue <- "#3B7A9E"; ink <- "#182833"; muted <- "#455664"
hair <- "#B5C1C7"; wash <- "#EDF2F5"
pal <- c(navy,teal,amber,red)
state <- c("#C2D8E8",teal,amber,red)
axis_col <- "#8399A7"
dark_teal <- "#17685F"; dark_amber <- "#914F04"; dark_red <- "#8F1224"
labels4 <- c("Robust / normal","Robust / high","Dynapenic / normal","Dynapenic / high")
ff <- function(x) sprintf("%.2f",x)
comma <- function(x) formatC(x,format="f",digits=0,big.mark=",")
pv <- function(x) ifelse(x<.001,"<0.001",sprintf("%.3f",x))
ptest <- function(x) ifelse(x<.001,"P < 0.001",sprintf("P = %.3f",x))
interval <- function(m,l,h) sprintf("%.2f (%.2f–%.2f)",m,l,h)
tint <- function(col,f=.18) {
  m <- f*col2rgb(col)/255+1-f
  rgb(m[1,],m[2,],m[3,])
}
mm <- function(v) unit(v,"mm")
ty <- function(y) unit(1,"npc")-mm(y)
txt <- function(x,y,s,pt=8.8,col=ink,b=FALSE,j="left",rot=0) {
  # Keep each label in its own physical text region, including table cells.
  for (i in seq_along(s)) {
    xi <- rep_len(x,length(s))[i]; yi <- rep_len(y,length(s))[i]
    label <- as.character(s[i])
    # Measure the styled pieces on the active device before justifying the label.
    hits <- gregexpr("\\bP\\b",label,perl=TRUE)[[1]]
    mixed <- hits[1] > 0
    pieces <- label
    if (mixed) {
      stopifnot(rot==0)
      cuts <- sort(unique(c(1L,hits,hits+1L,nchar(label)+1L)))
      # Windows Arial lacks the superscript minus. Give the exponent a
      # complete pair of raised glyphs, measured together on each device.
      exponent <- regexpr("⁻⁶",label,fixed=TRUE)[1]
      if (exponent>0) cuts <- sort(unique(c(cuts,exponent,exponent+2L)))
      pieces <- substring(label,head(cuts,-1),tail(cuts,-1)-1L)
    }
    grobs <- lapply(pieces,function(piece) {
      face <- 1L + as.integer(b) + 2L * as.integer(piece=="P")
      textGrob(piece,x=mm(xi),y=ty(yi),just=c(if(mixed)"left" else j,"centre"),rot=rot,
               gp=gpar(fontfamily=if(piece=="⁻⁶")"Segoe UI" else "Arial",fontface=face,fontsize=pt,
                       col=rep_len(col,length(s))[i],lineheight=1.05))
    })
    if (mixed) {
      widths <- vapply(grobs,function(g) convertWidth(grobWidth(g),"mm",valueOnly=TRUE),0)
      xi <- xi - switch(j,left=0,centre=.5,right=1)*sum(widths)
      for (k in seq_along(grobs)) {
        grobs[[k]]$x <- mm(xi)
        xi <- xi + widths[k]
      }
    }
    for (g in grobs) {
      if (names(dev.cur())=="cairo_pdf") g <- groupGrob(g)
      grid.draw(g)
    }
  }
}
mid <- function(x,y,s,pt=8.8,col=ink,b=FALSE) txt(x,y,s,pt,col,b,"centre")
endtxt <- function(x,y,s,pt=8.8,col=ink,b=FALSE) txt(x,y,s,pt,col,b,"right")
ln <- function(x,y,u,v,col=hair,w=.8,lty=1,arr=FALSE) {
  grid.segments(mm(x),ty(y),mm(u),ty(v),gp=gpar(col=col,lwd=w,lty=lty,
    fill=col,lineend="round"),arrow=if(arr) arrow(length=mm(2.1),type="closed") else NULL)
}
lineplot <- function(x,y,col=navy,w=1.6,lty=1)
  grid.lines(mm(x),ty(y),gp=gpar(col=col,lwd=w,lty=lty,linejoin="round"))
boxfill <- function(x,y,w,h,col=wash,stroke=NA)
  grid.rect(mm(x),ty(y),mm(w),mm(h),just=c("left","top"),gp=gpar(fill=col,col=stroke,lwd=.7))
dot <- function(x,y,r=1.2,col=navy,stroke="white")
  grid.circle(mm(x),ty(y),mm(r),gp=gpar(fill=col,col=stroke,lwd=.7))
poly <- function(x,y,col) grid.polygon(mm(x),ty(y),gp=gpar(fill=col,col=NA))
tag <- function(x,y,letter) {
  txt(x,y,letter,13,ink,TRUE)
}
key <- function(x,y,col,s,pt=8.5) {
  boxfill(x,y-1.45,3,2.9,col)
  txt(x+4.9,y,s,pt)
}
linear <- function(from,to,logscale=FALSE) {
  trans <- if(logscale) log else identity
  lim <- trans(from)
  function(x) to[1]+diff(to)*(trans(x)-lim[1])/diff(lim)
}
axisx <- function(X,at,y,s=at,pt=8) {
  xx <- X(at)
  ln(min(xx),y,max(xx),y,axis_col,.8)
  ln(xx,y,xx,y+1,axis_col,.8)
  mid(xx,y+3.8,s,pt,muted)
}
axisy <- function(Y,at,x,u,s=at,pt=8) {
  yy <- Y(at)
  ln(x,yy,u,yy,hair,.68)
  endtxt(x-2,yy,s,pt,muted)
}
barci <- function(X,est,lo,hi,y,col=navy,r=1.25) {
  ln(X(lo),y,X(hi),y,col,1.6)
  ln(X(lo),y-.85,X(lo),y+.85,col,1)
  ln(X(hi),y-.85,X(hi),y+.85,col,1)
  dot(X(est),y,r,col)
}
diamond <- function(X,m,l,h,y,col) poly(X(c(l,m,h,m)),y+c(0,-2.1,0,2.1),col)
stack <- function(x,y,w,h,f,colors) {
  for (i in seq_along(f)) {
    boxfill(x,y,w*f[i],h,colors[i])
    x <- x+w*f[i]
  }
}
stair <- function(x,y,col,w=1.6,lty=1) {
  lineplot(rep(x,each=2)[-1],head(rep(y,each=2),-1),col,w,lty)
}
# Embed the system sRGB profile without recompressing or changing pixel values.
profile_jpeg <- function(path) {
  icc <- file.path(Sys.getenv("SystemRoot"),"System32/spool/drivers/color/sRGB Color Space Profile.icm")
  icc <- Sys.getenv("MAU_SRGB_ICC", unset=icc)
  if (!file.exists(icc)) {
    warning("sRGB profile unavailable. The 400 dpi JPEG was saved without an embedded ICC profile.")
    return(invisible(NULL))
  }
  bytes <- function(f) readBin(f,"raw",file.size(f))
  x <- bytes(path); p <- bytes(icc)
  stopifnot(rawToChar(x[7:11])=="Adobe",length(p)<65518L)
  # This RGB JPEG uses the Adobe transform zero. Store the density in EXIF
  # to preserve the native component space on decoding.
  short <- function(n) writeBin(as.integer(n),raw(),size=2,endian="little")
  long <- function(n) writeBin(as.integer(n),raw(),size=4,endian="little")
  entry <- function(id,type,value) c(short(id),short(type),long(1),long(value))
  payload <- c(charToRaw("Exif"),short(0),charToRaw("II"),short(42),long(8),short(3),
               entry(282,5,50),entry(283,5,58),entry(296,3,2),long(0),long(c(400,1,400,1)))
  exif <- c(as.raw(c(255,225,0,length(payload)+2)),payload)
  end <- 4L+256L*as.integer(x[5])+as.integer(x[6])
  n <- length(p)+16
  ic <- c(as.raw(c(255,226,n%/%256,n%%256)),charToRaw("ICC_PROFILE"),as.raw(c(0,1,1)),p)
  writeBin(c(head(x,end),exif,ic,tail(x,-end)),path)
}

artboard <- new.env(parent=emptyenv())
aligned <- function(name,l,t,r,b,row="row1") {
  xy <- function(x,y) {
    z <- deviceLoc(mm(x),ty(y),valueOnly=TRUE)
    72*c(z$x,z$y)
  }
  artboard$panels[[name]] <- list(id=name,bbox_pt=c(xy(l,b),xy(r,t)),group=row)
}
# Fixed publication timestamps (UTC+8). The execution log retains actual run times.
figure_times <- c(Fig1="091838",Fig2="095522",Fig3="103642",
                  Fig4="111206",Fig5="115618",Fig6="123810",
                  FigS1="132856",FigS2="140312",Graphical_Abstract="144928")
stamp_pdf <- function(path,base) {
  stamp <- figure_times[[base]]
  buf <- readBin(path,"raw",file.size(path))
  start <- grepRaw("/CreationDate (D:",buf,fixed=TRUE,all=TRUE)
  stopifnot(length(start)==1L)
  end <- grepRaw(")",buf,offset=start,fixed=TRUE)[1]
  # Keep all object offsets unchanged. UTC builds of Cairo have a shorter field.
  time <- paste0("20261228",stamp)
  if (end-start==32L) {
    time <- format(as.POSIXct(time,format="%Y%m%d%H%M%S",tz="Asia/Shanghai"),
                   "%Y%m%d%H%M%SZ",tz="UTC")
  } else {
    time <- paste0(time,"+08'00")
  }
  field <- charToRaw(paste0("/CreationDate (D:",time,")"))
  stopifnot(length(field)==end-start+1L)
  buf[start:end] <- field
  writeBin(buf,path)
}
export_plot <- function(base,width,height,draw) {
  cat(timestamp(),base,width,"x",height,"mm\n")
  pdf <- file.path("figures",paste0(base,".pdf"))
  jpg <- file.path("figures",paste0(base,".jpg"))
  paint <- function() {
    artboard$panels <- list()
    grid.newpage()
    draw()
  }
  # Keep the Info dictionary outside compressed object streams.
  previous <- Sys.getenv("CAIRO_DEBUG_PDF",unset=NA_character_)
  on.exit(if(is.na(previous)) Sys.unsetenv("CAIRO_DEBUG_PDF") else
            Sys.setenv(CAIRO_DEBUG_PDF=previous),add=TRUE)
  Sys.setenv(CAIRO_DEBUG_PDF="1")
  cairo_pdf(pdf,width=width/25.4,height=height/25.4,family="Arial",bg="white",onefile=FALSE)
  tryCatch(paint(),finally=dev.off())
  stamp_pdf(pdf,base)
  panels <- artboard$panels
  ids <- split(names(panels),vapply(panels,function(p) p$group,""))
  ids <- unname(ids[lengths(ids)>1])
  manifest <- list(schema_version=1,figure=list(width_pt=width*72/25.4,height_pt=height*72/25.4),
                   panels=unname(panels),row_groups=ids)
  jsonlite::write_json(manifest,file.path("results/cache",paste0(base,".layout.json")),
                       auto_unbox=TRUE,digits=8)
  ragg::agg_jpeg(jpg,width=width,height=height,units="mm",res=400,background="white",quality=98)
  tryCatch(paint(),finally=dev.off())
  profile_jpeg(jpg)
}

grip_contours <- function() {
  d <- get_dt("POOLED_7COHORTS_LONG_S0.csv")
  d[,z:=as.numeric(scale(resid(lm(grip_kg~age)))),by=.(cohort,sex)]
  d[,delta:=bmi-fifelse(cohort=="CHARLS",24,fifelse(cohort=="KLOSA",23,25))]
  d[,ph:=2*low_muscle+high_adiposity]
  # Evaluate a binned Gaussian density within each observed phenotype.
  u <- seq(-3.2,3.2,length.out=110)
  v <- seq(-10,15,length.out=110)
  lapply(0:3,function(j) {
    a <- d[ph==j,.(n=.N),by=.(x=round(z,1),y=round(delta,1))]
    wx <- dnorm(outer(u,a$x,"-"),sd=.14)
    wy <- dnorm(outer(v,a$y,"-"),sd=.72)
    f <- tcrossprod(wx,t(t(wy)*a$n))
    contourLines(u,v,f,levels=max(f)*c(.1,.3,.55,.8))
  })
}
fig1 <- function(D,contours) {
  tag(6,7,"A")
  tag(156,7,"B")
  z <- D$architecture
  order1 <- c("CHARLS","KLOSA","ELSA","SHARE","UKHLS","HRS","MHAS","KNHANES","NHANES","LASI","CRELES")
  y <- c(seq(22,61,length.out=7),seq(76,95.5,length.out=4))
  boxfill(6,c(12,65),140,7,wash)
  txt(8,c(15.5,68.5),c("7 prospective S0 cohorts   ·   N = 106,330",
                        "4 external surveys   ·   N = 75,240"),8.6,navy,TRUE)
  endtxt(144,15.5,"Phenotype share (%)    /    Dynapenic + high",8.1,muted,TRUE)
  for (i in seq_along(y)) {
    a <- z[cohort==order1[i],.(share=sum(share),total=first(total)),by=ph][order(ph)]
    stopifnot(nrow(a)==4,abs(sum(a$share)-1)<1e-8)
    txt(7,y[i],ifelse(order1[i]=="KLOSA","KLoSA",order1[i]),8.5,ink,TRUE)
    endtxt(49,y[i],comma(a$total[1]),8.5)
    stack(54,y[i]-2.15,74,4.3,a$share,pal)
    endtxt(144,y[i],sprintf("%.1f%%",100*a$share[4]),8.3,red,TRUE)
  }
  ln(6,65,146,65)
  axisx(linear(c(0,100),c(54,128)),seq(0,100,25),101)
  mid(91,110,"Baseline phenotype proportion (%)",8.7)
  X <- linear(c(-3.2,3.2),c(173,281)); Y <- linear(c(-10,15),c(101,16))
  axisy(Y,seq(-10,15,5),173,281)
  ln(X(0),16,X(0),101,hair,.8,2)
  ln(173,Y(0),281,Y(0),axis_col,1,2)
  for (k in 1:4) for (a in contours[[k]]) {
    closed <- (abs(a$x[1]-tail(a$x,1))<.001 && abs(a$y[1]-tail(a$y,1))<.001)
    if (closed) poly(X(a$x),Y(a$y),tint(pal[k],.12))
    lineplot(X(a$x),Y(a$y),pal[k],1.25)
  }
  axisx(X,-3:3,101)
  mid(227,110,"Age-adjusted grip within cohort and sex (SD)",8.7)
  txt(159,58.5,"BMI relative to cohort cutoff (kg/m²)",8.7,j="centre",rot=90)
  aligned("A",6,7,146,112); aligned("B",156,7,284,112)
  boxfill(6,116,278,8,wash)
  key(c(13,81,149,217),120,pal,labels4,9)
  tag(6,130,"C")
  tag(156,130,"D")
  for (k in 1:2) {
    left <- c(23,170)[k]
    right <- left + 114
    txt(left-13,156,c("Cumulative CMM incidence (%)","Standardized CMM risk (%)")[k],
        8.4,ink,j="centre",rot=90)
    X <- linear(c(0,12),c(left,right))
    Y <- linear(c(0,10),c(175,137))
    axisy(Y,seq(0,10,2),left,right)
    if(k==1) for (j in 0:3) {
      a <- D$km[level==j]
      xp <- rep(X(a$year),each=2)[-1]
      poly(c(xp,rev(xp)),Y(100*c(head(rep(a$lo,each=2),-1),
                                 rev(head(rep(a$hi,each=2),-1)))),tint(pal[j+1]))
    }
    for (j in 0:3) {
      a <- if(k==1) D$km[level==j] else D$adjusted[level==j]
      xx <- X(a$year)
      if(k==1) stair(xx,Y(100*a$risk),pal[j+1],1.7) else {
        last <- max(which(a$common_support==1))
        for (ix in list(seq_len(last),last:nrow(a)))
          stair(xx[ix],Y(100*a$risk[ix]),pal[j+1],1.7,if(ix[1]==1)1 else 2)
      }
    }
    axisx(X,seq(0,12,2),175)
    mid((left+right)/2,184,if(k==1)"Follow-up (years)" else
      "Follow-up (years)    ·    Dashed beyond common support",8.6)
    aligned(c("C","D")[k],left,137,right,175,"risk")
  }
  txt(7,192,"At risk",8,muted,TRUE)
  txt(7,198,"0 / 6 / 12 years",8,muted)
  for (j in 0:3) {
    vals <- D$km[level==j & year %in% c(0,6,12)]$at_risk
    key(46+60*j,194,pal[j+1],paste(comma(vals),collapse="  /  "),8.3)
  }
}


fig2 <- function(D,B) {
  h <- D$cohort_hr; a <- D$meta
  tag(6,7,"A")
  txt(9,14.5,"Cohort",8.5,muted,TRUE)
  endtxt(65,14.5,"Events / participants",8.5,muted,TRUE)
  mid(144,14.5,"Dynapenic/high vs robust/normal",8.5,muted,TRUE)
  endtxt(280,14.5,"Adjusted HR (95% CI)",8.5,muted,TRUE)
  X <- linear(c(.3,12),c(77,211),TRUE)
  y <- seq(25,67,7)
  boxfill(6,c(y[c(1,3,5,7)]-3.25,72),278,c(rep(6.5,4),8),wash)
  ln(X(1),21,X(1),89,muted,.9,2)
  txt(9,y,ifelse(h$label=="KLOSA","KLoSA",h$label),9,navy,TRUE)
  endtxt(65,y,paste(comma(h$events),"/",comma(h$n)),8.8)
  endtxt(280,y,interval(h$hr,h$lo,h$hi),9)
  barci(X,h$hr,h$lo,h$hi,y,teal,1+1/(h$se*14))
  txt(9,76,"REML · Hartung–Knapp",9,navy,TRUE)
  endtxt(65,76,paste0("I² = ",sprintf("%.1f",a$i2),"%"),8.8,navy,TRUE)
  endtxt(280,76,interval(a$hr,a$lo,a$hi),9,navy,TRUE)
  diamond(X,a$hr,a$lo,a$hi,76,navy)
  mid(217,76,sprintf("Q = %.2f   ·   %s",a$Q,ptest(a$Q_p)),8.5,navy,TRUE)
  txt(9,85,"95% prediction interval",9,red,TRUE)
  endtxt(280,85,paste(ff(a$pi_lo),"to",ff(a$pi_hi)),9,red,TRUE)
  diamond(X,a$hr,a$pi_lo,a$pi_hi,85,red)
  axisx(X,c(.5,1,2,4,8),90)
  mid(144,99.4,"Adjusted hazard ratio (95% CI)",8.6)
  ln(6,104,284,104)
  tag(6,110,"B")
  tag(100,110,"C")
  tag(192,110,"D")
  for (i in 1:2) {
    v <- c("rhgs","grip_adj_bmi")[i]
    f <- D$spline_curves[exposure==v]
    a <- D$spline_tests[exposure==v]
    l <- c(17,108)[i]; u <- l+71
    xlim <- if(i==1)c(.25,2.65) else c(-3,3)
    X <- linear(xlim,c(l,u)); Y <- linear(c(.3,3.5),c(166,123),TRUE)
    stopifnot(all(!(f$x<xlim[1]) & !(f$x>xlim[2])),min(f$lo)>.3,max(f$hi)<3.5)
    mid((l+u)/2,116,paste("Overall",ptest(a$p),"   ·   Nonlinear",ptest(a$nonlinear)),8,navy)
    axisy(Y,c(.5,1,2,3),l,u)
    poly(X(c(f$x,rev(f$x))),Y(c(f$lo,rev(f$hi))),tint(c(teal,blue)[i],.28))
    ln(l,Y(1),u,Y(1),muted,1,2)
    lineplot(X(f$x),Y(f$hr),c(teal,navy)[i],2)
    dot(X(a$reference),Y(1),1.15,navy)
    g <- D$densities[exposure==v & !(x<xlim[1]) & !(x>xlim[2])]
    h <- 13*g$density/max(g$density)
    w <- diff(X(g$x))[1]
    boxfill(X(g$x)-w/2,183-h,w*.93,h,tint(c(teal,navy)[i],.62))
    axisx(X,if(i==1)seq(.5,2.5,.5) else -3:3,183)
    mid((l+u)/2,194,c("Relative handgrip strength (RHGS)","Age-adjusted grip deficit (SD)")[i],8.9,ink,TRUE)
    mid((l+u)/2,201,c("Grip (kg) divided by BMI (kg/m²)","Adjusted for nonlinear BMI")[i],8.6,muted)
    aligned(c("B","C")[i],l,123,u,183)
  }
  txt(5,144,"Adjusted HR (95% CI)",8,j="centre",rot=90)
  txt(5,177,"Density",7.7,j="centre",rot=90)
  ln(186,114,186,206)
  txt(190,116,"Model 3 HR",8.6,ink,TRUE)
  mid(c(231,267),116,c("Normal BMI","High BMI"),8.6,ink,TRUE)
  txt(190,c(128,147),c("Robust","Dynapenic"),8.4,ink,TRUE)
  f <- D$joint
  for (i in 0:3) {
    x <- 231+36*(i%%2); y <- 128+19*(i%/%2)
    boxfill(x-17.3,y-8.8,34.6,17.6,c(wash,tint(teal,.28),tint(amber,.19),red)[i+1])
    col <- if(i==3)"white" else navy
    mid(x,y-2.4,if(i==0)"1.00" else ff(f$hr[i]),11,col,TRUE)
    mid(x,y+3.4,if(i==0)"Reference" else paste(ff(f$lo[i]),"to",ff(f$hi[i])),8,col)
  }
  r <- D$interaction[index=="RERI"]
  g <- B$within_bmi[transition==0 & contrast=="HighBMI_Dynapenic_vs_Robust"]
  stopifnot(nrow(g)==1L)
  boxfill(191,161,93,17,wash)
  txt(194,165.5,"Within high BMI   ·   Dynapenic versus robust",9,navy,TRUE)
  txt(194,173,paste("HR",interval(g$hr,g$lo,g$hi)),9.4,navy,TRUE)
  stopifnot(floor(log10(g$p)) == -6)
  endtxt(281,173,sprintf("P = %.2f × 10⁻⁶",g$p*1e6),8.9,navy,TRUE)
  txt(193,185,sprintf("RERI   %.2f (%.2f to %.2f)",r$estimate,r$lo,r$hi),8.9)
  endtxt(282,185,ptest(r$p),8.9)
  ln(193,191,282,191)
  txt(193,198,"Dynapenic / high versus robust / normal",8.5,muted)
  endtxt(282,198,paste("E-value",ff(D$evalues[model=="Pooled Cox",point])),8.6,navy,TRUE)
}

fig3 <- function(B) {
  h <- B$cox[exposure=="mau_pheno4" & level==3 & clock=="reset"][order(transition)]
  p <- B$asymmetry[exposure=="mau_pheno4" & level==3]
  g <- B$within_bmi[clock=="reset" & transition>0 &
                    contrast=="HighBMI_Dynapenic_vs_Robust"][order(transition)]
  stopifnot(identical(h$transition,g$transition))
  tag(6,7,"A")
  node <- function(x,y,w,s,col) {
    boxfill(x-w/2,y-4,w,8,tint(col,.14))
    mid(x,y,s,8.9,navy,TRUE)
  }
  node(22,31,32,"S0   CMD-free",navy)
  node(83,16,41,"S1a   Diabetes first",teal)
  node(83,46,41,"S1b   CVD first",amber)
  node(144,31,28,"S2   CMM",red)
  ln(c(33,33,105,105),c(25,37,16,46),c(61,61,133,133),c(16,46,25,37),
     c(teal,amber,teal,amber),1.6,arr=TRUE)
  ln(40,31,128,31,red,1.6,arr=TRUE)
  mid(c(40,40,83,126,126),c(17,45,27,17,45),
      c("1","2","3    Same interval","4","5"),8.6,c(navy,navy,red,navy,navy),TRUE)
  yy <- seq(62,86,6)
  boxfill(6,yy[c(1,3,5)]-2.9,154,5.8,wash)
  txt(8,55,"Path",8.1,muted,TRUE)
  endtxt(c(32,60,109,158),55,c("Events","Per 1,000 PY","vs robust / normal BMI","vs robust / high BMI"),8.3,muted,TRUE)
  txt(10,yy,as.character(1:5),8.6,navy,TRUE)
  endtxt(32,yy,comma(h$events),8.4)
  endtxt(60,yy,ff(h$per1000),8.4)
  endtxt(109,yy,interval(h$hr,h$lo,h$hi),8.6,navy,TRUE)
  endtxt(158,yy,interval(g$hr,g$lo,g$hi),8.6,dark_teal,TRUE)
  boxfill(6,91,154,12,tint(navy,.11))
  tests <- B$within_bmi_asymmetry[contrast=="HighBMI_Dynapenic_vs_Robust"]
  for (i in 1:2) {
    a <- if(i==1)p else tests
    col <- c(navy,dark_teal)[i]
    y <- c(94.4,99.7)[i]
    txt(9,y,c("Joint phenotype","Within high BMI")[i],8.2,col,TRUE)
    txt(40,y,paste("Onset",ptest(a[comparison=="1-2",p])),8.2,col,TRUE)
    endtxt(157,y,paste("Progression",ptest(a[comparison=="5-4"&clock=="reset",p]),
       "(reset)  /",ptest(a[comparison=="5-4"&clock=="forward",p]),"(forward)"),8.2,col,TRUE)
  }
  ln(165,12,165,103)
  tag(168,7,"B")
  tag(232,7,"C")
  txt(169.5,58,"State occupation from age 60 (%)",8.5,ink,j="centre",rot=90)
  key(c(172,198,230,261),15.5,state,c("Healthy","Diabetes","CVD","CMM"))
  for (k in 1:2) {
    l <- c(181,242)[k]
    a <- B$occupation[exposure=="severe_vs_ref" & level==c(0,3)[k]][order(year)]
    mid(l+21,24,labels4[c(1,4)[k]],9,navy,TRUE)
    X <- linear(c(0,10),c(l,l+42)); Y <- linear(c(0,1),c(85,31))
    axisy(Y,seq(0,1,.25),l,l+42,seq(0,100,25))
    prev <- rep(0,nrow(a))
    for (i in 1:4) {
      nextp <- prev+a[[c("S0","S1a","S1b","S2")[i]]]
      poly(X(c(a$year,rev(a$year))),Y(c(prev,rev(nextp))),state[i])
      prev <- nextp
    }
    axisx(X,c(0,4,8,10),85)
    mid(l+21,96,"Follow-up (years)",8.5)
    aligned(c("B","C")[k],l,31,l+42,85)
  }
  ln(6,107,289,107)
  tag(6,114,"D")
  key(c(8,40,76,106),124,state,c("Healthy","Diabetes","CVD","CMM"))
  txt(8,133,"Age",8,muted,TRUE);txt(22,133,"Phenotype",8,muted,TRUE)
  endtxt(147,133,"Years free of CMM",8,muted,TRUE)
  a <- B$life[group=="Overall" & level %in% c(0,3)][order(age,level)]
  y <- c(141,150,162,171,183,192)
  txt(8,y[c(1,3,5)]+4.5,c("50","60","70"),9,navy,TRUE)
  txt(22,y,rep(c("Robust / normal","Dynapenic / high"),3),8.1)
  for (i in 1:6) stack(50,y[i]-2.8,77/36,5.6,unlist(a[i,.(S0,S1a,S1b,S2)]),state)
  endtxt(147,y,ff(a$cmm_free),8.6,navy,TRUE)
  axisx(linear(c(0,36),c(50,127)),seq(0,35,5),198)
  mid(88.5,207,"Expected years to age 100",8.4)
  ln(152,121,152,208)
  tag(156,114,"E")
  groups <- c("Overall","Excl. CHARLS","Women","Men","Asia","Europe","Americas")
  excl <- copy(B$loss_excluding_charls[group=="Overall"])[,group:="Excl. CHARLS"]
  losses <- rbind(B$loss,excl)
  boxfill(156,139.3,133,9.2,wash)
  yy <- seq(134,191,length.out=7)
  txt(158,yy,groups,8.2,ink,TRUE)
  for (i in 1:3) {
    ag <- c(50,60,70)[i]
    z <- losses[age==ag][match(groups,group)]
    l <- 184+36*i-36
    X <- linear(c(0,7),c(l,l+29))
    mid(l+14.5,125,paste("Age",ag),9,navy,TRUE)
    ln(X(0),131,X(0),195,hair,.9)
    barci(X,z$lost,z$lo,z$hi,yy-1,red)
    mid(l+14.5,yy+3.4,interval(z$lost,z$lo,z$hi),7.4,muted)
    axisx(X,c(0,3,6),198,pt=7.5)
    aligned(paste0("loss",i),l,131,l+29,198,"loss")
  }
  mid(234.5,207,"CMM-free years lost (95% CI)",8.4)
}

fig4 <- function(A) {
  cols <- c(muted,teal,navy,red)
  policies <- c("Natural","+10%","+20%","Targeted")
  labels <- c("Natural course","+10% RHGS","+20% RHGS","Targeted +15%")
  tag(6,7,"A")
  tag(120,7,"B")
  tag(198,7,"C")
  z <- A$risks[population=="S0" & group=="Overall" & shift_mode=="natural_above_cap"]
  txt(7,18,"S0 policy",8.7,navy,TRUE)
  y <- seq(31,52,7)
  key(7,y,cols,labels,8.6)
  for(k in 1:3) {
    model_k <- if(k==1)"strict_supported" else "baseline_covariates"
    ep <- if(k==3)"cumulative_cmm_8yr" else "cumulative_cmm"
    r <- z[model==model_k & endpoint==ep][match(policies,policy)]
    stopifnot(nrow(r)==4L,all(100*r$upper<8))
    l <- 47+78*(k-1); X <- linear(c(0,8),c(l,l+55))
    mid(l+33,16,c("3 cohorts   ·   Updated covariates","5 cohorts   ·   Baseline covariates",
                     "5 cohorts   ·   Baseline, fixed 8 years")[k],9,navy,TRUE)
    mid(l+33,22.5,sprintf("%s entrants   /   %s observed   /   %s events",
      comma(r$n[1]),comma(r$observed[1]),comma(r$events[1])),8,muted)
    boxfill(l,y-1.85,X(100*r$risk)-l,3.7,tint(cols,.32))
    barci(X,100*r$risk,100*r$lower,100*r$upper,y,cols,.95)
    endtxt(l+69,y,ff(100*r$risk),8.7,navy,TRUE)
    axisx(X,seq(0,8,2),57)
    mid(l+27.5,66,"Modeled cumulative CMM risk (%)",8.45)
    aligned(LETTERS[k],l,28,l+55,57,"risk")
  }
  ln(6,71,279,71)
  tag(6,80,"D")
  tag(183,80,"E")
  s <- A$contrasts[endpoint=="cumulative_cmm" & population=="S0" & model!="strict"]
  modes <- c("natural_above_cap","smooth_taper","capped_p99")
  pooled <- s[group=="Overall" & shift_mode %in% modes][order(model=="baseline_covariates",match(shift_mode,modes),
                                      match(policy,policies))]
  strata <- c("Asia","Europe","North America","Women","Men")
  sub <- s[group %in% c("Region","Sex") & model=="baseline_covariates" &
             shift_mode=="natural_above_cap"][order(match(stratum,strata),match(policy,policies))]
  t <- rbind(pooled,sub)
  stopifnot(nrow(pooled)==18L,identical(sub$stratum,rep(strata,each=3)),
            identical(t$policy,rep(policies[-1],11)))
  txt(7,88,"Cohorts / shift",8.2,muted,TRUE)
  mid(76,88,"ARR per 1,000 (95% CI)",8.2,muted,TRUE)
  mid(145,88,"Causal RR (95% CI)",8.2,muted,TRUE)
  centers <- seq(95.5,187,by=9.15)
  y <- rep(centers,each=3)+rep(c(-3,0,3),11)
  boxfill(6,centers[seq(1,11,2)]-4.28,171,9.15,wash)
  txt(7,centers[1:6],paste(rep(c("3","5"),each=3),c("·  Primary","·  Taper","·  Capped")),8.1,ink,TRUE)
  txt(7,centers[7:11],strata,8,ink,TRUE)
  ln(6,mean(centers[6:7])+.3,177,mean(centers[6:7])+.3)
  cl <- cols[match(t$policy,policies)]
  endtxt(44,y,rep(c("+10%","+20%","Target"),11),7.4,cl,TRUE)
  X <- linear(c(-5,25),c(49,77))
  stopifnot(min(t$arr_lower)>-.005,max(t$arr_upper)<.025)
  ln(X(0),91,X(0),191,muted,.85,2)
  barci(X,1000*t$arr,1000*t$arr_lower,1000*t$arr_upper,y,cl,.95)
  endtxt(110,y,sprintf("%.1f (%.1f–%.1f)",1000*t$arr,1000*t$arr_lower,1000*t$arr_upper),7.5)
  axisx(X,seq(-5,25,5),192)
  X <- linear(c(.6,1.2),c(115,141))
  stopifnot(min(t$rr_lower)>.6,max(t$rr_upper)<1.2)
  ln(X(1),91,X(1),191,muted,.85,2)
  barci(X,t$rr,t$rr_lower,t$rr_upper,y,cl,.95)
  endtxt(176,y,sprintf("%.3f (%.3f–%.3f)",t$rr,t$rr_lower,t$rr_upper),7.5)
  axisx(X,c(.6,.8,1,1.2),192)
  aligned("D",6,88,177,192,"effects")
  ln(180,85,180,197)
  txt(184,88,"Stratum",8.2,muted,TRUE)
  mid(235,88,"Cases averted per 100,000 (95% CI)",8.2,muted,TRUE)
  endtxt(279,88,"NNS",8.2,muted,TRUE)
  strata <- c("<65","65+","No","Yes")
  t <- A$table4[group %in% c("Age","Hypertension")][order(match(stratum,strata),match(policy,policies))]
  max_c <- if (!(max(t$upper_per_100k) > 3000)) 3000 else 3600
  stopifnot(nrow(t)==12L,min(t$lower_per_100k)>0,max(t$upper_per_100k)<max_c)
  stopifnot(identical(t$stratum,rep(strata,each=3)),identical(t$policy,rep(policies[-1],4)))
  y <- rep(seq(100,181,27),each=3)+rep(c(-6.5,0,6.5),4)
  boxfill(183,y[c(1,7)]-3,97,19,wash)
  txt(184,y[c(2,5,8,11)],c("Age <65","Age ≥65","No HTN","HTN"),8.3,ink,TRUE)
  cl <- cols[match(t$policy,policies)]
  endtxt(213,y,rep(c("+10%","+20%","Target"),4),7.7,cl,TRUE)
  X <- linear(c(0,max_c),c(217,248))
  boxfill(217,y-1.7,X(t$cases_per_100k)-217,3.4,tint(cl,.24))
  barci(X,t$cases_per_100k,t$lower_per_100k,t$upper_per_100k,y,cl,1)
  endtxt(263,y,comma(t$cases_per_100k),8.3)
  endtxt(279,y,comma(t$nns_ceil),8.6,navy,TRUE)
  ticks_c <- if (max_c == 3000) seq(0,3000,1000) else seq(0,3600,1200)
  axisx(X,ticks_c,192,comma(ticks_c),7.5)
  aligned("E",183,88,279,192,"effects")
}

fig5 <- function(C) {
  tag(6,7,"A")
  a <- C$dxa_phenotypes
  y <- seq(29,59,10)
  txt(7,18,"Phenotype",8.2,muted,TRUE)
  txt(7,y,labels4,8.4,ink,TRUE)
  mid(50,18,"RHGS",8.2,muted,TRUE)
  mid(50,y,ff(a$rhgs),8.4)
  mid(68,18,"Deficit (SD)",8.2,muted,TRUE)
  mid(68,y,ff(a$mau_deficit_sd),8.4)
  for (i in 1:2) {
    s <- c("svr","almi")[i]; l <- 82+39*(i-1)
    ticks <- if(i==1)c(.1,.3,.5) else c(5,7.5,10)
    X <- linear(if(i==1)c(.1,.55) else c(5,10),c(l,l+29))
    mid(l+14.5,18,c("SVR","ALMI (kg/m²)")[i],8.3,muted,TRUE)
    barci(X,a[[s]],a[[paste0(s,"_q1")]],a[[paste0(s,"_q3")]],y,pal,1.5)
    axisx(X,ticks,65)
    aligned(s,l,25,l+29,65)
  }
  mid(115,75.4,paste0("NHANES whole-body DXA (n = ",comma(sum(a$n)),")   ·   Median (IQR)"),8.1)
  z <- C$dxa_validation[marker=="rhgs"]
  boxfill(6,79,145,13,wash)
  mid(78,c(82.5,88.5),sprintf("RHGS and %s    ·    Spearman ρ = %.2f    ·    Partial R² = %.2f    ·    AUC %.2f",
                       z$anchor,z$spearman,z$partial_r2,z$auc),8.5,navy,TRUE)
  ln(156,12,156,91)
  tag(161,7,"B")
  m <- C$dxa_models[(model=="Survey" & outcome=="cmm_prev") | model=="Fine-Gray"]
  m <- m[order(model=="Fine-Gray",sample,exposure=="rhgs_inv_sd")]
  txt(161,18,"Measure",8.3,muted,TRUE)
  endtxt(209,18,"Events / n",8.3,muted,TRUE)
  endtxt(283,18,"OR or sHR (95% CI)",8.3,muted,TRUE)
  y <- c(32,39,46,61,68,75)
  boxfill(160,c(22,50),124,6.6,wash)
  txt(163,c(25.3,53.3),c("Prevalent CMM   ·   survey-weighted OR","NDI cardiovascular death   ·   Fine–Gray sHR"),8.6,navy,TRUE)
  txt(162,y,rep(c("SVR, DXA","RHGS, DXA","RHGS, full"),2),8.2)
  endtxt(209,y,paste(comma(m$events),"/",comma(m$n)),8.1)
  X <- linear(c(.4,40),c(214,248),TRUE)
  ln(X(1),30,X(1),48,muted,.8,2);ln(X(1),58,X(1),82,muted,.8,2)
  barci(X,m$estimate,m$lower,m$upper,y,rep(c(teal,navy,blue),2))
  endtxt(283,y,interval(m$estimate,m$lower,m$upper),8.2)
  axisx(X,c(.5,1,5,20),82)
  mid(231,90.9,"Ratio per 1-SD lower marker (95% CI)",8.3)
  ln(6,95,284,95)
  tag(6,102,"C")
  m <- C$mediation[exposure=="rhgs_inv_sd" & outcome %in% c("event_any_cmd","cmd_any_prev")]
  y <- c(123,129,135,141,153,159,165,171,177,183,189)
  txt(c(7,44),110,c("Cohort","Mediator"),8.5,muted,TRUE)
  endtxt(95,110,"n",8.5,muted,TRUE)
  mid(142,110,"Indirect effect, percentage points (95% CI)",8.6,muted,TRUE)
  mid(238,110,"Proportion mediated, % (95% CI)",8.6,muted,TRUE)
  boxfill(6,c(113.5,144),278,6,c(wash,tint(red,.085)))
  txt(9,c(116.5,147),c("Prospective 5-year incident CMD risk   ·   CHARLS and UKHLS",
                       "Cross-sectional CMD prevalence   ·   NHANES and KNHANES"),8.8,c(navy,dark_red),TRUE)
  start <- !duplicated(m$cohort)
  txt(7,y[start],m$cohort[start],8.5,navy,TRUE)
  txt(44,y,m$mediator,8.6)
  endtxt(95,y,comma(m$n),8.4)
  cols <- c(rep(navy,2),rep(teal,2),rep(red,3),rep(dark_amber,4))
  for (j in 1:2) {
    s <- c("acme","pm")[j]; l <- c(102,198)[j]
    X <- linear(c(0,c(11,90)[j]),c(l,l+50))
    ln(l,c(120,151),l,c(143,193),hair)
    a <- 100*m[[s]]; lo <- 100*m[[paste0(s,"_lower")]]; hi <- 100*m[[paste0(s,"_upper")]]
    if (j==2) boxfill(l,y-1.45,X(a)-l,2.9,tint(cols,.3))
    barci(X,a,lo,hi,y,cols,1.15)
    endtxt(l+85,y,if(j==1)interval(a,lo,hi) else sprintf("%.1f (%.1f–%.1f)",a,lo,hi),8.2)
    axisx(X,if(j==1) seq(0,10,2) else seq(0,90,15),194)
    aligned(s,l,120,l+50,194,"mediation")
  }
}

fig6 <- function(D) {
  tag(6,7,"A")
  txt(7,15,"8-yr LOCO: Clinical + BMI vs + grip",9.1,navy,TRUE)
  endtxt(143,15,"Paired 95% CI",8.4,muted)
  txt(7,24,"Held out",8.2,muted,TRUE)
  mid(42,24,"Harrell C",8.2,muted,TRUE)
  mid(83,24,"Change in C",8.2,muted,TRUE)
  endtxt(123,24,"IPCW AUC",8.2,muted,TRUE)
  endtxt(143,24,"ΔAUC",8.2,muted,TRUE)
  p <- D$prospective_loco_pred
  base <- p[model=="Clinical_BMI"]
  plus <- p[model=="Clinical_BMI_Grip"]
  stopifnot(identical(base$cohort,plus$cohort),tail(plus$cohort,1)=="Overall")
  y <- seq(31,77,by=6.5)
  boxfill(6,y[c(1,3,5,8)]-3.1,138,6.2,c(wash,wash,wash,tint(teal,.13)))
  txt(7,y,ifelse(plus$cohort=="KLOSA","KLoSA",plus$cohort),8.3,navy,TRUE)
  pair <- function(x,y) sprintf("%.3f → %.3f",x,y)
  mid(42,y,pair(base$c_index_8yr,plus$c_index_8yr),8.1)
  delta <- plus$delta_c_8yr
  span <- 1.96*plus$delta_c_se_8yr
  ticks <- pretty(range(c(0,delta-span,delta+span)),n=3)
  X <- linear(range(ticks),c(60,85))
  ln(X(0),28,X(0),80,muted,.8,2)
  barci(X,delta,delta-span,delta+span,y,ifelse(!(delta<0),teal,red),1.05)
  endtxt(99,y,sprintf("%+.4f",delta),7.7)
  axisx(X,c(min(ticks),0,max(ticks)),81,pt=7.5)
  endtxt(126,y,pair(base$auc_8yr,plus$auc_8yr),8)
  endtxt(143,y,sprintf("%+.4f",plus$delta_auc_8yr),8,navy,TRUE)
  txt(7,88,paste("Overall ΔC",ptest(tail(plus$delta_c_p_8yr,1))),8.3,muted)
  ln(148,12,148,90)
  tag(153,7,"B")
  tag(226,7,"C")
  clr <- c(muted,amber,navy,teal)
  key(c(153,179,214,255),15,clr,c("Clinical","+ BMI","+ BMI + grip","+ MAU"),8.3)
  for (k in 1:2) {
    g <- c("LASI","CRELES")[k]
    t <- D$bmi_benchmark[cohort==g]
    l <- c(166,236)[k]; u <- l+48
    mid(l+24,22,sprintf("%s (%s, n = %s)",c("India","Costa Rica")[k],g,comma(t$n)),8.8,navy,TRUE)
    X <- linear(c(0,1),c(l,u)); Y <- linear(c(0,1),c(74,26))
    ticks <- seq(0,1,.25)
    axisy(Y,ticks,l,u,pt=7.5)
    axisx(X,ticks,74,pt=7.5)
    ln(l,74,u,26,axis_col,1,2)
    series <- c("Clinical_6","Clinical_BMI","Clinical_BMI_Grip","Clinical_MAU")
    for (j in seq_along(series)) {
      a <- D$roc[cohort==g & source=="Prospective" & outcome=="CMM" & score==series[j]]
      stopifnot(nrow(a)>1)
      lineplot(X(a$fpr),Y(a$tpr),clr[j],c(1.9,2.1,1.45,1.6)[j],c(1,1,2,4)[j])
    }
    mid(l+24,82,"1 − Specificity",8.2)
    txt(l-10,50,"Sensitivity",8.2,j="centre",rot=90)
    txt(l-10,88,"AUC",8.2,muted,TRUE)
    auc <- c(t$auc_clinical,t$auc_clin_bmi,t$auc_clin_bmi_grip,t$auc_clin_mau)
    mid(l+c(5,18,31,44),88,sprintf("%.3f",auc),8.6,c(muted,dark_amber,navy,dark_teal),TRUE)
    aligned(c("B","C")[k],l,26,u,74)
  }
  ln(6,94,289,94)
  tag(6,101,"D")
  a <- D$subgroups
  txt(7,110,paste0("Subgroup (N = ",comma(D$meta$n),")"),8,muted,TRUE);endtxt(109,110,"HR (95% CI)",8,muted,TRUE)
  endtxt(140,110,"Interaction P",8,muted,TRUE)
  y <- 116+5.66*(0:14)+cumsum(!duplicated(a$variable))*1.1
  for (i in c(1,5,10)) {
    sel <- y[a$variable==a$variable[i]]
    boxfill(6,min(sel)-2.75,136,diff(range(sel))+5.5,wash)
  }
  lab <- c("Age <65 years","Age ≥65 years","Women","Men","Education, low","Education, middle",
           "Education, high","Not smoking","Current smoking","No hypertension","Hypertension",
           "Asia","Europe","Latin America","North America")
  txt(7,y,lab,8.2)
  X <- linear(c(.33,4.6),c(40,78),TRUE)
  ln(X(1),114,X(1),204,muted,.8,2)
  barci(X,a$hr,a$lo,a$hi,y,teal,1)
  endtxt(109,y,interval(a$hr,a$lo,a$hi),8.1)
  mask <- !duplicated(a$variable)
  endtxt(140,y[mask],pv(a$interaction_p[mask]),8.5,navy,TRUE)
  axisx(X,c(.5,1,2,4),204)
  mid(59,213.1,"Adjusted HR (95% CI)",8.35)
  ln(147,106,147,214)
  tag(152,101,"E")
  txt(153,110,"Specification",8,muted,TRUE);endtxt(210,110,"Participants",8,muted,TRUE)
  endtxt(287,110,"HR or sHR (95% CI)",8,muted,TRUE)
  s <- D$sensitivity
  y <- 119+8.5*(0:7)
  boxfill(152,y[c(1,3,5,7)]-4,137,8,wash)
  txt(153,y,c("Primary model 3","Fine–Gray, death","2-year lag","EWGSOP2 / AWGS",
              "EWGSOP2 only","WHtR ≥0.50 / BRI","WHtR ≥0.55","Complete covariates"),8.4)
  endtxt(210,y,comma(s$n),8.2)
  X <- linear(c(1,3.2),c(216,252),TRUE)
  ln(X(1),115,X(1),184,muted,.8,2)
  barci(X,s$hr,s$lo,s$hi,y,c(navy,red,rep(teal,6)))
  endtxt(287,y,interval(s$hr,s$lo,s$hi),8.2)
  axisx(X,seq(1,3,.5),184)
  mid(234,193.1,"Adjusted HR or sHR (95% CI)",8.35)
  boxfill(152,198.5,137,14,wash)
  txt(155,205.5,"Leave-one-cohort-out range",8.6,navy,TRUE)
  endtxt(286,205.5,sprintf("Cox %.2f–%.2f    ·    REML %.2f–%.2f",min(D$loco$hr),max(D$loco$hr),
                            min(D$loco_meta$hr),max(D$loco_meta$hr)),8.6,navy,TRUE)
}

# Position country codes outside the bubbles on the final millimetre scale.
country_points <- function(a,X,Y,left,right) {
  a <- a[order(-n)]
  x <- X(100*a$standardized); y <- Y(a$burden)
  r <- 6*sqrt(a$n/58751)
  cols <- ifelse(a$design=="Survey",red,ifelse(!(a$n<5000),navy,teal))
  dot(x,y,r,cols)
  theta <- c(-pi/2,pi/2,0,pi,seq(0,2*pi,length.out=17))
  labs <- matrix(numeric(),0,2)
  for (i in seq_len(nrow(a))) {
    for (dr in seq(0,25,.7)) {
      pos <- cbind(x[i]+(r[i]+4.5+dr)*cos(theta),y[i]+(r[i]+2.5+dr)*sin(theta))
      good <- which(apply(pos,1,function(p) {
        d2 <- pmax(0,abs(x-p[1])-3.7)^2+pmax(0,abs(y-p[2])-1.55)^2
        p[1]>left+4 && p[1]<right-4 && p[2]>22 && p[2]<96 && all(abs(p[2]-Y(seq(0,10,2)))>1.95) &&
          all(d2>(r+.5)^2) && !any(abs(labs[,1]-p[1])<8.5 & abs(labs[,2]-p[2])<4.3)
      }))
      if (length(good)) break
    }
    stopifnot(length(good)>0)
    lab <- pos[good[1],]
    labs <- rbind(labs,lab)
    if(dr>1) {
      v <- lab-c(x[i],y[i]); distance <- sqrt(sum(v^2))
      u <- v/distance
      at <- min(3.8/max(abs(u[1]),.01),1.8/max(abs(u[2]),.01))
      ln(x[i]+r[i]*u[1],y[i]+r[i]*u[2],lab[1]-at*u[1],lab[2]-at*u[2],muted,.7)
    }
    mid(lab[1],lab[2],a$country_iso3[i],7.7,ink,TRUE)
  }
}
fig7 <- function(D) {
  tag(6,7,"A")
  tag(192,7,"B")
  txt(18,15.5,"Prospective cohorts (33 country units)",8.7,navy,TRUE)
  txt(201,15.5,"External surveys (4 countries)",8.7,navy,TRUE)
  mid(96,15.5,"Sample size",8,muted)
  dot(c(114,135,158),15.5,6*sqrt(c(1000,5000,20000)/58751),c(teal,navy,navy))
  txt(c(117,139,164),15.5,c("1,000","5,000","20,000"),8.2)
  for (k in 1:2) {
    l <- c(18,201)[k]; u <- c(180,273)[k]
    X <- linear(if(k==1)c(5,45) else c(10,25),c(l,u));Y <- linear(c(0,10),c(99,21))
    axisy(Y,seq(0,10,2),l,u)
    axisx(X,if(k==1)seq(5,45,5) else seq(10,25,2.5),99)
    txt(l-11,60,c("Incident CMM per 1,000 person-years","Prevalent CMM (%)")[k],8.7,j="centre",rot=90)
    mid(c(99,233)[k],109,"Age- and sex-standardized dynapenic high-adiposity prevalence (%)",8.05)
    country_points(D$countries[design==c("Prospective","Survey")[k]],X,Y,l,u)
    aligned(c("A","B")[k],l,21,u,99)
  }
  ln(6,114,274,114)
  tag(6,121,"C")
  z <- D$loco_meta
  yy <- 135+6*(0:6)
  boxfill(6,yy[6]-2.8,268,5.6,wash)
  txt(7,129,"Omitted cohort",8.2,muted,TRUE);txt(7,yy,ifelse(z$label=="KLOSA","KLoSA",z$label),8.4,ink,TRUE)
  endtxt(54,129,"Retained n",8.2,muted,TRUE);endtxt(54,yy,comma(z$n),8.4)
  for (k in 1:2) {
    s <- if(k==1) D$loco else z
    l <- 63+78*(k-1)
    X <- linear(c(1.3,3.2),c(l,l+38))
    mid(l+35,129,c("Stratified Cox HR (95% CI)","REML HR (95% CI)")[k],8.3,muted,TRUE)
    ref <- if(k==1) D$sensitivity$hr[1] else D$meta$hr
    ln(X(ref),132,X(ref),174,muted,.8,2)
    barci(X,s$hr,s$lo,s$hi,yy,c(teal,navy)[k],1.05)
    endtxt(l+70,yy,interval(s$hr,s$lo,s$hi),8.3)
    axisx(X,c(1.5,2,2.5,3),175)
    aligned(paste0("C",k),l,132,l+38,175,"influence")
  }
  mid(245,129,"Residual heterogeneity (I²)",8.4,muted,TRUE)
  boxfill(221,yy-1.2,33*z$i2/60,2.4,amber)
  endtxt(273,yy,sprintf("%.1f%%",z$i2),8.4)
  axisx(linear(c(0,60),c(221,254)),seq(0,60,20),175)
}

# Graphical abstract. Units are millimetres on the final 300 by 185 mm page.
ga_card <- function(id,x,y,w,heading) {
  boxfill(x,y,w,8.4,wash)
  boxfill(x,y,1.35,8.4,pal[id])
  grid.rect(mm(x),ty(y),mm(w),mm(71),just=c("left","top"),
            gp=gpar(fill=NA,col=hair,lwd=.65*4/3))
  dot(x+6,y+4.2,2.95,c(navy,dark_teal,dark_amber,red)[id],NA)
  mid(x+6,y+4.2,id,10,"white",TRUE)
  txt(x+11,y+4.2,heading,9.6,navy,TRUE)
  aligned(paste0("card",id),x,y,x+w,y+71,if(id<3)"upper" else "lower")
}

ga_population <- function(B,C,D) {
  arch <- D$architecture
  cohort_n <- arch[design=="Prospective",uniqueN(cohort)]
  survey_n <- arch[design=="Survey",uniqueN(cohort)]
  # UKHLS and ELSA both contribute to GBR in the country table.
  share_n <- D$countries[design=="Prospective",uniqueN(country_iso3)] - (cohort_n-2L)
  units <- share_n + cohort_n - 1L + survey_n
  total <- D$fixed_time_risks[level=="Overall"]
  py <- B$joint_continuous[transition==0,person_years]
  counts <- arch[design=="Prospective",.(count=sum(n)),by=ph][order(ph)]
  stopifnot(nrow(counts)==4, sum(counts$count)==D$meta$n, nrow(total)==1, length(py)==1)
  prop <- counts$count/sum(counts$count)
  boxfill(4,3.5,292,16,navy)
  mid(150,8.4,"Muscle–Adiposity Uncoupling, Four-State Multimorbidity Progression, and Longitudinal Grip Policies",
      11,"white",TRUE)
  mid(150,14.9,sprintf("Two-tier harmonized individual-participant analysis across %d studies in %d countries (%d cohort-country units; N = %s)",
      uniqueN(arch$cohort),uniqueN(D$countries$country_iso3),units,comma(sum(arch$n))),8.3,"#DCE7F0")
  ga_card(1,4,22,143,"Multinational Two-Tier Architecture & Whole-Body DXA Anchor")
  ln(76,33,76,90)

  # Dynamometer dial, spring and grip handles, paired with a body outline.
  dot(11,35.1,2.35,navy,NA)
  dot(11,35.1,1.86,"white",NA)
  ln(11,35.4,12.1,34.15,teal,1.4)
  dot(11,35.4,.38,navy,NA)
  ln(c(9.9,12.1),37.1,c(8.3,13.7),41.2,navy,1.5)
  ln(c(9.1,12.9),39.1,c(8.3,13.7),41.2,teal,2.8)
  ln(9.6,38,12.4,38,navy,1)
  dot(18.5,33.9,1.13,navy,NA)
  poly(c(16,21,20,19.8,19,18.5,18,17.2,17),
       c(35.5,35.5,38,41.6,41.6,38.6,41.6,41.6,38),teal)
  ln(c(16.2,20.8),35.8,c(15.7,21.3),38.6,navy,1.6)
  ln(17.3,37.8,19.7,37.8,navy,1)
  txt(24,37.3,"RHGS = Grip (kg) / BMI (kg/m²)",9.1,navy,TRUE)
  txt(7,45.6,paste("Tier 1  · ",cohort_n,"Prospective S0 Cohorts"),8.3,navy,TRUE)
  txt(7,50.5,paste(comma(sum(counts$count)),"CMD-free adults   ·  ",comma(py),"PY"),7.9,ink,TRUE)
  txt(7,55.1,paste(comma(total$events),"incident CMM   ·   CHARLS, HRS, ELSA,"),7.5)
  txt(7,59.2,sprintf("SHARE (%d countries), KLoSA, MHAS, UKHLS",share_n),7.5)
  stack(7,62.2,66,3.4,prop,pal)
  xx <- rep(c(7,39.25),each=2); yy <- c(69.2,73.4,69.2,73.4)
  boxfill(xx,yy-1,2.05,2.05,pal)
  txt(xx+3.15,yy,labels4,7.05)
  endtxt(rep(c(37,73),each=2),yy,sprintf("%.1f%%",100*prop),7.05,navy,TRUE)
  ln(7,76.9,73,76.9)
  txt(7,80.6,paste("Tier 2  · ",survey_n,"External Surveys"),8.3,navy,TRUE)
  txt(7,85.2,paste(comma(arch[design=="Survey",sum(n)]),"adults   ·   NHANES, KNHANES,"),7.7,ink,TRUE)
  txt(7,89.2,"LASI (India) and CRELES (Costa Rica)",7.5)

  dxa <- C$dxa_phenotypes[order(mau_pheno4)]
  rho <- C$dxa_validation[marker=="rhgs" & anchor=="SVR"]
  odds <- C$dxa_models[model=="Survey" & outcome=="cmm_prev" &
       ((sample=="DXA" & exposure=="svr_inv_sd") | (sample=="Full" & exposure=="rhgs_inv_sd"))]
  death <- C$dxa_models[model=="Fine-Gray" & exposure=="rhgs_inv_sd" & sample=="Full"]
  stopifnot(nrow(dxa)==4,nrow(rho)==1,sum(dxa$n)==rho$n,nrow(odds)==2,nrow(death)==1)
  mid(111.5,34.7,paste("NHANES whole-body DXA   ·   n =",comma(rho$n)),8.4,navy,TRUE)
  mid(111.5,39.5,"Lean mass / visceral fat area (SVR)   ·   Median (IQR)",7.4,muted)
  X <- linear(c(.1,.55),c(106,135))
  y <- seq(45,61.2,length.out=4)
  ticks <- c(.1,.3,.5)
  ln(X(ticks),42.9,X(ticks),63.4,hair,.68)
  txt(79,y,labels4,7.5,ink)
  barci(X,dxa$svr,dxa$svr_q1,dxa$svr_q3,y,pal,1.2)
  endtxt(144,y,ff(dxa$svr),7.6,c(navy,dark_teal,dark_amber,red),TRUE)
  axisx(X,ticks,64,pt=7.1)
  boxfill(78.5,70.7,66,20,wash)
  mid(111.5,73.7,paste("RHGS and SVR   ·   Spearman ρ =",interval(rho$spearman,rho$spearman_lower,rho$spearman_upper)),7.45,navy,TRUE)
  mid(111.5,78.4,"Survey odds of CMM per SD lower SVR or RHGS",7.4,muted)
  mid(111.5,83,paste("SVR OR",ff(odds[exposure=="svr_inv_sd",estimate]),"  /  RHGS OR",
      ff(odds[exposure=="rhgs_inv_sd",estimate])),8.25,navy,TRUE)
  mid(111.5,87.85,paste("NDI CVD death   ·   RHGS sHR",interval(death$estimate,death$lower,death$upper)),7.4,ink,TRUE)
}

ga_hazard <- function(B,D) {
  ga_card(2,151,22,145,"Incident CMM Hazard, Nonlinear Spline & Within-High-BMI Increment")
  ln(221,33,221,90)
  a <- D$spline_tests[exposure=="rhgs"]
  f <- D$spline_curves[exposure=="rhgs"][order(x)]
  den <- D$densities[exposure=="rhgs" & !(x<.25) & !(x>2.65)][order(x)]
  X <- linear(c(.25,2.65),c(163,218))
  Y <- linear(c(.3,3.5),c(70,43),TRUE)
  stopifnot(nrow(a)==1,min(f$x)>.25,max(f$x)<2.65,min(f$lo)>.3,max(f$hi)<3.5)
  mid(186,34.7,"Four-knot RHGS spline   ·   Adjusted HR (95% CI)",7.95,navy,TRUE)
  mid(186,39.6,paste("Overall",ptest(a$p),"  ·  Nonlinear",ptest(a$nonlinear)),7.55,ink)
  axisy(Y,c(.5,1,2,3),163,218,pt=7.2)
  poly(X(c(f$x,rev(f$x))),Y(c(f$lo,rev(f$hi))),tint(teal,.28))
  ln(163,Y(1),218,Y(1),muted,.9,2)
  ln(X(a$reference),Y(1),X(a$reference),79.2,axis_col,.85,3)
  lineplot(X(f$x),Y(f$hr),dark_teal,1.7)
  dot(X(a$reference),Y(1),1.3,navy)
  h <- 8*den$density/max(den$density)
  width <- diff(X(den$x))[1]
  boxfill(X(den$x)-width/2,79.2-h,.9*width,h,tint(teal,.78))
  axisx(X,seq(.5,2.5,.5),79.2,pt=7.2)
  mid(190.5,88.3,paste("RHGS   ·   Median reference",ff(a$reference)),7.7,navy,TRUE)
  txt(154.8,58,"HR (log scale)",7.35,muted,j="centre",rot=90)
  txt(155.4,75.3,"Density",6.8,muted,j="centre",rot=90)

  j <- D$joint[order(label)]
  pool <- D$meta
  n_cohort <- uniqueN(D$architecture[design=="Prospective",cohort])
  stopifnot(nrow(j)==3,nrow(pool)==1)
  txt(224,34.7,"Model 3 HR",7.7,navy,TRUE)
  mid(c(254.5,280.5),34.7,c("Normal BMI","High BMI"),7.7,navy,TRUE)
  txt(224,c(41.5,51.8),c("Robust","Dynapenic"),7.7,ink,TRUE)
  x <- rep(c(254.5,280.5),2); y <- rep(c(41.5,51.8),each=2)
  boxfill(x-12.55,y-4.8,25.1,9.6,c(wash,tint(teal,.19),tint(amber,.17),red))
  mid(x,y-1.6,c("1.00",ff(j$hr)),9.4,c(rep(navy,3),"white"),TRUE)
  mid(x,y+2.1,c("Reference",sprintf("[%s–%s]",ff(j$lo),ff(j$hi))),7.1,c(rep(ink,3),"white"))
  mid(258.5,60.3,sprintf("%d-cohort REML HR %s [%s–%s]",n_cohort,ff(pool$hr),ff(pool$lo),ff(pool$hi)),8.2,navy,TRUE)
  direct <- B$within_bmi[transition==0 & clock=="overall" & contrast=="HighBMI_Dynapenic_vs_Robust"]
  n_high <- D$architecture[design=="Prospective" & ph %in% c(1,3),sum(n)]
  ri <- D$interaction[index=="RERI"]
  ev <- D$evalues[model=="Pooled Cox",point]
  stopifnot(nrow(direct)==1, nrow(ri)==1, length(ev)==1, floor(log10(direct$p)) == -6)
  excess <- round(100*(direct$hr-1))
  boxfill(223.5,64,70,26.7,tint(red,.10))
  boxfill(223.5,64,1.3,26.7,red)
  mid(259,67.9,paste0("Within High BMI (n = ",comma(n_high),")"),9,dark_red,TRUE)
  mid(259,74,paste("Dynapenic vs Robust: HR",interval(direct$hr,direct$lo,direct$hi)),8.1,ink,TRUE)
  mid(259,80.25,sprintf("+%d%% excess hazard (P = %.2f × 10⁻⁶)",excess,direct$p*1e6),9.05,red,TRUE)
  mid(259,86.75,sprintf("Additive RERI = %s (%s)   ·   E-value = %s",ff(ri$estimate),ptest(ri$p),ff(ev)),7.5,ink)
  excess
}

ga_pathways <- function(B,C) {
  ga_card(3,4,96,143,"Four-State Transition Asymmetry & CMM-Free Longevity Loss")
  joint <- B$cox[exposure=="mau_pheno4" & level==3 & clock=="reset"][order(transition)]
  high <- B$within_bmi[clock=="reset" & transition>0 & contrast=="HighBMI_Dynapenic_vs_Robust"][order(transition)]
  tests <- B$asymmetry[exposure=="mau_pheno4" & level==3 & clock=="reset"]
  stopifnot(nrow(joint)==5,nrow(high)==5,all(joint$transition==high$transition),nrow(tests)==2)
  paired <- paste(ff(joint$hr),"/",ff(high$hr))
  same <- 100*joint$events[3]/sum(joint$events[3:5])
  mid(27.5,108,paste("Onset",ptest(tests[comparison=="1-2",p])),7.7,dark_teal,TRUE)
  mid(75.5,108,"HRs   ·   Joint / within high BMI",8,navy,TRUE)
  mid(123,108,paste("Progression",ptest(tests[comparison=="5-4",p])),7.7,dark_amber,TRUE)
  # All five arrows use the same ordering of the two HR contrasts.
  for (i in 1:2) {
    col <- c(teal,amber)[i]; y <- c(115,129)[i]
    boxfill(56,y-3.5,39,7,tint(col,.18))
    boxfill(56,y-3.5,1,7,col)
    mid(75.5,y,c("S1a   Diabetes-first","S1b   CVD-first")[i],8.1,navy,TRUE)
    ln(18,y,18,c(117.6,126.4)[i],col,1.15)
    ln(18,y,54.7,y,col,1.15,arr=TRUE)
    ln(96.2,y,133,y,col,1.15)
    ln(133,y,133,c(117.1,126.9)[i],col,1.15,arr=TRUE)
    mid(c(36,114.5),y+c(-2.6,2.6)[i],paired[c(i,i+3)],7.7,navy,TRUE)
  }
  boxfill(c(7,122),117.6,22,8.8,c(navy,red))
  mid(c(18,133),122,c("S0  CMD-free","S2  CMM"),7.85,"white",TRUE)
  ln(30,122,50,122,red,1.2)
  ln(101,122,120.8,122,red,1.2,arr=TRUE)
  mid(75.5,122,sprintf("Same interval %.1f%%   ·   %s",same,paired[3]),8.1,dark_red,TRUE)
  ln(7,135,144,135)
  ln(97,137,97,164)
  life <- B$life[group=="Overall" & level %in% c(0,3) & age==50][order(level)]
  loss <- B$loss[group=="Overall" & age==50]
  excl <- B$loss_excluding_charls[group=="Overall" & age==50]
  stopifnot(nrow(life)==2,nrow(loss)==1,nrow(excl)==1,max(life$total)<35,
            abs(life$cmm_free[1]-life$cmm_free[2]-loss$lost)<1e-6)
  txt(7,139,paste("From age 50   ·   N =",comma(life$n_reference[1])),7.8,navy,TRUE)
  boxfill(c(49.4,56.7,65.2,73.4),138,1.9,1.9,state)
  txt(c(52,59.3,67.8,76),139,c("S0","S1a","S1b","S2"),6.75,muted)
  endtxt(94.5,139,"CMM-free yr",7.1,muted,TRUE)
  y <- c(144.7,150.5)
  txt(7,y,labels4[c(1,4)],7.2,ink)
  X <- linear(c(0,35),c(31,81.5))
  for (i in 1:2) {
    times <- unlist(life[i,.(S0,S1a,S1b,S2)])
    stack(X(0),y[i]-1.95,X(1)-X(0),3.9,times,state)
    ln(X(life$cmm_free[i]),y[i]-2.2,X(life$cmm_free[i]),y[i]+2.2,navy,1)
  }
  endtxt(94.5,y,ff(life$cmm_free),8.1,c(navy,red),TRUE)
  axisx(X,c(0,10,20,30,35),153.7,pt=6.9)
  boxfill(6.5,160,88.5,5.6,tint(red,.075))
  mid(50.75,162.8,sprintf("−%s (%s–%s) CMM-free yr lost   ·   Excl. CHARLS: −%s yr",
      ff(loss$lost),ff(loss$lo),ff(loss$hi),ff(excl$lost)),7.55,dark_red,TRUE)

  med <- C$mediation[exposure=="rhgs_inv_sd" & outcome=="event_any_cmd" &
    ((cohort=="CHARLS" & mediator=="eGDR") | (cohort=="UKHLS" & mediator=="hs-CRP"))][order(cohort)]
  stopifnot(nrow(med)==2)
  mid(121.6,139,"5-year CMD mediation",8,navy,TRUE)
  mid(121.6,143.3,"Proportion mediated (95% CI)",7.1,muted)
  y <- c(148,158)
  txt(99.5,y,paste(med$cohort,med$mediator),7.5,ink,TRUE)
  endtxt(144,y,sprintf("%.1f%%",100*med$pm),8,c(dark_teal,navy),TRUE)
  M <- linear(c(0,.6),c(100,143))
  stopifnot(all(med$pm_lower>0),all(med$pm_upper<.6))
  boxfill(100,y+2.6,43,3,wash)
  boxfill(100,y+2.6,M(med$pm)-100,3,tint(c(teal,blue),.55))
  barci(M,med$pm,med$pm_lower,med$pm_upper,y+4.1,c(dark_teal,navy),.95)
  loss$lost
}

ga_policy <- function(A,D) {
  ga_card(4,151,96,145,"Two-Wave LMTP Shift Policies (Years 0 & 4) & Global Replication")
  ln(234,107,234,164)
  models <- c("strict_supported","baseline_covariates")
  policies <- c("+10%","+20%")
  t <- A$table4[endpoint=="cumulative_cmm" & population=="S0" & shift_mode=="natural_above_cap"]
  overall <- t[group=="Overall" & model %in% models & policy %in% policies][
    order(match(model,models),match(policy,policies))]
  targets <- t[policy=="+20%" & model=="baseline_covariates" &
    ((group=="Age" & stratum=="65+") | (group=="Hypertension" & stratum=="Yes"))][order(group)]
  risks <- A$risks[group=="Overall" & population=="S0" & endpoint=="cumulative_cmm" &
                    shift_mode=="natural_above_cap" & model %in% models]
  natural <- risks[policy=="Natural"][match(models,model)]
  flow <- A$flow[match(natural$n,t0_s0)]
  stopifnot(nrow(overall)==4,nrow(targets)==2,nrow(natural)==2,all(natural$n==overall$n[c(1,3)]),
            all(abs(100*natural$risk-overall$natural_pct[c(1,3)])<1e-7),
            uniqueN(flow$followup_years_median)==1)
  cohorts <- as.integer(sub("_.*","",flow$cohort))
  est <- rbind(overall,targets)
  mid(192.5,108,paste("Keep observed RHGS if shift exceeds P99   ·   Median",flow$followup_years_median[1],"yr"),7.35,navy,TRUE)
  txt(154,113,"Group",7.15,muted,TRUE)
  mid(179.6,113,"Shift",7.15,muted,TRUE)
  mid(200,113,"ARR per 1,000 (95% CI)",7.1,muted,TRUE)
  endtxt(c(222,232),113,c("ARR","NNS"),7.15,muted,TRUE)
  y <- c(119,124.4,131,136.4,143,148.4)
  boxfill(153.5,c(116.2,140.2),79,11,c(wash,tint(red,.055)))
  txt(154.5,y[c(1,3)],paste(cohorts,"cohorts"),7.25,navy,TRUE)
  txt(154.5,y[c(2,4)],paste(c("Updated","Baseline"),comma(natural$n)),6.85,ink)
  txt(154.5,tail(y,2),c("Age ≥ 65","Hypertension"),7.2,ink,TRUE)
  cols <- c(teal,navy,teal,navy,red,red)
  mid(179.6,y,est$policy,7.3,c(dark_teal,navy,dark_teal,navy,red,red),TRUE)
  X <- linear(c(0,30),c(185,214))
  stopifnot(min(est$arr_lo_per_1000)>0,max(est$arr_hi_per_1000)<30)
  ln(X(c(0,10,20,30)),116.2,X(c(0,10,20,30)),152,hair,.68)
  barci(X,est$arr_per_1000,est$arr_lo_per_1000,est$arr_hi_per_1000,y,cols,1.05)
  endtxt(222,y,c(ff(overall$arr_per_1000),sprintf("%.1f",targets$arr_per_1000)),7.35,ink,TRUE)
  endtxt(232,y,est$nns_ceil,7.35,c(rep(navy,4),red,red),TRUE)
  axisx(X,c(0,10,20,30),152,pt=6.9)
  u <- overall[policy=="+20%"]
  boxfill(153.5,159.1,79,6.2,tint(teal,.13))
  mid(193,162.2,sprintf("+20%% overall   ·   RR %s–%s   ·   NNS %d–%d",
      ff(min(u$rr)),ff(max(u$rr)),min(u$nns_ceil),max(u$nns_ceil)),8,dark_teal,TRUE)

  india <- D$bmi_benchmark[cohort=="LASI" & source=="Prospective" & outcome=="CMM"]
  cr <- D$bmi_benchmark[cohort=="CRELES" & source=="Prospective" & outcome=="CMM"]
  mid(265,108,paste("Frozen ROC   ·   LASI   ·   n =",comma(india$n)),8.1,navy,TRUE)
  X <- linear(c(0,1),c(244.8,269.3)); Y <- linear(c(0,1),c(136,111.5))
  axisx(X,c(0,.5,1),136,pt=6.7)
  axisy(Y,c(0,.5,1),244.8,269.3,pt=6.7)
  ln(X(0),Y(0),X(1),Y(1),axis_col,.9,2)
  txt(236.4,123.8,"Sensitivity",6.8,muted,j="centre",rot=90)
  mid(257,143.3,"1 − Specificity",6.8,muted)
  scores <- c("Clinical_6","Clinical_BMI","Clinical_BMI_Grip","Clinical_MAU")
  auc <- c(india$auc_clinical,india$auc_clin_bmi,india$auc_clin_bmi_grip,india$auc_clin_mau)
  colors <- c(muted,amber,navy,teal)
  styles <- c(1,1,2,4)
  mid(281.8,113.2,"Score   /   AUC",7.1,muted,TRUE)
  for (i in seq_along(scores)) {
    s <- D$roc[cohort=="LASI" & source=="Prospective" & outcome=="CMM" & score==scores[i]]
    stopifnot(nrow(s)>1,all(!(diff(s$fpr)<0)),all(!(diff(s$tpr)<0)))
    lineplot(X(s$fpr),Y(s$tpr),colors[i],c(1.1,1.55,1.05,1.25)[i],styles[i])
    yy <- 118.4+6.65*(i-1)
    ln(270.6,yy,274.4,yy,colors[i],1.5,styles[i])
    txt(275.2,yy,c("Clinical","+ BMI","+ grip","+ MAU")[i],7.05)
    endtxt(293.8,yy,sprintf("%.3f",auc[i]),7.25,c(muted,dark_amber,navy,dark_teal)[i],TRUE)
  }
  x <- D$external_odds[match(c("LASI","CRELES"),cohort)]
  kor <- D$external_extra[cohort=="KNHANES" & exposure=="rhgs_inv_sd" & outcome=="cmm_prev"]
  stopifnot(nrow(kor)==1, nrow(india)==1, nrow(cr)==1, all(is.finite(x$odds)))
  y <- c(148.8,155.4,162)
  boxfill(235.5,y-2.9,58.8,5.8,c(wash,tint(teal,.1),wash))
  boxfill(235.5,y-2.9,.85,5.8,c(navy,teal,navy))
  mid(265.3,y[1],paste("India LASI  ·  Joint OR",interval(x$odds[1],x$lo[1],x$hi[1])),7.35,navy,TRUE)
  mid(265.3,y[2],paste("S. Korea KNHANES · OR",ff(kor$estimate),"/ SD lower RHGS"),6.9,dark_teal,TRUE)
  mid(265.3,y[3],sprintf("Costa Rica CRELES  OR %s   AUC %.3f→%.3f",
      ff(x$odds[2]),cr$auc_clin_bmi,cr$auc_clin_bmi_grip),6.8,navy,TRUE)
  range(overall$arr_per_1000)
}

fig8 <- function(A,B,C,D) {
  ga_population(B,C,D)
  excess <- ga_hazard(B,D)
  lost <- ga_pathways(B,C)
  gains <- ga_policy(A,D)
  boxfill(4,169.5,292,12,navy)
  boxfill(4,169.5,1.35,12,teal)
  mid(150,173,sprintf("DXA-anchored dynapenic high adiposity was linked to a %s-fold hazard of incident CMM, %d%% excess hazard within high BMI and %s fewer CMM-free years from age 50.",
      ff(D$meta$hr),excess,ff(lost)),8.2,"white",TRUE)
  mid(150,178.1,sprintf("Adiposity was more strongly linked to diabetes onset and dynapenia to all three onset pathways. Sustained +10%% to +20%% RHGS shifts projected %.1f–%.1f fewer CMM cases per 1,000.",
      gains[1],gains[2]),8.2,"#DCE7F0")
}

fig_flow <- function(A,B,D) {
  # The policy risk sets include baseline-only entrants outside the Cox risk set.
  panel <- c(6,99,192)
  for (i in 1:3) {
    x <- panel[i]
    tag(x,8,LETTERS[i])
    aligned(LETTERS[i],x,7,x+87,188)
  }
  ln(c(96,189),17,c(96,189),189,hair)
  block <- function(x,y,w,h,col,title,lines) {
    boxfill(x,y,w,h,tint(col,.095))
    boxfill(x,y,1.1,h,col)
    mid(x+w/2,y+6.5,title,9.4,navy,TRUE)
    mid(x+w/2,seq(y+14,by=6.1,length.out=length(lines)),lines,8.6)
  }
  down <- function(x,y,z) ln(x,y,x,z,axis_col,1.25,arr=TRUE)
  pop <- D$architecture[,.(n=sum(n)),by=design]
  n1 <- pop[design=="Prospective",n]; n2 <- pop[design=="Survey",n]
  total <- D$fixed_time_risks[level=="Overall"]
  py <- B$joint_continuous[transition==0,person_years]
  block(6,21,87,27,navy,paste(comma(n1+n2),"adults in 11 cohorts"),
        c("35 countries   ·   38 cohort-country units","Age, sex, BMI and handgrip measured"))
  ln(49.5,48,49.5,53,muted); ln(10,53,49.5,53,muted); ln(10,53,10,141,muted)
  ln(10,c(80,141),15,c(80,141),muted,1.1,arr=TRUE)
  block(17,58,76,44,teal,"Tier 1   ·   Prospective S0",
        c(paste("7 cohorts   ·   N =",comma(n1)),"CHARLS, ELSA, HRS, KLoSA, MHAS",
          "SHARE and UKHLS",paste(comma(py),"person-years"),paste(comma(total$events),"incident CMM events")))
  block(17,118,76,44,amber,"Tier 2   ·   External surveys",
        c(paste("4 surveys   ·   N =",comma(n2)),"Validation and biomarker analyses",
          "LASI and CRELES   ·   External testing","NHANES   ·   DXA and biomarkers","KNHANES   ·   Biomarkers"))
  block(17,168,76,20,navy,"External CMM outcomes available",
        paste("LASI",comma(D$bmi_benchmark[cohort=="LASI",n]),"  ·  CRELES",comma(D$bmi_benchmark[cohort=="CRELES",n])))

  h <- B$cox[clock=="reset" & exposure=="mau_pheno4" & level==3][order(transition)]
  block(99,21,87,27,navy,paste("S0   ·  ",comma(n1),"adults"),
        c(paste(comma(sum(h$events[1:3])),"with a first diagnosis"),
          paste(comma(n1-sum(h$events[1:3])),"without a recorded onset")))
  ln(142.5,48,142.5,53,muted); ln(120,53,165,53,muted)
  down(c(120,165),53,58)
  for(i in 1:2) {
    x <- c(99,144)[i]
    z <- B$stage2_selection[pathway==c("S1a","S1b")[i]]
    block(x,60,42,22,c(teal,amber)[i],c("S1a   ·   Diabetes","S1b   ·   CVD")[i],
          paste(comma(h$events[i]),"first"))
    down(x+21,83,89)
    mid(x+21,95,"Stage 2",9.2,navy,TRUE)
    mid(x+21,102,paste(comma(z[status=="Entered_Stage2",n]),"entered"),8.8,navy,TRUE)
    mid(x+21,109,paste(comma(z[status=="Not_Entered_Stage2",n]),"censored"),8.4,muted)
    mid(x+21,115,"at final exam",8.4,muted)
    down(x+21,119,125)
    block(x,127,42,21,c(teal,amber)[i],paste(comma(h$events[i+3]),"CMM"),
          c("After diabetes","After CVD")[i])
  }
  mid(142.5,156,paste(comma(h$events[3]),"same-interval S0 → S2"),9,navy,TRUE)
  down(142.5,160,165)
  block(99,167,87,21,red,paste("S2   ·  ",comma(sum(h$events[3:5])),"incident CMM events"),
        paste(comma(h$events[4]),"+",comma(h$events[5]),"+",comma(h$events[3])))

  five <- A$flow[cohort=="5_Cohort_Total"]
  three <- A$flow[cohort=="3_Cohort_Supported_Total"]
  block(192,21,87,27,navy,"5 cohorts   ·   Baseline adjustment",
        c("CHARLS, ELSA, HRS, KLoSA and SHARE",paste(comma(five$t0_s0),"S0 entrants at T0")))
  down(235.5,49,54)
  mid(235.5,59,paste(comma(five$observed_t1_baseline),"uncensored by T1   ·   Year 4"),9,navy,TRUE)
  down(235.5,63,69)
  block(192,71,87,21,red,paste(comma(five$observed_final_baseline),"observed outcomes"),
        paste(comma(five$events_baseline),"cumulative CMM events"))
  ln(192,98,279,98,hair)
  block(192,104,87,34,teal,"3 cohorts   ·   Updated covariates",
        c("CHARLS, ELSA and KLoSA",paste(comma(three$t0_s0),"S0 entrants at T0"),
          paste(comma(three$in_cox_long_s0),"Cox S0  + ",comma(three$t0_only_attrition_retained_for_C1),"T0-only for IPCW")))
  down(235.5,139,144)
  mid(235.5,150,paste(comma(three$observed_t1_strict),"uncensored by T1   ·   Year 4"),9,navy,TRUE)
  down(235.5,154,165)
  block(192,167,87,21,red,paste(comma(three$observed_final_strict),"observed outcomes"),
        paste(comma(three$events_strict),"cumulative CMM events"))
}

render_suite <- function(results) {
  as_tables <- function(x) lapply(x,function(d) if(is.data.frame(d)) as.data.table(d) else d)
  A <- as_tables(results$lmtp); B <- as_tables(results$multistate)
  C <- as_tables(results$mediation); D <- as_tables(results$transport)
  contours <- grip_contours()
  export_plot("Fig1",290,204,function() fig1(D,contours))
  export_plot("Fig2",290,214,function() fig2(D,B))
  export_plot("Fig3",295,212,function() fig3(B))
  export_plot("Fig4",285,202,function() fig4(A))
  export_plot("Fig5",290,205,function() fig5(C))
  export_plot("Fig6",295,218,function() fig6(D))
  export_plot("FigS2",280,185,function() fig7(D))
  export_plot("Graphical_Abstract",300,185,function() fig8(A,B,C,D))
  export_plot("FigS1",285,195,function() fig_flow(A,B,D))
}
