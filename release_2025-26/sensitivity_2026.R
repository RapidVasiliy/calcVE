# Запуск после calc_adjVE_2026.R из той же рабочей папки.
# Rscript sensitivity_2026.R [путь_к_data_filtr_4py.csv]
# low/high: прежние ДИ Вальда (или точные для MH); profile_lo/hi: профильные ДИ glm.
args <- commandArgs(trailingOnly=TRUE)
path <- if(length(args)) args[1] else "результаты_R_2025-26/data_filtr_4py.csv"
z <- read.csv(path, fileEncoding="UTF-8")
z$date <- as.Date(z$date)
z$day <- as.numeric(z$date-min(z$date))
z$week <- z$day %/% 7
z$month <- format(z$date,"%Y-%m")
z$month[z$month=="2025-09"] <- "2025-10"
z$month[z$month=="2026-06"] <- "2026-05"
stopifnot(all(z$cases %in% 0:1),all(z$svacc %in% 0:1))
school <- subset(z, age>=7 & age<15)
library(splines)
# Узлы по квантилям полной выборки каждой возрастной группы.
# Сохраняем их при исключении центров и отдельных привитых.
# Старый алгоритм из calc_adjVE_Dec 4_2025_agegroups_RUS_merged.R:
# confint(glm) — профиль правдоподобия; в R 4.1.x метод предоставляет MASS.
if (!requireNamespace("MASS", quietly=TRUE)) stop("Для профильных ДИ нужен пакет MASS")
profile_ve <- function(fit, level=.95) {
  tryCatch({
    ci <- suppressMessages(stats::confint(fit, parm="svacc", level=level))
    ci <- as.numeric(ci)
    b <- unname(coef(fit)[["svacc"]])
    if (length(ci)!=2L || !all(is.finite(ci)) || ci[1]>b || ci[2]<b)
      stop("не найдены две конечные границы профиля")
    list(lo=100*(1-exp(ci[2])), hi=100*(1-exp(ci[1])), status="OK")
  }, warning=function(w) list(lo=NA_real_,hi=NA_real_,status=paste("профиль:",conditionMessage(w))),
     error=function(e) list(lo=NA_real_,hi=NA_real_,status=paste("профиль:",conditionMessage(e))))
}

fit <- function(d,terms,include_profile=TRUE) {
  m <- glm(reformulate(c("svacc",terms),"cases"),family=binomial(),data=d)
  stopifnot(m$converged,nobs(m)==nrow(d),!anyNA(coef(m)))
  b <- coef(m)[["svacc"]]
  se <- sqrt(vcov(m)["svacc","svacc"])
  wald <- 100*(1-exp(b+c(0,1,-1)*qnorm(.975)*se))
  if (!include_profile) return(wald)
  list(ve=wald,profile=profile_ve(m))
}
# Точная условная оценка с фиксированными полями таблиц 2 x 2.
matched <- function(d,period) {
  id <- interaction(d$site,period,drop=TRUE)
  a <- table(d$svacc,d$cases,id)
  ok <- apply(a,3,function(x) all(rowSums(x)>0) && all(colSums(x)>0))
  a <- a[,,ok,drop=FALSE]
  m <- mantelhaen.test(a,exact=TRUE)
  list(ve=100*(1-c(unname(m$estimate),rev(as.numeric(m$conf.int)))),
       n=sum(a),v=sum(a[2,,]),strata=sum(ok))
}
analyse <- function(d,label) {
  basis <- ns(d$day,df=4)
  d$curve <- I(basis)
  d$age_curve <- I(ns(d$age,df=3))
  site <- "factor(site)"
  main <- c("age",site,"curve")
  specs <- list("Грубая"=character(),"Только возраст"="age",
                "Возраст и центр"=c("age",site),
                "Линейная дата"=c("age",site,"day"),
                "Месяцы"=c("age",site,"factor(month)"),
                "Сплайн 3"=c("age",site,"ns(day,df=3)"),
                "Сплайн 4"=main,"Сплайн 6"=c("age",site,"ns(day,df=6)"),
                "Сплайн 8"=c("age",site,"ns(day,df=8)"),
                "Сплайн 4 и сплайн возраста"=c("age_curve",site,"curve"),
                "Сплайн 4 без центра"=c("age","curve"))
  row <- function(method,x,values,n=nrow(x),v=sum(x$svacc),strata=NA) {
    if (is.list(values)) {
      p <- values$profile; vals <- values$ve; ci_method <- "Wald"
    } else {
      p <- list(lo=NA_real_,hi=NA_real_,status="не применяется: точный условный ДИ")
      vals <- values; ci_method <- "Exact conditional"
    }
    data.frame(group=label,method=method,n=n,v=v,ve=vals[1],low=vals[2],high=vals[3],strata=strata,
      ci_method=ci_method,profile_lo=p$lo,profile_hi=p$hi,profile_status=p$status)
  }
  out <- lapply(names(specs),function(k) row(k,d,fit(d,specs[[k]])))
  for (k in sort(unique(d$site))) {
    x <- subset(d,site!=k)
    out[[length(out)+1]] <- row(paste("Без центра",k),x,fit(x,main))
  }
  sites <- unique(d$site[d$svacc==1])
  x <- subset(d,site %in% sites)
  out[[length(out)+1]] <- row("Оба статуса",x,fit(x,main))
  for (k in c(4,2,1)) {
    m <- matched(d,d$week %/% k)
    out[[length(out)+1]] <- row(paste("Центр и период, недель",k),d,m$ve,m$n,m$v,m$strata)
  }
  if(label=="7–14") {
    for (spec in list(c("age",site,"day"),main)) {
      influence <- sapply(which(d$svacc==1),function(i) fit(d[-i,],spec,include_profile=FALSE))
      print(c(tail(spec,1),range(influence[1,]),sum(influence[3,]<0)))
    }
  }
  do.call(rbind,out)
}
res <- rbind(analyse(z,"Все"),analyse(school,"7–14"))
write.csv(res,file.path(dirname(path),"sensitivity.csv"),row.names=FALSE,fileEncoding="UTF-8")
print(res,digits=4)
expected <- function(stratum) {
  rates <- tapply(school$cases[school$svacc==0],stratum[school$svacc==0],mean)
  matched_rates <- rates[as.character(stratum[school$svacc==1])]
  stopifnot(!anyNA(matched_rates))
  sum(matched_rates)
}
print(c(observed=sum(school$cases*school$svacc),
  pooled=mean(school$cases[school$svacc==0])*sum(school$svacc),
  site=expected(school$site),
  month=expected(interaction(school$site,school$month)),
  week=expected(interaction(school$site,school$week))))
print(with(school,table(site,svacc,cases)))
print(with(school,table(month,svacc,cases)))
