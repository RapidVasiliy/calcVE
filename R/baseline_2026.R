# Исправленная версия calc_adjVE_Dec 4_2025_agegroups_RUS_merged.R.
# Rscript baseline_2026.R каталог_результатов книга.xlsx [часть2.xlsx]
# Без аргументов выполняется контрольный сезон 2025/26. Нужен пакет readxl.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "результаты_R_2025-26"
files <- if (length(args) >= 2) args[-1] else file.path(Sys.getenv("USERPROFILE"),
  "YandexDisk/НИИ гриппа/12.2026 Отчёт ГЗ/ГН 07-12-2026.xlsx")
min_age <- 0.5
age_breaks <- c(0,3,7,15,65,Inf)
age_labels <- c("0–2","3–6","7–14","15–64","65+")
# Разрез последнего запуска декабря: c(0,15,50,Inf), c("0–14","15–49","50+").
start <- NULL
end <- NULL
onset_field <- NULL
max_delay <- NULL
exclude_antivirals <- FALSE
labs <- c("h1n1","h3n2","a_nosub","victoria","yamagata","b_nosub")
need <- c("both_id_patient","both_id_hospital","both_age","both_age_unit",
  "both_swab_date","both_positive_result","both_influ_vac_current_season",
  "both_vac_14d_before_ili_sym", paste0("both_lab_flu_", labs))
read_part <- function(f) {
  x <- as.data.frame(readxl::read_excel(f,guess_max=100000))
  names(x) <- trimws(names(x))
  extra <- if (exclude_antivirals) c("both_antiviral_preceding","both_antiviral_preceding_date",
    "both_antiviral_during","both_antiviral_during_date")
  missing <- setdiff(c(need,onset_field,extra),names(x))
  if (length(missing)) stop("Отсутствуют поля: ",paste(missing,collapse=", "))
  x
}
raw <- do.call(rbind,lapply(files,read_part))
original <- nrow(raw)
raw <- unique(raw)
labs <- c(labs,intersect(c("h1nother","h3nother"),sub("^both_lab_flu_","",names(raw))))
if (length(unique(na.omit(raw$season_reporting))) > 1) stop("Выберите один сезон")
date_col <- function(v) {
  if (is.numeric(v) && !inherits(v,c("POSIXt","Date"))) return(as.Date(v,origin="1899-12-30"))
  as.Date(v)
}
swab <- date_col(raw$both_swab_date)
ids <- data.frame(id=raw$both_id_patient,site=raw$both_id_hospital,swab=swab)
if (any(duplicated(ids[complete.cases(ids),]))) stop("Проверьте повторы центр–пациент–мазок")
age <- raw$both_age / unname(c("1"=1,"2"=12,"3"=365.25)[as.character(raw$both_age_unit)])
v <- raw$both_influ_vac_current_season
svacc <- ifelse(v %in% 0,0,ifelse(v %in% 1 & raw$both_vac_14d_before_ili_sym %in% 1,1,NA))
test <- raw$both_positive_result
flag <- raw[,paste0("both_lab_flu_",labs),drop=FALSE]
names(flag) <- labs
conflict <- test %in% 0 & rowSums(flag==1,na.rm=TRUE)>0
dt <- if (is.null(onset_field)) swab else date_col(raw[[onset_field]])
filters <- list("ключ эпизода и дата мазка"=complete.cases(ids),"возраст"=age>=min_age,
  "результат теста"=test %in% 0:1 & !conflict,"статус вакцинации"=!is.na(svacc),
  "календарная дата"=!is.na(dt))
if (!is.null(start)) filters[["начало окна"]] <- swab>=as.Date(start)
if (!is.null(end)) filters[["конец окна"]] <- swab<=as.Date(end)
if (!is.null(max_delay)) {
  if (is.null(onset_field)) stop("Укажите дату начала симптомов")
  filters[["окно взятия мазка"]] <- swab>=dt & as.numeric(swab-dt)<=max_delay
}
if (exclude_antivirals) {
  untreated <- rep(TRUE,nrow(raw))
  for (field in c("both_antiviral_preceding","both_antiviral_during")) {
    first <- date_col(raw[[paste0(field,"_date")]])
    status <- raw[[field]]
    untreated <- untreated & (status %in% 0 | (status %in% 1 & first>swab))
  }
  filters[["до лечения"]] <- untreated
}
keep <- rep(TRUE,nrow(raw))
audit <- c("вход"=original,"без полных повторов"=nrow(raw))
for (nm in names(filters)) {
  keep <- keep & filters[[nm]] %in% TRUE
  audit[nm] <- sum(keep)
}
z <- data.frame(age=age,site=ids$site,date=dt,svacc=svacc,cases=test)
types <- list(H1="h1n1",H3="h3n2",A=labs[-(4:6)],B=labs[4:6])
for (nm in names(types)) {
  positive <- rowSums(flag[,types[[nm]],drop=FALSE]==1,na.rm=TRUE)>0
  z[[nm]] <- ifelse(test %in% 0,0,ifelse(positive,1,NA))
}
z <- z[keep,,drop=FALSE]
z$age_group <- cut(z$age,age_breaks,right=FALSE,labels=age_labels)
if (anyNA(z$age_group)) stop("Границы групп не охватывают все возрасты")
# Базовые модели без ковариат. Для профильных интервалов в старых версиях R нужен MASS.
estimate <- function(d,y,group) {
  d <- d[!is.na(d[[y]]),,drop=FALSE]
  counts <- as.vector(table(factor(d$svacc,levels=c(1,0)),factor(d[[y]],levels=c(1,0))))
  row <- data.frame(group=group,outcome=y,n=nrow(d),case_v=counts[1],case_u=counts[2],
                    control_v=counts[3],control_u=counts[4],ve=NA_real_,low=NA_real_,
                    high=NA_real_,status="нулевая ячейка")
  if (any(counts==0)) return(row)
  model <- glm(reformulate("svacc",y),data=d,family=binomial())
  stopifnot(model$converged,nobs(model)==nrow(d))
  ci <- suppressMessages(confint(model,parm="svacc",level=.95))
  row$ve <- 100*(1-exp(coef(model)[["svacc"]]))
  row$low <- 100*(1-exp(ci[2]))
  row$high <- 100*(1-exp(ci[1]))
  row$status <- "OK"
  row
}
groups <- c(list("Все"=z,"Все 3+"=z[z$age>=3,],"До 7 лет"=z[z$age<7,],
                 "15+"=z[z$age>=15,]),split(z,z$age_group))
rows <- lapply(names(groups),function(g) do.call(rbind,lapply(c("cases",names(types)),
  function(y) estimate(groups[[g]],y,g))))
result <- do.call(rbind,rows)
dir.create(out,showWarnings=FALSE,recursive=TRUE)
save_csv <- function(obj,name) write.csv(obj,file.path(out,name),row.names=FALSE,fileEncoding="UTF-8",na="")
save_csv(result,"VE_baseline.csv")
save_csv(data.frame(step=names(audit),n=unname(audit)),"отбор.csv")
print(audit)
print(result)
