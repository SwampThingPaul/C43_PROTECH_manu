## PROTECH Data Analysis
## Created by: Paul Julian (pjulian@evergladesfoundation.org)

AnalystHelper:::clear_session()

library(AnalystHelper)
library(EVERSpatDat)
library(reshape2)
library(plyr)
library(openxlsx)

library(mgcv)
library(DHARMa)
library(gratia)
library(emmeans)

## Paths
plot.path <- "./Plots"
export.path <- "./export"
data.path <- "./Data"


# Functions ---------------------------------------------------------------
source("./src/funcs.R")


# Data --------------------------------------------------------------------
period_cols <- c(
  Variable = "#D55E00",  # vermillion
  Moderate = "#0072B2",  # blue
  Full     = "#CC79A7"   # reddish purple
)
period_labs <- names(period_cols)# c("Variable","Moderate","Full")
period_cols <- adjustcolor(period_cols,0.5)

Q_cols <- c(Inflow = "#009E73", Outflow = "#4D4D4D")

## Stage-Area-Volume Relationship ------------------------------------------
c43res_sav <- read.xlsx(file.path(data.path,"JulianElliott_dataset.xlsx"),sheet = 2)

plot(volume_hm3~stg_mNGVD,c43res_sav)
plot(area_hm2~stg_mNGVD,c43res_sav)

## RSMBN output ------------------------------------------------------------
model_dat <- read.xlsx(file.path(data.path,"JulianElliott_dataset.xlsx"),sheet = 3) 
model_dat$Date <- convertToDate(model_dat$Date)
model_dat <- model_dat|>
  mutate(
    DOY = as.numeric(format(Date,"%j")),
    CY = as.numeric(format(Date,"%Y")),
    month = as.numeric(format(Date,"%m")),
    WY = WY(Date),
    Date = date.fun(Date)
  )

sim_periods_WY <- list()
sim_periods_WY[[1]] <- data.frame(WY = seq(1973,1977,1),period_name = "Variable")
sim_periods_WY[[2]] <- data.frame(WY = seq(1984,1988,1),period_name = "Moderate")
sim_periods_WY[[3]] <- data.frame(WY = seq(1993,1997,1),period_name = "Full")
sim_periods_WY <- do.call(rbind,sim_periods_WY)
sim_periods_WY$period_name <- factor(sim_periods_WY$period_name,levels= c("Variable","Moderate","Full"))

### Hydrology comparison --------------------------------------------------------
# Cycle_Index
## 0 = little/no storage movement
## 0.5 = roughly half of a full drawdown-refill equivalent
## 1.0 = roughly one full reservoir drawdown-refill cycle
## >1.0 = more than one equivalent full cycle during the season

# Turnover metrix 
## 1.0 = annual outflow equals one mean-storage volume
## 2.5 = the reservoir released about 2.5 times its mean stored volume over the year
## <1 = reservoir is relatively stagnant / storage-dominant
## high values = reservoir is being actively cycled / passed through

model_dat$depth <- model_dat$C43RES - min(c43res_sav$stg_mNGVD)

model_dat$storage_hm3 <- stage_to_storage(model_dat$C43RES)
model_dat$delta_S <- c(NA,diff(model_dat$storage_hm3))
model_dat$pct_capacity <- 100 * model_dat$storage_hm3 / max(c43res_sav$volume_hm3)

model_dat$out_flush <- with(model_dat,C43RESPUMPOUT/storage_hm3)
model_dat$nomHRT <- with(model_dat,ifelse(C43RESPUMPOUT==0,NA,storage_hm3/C43RESPUMPOUT))

model_dat <- model_dat[order(model_dat$Date),]
res_cycle <- model_dat|>
  ddply(c("WY","period_name"),summarise,
        n_days = sum(!is.na(pct_capacity)),
        mean_storage_hm3 = mean(storage_hm3, na.rm = TRUE),
        max_storage_hm3 = max(storage_hm3, na.rm = TRUE),
        min_storage_hm3 = min(storage_hm3, na.rm = TRUE),
        gross_storage_movement_hm3 = sum(abs(delta_S), na.rm = TRUE),
        cycle_index = sum(abs(delta_S),na.rm = TRUE)/
          (2*max(storage_hm3,na.rm = TRUE)),
        # cycle_index = sum(abs(delta_S),na.rm = TRUE)/
        #   (2*(max_storage_hm3 - min_storage_hm3)),
        Qout = sum(C43RESPUMPOUT,na.rm = TRUE),
        turnover_mean_store = Qout / mean(storage_hm3,na.rm=T),
        turnover_capacity = Qout /max(c43res_sav$volume_hm3),
        med_flush = median(out_flush,na.rm=T),
        min_flush = min(out_flush,na.rm=T),max_flush = max(out_flush,na.rm=T),
        med_HRT = median(nomHRT,na.rm=T)/365
  )|>
  subset(n_days>245);# catch incomplete years due to WY (annual)

res_cycle2 <- subset(res_cycle,!is.na(period_name))

month_Q <- ddply(model_dat,c("CY","month","WY"),summarise,
                 sum_tot_in = sum(C43RESPUMPIN,na.rm = TRUE),
                 sum_tot_out = sum(C43RESPUMPOUT,na.rm = TRUE))|>
  mutate(
    monCY_date = date.fun(paste(CY,month,"01",sep="-"))
  )

WY_Q <- ddply(model_dat,c("WY"),summarise,
              sum_tot_in = sum(C43RESPUMPIN,na.rm = TRUE),
              sum_tot_out = sum(C43RESPUMPOUT,na.rm = TRUE),
              N.val = N.obs(C43RESPUMPOUT))|>
  subset(N.val>300)

### Summary stats -----------------------------------------------------------
sum_Stats_hydro <- ddply(res_cycle2,c("period_name"),summarise,
                         med_storage = median(mean_storage_hm3),
                         med_CI = median(cycle_index),
                         med_TO = median(turnover_mean_store),
                         med_HRT = median(med_HRT))



## PROTECH baseline --------------------------------------------------------

input_dat <- openxlsx::read.xlsx(
  xlsxFile = file.path(data.path,"20260309_InputData2.xlsx"),
  sheet = "In lake Sum")

base_cal <- read.xlsx(file.path(data.path,"JulianElliott_dataset.xlsx"),sheet = 5) 

base_cal$date2 <- date.fun(as.Date(base_cal$day - 1,origin = "2026-01-01")) # seq(date.fun("2026-01-01"),date.fun("2026-12-31"),"1 days")
base_cal$month <- as.numeric(format(base_cal$date2,"%m"))

base_cal <- merge(base_cal,input_dat[,c("DOY","Chla","WTemp")],
                  by.x = "day",by.y = "DOY",all.x=TRUE)


### Sense Check -------------------------------------------------------------
temp_metrics <- model_performance(base_cal$WTemp,base_cal$TempDegC)
temp_metrics

chl_rslt <- rbind(
  cbind(data.frame(data_type = "Obs",sea = "all"),sum_fun(base_cal$Chla)),
  cbind(data.frame(data_type = "Modeled",sea = "all"),sum_fun(base_cal$tot_Chl_ugL))
)

base_cal_melt <- melt(base_cal[c("day","Chla","tot_Chl_ugL")],id.vars = "day")|>
  mutate(data_type = ifelse(variable == "Chla","Obs","Modeled"))
base_cal_melt$data_type <- factor(base_cal_melt$data_type,levels = c("Modeled","Obs"))
base_cal_melt$date <- date.fun(as.Date(base_cal_melt$day - 1,origin = "2026-01-01")) # seq(date.fun("2026-01-01"),date.fun("2026-12-31"),"1 days")
base_cal_melt$hydro_sea <- FL.Hydroseason(base_cal_melt$date)|>
  factor(level = c("A_Wet","B_Dry"))

chla_comp_seas <- expand.grid(hydr_sea = c("A_Wet","B_Dry"),data_type = c("Modeled","Obs"))

chl_sea_rslt <- lapply(seq_along(chla_comp_seas$hydr_sea), function(i){
  tmp_dat <- subset(base_cal_melt,data_type == chla_comp_seas$data_type[i]&
                      hydro_sea == chla_comp_seas$hydr_sea[i])
  cbind(data.frame(data_type = chla_comp_seas$data_type[i],
                   sea = chla_comp_seas$hydr_sea[i]),
        sum_fun(base_cal_melt$value))
  
})

chl_sea_rslt <- do.call(rbind,chl_sea_rslt)
chl_sea_rslt[order(chl_sea_rslt$sea,chl_sea_rslt$data_type),]
chl_sea_rslt[order(chl_sea_rslt$data_type,chl_sea_rslt$sea),]


## PROTECH Simulations -----------------------------------------------------
alts <- c("baseline","N26_P40", "N26_P50", "N26_P60", "N26_P70")
alts_labs <- c("Base","N26% - P40%","N26% - P50%","N26% - P60%","N26% - P70%")
alts_labs2 <- c("Base","N26%\nP40%","N26%\nP50%","N26%\nP60%","N26%\nP70%")

protech_dat <- read.xlsx(file.path(data.path,"JulianElliott_dataset.xlsx"),sheet = 4) 
protech_dat$date2 <- convertToDate(protech_dat$Date)|>date.fun()
protech_dat$ops <- factor(protech_dat$ops,
                          levels = c("variable",'moderate','full'))
protech_dat$alt <- factor(protech_dat$alt,levels = alts)
protech_dat$WY <- WY(protech_dat$date2)
### Annual Summary ----------------------------------------------------------------
summary_wy <- ddply(protech_dat,c("ops","alt","WY"),summarise,
                    N_val = N.obs(tot_Chl_ugL),
                    mean    = mean(tot_Chl_ugL,na.rm=TRUE),
                    geomean = exp(mean(log(tot_Chl_ugL),na.rm=TRUE)),
                    median  = median(tot_Chl_ugL,na.rm=TRUE),
                    p75     = quantile(tot_Chl_ugL, 0.75,na.rm=TRUE),
                    p90     = quantile(tot_Chl_ugL, 0.90,na.rm=TRUE),
                    p95     = quantile(tot_Chl_ugL, 0.95,na.rm=TRUE),
                    maximum = max(tot_Chl_ugL,na.rm=TRUE),
                    f20 = mean(tot_Chl_ugL>20,na.rm=TRUE)*100,
                    f40 = mean(tot_Chl_ugL>40,na.rm=TRUE)*100,
                    # Intensity conditional on exceeding the threshold
                    bloom_int_20 = mean(tot_Chl_ugL[tot_Chl_ugL>20] - 20,na.rm=TRUE),
                    bloom_int_40 = mean(tot_Chl_ugL[tot_Chl_ugL>40] - 40,na.rm=TRUE),
                    # Cumulative exceedance, units of micrograms/L-days
                    ce20 = sum(pmax(tot_Chl_ugL - 20,0),na.rm = TRUE),
                    ce40 = sum(pmax(tot_Chl_ugL - 40,0),na.rm = TRUE),
                    # Mean annualized exceedance burden (ug/L)
                    # ce20_per_day = if (N_val > 0){mean(pmax(chl - 20, 0))}else{NA_real_},
                    ce20_per_day = mean(pmax(tot_Chl_ugL - 20, 0)),
                    ce40_per_day = mean(pmax(tot_Chl_ugL - 40, 0)),
                    # normalize cumulative exceedance (dimensionless)
                    neb20 = mean(pmax((tot_Chl_ugL - 20)/20, 0)),
                    neb40 = mean(pmax((tot_Chl_ugL - 40)/40, 0)),
                    bloom_days20 = sum(tot_Chl_ugL>20,na.rm = TRUE),
                    nonbloom_days20 = sum(is.finite(tot_Chl_ugL)) - bloom_days20,
                    bloom_days40 = sum(tot_Chl_ugL>40,na.rm = TRUE),
                    nonbloom_days40 = sum(is.finite(tot_Chl_ugL)) - bloom_days40
)|>
  subset(N_val>300) 

baseline_wy <- subset(summary_wy, alt == "baseline")

### bloom metrics -----------------------------------------------------------
threshold_wy <- ddply(
  protech_dat,
  c("ops", "alt", "WY"),
  function(z) {
    # Sort each scenario-year time series
    z$date2 <- as.Date(z$date2)
    z <- z[order(z$date2), ]
    # Create a complete daily sequence so that missing dates
    # interrupt bloom events rather than joining them
    all_dates <- seq(min(z$date2, na.rm = TRUE),max(z$date2, na.rm = TRUE),by = "day")
    chl <- rep(NA_real_, length(all_dates))
    chl[match(z$date2, all_dates)] <- z$tot_Chl_ugL
    valid <- is.finite(chl)
    N_val <- sum(valid)
    
    # Overall annual chlorophyll statistics
    result <- data.frame(
      N_val = N_val,
      mean_chla = mean(chl,na.rm = TRUE),
      gm_chla = exp(mean(log(chl),na.rm=TRUE)),
      median_chla = median(chl,na.rm = TRUE),
      p90_chla = quantile(chl,probs = 0.90,na.rm = TRUE),
      p95_chla = quantile(chl,probs = 0.95,na.rm = TRUE),
      max_chla = max(chl,na.rm = TRUE)
    )
    # Calculate bloom metrics for each threshold
    for (threshold in c(20, 40)) {
      # Use > to match your existing threshold definition
      bloom <- valid & chl > threshold
      # Run-length encoding
      bloom_rle <- rle(bloom)
      # Lengths of runs where bloom == TRUE
      durations <- bloom_rle$lengths[bloom_rle$values]
      n_events <- length(durations)
      n_days <- sum(bloom)
      # Assign an event identifier to each bloom day
      event_start <- bloom & c(TRUE, !head(bloom, -1))
      event_id <- cumsum(event_start)
      event_id[!bloom] <- NA_integer_
      event_ids <- unique(event_id[!is.na(event_id)])
      # Event-specific peaks and cumulative exceedances
      if (n_events > 0) {
        event_peaks <- vapply(event_ids,function(id) {max(chl[event_id == id],na.rm = TRUE)},numeric(1))
        event_exceedances <- vapply(event_ids,function(id) {
          event_chl <- chl[event_id == id]
          sum(pmax(event_chl - threshold, 0),na.rm = TRUE)},numeric(1))
      } else {
        event_peaks <- numeric(0)
        event_exceedances <- numeric(0)
      }
      # Prefix used for resulting column names
      suffix <- paste0("_gt_", threshold)
      result[[paste0("days", suffix)]] <- n_days 
      result[[paste0("per", suffix)]] <- if (N_val > 0) { 100 * n_days / N_val} else {NA_real_}
      result[[paste0("n_events", suffix)]] <- n_events
      result[[paste0("mean_dur", suffix)]] <- if (n_events > 0) {mean(durations)} else {0}
      result[[paste0("median_dur", suffix)]] <- if (n_events > 0) {median(durations)} else {0}
      result[[paste0("max_dur", suffix)]] <- if (n_events > 0) {max(durations)} else {0}
      result[[paste0("cum_exceed", suffix)]] <- sum(pmax(chl - threshold,0),na.rm = TRUE)
      result[[paste0("mean_event_exceed", suffix)]] <- if (n_events > 0) {mean(event_exceedances)} else {0}
      result[[paste0("max_event_exceed", suffix)]] <- if (n_events > 0) {max(event_exceedances)} else {0}
      result[[paste0("mean_event_peak", suffix)]] <- if (n_events > 0) {mean(event_peaks)} else {NA_real_}
      result[[paste0("max_event_peak", suffix)]] <- if (n_events > 0) {max(event_peaks)} else {NA_real_}
    }
    result
  }
) |> subset(N_val > 300)
threshold_wy$alt <- factor(threshold_wy$alt,levels = c("baseline",paste0("N26_P",c(40, 50, 60, 70))))

threshold_wy_base <- subset(threshold_wy,alt == "baseline")

boxplot(median_dur_gt_20~ops,threshold_wy_base)
kruskal.test(median_dur_gt_20~ops,threshold_wy_base)
boxplot(median_dur_gt_40~ops,threshold_wy_base)
kruskal.test(median_dur_gt_40~ops,threshold_wy_base)

aggregate(n_events_gt_20~ops,threshold_wy_base,sum,na.rm=T)
aggregate(n_events_gt_40~ops,threshold_wy_base,sum,na.rm=T)

### Persistent Baseline ----------------------------------------------------------------

chl_perbase <- ddply(
  protech_dat,
  c("ops", "alt"),
  function(z) {
    persistent_baseline(
      date = z$date2,
      chl = z$tot_Chl_ugL,
      window = 61,
      prob = c(0.20),
      spar = 0.60
    )
  }
)|>
  mutate(WY = WY(date),
         Date = date.fun(date))

#### sensitivity analysis ----------------------------------------------------
## Parameter combinations
perbase_sense_settings <- expand.grid(
  window = c(31, 61, 91),
  prob   = c(0.10, 0.20, 0.30),
  spar   = c(0.50, 0.60, 0.70),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

## Give each combination a unique identifier
perbase_sense_settings$setting_id <- seq_len(nrow(perbase_sense_settings))

## Just baseline alt
## Run persistent_baseline() for every parameter combination
perbase_sense_daily_ls <- lapply(seq_len(nrow(perbase_sense_settings)), function(i) {
  settings_i <- perbase_sense_settings[i, ]
  result_i <- ddply(
    subset(protech_dat,alt == "baseline"),
    c("ops", "alt"),
    function(z) {
      
      persistent_baseline(
        date   = z$date2,
        chl    = z$tot_Chl_ugL,
        window = settings_i$window,
        prob   = settings_i$prob,
        spar   = settings_i$spar
      )
    }
  )
  
  ## Add the settings used for this run
  result_i$setting_id <- settings_i$setting_id
  result_i$window     <- settings_i$window
  result_i$prob       <- settings_i$prob
  result_i$spar       <- settings_i$spar
  
  result_i
})

perbase_sense_daily <- do.call(rbind,perbase_sense_daily_ls)
rownames(perbase_sense_daily) <- NULL

perbase_sense_daily$setting_label <- with(perbase_sense_daily,
                                          paste0(
                                            "W", window,
                                            "_Q", sprintf("%02d", round(prob * 100)),
                                            "_S", sprintf("%.2f", spar)
                                          )
)
perbase_sense_daily$reference_setting <- with(
  perbase_sense_daily,
  window == 61 &
    abs(prob - 0.20) < 1e-8 &
    abs(spar - 0.60) < 1e-8
)

perbase_sense_summary <- ddply(perbase_sense_daily,
                               c("ops", "alt","setting_id", "setting_label","window", "prob", "spar" ),
                               summarise,
                               n_days = sum(is.finite(chlorophyll) & is.finite(baseline)),
                               median_baseline = median( baseline,na.rm = TRUE),
                               mean_baseline = mean(baseline,na.rm = TRUE),
                               p90_baseline = quantile(baseline,probs = 0.90, na.rm = TRUE),
                               cumulative_baseline = sum(baseline, na.rm = TRUE),
                               mean_bloom_excess = mean( bloom_excess, na.rm = TRUE),
                               cumulative_bloom_excess = sum(bloom_excess,  na.rm = TRUE),
                               mean_chlorophyll = mean(chlorophyll,na.rm = TRUE)
)

perbase_sense_daily$WY <- WY(perbase_sense_daily$date)
perbase_sense_summary_wy <- ddply(perbase_sense_daily,
                                  c("ops", "alt","WY","setting_id", "setting_label","window", "prob", "spar" ),
                                  summarise,
                                  n_days = sum(is.finite(chlorophyll) & is.finite(baseline)),
                                  median_baseline = median( baseline,na.rm = TRUE),
                                  mean_baseline = mean(baseline,na.rm = TRUE),
                                  p90_baseline = quantile(baseline,probs = 0.90, na.rm = TRUE),
                                  cumulative_baseline = sum(baseline, na.rm = TRUE),
                                  mean_bloom_excess = mean( bloom_excess, na.rm = TRUE),
                                  cumulative_bloom_excess = sum(bloom_excess,  na.rm = TRUE),
                                  mean_chlorophyll = mean(chlorophyll,na.rm = TRUE)
)|>
  subset(n_days > 300)

reference_id <- with(perbase_sense_settings,setting_id[window == 61 & prob == 0.20 & spar == 0.60 ])
perbase_sense_summary_wy$obs_id <- with(
  perbase_sense_summary_wy,
  interaction(
    ops,
    alt,
    WY,
    drop = TRUE
  )
)

reference_values <- subset(perbase_sense_summary_wy,setting_id == reference_id, select = c("obs_id","median_baseline" ))
names(reference_values)[names(reference_values) == "median_baseline"] <- "reference_baseline"

perbase_sense_compare <- merge( perbase_sense_summary_wy, reference_values, by = "obs_id",all.x = TRUE)
perbase_sense_compare$absolute_difference <- with(perbase_sense_compare, median_baseline -reference_baseline)
perbase_sense_compare$percent_difference <- with(perbase_sense_compare, 100 * absolute_difference / reference_baseline)

setting_sensitivity <- ddply(perbase_sense_compare,
                             c("setting_id", "window", "prob", "spar" ), summarise,
                             mean_bias = mean( absolute_difference,na.rm = TRUE),
                             mean_perdiff = mean(percent_difference, na.rm=TRUE),
                             mean_absolute_difference = mean(abs(absolute_difference), na.rm = TRUE),
                             maximum_absolute_difference = max(abs(absolute_difference), na.rm = TRUE),
                             median_absolute_percent_difference = median(abs(percent_difference),na.rm = TRUE),
                             p90_absolute_percent_difference = as.numeric(  quantile(abs(percent_difference),0.90, na.rm = TRUE) ),
                             correlation_with_reference = cor( median_baseline,reference_baseline, use = "complete.obs")
)

### bloom metric comparisons ------------------------------------------------

kruskal.test(mean ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(mean,ops))

kruskal.test(f20 ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(f20,ops))
kruskal.test(f40 ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(f40,ops))

kruskal.test(neb20 ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(neb20,ops))
kruskal.test(neb40 ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(neb40,ops))

kruskal.test(bloom_int_20 ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(bloom_int_20,ops))
kruskal.test(bloom_int_40 ~ ops, data = baseline_wy)
with(baseline_wy,dunn.test::dunn.test(bloom_int_40,ops))

chl_perbase_WY_base <- subset(chl_perbase, alt == "baseline")|>
  ddply(c("WY","ops"),summarise,
        N_val = N.obs(baseline),
        med_base = median(baseline),
        mean_base = mean(baseline),
        med_bloomex = median(bloom_excess))|>
  subset(N_val>300)

kruskal.test(med_base ~ ops, chl_perbase_WY_base)
with(chl_perbase_WY_base,dunn.test::dunn.test(mean_base,ops))

### WQ Treatment effect -----------------------------------------------------
## Paired baseline comparisons thresholds
baseline_meterics <- subset(threshold_wy,alt == "baseline", select = c("WY","days_gt_20","days_gt_40"))
names(baseline_meterics)[-1] <- paste0("base_",names(baseline_meterics)[-1])

wq_benefit_wy <- merge(subset(threshold_wy,alt!="baseline"),
                       baseline_meterics,
                       "WY",all.x = TRUE,sort = FALSE)[,c("WY","ops","alt",names(baseline_meterics)[-1],"days_gt_20","days_gt_40")]
wq_benefit_wy$bloom_days_avoided_20 <- with(wq_benefit_wy,base_days_gt_20 - days_gt_20)
wq_benefit_wy$bloom_days_avoided_40 <- with(wq_benefit_wy,base_days_gt_40 - days_gt_40)

wq_benefit_wy$pct_bloom_days_reduced_20 <- with(wq_benefit_wy,100*(bloom_days_avoided_20/base_days_gt_20))
wq_benefit_wy$pct_bloom_days_reduced_20 <- with(wq_benefit_wy,100*(bloom_days_avoided_20/base_days_gt_20))
wq_benefit_wy

wq_benefit_wy <- merge(wq_benefit_wy,
                       data.frame(alt = c("N26_P40", "N26_P50", "N26_P60", "N26_P70","baseline"), 
                                  nitrogen_removal_pct = c(26, 26, 26, 26, 0), 
                                  phosphorus_removal_pct = c(40, 50, 60, 70, 0)),
                       "alt"
)

### Linear mixed effects model ----------------------------------------------
summary_wy
summary_wy$ops_WY <- interaction(summary_wy$ops,summary_wy$WY,drop = TRUE)

mgcv_f20_add <- gam(
  cbind(bloom_days20, nonbloom_days20) ~
    ops +
    alt +
    s(ops_WY, bs = "re"),
  family = binomial(link = "logit"),
  method = "REML",
  data = summary_wy
)
summary(mgcv_f20_add)

mgcv_f20 <- gam(
  cbind(bloom_days20, nonbloom_days20) ~
    ops * alt +
    s(ops_WY, bs = "re"),
  family = binomial(link = "logit"),
  method = "REML",
  data = summary_wy
)
# represents:
##  operations as a fixed experimental factor;
## treatment alternatives as fixed management scenarios;
## the operations-by-treatment interaction;
## repeated treatment simulations within each hydrologic year;
## variation in baseline bloom propensity among operation-water-year combinations.
summary(mgcv_f20)

layout(matrix(1:4,2,2))
gam.check(mgcv_f20); abline(0,1,col = "Red")

testResiduals(simulateResiduals(mgcv_f20))

AIC(mgcv_f20_add, mgcv_f20)
AIC(mgcv_f20_add) - AIC(mgcv_f20)
anova(mgcv_f20_add, mgcv_f20, test = "Chisq")

#### Marginal and Conditional R2 ---------------------------------------------
# Marginal R²: variance explained by fixed effects.
# Conditional R²: variance explained by fixed and random effects combined.
# performance::r2_nakagawa(mgcv_f20)

## Model matrix on the linear-predictor scale
Xp <- predict(mgcv_f20, type = "lpmatrix")
## Names of the parametric coefficients
fixed_names <- names( summary(mgcv_f20)$p.coeff)
## Identify the matching columns in the model matrix
fixed_columns <- match( fixed_names,colnames(Xp))
if (anyNA(fixed_columns)) {
  stop(
    "One or more fixed-effect coefficients could not ",
    "be matched to the linear-predictor matrix."
  )
}
## Fixed-effect component of the linear predictor
eta_fixed <- as.numeric(Xp[, fixed_columns, drop = FALSE] %*%  coef(mgcv_f20)[fixed_names])
## Variance attributable to fixed effects
var_fixed <- var(eta_fixed, na.rm = TRUE)
## Random-effect variance from gam.vcomp()
vc <- gam.vcomp(mgcv_f20)
sd_random <- vc$all# ["s(ops_WY)","std.dev"]
var_random <- sd_random^2
## Distribution-specific variance for binomial-logit model
var_residual <- pi^2 / 3
## Nakagawa-style R-squared
R2_marginal <- var_fixed / (var_fixed + var_random +var_residual)
R2_conditional <- (var_fixed + var_random) / (var_fixed + var_random + var_residual)

R2_results <- data.frame(
  component = c("Fixed effects","Random effect","Distribution-specific residual", "Marginal R2","Conditional R2"),
  value = c(var_fixed,var_random,  var_residual,R2_marginal,R2_conditional))
R2_results


#### emmeans -----------------------------------------------------------------
vcomp_rslt <- gam.vcomp(mgcv_f20)
re_var <- vcomp_rslt$all^2
ICC <- re_var/ (re_var + pi^2/3)
ICC # ~ 0.5, roughly half of the residual latent-scale variability is associated with differences among operational-period water years

emm_f20 <- emmeans(mgcv_f20,~ alt | ops,  type = "response")
emm_f20
emmeans::joint_tests(mgcv_f20)

## 
trt_vs_base <- contrast(emm_f20,method = "trt.vs.ctrl", ref = 1,adjust = "holm")
trt_vs_base_ci <- summary(trt_vs_base,infer = c(TRUE, TRUE),type = "response")
trt_vs_base_ci

trt_vs_base_ci_df <- as.data.frame(trt_vs_base_ci)

## comparison of ops for each alt
emm_ops <- emmeans(mgcv_f20,~ ops | alt,type = "response")
ops_pairs <- pairs( emm_ops,adjust = "holm")
summary(ops_pairs,  infer = c(TRUE, TRUE),  type = "response")

emm_ops_prob <- regrid(
  emm_ops,
  transform = "response"
)

pairs(emm_ops_prob, adjust = "tukey")
## 
emm_joint <- emmeans( mgcv_f20, ~ alt * ops)
interaction_tests <- contrast(emm_joint,interaction = c("trt.vs.ctrl","pairwise"),ref = 1,adjust = "holm")
summary(interaction_tests,infer = c(TRUE, TRUE))


# omnibus test
joint_tests(mgcv_f20)

# estimated marginal means 
emm_f20_table <- as.data.frame(emm_f20)
emm_f20_table$bloom_frequency_pct <- 100 * emm_f20_table$prob
emm_f20_table$lower_pct <-  100 * emm_f20_table$lower.CL
emm_f20_table$upper_pct <-  100 * emm_f20_table$upper.CL

emm_f20_table$relative_reduction_pct <- NA_real_
for (op_i in unique(emm_f20_table$ops)) {
  ii <- emm_f20_table$ops == op_i
  p_base <- emm_f20_table$prob[ii &  emm_f20_table$alt == "baseline"]
  emm_f20_table$relative_reduction_pct[ii] <- 100 * (1 - emm_f20_table$prob[ii] / p_base)
}
emm_f20_table


## Extract treatment name from a contrast such as:
## "N26_P40 / baseline"
trt_vs_base_ci_df$alt <- sub(  " / baseline$",  "",  as.character(trt_vs_base_ci_df$contrast))

## Identify confidence-limit columns returned by emmeans
lower_or_name <- intersect( c("asymp.LCL", "lower.CL"), names(trt_vs_base_ci_df))
upper_or_name <- intersect(c("asymp.UCL", "upper.CL"),names(trt_vs_base_ci_df))
# if (length(lower_or_name) != 1L ||  length(upper_or_name) != 1L) {  stop(    "Could not uniquely identify the odds-ratio ",    "confidence interval columns."  )}

## Create consistently named odds-ratio fields
trt_vs_base_ci_df$odds_ratio <-  trt_vs_base_ci_df$odds.ratio
trt_vs_base_ci_df$odds_ratio_lower <- trt_vs_base_ci_df[[lower_or_name]]
trt_vs_base_ci_df$odds_ratio_upper <-  trt_vs_base_ci_df[[upper_or_name]]

## Calculate percentage reduction in odds
trt_vs_base_ci_df$odds_reduction_pct <- 100 * (1 - trt_vs_base_ci_df$odds_ratio)

emm_f20_combined <- merge(
  emm_f20_table[,c("ops","alt","bloom_frequency_pct","lower_pct", "upper_pct", "relative_reduction_pct")],
  trt_vs_base_ci_df[ , c("ops","alt","odds_ratio","odds_ratio_lower",  "odds_ratio_upper","odds_reduction_pct","t.ratio","p.value" )],
  by = c("ops", "alt"),
  all.x = TRUE,
  sort = FALSE
)

is_base <- emm_f20_combined$alt == "baseline"
emm_f20_combined$odds_ratio[is_base] <- 1
emm_f20_combined$odds_ratio_lower[is_base] <- NA_real_
emm_f20_combined$odds_ratio_upper[is_base] <- NA_real_
emm_f20_combined$odds_reduction_pct[is_base] <- 0
emm_f20_combined$relative_reduction_pct[is_base] <- 0

ops_order <- c( "variable", "moderate", "full")
alt_order <- c( "baseline", "N26_P40","N26_P50","N26_P60","N26_P70")
emm_f20_combined$ops <- factor(emm_f20_combined$ops,levels = ops_order)
emm_f20_combined$alt <- factor( emm_f20_combined$alt, levels = alt_order)
emm_f20_combined <- emm_f20_combined[ order(emm_f20_combined$ops, emm_f20_combined$alt),]
rownames(emm_f20_combined) <- NULL

emm_f20_table <- emm_f20_combined
emm_f20_table 

