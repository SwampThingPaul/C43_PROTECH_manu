
## Reservoir - PROTECH input data
## Created by: Paul Julian (pjulian@evergladesfoundation.org)
## Created on: 2026-03-09

AnalystHelper:::clear_session()

library(AnalystHelper)
library(reshape2)
library(plyr)
library(openxlsx)

# DSS file access
library(dssrip2)
dss_connect(monolith = TRUE)

# build workbook
wb <- createWorkbook()
addWorksheet(wb,"README")
addWorksheet(wb,"Met")
addWorksheet(wb,"Inflow")
addWorksheet(wb,"Outflow")
addWorksheet(wb,"Bathy")
addWorksheet(wb,"Modeling")
addWorksheet(wb,"Modeling Sum")
addWorksheet(wb,"Phytoplankton")
addWorksheet(wb,"In lake")
addWorksheet(wb,"In lake Sum")

# -------------------------------------------------------------------------
dates <- date.fun(c("2015-01-01","2025-12-31"))
diff(dates)/365


# Met Data ----------------------------------------------------------------
met_dbkeys_ls <- list()
met_dbkeys_ls[[1]] <- data.frame(param = "WNDS",DBKEY = "15487")
met_dbkeys_ls[[2]] <- data.frame(param = "RADT",DBKEY = "15490")
met_dbkeys_ls[[3]] <- data.frame(param = "AIRT",DBKEY = "15494")
met_dbkeys_ls[[4]] <- data.frame(param = "HUMI",DBKEY = "15493")
met_dbkeys <- do.call(rbind,met_dbkeys_ls)

# check metadata
# insight_dbkey_meta(met_dbkeys$DBKEY)

met_dat_ls <- lapply(seq_along(met_dbkeys$DBKEY), function(i) {
  # Attempt to retrieve data and handle errors
  tryCatch({
    dbkey <- met_dbkeys$DBKEY[i]
    
    tmp <- insight_fetch_daily(dates[1],dates[2], dbkey)
    tmp$DBKEY <- as.character(dbkey)
    #setTxtProgressBar(pb, i)
    tmp
  }, error = function(e) {
    # message(sprintf("Skipping DBKEY %s due to error: %s", dbkey, e$message))
    NULL  # Return NULL if there's an error
  })
})

met_dat <- do.call(rbind,met_dat_ls)
# convert wind speed mph to m/s
met_dat$Data.Value <- with(met_dat,ifelse(parameter == "WNDS",Data.Value*0.44704,Data.Value))

met_dat <- met_dat|>
  mutate(
    DOY = as.numeric(format(Date,"%j")),
    CY = as.numeric(format(Date,"%Y"))
  )

met_dat_sum <- dcast(met_dat,DOY~parameter,value.var = "Data.Value",fun.aggregate = function(x) round(mean(x,na.rm=T),2))
met_dat_sum <- met_dat_sum[,c("DOY","WNDS","AIRT","RADT","HUMI")]

writeData(wb, "Met", x = met_dat_sum,na.string = "")

# Inflow WQ ---------------------------------------------------------------
params <- data.frame(
  param = c("SRP","NOx","SiO2","WTemp","Chla","TN","TP","NH3"),
  testNumber = c(23,18,27,7,179,80,25,20)
)

wq_inflow <- insight_fetch_wq(dates[1],dates[2],"S79",params$testNumber)|>
  merge(params,"testNumber")|>
  subset(collectMethod=="G"&sampleType=="SAMP")
unique(wq_inflow$sampleType)
unique(wq_inflow$collectMethod)

wq_inflow$Date.EST <- date.fun(wq_inflow$colDATETIME)
wq_inflow$HalfMDL_ugL <- with(wq_inflow,ifelse(!(param%in%c("Chla","WTemp")),HalfMDL*1000,HalfMDL))

wq_inflow_xtab <- dcast(wq_inflow,Date.EST~param,value.var = "HalfMDL_ugL",mean,na.rm=T)
wq_inflow_xtab <- wq_inflow_xtab|>
  mutate(
    DIN = NH3 + NOx,
    DOY = as.numeric(format(Date.EST,"%j")),
    CY = as.numeric(format(Date.EST,"%Y"))
  )

wq_inflow_DOY_sum <- melt(wq_inflow_xtab,id.vars = c("Date.EST","DOY","CY"))|>
  subset(variable!="Chla")|>
  dcast(DOY~variable,value.var="value",fun.aggregate = function(x) round(mean(x,na.rm=T),2))

wq_inflow_DOY_sum <- wq_inflow_DOY_sum[,c("DOY","WTemp","SRP","NOx","SiO2","TN","TP","NH3","DIN")]

wq_inflow_DOY_sum[is.na(wq_inflow_DOY_sum)]=NA
writeData(wb,"Inflow",x = wq_inflow_DOY_sum,keepNA = TRUE, na.string = "")

# Modeled inflow/outflow --------------------------------------------------
LOSOM.RSM.datpath <- "C:/Julian_LaCie/_GitHub/LOSOM_ModelEval/Data/Iteration_3/Model_Output"
LOSOM.alts  <- c("PA25")

Q.RSM.tag <- c("C43RESPUMPIN","C43RESPUMPOUT")
STG.RSM.tag <- c("C43RES")
RSM.tag <- c(Q.RSM.tag,STG.RSM.tag)
dss_path <- paste(LOSOM.RSM.datpath,LOSOM.alts,"RSMBN_output.dss",sep="/")

alt_cat <- dss_catalog(dss_path)|>
  dss_parts_split()
# subset(alt_cat,B%in%RSM.tag)

dat_ls <- vector("list",length(RSM.tag))


for(i in seq_along(RSM.tag)){
  dat_parts <- subset(alt_cat,B==RSM.tag[i])
  
  tmp <- dss_read(dss_path,dss_parts_combine(dat_parts))
  names(tmp) <- c("Date","Data.Value")
  
  tmp$Date <- as.Date(tmp$Date) - 1
  tmp$ALT <- LOSOM.alts
  tmp$loc <- RSM.tag[i]
  tmp$param <- dat_parts$C
  
  dat_ls[[i]] <- tmp
}
dss_close(dss_path)

dat <- do.call(rbind,dat_ls)
unique(dat$param)


cfs.to.hm3d <- function(x) cfs.to.m3d(x)/100^3
cfs.to.hm3d(1)
conv <- list(
  FLOW  = cfs.to.hm3d,
  STAGE = ft.to.m
)

dat$Data.Value_conv <- dat$Data.Value
m <- match(dat$param, names(conv))
hit <- !is.na(m)

dat$Data.Value_conv[hit] <-
  mapply(function(fun, x) fun(x),
         conv[m[hit]],
         dat$Data.Value[hit])


model_dat <- dcast(dat,Date~loc,value.var = "Data.Value_conv",fun.aggregate = function(x) round(mean(x,na.rm=T),4))|>
  mutate(
    DOY = as.numeric(format(Date,"%j")),
    CY = as.numeric(format(Date,"%Y")),
    month = as.numeric(format(Date,"%m")),
    WY = WY(Date),
    Date = date.fun(Date)
  )

model_dat <- dcast(LOSOM.Q,Date~SITE,value.var = "Data.Value_conv",fun.aggregate = function(x) round(mean(x,na.rm=T),4))
writeData(wb,"Modeling",x = model_dat[,c('Date',RSM.tag)],keepNA = TRUE, na.string = "")

DOY_model_sum <- dcast(LOSOM.Q,DOY~SITE,value.var = "Data.Value_conv",fun.aggregate = function(x) round(mean(x,na.rm=T),2))
writeData(wb,"Modeling Sum",x = DOY_model_sum[,c('DOY',RSM.tag)],keepNA = TRUE, na.string = "")

# Phytoplankton -----------------------------------------------------------
## process in src/FDEP_BGASppData.R
phyto <- read.csv("C:/Julian_LaCie/_GitHub/PROTECH_Everglades/export/FDEP_algae_spp.csv")
# head(phyto)
vars <- c("Date.EST", "Sample.Location", "Latitude", 
          "Longitude", "Sample.Depth","Algal.ID","Spp", "spp.fx", "genus", "species")
phyto <- phyto[,vars]

writeData(wb,"Phytoplankton",x = phyto,keepNA = TRUE, na.string = "")
# Stage-Area-Volume Relationship ------------------------------------------
# ft.to.m(1)/100 # feet to hectometers
ft2_to_hm2 <- function(x) x*(ft.to.m(1)/100)^2
ft3_to_hm3 <- function(x) x*(ft.to.m(1)/100)^3

c43res_sav <- data.frame(
  stg_ftNGVD = c(19.24, 20, 23, 26, 30, 33, 36, 39, 42),
  area_ft2 = c(0, 30630225, 158341256, 402624515, 403570244, 404573462, 
               405562998, 406553486, 408582626),
  volume_ft3 = c(0, 83853000, 416041560, 1303010280, 2907194400, 4121560080, 
                 5338974960, 6559831080, 7779903120)
  
)
c43res_sav$depthFt <- with(c43res_sav,stg_ftNGVD-min(stg_ftNGVD))
c43res_sav$stg_mNGVD <- ft.to.m(c43res_sav$stg_ftNGVD)
c43res_sav$depth_m <- ft.to.m(c43res_sav$depthFt)
c43res_sav$area_hm2 <- ft2_to_hm2(c43res_sav$area_ft2)
c43res_sav$volume_hm3 <- ft3_to_hm3(c43res_sav$volume_ft3)

vars <- c("stg_mNGVD","depth_m","area_hm2","volume_hm3")
writeData(wb,"Bathy",x = c43res_sav[,vars],keepNA = TRUE, na.string = "")



# In-Lake -----------------------------------------------------------------
LOK_sites <- c("L001","POLESOUT","FEBOUT","L005","L008","L004","LZ40",
               "PALMOUT","L006","LZ30","L007")
params
LOK.WQ.dat.list <- lapply(seq_along(LOK_sites), function(i) {
  site <- LOK_sites[i]
  tryCatch({
    tmp <- insight_fetch_wq(dates[1], dates[2], site, params$testNumber)
    tmp
  },error = function(e) {
    message(sprintf("Skipping SITE %s due to error: %s", site, e$message))
    NULL  # Return NULL if there's an error
  })
})
LOK.WQ.dat.list <- Filter(Negate(is.null), LOK.WQ.dat.list)

LOK_WQ_dat <- do.call(rbind, LOK.WQ.dat.list)|>
  subset(collectMethod=="G"&sampleType=="SAMP")|> # Grab sample only
  merge(params,"testNumber")

LOK_WQ_dat$Date.EST <- date.fun(LOK_WQ_dat$colDATETIME)
LOK_WQ_dat$HalfMDL_ugL <- with(LOK_WQ_dat,ifelse(!(param%in%c("Chla","WTemp")),HalfMDL*1000,HalfMDL))

LOK_WQ_dat_xtab <- dcast(LOK_WQ_dat,Date.EST+station ~param,value.var = "HalfMDL_ugL",mean,na.rm=T)
LOK_WQ_dat_xtab <- LOK_WQ_dat_xtab|>
  mutate(
    DIN = NH3 + NOx,
    DOY = as.numeric(format(Date.EST,"%j")),
    CY = as.numeric(format(Date.EST,"%Y"))
  )
LOK_WQ_dat_xtab[is.na(LOK_WQ_dat_xtab)]=NA
writeData(wb,"In lake",x = LOK_WQ_dat_xtab,keepNA = TRUE, na.string = "")

LOK_DOY_sum <- melt(LOK_WQ_dat_xtab,id.vars = c("Date.EST","DOY","CY","station"))|>
  dcast(DOY~variable,value.var="value",fun.aggregate = function(x) round(mean(x,na.rm=T),2))
plot(LOK_DOY_sum$Chla)
plot(LOK_DOY_sum$SiO2)

LOK_DOY_sum <- LOK_DOY_sum[,c("DOY","WTemp","Chla","SRP","NOx","SiO2","TN","TP","NH3","DIN")]

LOK_DOY_sum[is.na(LOK_DOY_sum)]=NA
writeData(wb,"In lake Sum",x = LOK_DOY_sum,keepNA = TRUE, na.string = "")

# README ------------------------------------------------------------------
readme_lines <- list()
readme_lines[[1]] <- c("Data prepared using ./src/PROTECH_input_prep.R",
                       paste("All observed data is from",dates[1],"and",dates[2]))
readme_lines[[2]] <- c(
  "Met Tab:",
  "Site: S78W",
  "Parameters include Wind Speed (converted to m/s), Air Temp, total solar Radiation and percent humidity",
  paste0(met_dbkeys$param," (DBKEY:",met_dbkeys$DBKEY,")"),
  " "
)
readme_lines[[3]] <- c(
  "Inflow Tab:",
  "Site: S79",
  "All data retrieved from SFWMD, mg/L units converted to ug/L (x1000)",
  "Sampling frequencies varies between parameters, additional parameters provided for context",
  "No observed inflow discharge data, see modeling and modeling sum tab.",
  " "
)
readme_lines[[4]] <- c(
  "Outflow Tab:",
  "No observed inflow discharge data, see modeling and modeling sum tab.",
  " "
)
readme_lines[[5]] <- c(
  "Modeling Tab:",
  "Daily modeled timeseries of Reservoir inflow, outflow and x",
  "Modeling from Lake Okeechobee System Operating Manual - Preferred Alternative 2025",
  "Data converted from Ft (stage NGVD29; C43RES) to meters; cfs (discharge; C43RESPUMPIN,C43RESPUMPOUT) to hm3/d",
  " "
)
readme_lines[[6]] <- c(
  "Modeling Sum Tab:",
  "DOY summary of modeling data, from Modeling Tab",
  " "
)
readme_lines[[7]] <- c(
  "Bathy Tab:",
  "Depth, Area and Volume relationship from LOSOM PA25 model run.",
  "Depth converted to depth from National Geodetic Vertical Datum of 1929 (NGVD29) measured in Feet",
  "Area (Ft2) and Volume (Ft3) were also converted to hm2 and hm3",
  " "
)
readme_lines[[8]] <- c(
  "Phytoplankton Tab:",
  "Phytoplankton species occurance within Lake Okeechobee and Caloosahatchee River canal (C34)",
  "Data from FDEP, see ./src/FDEP_BGASppData.R for spatial query and data cleaning",
  " "
)
readme_lines[[9]] <- c(
  "In Lake Tab:",
  "Time series data retrieved from SFWMD from locations",
  paste(LOK_sites,collapse=", "),
  paste("for parameters",paste(params$param,collapse=", ")),
  " "
)
readme_lines[[10]] <- c(
  "In Lake Sum Tab:",
  "DOY summary of spatially averaged data across Lake Okeechobee",
  " "
)

readme_txt <- unlist(readme_lines,use.names=FALSE)

writeData(wb, "README", readme_txt)

# start_notes_row <- nrow(readme_tbl) + 3
# writeData(wb, "README", data.frame(Notes = notes), startRow = start_notes_row,
#           startCol = 1, colNames = FALSE)
# END ---------------------------------------------------------------------
saveWorkbook(wb, paste0(oneDrive_loc,format(Sys.Date(),"%Y%m%d"),"_InputData2.xlsx"), overwrite = TRUE)

