
library(sf)
library(terra)
library(httr2)
library(jsonlite)
library(EVERSpatDat)

utm17 <- st_crs(26917)
wgs84 <- st_crs(4326)


link <- "https://geoweb.sfwmd.gov/agsext2/rest/services/MonitoringLocations/DBHYDRO_SiteStation/FeatureServer/4/query?outFields=*&where=1%3D1&f=geojson"
wmd.mon <- link|>
  st_read()|>
  st_transform(utm17)|>
  transform(
    START_DATE=date.fun(as.POSIXct(as.numeric(START_DATE)/1000,origin="1970-01-01",tz='EST')),
    END_DATE=date.fun(as.POSIXct(as.numeric(END_DATE)/1000,origin="1970-01-01",tz='EST'))
  )

LOK_monitoring <- subset(wmd.mon,SITE%in%c("L001","POLESOUT","FEBOUT","L005","L008","L004",
                                           "LZ40","PALMOUT","L006","L007","LZ30")& 
                           ACTIVITY_SUBTYPE == "Surface Water Grab"& STATUS == "Active")


# error with link
# link <-  "https://gis.myfwc.com/hosting/rest/services/Open_Data/Florida_Shoreline_1to40000_Scale_Polygon/MapServer/3/query?outFields=*&where=1%3D1&f=geojson";#1:40000 scale
# shore_all <- link|>
#   st_read()|>
#   st_transform(utm17)

data("FWCShore_clip")
shore_all <- FWCShore_clip

link  <-  "https://geoweb.sfwmd.gov/agsext1/rest/services/WaterManagementSystem/All_Structures/FeatureServer/4/query?outFields=*&where=1%3D1&f=geojson"
wmd.struct <- link|>
  st_read()|>
  st_transform(utm17)

aoi_pts <- data.frame(X = c(-81.957262839762, -80.3705440184316, 
                            -80.3713022860419, -81.954229377246),
                      Y = c(26.6092902875045, 26.6145559251753, 
                            27.2860537224252, 27.2833841053491))|>
  st_as_sf(coords = c("X","Y"),crs = wgs84)

aoi <- aoi_pts|>
  st_combine() |>
  st_cast("POLYGON")

##
C43_res <- subset(SFWMD_Projects,PROJ_COMP_NAME=="Caloosahatchee River(C-43) West Basin Storage Reservoir")

AOI_gen <- subset(wmd.struct,NAME%in%c("S308","S65E","S2","S79",
                                       "S470","S479","S476"))


## Waterbodies data
base_url <- paste0(
  "https://geoweb.sfwmd.gov/agsext1/rest/services/",
  "WaterManagementSystem/Waterbodies/FeatureServer/2/query"
)

# Supplied extent, in EPSG:2881
aoi <- st_transform(aoi,utm17)|>
  st_buffer(20e3)|>
  st_transform(st_crs(2881))

bbox <- st_bbox(aoi)
bbox_string <- paste(bbox, collapse = ",")

# WATERBODYTYPE is numeric.
# Example: query lakes only
# waterbody_where <- "WATERBODYTYPE = 2"; # for specific field
# waterbody_where <- "1=1" # for all waterbodytypes 
waterbody_where <- "WATERBODYTYPE IN (2, 3, 7)"; # specific waterbodies

waterbody_types <- c(
  "Canal Segment"  = 1,
  "Lake"           = 2,
  "Marsh"          = 3,
  "Estuary"        = 4,
  "Lagoon / Bay"   = 5,
  "Stream / River" = 7
)

id_response <- request(base_url) |>
  req_body_form(
    where          = waterbody_where,
    geometry       = bbox_string,
    geometryType   = "esriGeometryEnvelope",
    inSR           = "2881",
    spatialRel     = "esriSpatialRelIntersects",
    returnGeometry = "false",
    returnIdsOnly  = "true",
    f              = "json"
  ) |>
  req_perform() |>
  resp_body_json(simplifyVector = TRUE)

if (!is.null(id_response$error)) {stop(id_response$error$message)}
object_ids <- id_response$objectIds
length(object_ids)

if (length(object_ids) == 0) {stop("No matching waterbodies were found in the supplied extent.")}
batch_size <- 5000

id_batches <- split(object_ids, ceiling(seq_along(object_ids) / batch_size))
length(id_batches)
get_waterbody_batch <- function(ids) {
  
  response <- request(base_url) |>
    req_body_form(
      objectIds     = paste(ids, collapse = ","),
      outFields     = "*",
      returnGeometry = "true",
      outSR          = "4326",
      f              = "geojson"
    ) |>
    req_perform()
  
  temp_geojson <- tempfile(fileext = ".geojson")
  
  writeBin(
    resp_body_raw(response),
    temp_geojson
  )
  
  result <- st_read(
    temp_geojson,
    quiet = TRUE
  )
  
  unlink(temp_geojson)
  
  result
}

waterbody_parts <- lapply(
  seq_along(id_batches),
  function(i) {
    message(
      "Downloading batch ",
      i,
      " of ",
      length(id_batches)
    )
    
    get_waterbody_batch(id_batches[[i]])
  }
)

waterbodies_all <- do.call(rbind, waterbody_parts)

waterbodies_all <- st_transform(
  waterbodies_all,
  utm17
)



# Map ---------------------------------------------------------------------
library(USAboundaries)
SW.US <- c("Florida","Georgia","Alabama","South Carolina")
FL.shp <- us_states(resolution ="low",states=SW.US)|>
  st_transform(utm17)

AOI.poly <- raster::extent(st_bbox(st_buffer(AOI_gen,10e3)))|>
  as("SpatialPolygons")|>
  st_as_sf()
st_crs(AOI.poly) = utm17

inset_fig <- function(parent, xleft, xright, ybottom, ytop) {
  c(
    parent[1] + xleft   * diff(parent[1:2]),
    parent[1] + xright  * diff(parent[1:2]),
    parent[3] + ybottom * diff(parent[3:4]),
    parent[3] + ytop    * diff(parent[3:4])
  )
}


par(oma=c(0.25,0.25,0.25,0.25),mar=c(0,0,0,0),xpd=F)

## project feature map
bbox.lims <- st_bbox(st_buffer(AOI_gen,5e3))
plot(st_geometry(shore_all),col="cornsilk",border="grey",bg="lightblue",ylim=bbox.lims[c(2,4)],xlim=bbox.lims[c(1,3)],lwd=0.1)
plot(st_geometry(subset(waterbodies_all,WATERBODYTYPE==3)),col=adjustcolor("darkolivegreen4",0.25),border=NA,add=T)
plot(st_geometry(subset(waterbodies_all,WATERBODYTYPE==2&NAME!="LAKE OKEECHOBEE")),col="lightblue",border=NA,add=T)
plot(st_geometry(subset(waterbodies_all,WATERBODYTYPE==7)),col="lightblue",border="lightblue3",add=T)
plot(st_geometry(eaa),col="lightgoldenrod1",border="forestgreen",add=T)
plot(st_geometry(C43_res),add=T,col="indianred1")
plot(st_geometry(LOK),add=T,col="lightblue",border=NA)
plot(st_geometry(canals),add=T,col="dodgerblue2",lwd=1.25)
plot(st_geometry(LOK_monitoring),add = TRUE,pch=21,bg = "springgreen2",cex = 1.25, lwd = 0.5)
plot(st_geometry(subset(wmd.struct,NAME%in%c("S79","S78","S77",'S308',"S65E","S2","S3","S4",'C10A','S72',
                                             "S71","C10",'S352',"S135","S191","S193","S127",
                                             "S129",'S131','C5',"C5A",'S310',
                                             "S5A","S6","S7","S8","S79","S80","S155","CWPB2S",
                                             "S470","S479","S476"))),
     add=T,pch=21,bg="grey50",cex=1.25,lwd=0.01)
plot(st_geometry(sfwmd_bound),add=T,border="grey",lwd=1.25)
box(lwd=1)
mapmisc::scaleBar(LOK,"bottomright",bty="n",cex=1,outer=F)
st_txt(subset(wmd.struct,NAME=="S78"),"Caloosahatchee River",font=2,cex=0.8,pos = 2, offset = 2)
st_txt(C43_res,"C43 Reservoir",font=2,cex=0.8,offset=0.75,pos=1)
st_txt(st_centroid(LOK),"Lake\nOkeechobee",font=2,cex=0.8)
st_txt(subset(wmd.struct,NAME%in%c("S79","S78")),subset(wmd.struct,NAME%in%c("S79","S78"))$NAME,font=2,cex=0.8,pos = 1)

fig_B <- par("fig")
fig_B_inset <- inset_fig(
  parent  = fig_B,
  xleft   = 0.01,
  xright  = 0.30,
  ybottom = 0.60,
  ytop    = 0.99
)
par(fig = fig_B_inset,new = TRUE, mar = c(0, 0, 0, 0),xpd = FALSE)

bbox.lims <- st_bbox(sfwmd_bound)
plot(st_geometry(FL.shp),ylim=bbox.lims[c(2,4)],xlim=bbox.lims[c(1,3)],col="grey65",border="white",lwd=0.2,xpd=F)
plot(st_geometry(sfwmd_bound),add=T,col=adjustcolor("grey85",0.5),border=F)
plot(st_geometry(LOK),add=T,border=NA,col="lightblue")
plot(st_geometry(canals),add=T,col="lightsteelblue3",lwd=0.1)
plot(st_geometry(AOI.poly),add=T,border=adjustcolor("red",0.5),lwd=2,lty=1)
box(lwd=1)

legend("topleft", inset = c(0.01,1.025),
       legend=c("C43 Reservoir",
                "Everglades Agricultural Area",
                "Major Water Control Structures",
                "Major Canals","In-Lake Water Quality Sampling"),
       pch=c(22,22,21,NA,21),pt.bg=c("indianred1","lightgoldenrod1","grey",NA,"springgreen2"),
       lty=c(0,0,0,1,0),lwd=c(0.5,0.5,0.5,2,0.5),col=c(rep("black",3),"dodgerblue2","black"),
       pt.cex=1.5,ncol=1,cex=0.8,bty="o",y.intersp=1,x.intersp=0.75,xpd=NA,xjust=0.5,yjust=0,
       bg = "white")
