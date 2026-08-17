### Created: November 2018
### Edited: July 2019
### Annotated: November 2023
### extracts and combines logger data downloaded with Thermodataviewer TD

###################################
# Load packages and corresponding libraries 
library(lubridate)
library(dplyr)
library(tidyr)
library("forecast") # I hope this package still exists (#https://cran.r-project.org/web/packages/forecast/index.html). Alternatively, may you wanna use a different one for imputing of the missing values.
#You could impute missing values with a principal component analysis using the missMDA package, if forecast is not available

###set directory to folder, where you have all csv-data from the loggers named "site_logger.csv"
### no other csv-file should be in that folder!!!
#setwd("C:\\Users\\maria\\...\\FOLDERWITHLOGGERDATA")
setwd("C:\\Users\\f0081kw\\Dropbox (Personal)\\ARCHIVE-GENERAL\\GRFP\\GROW\\Wattkast ms\\Data for Jessie November 2023\\Lascars_2019_2021")

# You may need to change a bit the code bellow since the files that have 2021 in their file name contain 
# recordings for 2 years from September 2019 to September 2021 (many of them stopped recording earlier then September 2021, since the battery is not supposed to work that long, damn corona :( )
# You can run the code below first and then see where you need to make adjustments


#Code I used to go through the list of files containing recordings of temperature and making them into a data frame that I can process: remove first 2 days and last week of recordings, calculate averages, etc.

######################################################
#import files in a list of a different data frame
######################################################
temp <- list.files(pattern="*.txt")
myData <- NULL
myData <- lapply(temp, function(x) {
  tryCatch(
    read.csv(x, 
             header = FALSE, dec=".", sep = "," , skip=1,
             colClasses=c("numeric","character","numeric","numeric","numeric","NULL"),
             col.names=c('ID','Time','Celsius','Humidity','Dew Point',"NULL")) %>% mutate(Time = ymd_hms(Time)),
    error=function(e) {message(e)
      return(NULL)},
    warning=function(w) {message(w)})
})
#have a look at structure of data
str(myData)
# have a look at first element in the list
head(month(myData[[3]]["Time"][[1]][1]))

#############################
#add Tree ID to each site
############################ 
IDsite<-lapply(seq(myData), function(i){
  as.character(data.frame(strsplit(temp[i], "_"))[1,])
})

IDlogger<-lapply(seq(myData), function(i){
  substr(as.character(data.frame(strsplit(temp[i], "_"))[2,]),1,6)
})

###############
#save data into one dataset
myData2<-mapply(cbind, IDsite, IDlogger, myData, SIMPLIFY=F)
head(myData2[[7]]["Time"])
############################

###############################
#selecting the most important columns: IDsite (treeID), year, Datetime, temp, hum
myData3<-lapply(myData2, function(x) subset(x,select=c(1,2,4,5,6)))

#rename columns
name.myDataTemp<-c("IDsite","logger", "Datetime","temp", "hum")
myData4<- lapply(seq(myData3), function(i) {
  y<- data.frame(myData3[[i]])
  names(y) <- c(name.myDataTemp)
  return(y)
})
head(myData4[[1]])

#make list flat / make dataframe
myDataDF<-as.data.frame(do.call(rbind.data.frame, myData4))
data_main <- as_tibble(myDataDF)

## JM SKIPPING
# #Here change to the relevant years (e.g., 2019, 2020 and 2021)
# Year <- rep(2014:2018,each=12)[5:57]
# Month <- c(rep(5:12),rep(1:12),rep(1:12),rep(1:12),rep(1:9))
# 
# obs_years <- NULL
# for (IDsite in unique(data_main$IDsite)) {
#   obs_years <- obs_years %>% bind_rows(tibble(IDsite,Year,Month))
# }

# unwrap Datetime into Year and Month columns
data_main <- data_main %>% mutate(Month = month(Datetime), Year = year(Datetime), Day = day(Datetime), Hour = hour(Datetime), DOY = yday(Datetime))

## JM start
# remove dates before loggers were placed in the field (23 Sept 2018 for 2019 loggers, 23 Sept 2019 for 2021 loggers).
# Because only concerned with 1 Jan - 1 Jun dates, just get rid of anything before 1 Jan 2019 for 2019 loggers
# and anything before 1 Jan 2020 for 2021 loggers.
data_main <- data_main %>% filter((logger == 2019 & Year >= 2019) | (logger == 2021 & Year >= 2020))

# Remove 2021 logger data for tree 185 -- shows unreasonable temps across entire recording period
data_main <- data_main[-which(data_main$logger == 2021 & data_main$IDsite == 185),]

#separating into 1 Jan - 1 Jun per year of spring phenology data (2019 and 2020)
data_main2 <- data_main %>% filter(Year > 2018 & Year < 2021 & Month < 6)

data_main3 <- data_main2 %>% group_by(IDsite, Datetime, Year, Month, Day, Hour, DOY) %>% summarise(avg_temp = mean(temp))

data_main3 <- data_main3 %>% mutate(Tx_Tbase = ifelse(avg_temp - 5 > 0, avg_temp - 5, 0))
data_main3 <- data_main3 %>% group_by(Year, IDsite) %>% mutate(cum_GDH = cumsum(Tx_Tbase))

data_main3 <- data_main3 %>% group_by(Year, IDsite) %>% mutate(n = n())
data_main3 <- data_main3 %>% filter((Year == 2019 & n == 3624) | (Year == 2020 & n == 3648))

data_main3 <- data_main3 %>% mutate(cum_GDD = cum_GDH/24)

setwd("C:\\Users\\f0081kw\\Dropbox (Personal)\\ARCHIVE-GENERAL\\GRFP\\GROW\\Wattkast ms\\Wattkast-phenology\\raw-data")
write.csv(data_main3, file = "Lascars-GDD.csv")

with(as.data.frame(data_main), table(IDsite, Year, Month))

data_main <- as_tibble(myDataDF)
# unwrap Datetime into Year and Month columns
data_main <- data_main %>% mutate(Month = month(Datetime), Year = year(Datetime), Day = day(Datetime), Hour = hour(Datetime), DOY = yday(Datetime))

# Remove 2021 logger data for tree 185 -- shows unreasonable temps across entire recording period
data_main <- data_main[-which(data_main$IDsite == 185),]
data_main <- data_main[-which(data_main$Year == 2018),]



# This one
data_aut <- data_main %>% filter(logger == 2021 & Year == 2020 & DOY >= 205 & DOY <= 295)
data_aut2 <- data_aut %>% group_by(Year, IDsite) %>% summarise(mean_temp = mean(temp), n = n())
