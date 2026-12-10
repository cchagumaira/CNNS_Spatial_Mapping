###########################################################################
###########################################################################
#
#  R script for exploratory analysis, variogram estimation and validation
#  and kriging of serum retinol - with temperature, rainfall and elevation
#  as proposed fixed effects in three Inidan states, Bihar, Chhatisgah and Jhakarnd. 
#
###########################################################################
###########################################################################


library(readxl)
library(psych)
library(geodist)
library(gdata)
library(mapdata) 
library(sp)
library(geoR)
library(survey)
library(dplyr)
library(plotrix)
library(raster)



source("functions/CEPHaStat_3.2.R")
source("functions/alpha_investment_function.R")

#  Note  function commands at the bottom of this script must be
#  run before the analyses are attempted

#  Note  that the script uses data from the Comprehensive National Nutrition Survey (CNNS) 2016-18, 
#  owned by the Ministry of Health and Family Welfare (MoHFW), Government of India (https://mohfw.gov.in),
#  UNICEF India (https://www.unicef.org/india) and the Population Council (https://www.popcouncil.org). 
#  The authors were granted access for research purposes and are not permitted to redistribute the dataset.


###########################################################################
###########################################################################

# read in the survey data

#data<-read_excel("CNNS 0-4 Yrs.xls") # pre-school children-- 0-4 years
# data<-read_excel("CNNS 5-9 Yrs.xls")# school aged children-- 5-9 years

data<-read_excel("data/CNNS 10-19 Yrs.xls") # adolescents -- 10-19 years

# load the PSU coordinates

loc.df<- read_excel("data/Coordinates for the CNNS 3DIST PSU OCTOBER 2024.xlsx") 

#########################################
### cleaning and sorting the survey data

names(data)
head(data)

data$int_date <- as.Date(paste(data$Interview_year, data$Interview_month,
                               data$Interview_day, sep = "-"))

# subset the data to remain with relevant columns

names(data)
data.df<-data[c(1,2,3,4,5,7,116,120,91,96, 11)]
names(data.df)
head(data.df)

#  First, replace all occurrences of 9998 with NA in the entire data frame

data.df[data.df == 9998] <- NA

# change column names

names(data.df)[c(1:11)]<-c("unique_id","state", "urbanity","psuno","psu_state","hhid",
                          "state.bio.weight","national.survey.wght","crp","retinol_g", "sex")
names(data.df)

# change variable names for states 

data.df$state<-factor(data.df$state,
                      level = c("Andhra Pradesh (28)", "Arunachal Pradesh (12)", "Assam (18)",
                                "Bihar (10)","Chhattisgarh (22)","Goa (30)", "Gujarat (24)",
                                "Haryana (6)","Himachal Pradesh (2)","Jammu and Kashmir (1)",
                                "Jharkhand (20)","Karnataka (29)","Kerala (32)",
                                "Madhya Pradesh (23)","Maharashtra (27)","Manipur (14)",
                                "Meghalaya (17)","Mizoram (15)","Nagaland (13)",
                                "NCT of Delhi (7)","Odisha (21)","Punjab (3)",
                                "Rajasthan (8)","Sikkim (11)","Tamil Nadu (33)",
                                "Telangana (99)","Tripura (16)", "Uttar Pradesh (9)",
                                "Uttarakhand (5)","West Bengal (19)"),
                      labels = c("Andhra Pradesh", "Arunachal Pradesh", "Assam",
                                 "Bihar","Chhattisgarh","Goa", "Gujarat",
                                 "Haryana","Himachal Pradesh","Jammu and Kashmir",
                                 "Jharkhand","Karnataka","Kerala",
                                 "Madhya Pradesh","Maharashtra","Manipur",
                                 "Meghalaya","Mizoram","Nagaland",
                                 "NCT of Delhi","Odisha","Punjab",
                                 "Rajasthan","Sikkim","Tamil Nadu",
                                 "Telangana","Tripura", "Uttar Pradesh",
                                 "Uttarakhand","West Bengal"))

head(data.df)

##############################################################################################
##############################################################################################
# the PSU location file

head(loc.df)
names(loc.df)

psu.locs<-loc.df[c(15:16,1,2,3,5,17:41)]
names(psu.locs)
head(psu.locs)

# change column names

names(psu.locs)[c(3:6)]<-c("psuno","psu_state", "state", "urbanity")


# change variable names for states 


psu.locs$state<-factor(psu.locs$state,
                       level = c("BIHAR","CHATTISGARH","JHARKHAND"),
                       labels = c("Bihar","Chhattisgarh","Jharkhand"))

psu.locs$urbanity<-factor(psu.locs$urbanity,
                          levels=c("Rural", "Urban"),
                          labels=c("rural","urban"))


############################################################################################
# Rename the covariates 

#####################################################
# The MERIT DEM was developed by removing multiple error components (absolute bias, stripe noise, speckle noise, 
# and tree height bias) from the existing spaceborne DEMs (SRTM3 v2.1 and AW3D-30m v1).

names(psu.locs)[c(7)]<-"DEM"

#################################################################
# CHIRTSmax is a global 2-m maximum temperature (Tmax) product that directly combines satellite and 
# station-based estimates of Tmax to produce routinely updated data to support the monitoring of 
# temperature extremes (from January to December 2016).

names(psu.locs)[c(8:19)]<-c("Tmax_Jan", "Tmax_Feb","Tmax_Mar","Tmax_Apr",  
                            "Tmax_May","Tmax_Jun","Tmax_Jul","Tmax_Aug",  
                            "Tmax_Sept","Tmax_Oct","Tmax_Nov","Tmax_Dec")

  
###########################################################################
# CHIRPS: Rainfall Estimates from Rain Gauge and Satellite Observations
# chirps_v2_0_2016 - total monthly rainfall (from January to December 2016)

names(psu.locs)[c(20:31)]<-c("chirps_Jan", "chirps_Feb","chirps_Mar","chirps_Apr",
                             "chirps_May", "chirps_June","chirps_Jul","chirps_Aug",
                             "chirps_Sep", "chirps_Oct","chirps_Nov","chirps_Dec")

head(psu.locs)

# remove values below 0
# cols<-c("chirps_Jan", "chirps_Feb","chirps_Mar","chirps_Apr",
#         "chirps_May", "chirps_June","chirps_Jul","chirps_Aug",
#         "chirps_Sep", "chirps_Oct","chirps_Nov","chirps_Dec")

# psu.locs[cols] <- apply(psu.locs[cols], 2, function(x) ifelse(x < 0, 0, x))



##############################################################################################
# Adjustments and corrections
##############################################################################################
#
# only keep observations with biomarkers

data.df<-data.df[which(!is.na(data.df$retinol_g)),]

data.df$retinol_g<-ifelse(data.df$retinol_g=='Less than 16.8',16.8,data.df$retinol_g)
data.df$retinol_g<-ifelse(data.df$retinol_g=='Less than 7.1',7.1,data.df$retinol_g)
data.df$retinol_g<-ifelse(data.df$retinol_g=='Greater than 205.1',205.1,data.df$retinol_g)


data.df$retinol_g<-as.numeric(data.df$retinol_g)

data.df<-data.df[which(!is.na(data.df$retinol_g)),]


#change unit for Vit A (serum retinol in microg/dL -> we want micromol/L)

data.df$retinol<-(data.df$retinol_g/286.5)*10

#remove implausible values

data.df$retinol<-ifelse(data.df$retinol>20,NA,data.df$retinol)
head(data.df)

#summary statistics

summa(data.df$retinol)

plotname<-expression("Serum retinol /" ~mu ~mol~L^{-1})
summaplot(data.df$retinol, plotname) 

###################################################
###########################################################################
# Select data from relevant states
# Bihar, Jharkhand and Chhattisgarh

# Filter the data by selected state

nrow(data.df)

df1 <- subset(data.df, state == "Bihar")
df2 <- subset(data.df, state== "Chhattisgarh")
df3 <- subset(data.df, state == "Jharkhand")

data_in.df<-rbind(df1,df2,df3)

nrow(data_in.df)

data_in.df <- droplevels(subset(data_in.df, !is.na(data_in.df$retinol)))
data_in.df$state <- as.factor(data_in.df$state)

head(data_in.df)

data_in.df$crp_num<-ifelse(data_in.df$crp=='Less than 3.3',3.3, ifelse(data_in.df$crp=='Less than 3.2',3.2, ifelse(data_in.df$crp=='Less than 3.1',3.1,data_in.df$crp)))

data_in.df$crp_num<-as.numeric(data_in.df$crp_num) 

# remove crp greater than 5

data_in.df <- data_in.df[ is.na(data_in.df$crp_num) | data_in.df$crp_num < 5, ]

str(data_in.df)

#  Obtain summary statistics for vitamin A by state - not weighted

summary(data_in.df$retinol)

tapply(data_in.df$retinol,data_in.df$state,summary)

tapply(data_in.df$retinol,data_in.df$state,summa)

# # Create a column for vitamin A deficiency- values below 0.7 per child, where 1 is present and 0 otherwise. 
# 
# data_in.df$VAD<- NA
# data_in.df$VAD[which(data_in.df$retinol >= 0.7)]<- "0"
# data_in.df$VAD[which(data_in.df$retinol < 0.7)]<- "1"
# 
# str(data_in.df)
# data_in.df$VAD<-as.numeric(data_in.df$VAD)
# 
# head(data_in.df)
# 
# table(data_in.df$VAD, data_in.df$state)
# 
# # export csv for proportions of VAD 
# 
# prop<-data_in.df %>% dplyr::group_by(state, psu_state,psuno) %>%
#   dplyr::summarise(VAD_count = dplyr::n(),
#                    VAD_case = sum(VAD,na.rm = T),
#                    VAD_prop = (sum(VAD,na.rm = T)/dplyr::n()))
# 
# # add coordinates
# head(prop)
# prop.df<- merge(x=psu.locs,y=prop, 
#            by=c("psu_state","state","psuno"), all.x=TRUE)
# 
# head(prop.df)
# 
# prop.df$prop<-NA
# 
# prop.df
# # VAD > 20% 
# prop.df$prop[which(prop.df$VAD_prop > 0.2)]<-"true"
# prop.df$prop[which(prop.df$VAD_prop <= 0.2)]<-"false"
# 
# prop.exp<-prop.df[,c("psu_state","state","psuno","Latitude","Longitude","urbanity","VAD_prop","prop")]
# 
# write.csv(prop.exp, "data/proportions.csv")

#  Obtain summary statistics for vitamin A by state - weighted (table 2)

### need to apply survey design

##keep only observations with weights

data_in.df<-data_in.df[which(!is.na(data_in.df$state.bio.weight)),]
survey_design <-svydesign(id= data_in.df$psu_state, strata=data_in.df$state, weights=data_in.df$state.bio.weight, data = data_in.df, nest=TRUE)


# Table 2: Serum retinol concentration and prevalence of deficiency by state 

# all states
a <- svymean(~retinol, survey_design, na.rm = TRUE)
a 
confint(a)

# By state

a0<-svyby(data_in.df$retinol, ~state, survey_design, svymean)
a0
confint(a0)

# By Sex 

a1<-svyby(data_in.df$retinol, ~state, survey_design, svymean)
a1
confint(a1)








###VAD 

a2<-svyby(~VAD, ~state, survey_design, svyciprop, vartype="ci")

a5<- svyciprop(~VAD, survey_design, vartype='ci')


##################
# VAD by sex
N<-data_in.df |>group_by(sex) |>dplyr::summarize(n = n()) # number of children 
a5<-svyby(~VAD, ~sex, CNNS_design_state, svyciprop, vartype="ci")
a5<-as.data.frame(a5)

a5


a5$VAD<-a5$VAD*100
a5$ci_l<-a5$ci_l*100
a5$ci_u<-a5$ci_u*100

a5

# differences by sex

model<-svyglm(VAD~sex, design=CNNS_design_state)
summary(model)

regTermTest(model,~sex)
vcov(model)

##################









###### Figure S1

plotname<-expression("Serum retinol /" ~mu ~mol~L^{-1})
summaplot(data_in.df$retinol, plotname)  #  Figure S1 - W756 H396



######################################################################################################
# Next step, I want create a dataframe based on psu location file with the following variables
# (i) mean retinol per psu and (ii) proportion of VAD
# I will need to use survey weights for this part of the code 

CNNS_design_state<-svydesign(id= data_in.df$psu_state, 
                             strata=data_in.df$state, 
                             weights = data_in.df$national.survey.wght, 
                             survey.lonely.psu="adjust",
                             data=data_in.df, 
                             na.rm=TRUE,
                             nest=TRUE)

svymean(data_in.df$retinol, CNNS_design_state, na.rm=TRUE)

mean(data_in.df$retinol, na.rm=TRUE)

####################################################################
# Table 1 Descriptive statistics for the sampled population
# 
# medians for each state & confidence intervals
svyby(~retinol, ~state, CNNS_design_state,svyquantile,quantiles = 0.5, vartype="ci")

svyquantile(~retinol, CNNS_design_state, quantiles = 0.5)

# VAD for each state & confidence intervals

svyby(~VAD, ~state, CNNS_design_state, svyciprop, vartype="ci")

svyciprop(~VAD, CNNS_design_state, quantiles = 0.5)

# add the retinol mean per psu 

psu.data<-svyby(~retinol, ~psu_state+state+psuno, CNNS_design_state, svymean)

head(psu.data)
nrow(psu.data)

# now add the mean data to the PSU location file. 

df<- merge(x=psu.locs,y=psu.data, 
           by=c("psu_state","state","psuno"), all.x=TRUE)


names(df)
####################################################################################################################
####################################################################################################################

df<-df[complete.cases(df),]


# df$VAD<- NA
# df$VAD[which(df$retinol >= 0.7)]<- "0"
# df$VAD[which(df$retinol < 0.7)]<- "1"

# write.csv(df, "psu.locs.csv")

Long<-df$Longitude
Lat<-df$Latitude
z<-log(df$retinol)
N<-nrow(df)

# visualize the data

xy<-data.frame(cbind(Long,Lat))
names(xy)<-c("LONG","LAT")
coordinates(xy)<-~LONG+LAT
proj4string(xy)<-CRS("+proj=longlat +datum=WGS84")

# par(mfrow = c(1, 1)) 
plot(xy,pch=16,cex=0.1,col="red")


#################

# Produce a classified post-plot of the data with the bottom
# quantile in blue, the next in green, the next in yellow and
# the top in red.
#

quantiles<-as.character(cut(z,quantile(z,
                                       c(0,0.25,0.5,0.75,1), na.rm=TRUE),include.lowest=T,
                            label=c("blue","green","yellow","red")))


# Classified post-plot

plotname<-expression("Log Serum retinol /" ~mu ~mol~L^{-1})

# par(mfrow = c(1, 1)) 

options(scipen=5)
plot(Long,Lat,pch=16,col=quantiles,asp=1,
     xlab="Longitude",ylab="Latitude",cex=0.5)

# Exploratory plots to show E-W or N-S trends

par(mfrow=c(1,2))
par(mar=c(5,5,3,3))
plot(Long,(z),pch=16,cex=0.8,
     xlab="Longitude",ylab=plotname)

plot(Lat,(z),pch=16,cex=0.8,
     xlab="Latitude",ylab=plotname)


######################################################################################################################
#  Exploratory study of empirical variogram
##################################################################################################################
#######################################################################

#  Make a variogram cloud
N<-nrow(df)
NP<-0.5*N*(N-1)


lag<-vector("numeric",NP)
vclo<-vector("numeric",NP)
bear<-vector("numeric",NP)

ico=0

M<-geodist(cbind(Long,Lat),measure="geodesic")/1000 # citation("geodist")
lag<-lowerTriangle(M)
vclo<-dist(z,diag=F,upper=F)


lagbins<-cut(lag,seq(0,350,35),labels=seq(5,350,35))   # 10-km bins

lag2<-lag[!is.na(lagbins)]
vclo2<-vclo[!is.na(lagbins)]
lagbins<-factor(lagbins[!is.na(lagbins)])
nlags<-nlevels(lagbins)

####################################################

# Form estimates of the variogram

# Matrices in which to keep, for the lag bins in lagbins:

#  i. semiv - variogram estimates, fifth column is isotropic Matheron, columns
#  1 to 4 are directional (Matheron estimator), columns 6 and 7 are isotropic
#  estimates with Cressie-Hawkins and Dowd estimators respectively.
#
#  ii. npair and varlags - respectively the number of lag pairs per bin, and the mean
#	lag distance.  Columns 1 to 4 are directional (as in semiv) and 5 is isotropic.

semiv<-matrix(nrow=nlags,ncol=7)
npair<-matrix(nrow=nlags,ncol=5)
varlags<-matrix(nrow=nlags,ncol=5)


colnames(semiv)<-c("N-S,Ma","NE-SW,Ma","W-E,Ma","SE-NW,Ma","iso-Ma","iso-CH","iso-Do")
colnames(varlags)<-c("N-S","NE-SW","W-E","SE-NW","iso")
colnames(npair)<-c("N-S","NE-SW","W-E","SE-NW","iso")


varlags[,5]<-as.numeric(by(lag2, lagbins, mean))
npair[,5]<-as.numeric(by(lag2, lagbins, sum))/as.numeric(by(lag2, lagbins, mean))

#
# estimator
#
#  Matheron
semiv[,5]<-0.5*(as.numeric(by((vclo2)^2, lagbins, mean)))

# CH
semiv[,6]<-(as.numeric(by((sqrt(abs(vclo2))), lagbins, mean)))^4
semiv[,6]<-0.5*semiv[,6]/(0.457+0.459/npair[,5]+0.045/npair[,5]^2)

# Do

vclo2d<-c(vclo2,-vclo2)
lagbinsd<-c(lagbins,lagbins)

semiv[,7]<-0.5*(as.numeric(by(vclo2d, lagbinsd, mad)))^2

####################################################

#  Now plot the variograms
# par(mfrow=c(1,1))


maxv<-max(semiv[,5:7])
minv<-min(semiv[,5:7])

plot(varlags[,5],semiv[,5],ylim=c(0,maxv),xlab="Distance /km",ylab="Variance",pch=16)
points(varlags[,5],semiv[,6],pch=1)
points(varlags[,5],semiv[,7],pch=17)

locsv<-minv*c(0.6,0.4,0.2)
points(60,locsv[1],pch=16)
points(60,locsv[2],pch=1)
points(60,locsv[3],pch=17)

text(65,locsv[1],"Matheron",pos=4)
text(65,locsv[2],"Cressie-Hawkins",pos=4)
text(65,locsv[3],"Dowd",pos=4)


####  Fit exponential variogram functions to each set of estimates

# Reasonable initial estimates of the parameters must be entered below

co<-0.05
c1<-0.12
a<-65

maxl<-max(varlags[,5])*1.1
par(mfrow=c(2,2))

# Matheron's estimator


h<-varlags[,5]
sv<-semiv[,5]
npa<-npair[,5]
kap<-0.5

oo<-optim(c(co,c1,a),wls
          ,method="L-BFGS-B",
          lower=c(0.0,0.0,0),
          upper=c(1000000,1000000,5000))
Ahat<-length(h)*log(oo$value)+6

ooMa<-oo

oon<-optim(c(120),wlsnugg
           ,method="L-BFGS-B",
           lower=c(0.0),
           upper=c(1000000))

Ahatn<-length(h)*log(oon$value)+2

plot(varlags[,5],semiv[,5],ylim=c(0,maxv),xlim=c(0,maxl),xlab="Distance /km",ylab="Variance",pch=16)
#lines(seq(0,200),rep(oon$par[1],201))
lines(seq(0,maxl,0.1),oo$par[1]+oo$par[2]*(1-exp(-seq(0,maxl,0.1)/oo$par[3])))

mtext("a). Matheron",3,adj=0,line=0.5)

# Cressie's and Hawkins's estimator  CH

h<-varlags[,5]
sv<-semiv[,6]
npa<-npair[,5]
kap<-0.5

oo<-optim(c(co,c1,a),wls
          ,method="L-BFGS-B",
          lower=c(0.0,0.0,0),
          upper=c(1000000,1000000,5000))
ooCH<-oo
Ahat<-length(h)*log(oo$value)+6

oon<-optim(c(120),wlsnugg
           ,method="L-BFGS-B",
           lower=c(0.0),
           upper=c(1000000))

Ahatn<-length(h)*log(oon$value)+2


plot(varlags[,5],semiv[,6],ylim=c(0,maxv),xlim=c(0,maxl),xlab="Distance /km",ylab="Variance",pch=16)
lines(seq(0,maxl,0.1),oo$par[1]+oo$par[2]*(1-exp(-seq(0,maxl,0.1)/oo$par[3])))
mtext("b). Cressie-Hawkins",3,adj=0,line=0.5)


# Dowd's estimator Do


h<-varlags[,5]
sv<-semiv[,7]
npa<-npair[,5]
kap<-0.5

oo<-optim(c(co,c1,a),wls
          ,method="L-BFGS-B",
          lower=c(0.0,0.0,0),
          upper=c(1000000,1000000,5000))
ooDo<-oo
Ahat<-length(h)*log(oo$value)+6

oon<-optim(c(120),wlsnugg
           ,method="L-BFGS-B",
           lower=c(0.0),
           upper=c(1000000))

Ahatn<-length(h)*log(oon$value)+2

plot(varlags[,5],semiv[,7],ylim=c(0,maxv),xlim=c(0,maxl),xlab="Distance /km",ylab="Variance",pch=16)
lines(seq(0,maxl,0.1),oo$par[1]+oo$par[2]*(1-exp(-seq(0,maxl,0.1)/oo$par[3])))
mtext("c). Dowd",3,adj=0,line=0.5)


#
#  Cross-validation, performed on a subset of the data 
#
#  An exploratory plot of prediction errors is produced for each variogram
#  Validation outputs are saved in arrays kvopMA, kvopCH and kvopDo for the
#  estimators of Matheron, Cressie & Hawkins and Dowd respectively.
#

Nv<-nrow(df) # no need to subset


kvop<-matrix(nrow=Nv,ncol=5)


Nr<-Nv-1

# Make random sample without replacement

sam<-sample(1:N,Nv,replace=F)
#
# Subsample data
Long_s<-Long[sam]
Lat_s<-Lat[sam]
z_s<-(z[sam])

#
# Compute distance matrix for subsample

DM<-geodist(cbind(Long_s,Lat_s),measure="geodesic")/1000

#
#Select parameter set to validate

ooX<-ooMa  # Matheron

# variogram matrix

Gam<-ooX$par[1]+ooX$par[2]*(1-matern(DM,ooX$par[3],0.5))
diag(Gam)<-0

for (i in 1:Nv){
  
  print(i)
  
  A<-Gam[-i,-i]
  A<-cbind(A,rep(1,Nr))
  A<-rbind(A,c(rep(1,Nr),0))
  
  z_0<-z_s[i]
  z_n<-z_s[-i]
  
  b<-c(Gam[i,-i],1)
  
  lam<-solve(A)%*%b
  Zhat<-sum(z_n*lam[1:Nr])
  err<-z_0-Zhat
  kv<-t(b)%*%lam
  theta<-(err^2)/kv
  
  kvop[i,]<-c(z_0,Zhat,err,kv,theta)
}

dev.new()
summaplot(kvop[,3],"Kriging error")
kvopMa<-kvop


#Select parameter set to validate

ooX<-ooCH

# variogram matrix

Gam<-ooX$par[1]+ooX$par[2]*(1-matern(DM,ooX$par[3],0.5))
diag(Gam)<-0

for (i in 1:Nv){
  
  print(i)
  
  A<-Gam[-i,-i]
  A<-cbind(A,rep(1,Nr))
  A<-rbind(A,c(rep(1,Nr),0))
  
  z_0<-z_s[i]
  z_n<-z_s[-i]
  
  b<-c(Gam[i,-i],1)
  
  lam<-solve(A)%*%b
  Zhat<-sum(z_n*lam[1:Nr])
  err<-z_0-Zhat
  kv<-t(b)%*%lam
  theta<-(err^2)/kv
  
  kvop[i,]<-c(z_0,Zhat,err,kv,theta)
}

dev.new()
summaplot(kvop[,3],"Kriging error")
kvopCH<-kvop


#Select parameter set to validate

ooX<-ooDo

# variogram matrix

Gam<-ooX$par[1]+ooX$par[2]*(1-matern(DM,ooX$par[3],0.5))
diag(Gam)<-0

for (i in 1:Nv){
  
  print(i)
  
  A<-Gam[-i,-i]
  A<-cbind(A,rep(1,Nr))
  A<-rbind(A,c(rep(1,Nr),0))
  
  z_0<-z_s[i]
  z_n<-z_s[-i]
  
  b<-c(Gam[i,-i],1)
  
  lam<-solve(A)%*%b
  Zhat<-sum(z_n*lam[1:Nr])
  err<-z_0-Zhat
  kv<-t(b)%*%lam
  theta<-(err^2)/kv
  
  kvop[i,]<-c(z_0,Zhat,err,kv,theta)
}

dev.new()
summaplot(kvop[,3],"Kriging error")  # W519 H332
#summa(kvop[,5])
kvopDo<-kvop

colnames(kvopMa)<-c("z_0","Zhat","err","kv","theta")
colnames(kvopCH)<-c("z_0","Zhat","err","kv","theta")
colnames(kvopDo)<-c("z_0","Zhat","err","kv","theta")

#######################################################
#
#  Print out mean and median standardized squared prediction
#  error for each variogram.  If the median for Matheron
#  is in the interval [thetaCLL,thetaCLU] calculated below
#  then it is selected.  Otherwise the variogram for which
#  the median is in the range and closest to 0.455
#

summa(kvopMa[,5])[,c(1,2)]
summa(kvopCH[,5])[,c(1,2)]
summa(kvopDo[,5])[,c(1,2)]

thetaCLU<-0.455+2*sqrt(1/(8*(Nv/2)*(dchisq(0.455,1))^2))
thetaCLL<-0.455-2*sqrt(1/(8*(Nv/2)*(dchisq(0.455,1))^2))

print(c(thetaCLL,thetaCLU))

#Select parameter set for kriging (from ooMa, ooCH, ooDo depending
# on the decision above

ooX<-ooDo

####################################################################################################################
####################################################################################################################
####################################################################################################################
# Let us see of covariates can improve this model 

##################################################################################
#  Modelling VAD proportions as a function of environmental covariates
#
# ENVIRONMENTAL VARIABLES
#
# 1. Tmax_month:	Mean monthly temperature x 10 deg C
# 2. CHIRPS_month:	total monthly precipitation in mm
# 3. DEM 


# Mean monthly temperature 

par(mfrow=c(3,4))
par(mar=c(5,5,3,3))


#Exploratory analysis of the residuals from am OLS model fit

#############################
# with untransformed variable 

mod.exp<-lm((retinol)~DEM+Tmax_Jan+Tmax_Feb+Tmax_Mar+Tmax_Apr+Tmax_May+Tmax_Jun+Tmax_Jul+Tmax_Aug+Tmax_Sept+
                     Tmax_Oct+Tmax_Nov+Tmax_Dec+chirps_Jan+chirps_Feb+chirps_Mar+chirps_Apr+chirps_May+ 
                      chirps_June+chirps_Jul+chirps_Aug+chirps_Sep+chirps_Oct+chirps_Nov+chirps_Dec ,data=df)

summa(mod.exp$residuals)



plotname<-expression("Serum retinol /" ~mu ~mol~L^{-1}) 
summaplot(mod.exp$residuals, plotname) 

# plot of residuals. 
plot(mod.exp, which = 1) 


############################
# with transformed variable 

mod.exp<-lm(log(retinol)~DEM+Tmax_Jan+Tmax_Feb+Tmax_Mar+Tmax_Apr+Tmax_May+Tmax_Jun+Tmax_Jul+Tmax_Aug+Tmax_Sept+
              Tmax_Oct+Tmax_Nov+Tmax_Dec+chirps_Jan+chirps_Feb+chirps_Mar+chirps_Apr+chirps_May+ 
              chirps_June+chirps_Jul+chirps_Aug+chirps_Sep+chirps_Oct+chirps_Nov+chirps_Dec ,data=df)

summa(mod.exp$residuals)



plotname<-expression("log Serum retinol /" ~mu ~mol~L^{-1}) #  Figure S2 - W756 H396
summaplot(mod.exp$residuals, plotname) 


# plot of residuals. The red line is nearly flat. So I will use transformed retinol 
plot(mod.exp, which = 1) 

######################################
# The order of the test is as follows for (1) temperature, (2) precipitation and (3) elevation
# Temperature 

# a. April
# b. May
# c. February
# d. September
# e. March
# f. January
# g. June
# h. July
# i. August


############################################

Long<-df$Longitude
Lat<-df$Latitude
z<-log(df$retinol)
N<-nrow(df)
kap<-0.5 #Setting the smoothness parameter of the Matern correlation function to 0.5 (exponential)


# Make a distance matrix, and rescale to km


D<-geodist(cbind(Long,Lat),measure="geodesic")/1000


####################################################
# Next steps add the covariates one after the other & compare the LLR and p-values 

# create a table 2 to store llr and pvalues for each covar

Tab<-matrix(nrow=19, ncol=2)
rownames(Tab)<-c("M1","M2","M3","M4","M5","M6","M7","M8","M9","M10", "M11", "M12", 
                 "M13","M14","M15","M16","M17","M18","M19")
colnames(Tab)<-c("LLR", "pval")


######################################################
# Temperature 
#
######################################################
# 1.  Mean temperature in April as the first predictor
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Apr),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) # This out the log-likelihood ratio statistic, 
#	its degrees of freedom, and p-value for the null hypothesis.
# Add these to Tab

Tab[1,1]<-llr[1]
Tab[1,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 2.  Mean temperature in May 
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_May),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[2,1]<-llr[1]
Tab[2,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05


######################################################
# 3.  Mean temperature in Feb
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Feb),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[3,1]<-llr[1]
Tab[3,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05



######################################################
# 4.  Mean temperature in September
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Sep),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[4,1]<-llr[1]
Tab[4,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05



######################################################
# 5.  Mean temperature in March
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Mar),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[5,1]<-llr[1]
Tab[5,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 6.  Mean temperature in January
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Jan),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[6,1]<-llr[1]
Tab[6,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05


######################################################
# 7.  Mean temperature in June
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Jun),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[7,1]<-llr[1]
Tab[7,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 8.  Mean temperature in July
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Jul),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[8,1]<-llr[1]
Tab[8,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 9.  Mean temperature in Aug
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$Tmax_Aug),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[9,1]<-llr[1]
Tab[9,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# Precipitation
######################################################
# 10.  Precipitation in April
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Apr),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[10,1]<-llr[1]
Tab[10,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05


######################################################
# 11.  Precipitation in May
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_May),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[11,1]<-llr[1]
Tab[11,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 12.  Precipitation in Feb
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Feb),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[12,1]<-llr[1]
Tab[12,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05


######################################################
# 13.  Precipitation in Sept
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Sep),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[13,1]<-llr[1]
Tab[13,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 14.  Precipitation in March
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Mar),nrow=N,ncol=2)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[14,1]<-llr[1]
Tab[14,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 15.  Precipitation in January
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Jan),nrow=N,ncol=2)


# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[15,1]<-llr[1]
Tab[15,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value < 0.05

######################################################
# 16.  Precipitation in June
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Jan,df$chirps_Jun),nrow=N,ncol=3)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[16,1]<-llr[1]
Tab[16,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value < 0.05


######################################################
# 17.  Precipitation in July
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Jan,df$chirps_Jun,df$chirps_Jul),nrow=N,ncol=4)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-2
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[17,1]<-llr[1]
Tab[17,2]<-llr[3] 

print(Tab)  #  keep variable if p-value > 0.05


######################################################
# 18.  Precipitation in August
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Jan,df$chirps_Jun,df$chirps_Aug),nrow=N,ncol=4)

# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-3
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[18,1]<-llr[1]
Tab[18,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05

######################################################
# 19.  Digital elevation model 
#     add the covariate to the design matrix

M<-matrix(c(rep(1,N),df$chirps_Jan,df$chirps_Jun, df$DEM),nrow=N,ncol=4)


# Find the maximum residual log-likelihood estimates of the parameters

# Initial estimates from the Ordinary Kriging predictions 

# co = 0.01, c1 = 0.03, a=65

oo<-optim(c(65,-1,-1),rsl)

oo2<-optim(oo$par,rsl)

# find the generalized least squares estimates of the fixed effects parameters
# and their standard error (first row is intercept).

gls(oo2$par)

# Use rslred to find the log residual likelihood for the model with the added predictor
# dropped.  This is done with the projection matrix for the full model (following 
# Welham S J and Thompson R 1997 Likelihood ratio tests for fixed
# model terms using residual maximum likelihood J. R. Stat. Soc. B 59 701–14)

redlist<-3
reduced<-optim(oo2$par,rslred)

llr<-llrt(reduced$value,oo2$value,redlist) 

# Add these to Tab

Tab[19,1]<-llr[1]
Tab[19,2]<-llr[3] 

print(Tab)  # do not keep variable if p-value > 0.05


###########################################################
#  Next step:  
#  Alpha investment for serum retinol with fixed effects 
###################################################################

test_results <-as.data.frame(Tab)

colnames(test_results)[1]<-"loglikratio"
colnames(test_results)[2]<-"pvalue"


Nt<-nrow(test_results)


########################################################################################
#########################################################################
#  Alpha wealth updates are to be done here

# Set alpha value and payout (omega)

alp<-0.05
omeg<-alp*(1-alp)
hstar<-0
W<-alp

#  Vectors to hold outputs

Wealth<-c(alp,rep(0,Nt))
Level<-rep(0,Nt)
pval<-rep(0,Nt)

################################################

## Loop over all tests


for (j in 1:Nt){
  
  p<-test_results$pvalue[j]
  if(j==Nt){final<-"T"}else{final<-"F"}
  
  invest<-test_and_update(p,j,hstar,omeg,alp,W,final)
  
  #invest[1] #accept (0) or reject (1) Ho
  #invest[2] #alphaj level of reported test  0.025
  W<-invest[3] #Wj  current alpha wealth
  hstar<-invest[4] #hstar, index of last rejected hypothesis
  
  Wealth[j+1]<-W
  Level[j]<-invest[2]
  pval[j]<-p
}
Level


#
# Plots
dev.new()
par(mfrow=c(2,1))
par(mar=c(5,5,4,3))
Test<-seq(0,Nt)
Testl<-seq(1,Nt)

#lines(c(1,9),c(0.05,0.05))

plot(Test,Wealth,xlim=c(0,Nt),pch=16,ylab="Wealth after test",xlab="Test",yaxt="n",xaxt="n", cex.lab=1.1)
axis(2,seq(0,0.2,0.05),label=c("0","0.05","0.10","0.15","0.20"))
axis(1,at=c(0.0,1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0, 9.0, 10.0, 
            11.0, 12.0, 13.0,14.0, 15.0, 16.0,17.0,18.0,19.0),
     labels=c("", "1", "2", "3", "4","5","6", "7","8", "9", "10", "11",
              "12", "13","14", "15","16", "17","18", "19"))

lines(Test,Wealth)

mtext("(a) Alpha wealth",3,0.5,adj=0)

plot(Testl,Level,xlim=c(0,Nt),ylim=c(0,0.08),pch=16,ylab="Probability",xlab="Test",
     yaxt="n",xaxt="n",cex.lab=1.1)

mtext("(b) Fixed effects",3,0.5,adj=0)
axis(2,c(0,0.01,0.03,0.05,0.08),label=c("0","0.01","0.03","0.05",">0.05"),cex.axis=0.95)
axis(1,at=c(0.0,1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0, 9.0, 10.0, 
            11.0, 12.0, 13.0,14.0, 15.0, 16.0,17.0,18.0,19.0),
     labels=c("", "1", "2", "3", "4","5","6", "7","8", "9", "10", "11",
              "12", "13","14", "15","16", "17","18", "19"))

lines(Testl,Level)
axis.break(2,0.065,style="slash")
plotpval<-pval
for (i in 1:Nt){
  if(pval[i]>0.05)plotpval[i]<-0.08
}
points(Testl,plotpval)
lines(Testl,plotpval,lty=3) # H537 W624


#######################################################
# None of the fixed effects were selected and we select the parameter set for kriging 
# from the model fit with constant unknown mean  

ooX<-ooDo


#####################################################################
#  Kriging


# Make grid of target points

boundary<-read.csv("data/target.csv", header=T)
plot(boundary)


# Make a distance matrix among all data points

Long<-df$Longitude
Lat<-df$Latitude
z<-log(df$retinol)
N<-nrow(df)


urdata.df<-data.frame(cbind(Lat,Long,z))

Long<-urdata.df$Long
Lat<-urdata.df$Lat

DM<-matrix(0,nrow=N,ncol=N)
DM<-geodist(cbind(Long,Lat),measure="geodesic")/1000

#######################
# variogram matrix

Gam<-ooX$par[1]+ooX$par[2]*(1-matern(DM,ooX$par[3],0.5))

A<-Gam
A<-cbind(A,rep(1,N))
A<-rbind(A,c(rep(1,N),0))
Ainv<-solve(A) 


D.temp<-DM

# The diagonal elements of D.temp are zero, so we set those to a non-zero value:

diag(D.temp)<-1000000
which(D.temp==0, arr.ind=T)

############

df<-df[-c(49,48,58,57,92,90,139,123,155,153),]
nrow(df)


Long<-df$Longitude
Lat<-df$Latitude
z<-log(df$retinol)
N<-nrow(df)


DM<-geodist(cbind(Long,Lat),measure="geodesic")/1000

# variogram matrix

Gam<-ooX$par[1]+ooX$par[2]*(1-matern(DM,ooX$par[3],0.5))

A<-Gam
A<-cbind(A,rep(1,N))
A<-rbind(A,c(rep(1,N),0))
Ainv<-solve(A) 

Nt<-nrow(boundary)

krop<-matrix(nrow=Nt,ncol=4)

Allpoints<-cbind(Lat,Long)


for (it in 1:Nt){
  print(c(it,Nt))

  # Extract Lat and Long of target point

  Lat_t<-boundary$Lat[it]
  Long_t<-boundary$Long[it]

#  Bd<-matrix(nrow=(N+1),ncol=1)
  
  
#  for (j in 1:N){
    Bd<-as.vector(geodist(cbind(Long_t,Lat_t),Allpoints,measure="geodesic")/1000)
#  }
  
  #maxdis<-max(Bd[1:Ne])
  #print(c(it,it/Nt,maxdis))

  Bd<-ooX$par[1]+ooX$par[2]*(1-matern(Bd[1:N],ooX$par[3],0.5))
  Bd<-c(Bd,1)
  lam<-Ainv%*%Bd
  Zhat<-sum(z*lam[1:N])
  kv<-t(Bd)%*%lam
  lagr<-lam[N+1]
  krop[it,]<-c(Long_t,Lat_t,Zhat,kv)
}


colnames(krop)<-c("Longitude","Latitude","Zhat","kv")

head(krop)

combined.df<-data.frame(krop[,c(1:4)])


hist(combined.df$Zhat) # this is still in log 
hist(combined.df$kv)

combined.df$prob<-pnorm(log(0.7),combined.df$Zhat,sqrt(combined.df$kv))
hist(combined.df$prob)

combined.df$Zhat<-exp(combined.df$Zhat)
hist(combined.df$Zhat) # in original units

##################
# apply mask of kriging variance exceeds 75%  of the variance itself 

summa((df$retinol))
# 

combined.df$maskvalue<-0.75*0.1053392   #0.1369984
combined.df$kvmask<-NA

greatVar<-which(combined.df$kv > combined.df$maskvalue)
lessVar<-which(combined.df$kv <= combined.df$maskvalue)


combined.df$kvmask[greatVar]<- "great"
combined.df$kvmask[lessVar]<- "less"

head(combined.df)


write.csv(combined.df, "retinol_3Regions_pred_Sep_2025.csv")


######################################
# Some quick plot
######################################

############################
#  plot the prediction map 

export <- data.frame(x=combined.df$Longitude,y=combined.df$Latitude, z = combined.df$Zhat)

coordinates(export)<-~x+y
rast<-raster::raster(ext=extent(export))
rasOut<-rasterize(export, rast, export$z, fun=mean)

plot(rasOut)

# library(RColorBrewer)
# display.brewer.all()

options(scipen=999)

plot(rasOut, axes=TRUE, xlab="Longtude", ylab="Latitude",
     col = brewer.pal(n = 9, name = "Purples"),
     legend.args = list(text = expression("retinol /"~micromol~L^{-1}), side = 2,
                        font = 2, line = 0.5, cex = 1.0))

############################
#  plot the probability map

export <- data.frame(x=combined.df$Longitude,y=combined.df$Latitude, z = combined.df$prob)

coordinates(export)<-~x+y
rast<-raster(ext=extent(export))
rasOut2<-rasterize(export, rast, export$z, fun=mean)

plot(rasOut2)
rasOut2@crs


# Probability map 
options(scipen=999)

plot(rasOut2, axes=TRUE, xlab="Longtude", ylab="Latitude",
     col = brewer.pal(n = 9, name = "Greys"),
     legend.args = list(text = expression("Prob serum retinol < 0.7"~micromol~L^{-1}), side = 2,
                        font = 2, line = 0.5, cex = 1.0))


############################
#  plot the kriging variance map

export <- data.frame(x=combined.df$Longitude,y=combined.df$Latitude, z = combined.df$kv)

coordinates(export)<-~x+y
rast<-raster(ext=extent(export))
rasOut3<-rasterize(export, rast, export$z, fun=mean)

plot(rasOut3)
rasOut3@crs


plot(rasOut3, axes=TRUE, xlab="Longtude", ylab="Latitude",
     col = brewer.pal(n = 9, name = "Greys"),
     legend.args = list(text = expression("kriging variance"), side = 2,
                        font = 2, line = 0.5, cex = 1.0))



###################################################################################################
#
# end of script...below are some functions

###################################################################################################
#
# FUNCTIONS
#
###################################################################################################

########################################################################
#
# Residual log-likelihood following Marchant et al. 2009 notation
#
#
rsl<-function(theta){
  #print(theta)
  ph<-theta[1]
  c0<-exp(theta[2])
  c1<-exp(theta[3])
  
  #print(c(ph,c0,c1))
  
  A<-matern(D,ph,kap)
  
  V<-(c0*diag(N))+(c1*A)
  
  Bhat<-(solve(t(M)%*%solve(V)%*%M))%*%(t(M)%*%solve(V)%*%z)
  
  rankM<-rankMatrix(M)[1]
  
  p1<-0.5*(N-rankM)*log(2*pi)-det(M%*%t(M))
  L=chol(V)
  p2<-sum(log(diag(L)))
  p3<-0.5*log(det(t(M)%*%solve(V)%*%M))
  res<-(z-M%*%Bhat)
  p4<-0.5*t(res)%*%solve(V)%*%res
  
  return(p2+p3+p4-p1) # negative rll
  
  
}

########################################################################
#
# Residual log-likelihood following Marchant et al. 2009 notation for
# reduced model (here, model with predictor in last column of M removed)
# but projection matrix is for the full model.  M0 is the design matrix
# for the reduced model.
#
#
rslred<-function(theta){
  
  ph<-theta[1]
  c0<-exp(theta[2])
  c1<-exp(theta[3])
  
  
  # redlist contains list of columns to be dropped from M
  M0<-M[,-redlist]
  
  A<-matern(D,ph,kap)
  
  V<-(c0*diag(N))+(c1*A)
  
  Bhat<-(solve(t(M0)%*%solve(V)%*%M0))%*%(t(M0)%*%solve(V)%*%z)
  
  rankM<-rankMatrix(M)[1]
  
  p1<-0.5*(N-rankM)*log(2*pi)-det(M%*%t(M))
  p2<-0.5*log(det(V))
  p3<-0.5*log(det(t(M)%*%solve(V)%*%M))
  res<-(z-M0%*%Bhat)
  p4<-0.5*t(res)%*%solve(V)%*%res
  
  return(p2+p3+p4-p1) # negative rll
  
  
}


###########################################################################
#
# extract generalized least squares estimates and their standard error
#

gls<-function(theta){
  
  ph<-theta[1]
  c0<-exp(theta[2])
  c1<-exp(theta[3])
  
  A<-matern(D,ph,kap)
  
  V<-(c0*diag(N))+(c1*A)
  
  Bhat<-(solve(t(M)%*%solve(V)%*%M))%*%(t(M)%*%solve(V)%*%z)
  
  C<-solve(t(M)%*%solve(V)%*%M)
  
  op<-(cbind(Bhat,sqrt(diag(C))))
  colnames(op)<-c("Estimate","Standard error")
  
  return(op)
}

###########################################################################
#
# extract residuals
#

resids<-function(theta){
  
  ph<-theta[1]
  c0<-theta[2]
  c1<-theta[3]
  
  A<-matern(D,ph,kap)
  
  V<-(c0*diag(N))+(c1*A)
  
  Bhat<-(solve(t(M)%*%solve(V)%*%M))%*%(t(M)%*%solve(V)%*%z)
  
  res<-(z-M%*%Bhat)
  
  return(res)
}

###########################################################################
#
# extract fitted values
#

fitval<-function(theta){
  
  ph<-theta[1]
  c0<-theta[2]
  c1<-theta[3]
  
  A<-matern(D,ph,kap)
  
  V<-(c0*diag(N))+(c1*A)
  
  Bhat<-(solve(t(M)%*%solve(V)%*%M))%*%(t(M)%*%solve(V)%*%z)
  
  fitv<-(M%*%Bhat)
  
  return(fitv)
}

###########################################################################
#
# LLRT
#

llrt<-function(nll1,nll2,redlist){
  
  L<-2*(nll1-nll2)
  df<-length(redlist)
  pval<-1-pchisq(L,df)
  
  return(c(L,df,pval))
}


###########################################################################
###########################################################################

matern<-function (u, phi, kappa) 
{
  if (is.vector(u)) 
    names(u) <- NULL
  if (is.matrix(u)) 
    dimnames(u) <- list(NULL, NULL)
  uphi <- u/phi
  uphi <- ifelse(u > 0, (((2^(-(kappa - 1)))/ifelse(0, Inf, 
                                                    gamma(kappa))) * (uphi^kappa) * besselK(x = uphi, nu = kappa)), 
                 1)
  uphi[u > 600 * phi] <- 0
  return(uphi)
}
########################################################################

dispvar<-function(phi,c0,c1,kap){
  set.seed(19650813)
  M<-nrow(grid.df)
  Tot<-0
  for (i in 1:10000){
    I<-sample(1:M,1)
    J<-sample(1:M,1)
    hlag<-distVincentySphere(c(grid.df$Long[I],grid.df$Lat[I]),
                             c(grid.df$Long[J],grid.df$Lat[J]))/1000 #
    Tot<-Tot+c0+c1*(1-matern(hlag, phi, kap))
  }
  return(Tot/10000)
}


############################

wls<-function(theta){
  
  c0<-theta[1]
  c1<-theta[2]
  phi<-theta[3]
  
  
  nh<-length(h)
  
  wss<-0
  
  for (i in 1:nh){
    svm<-c0+c1*(1-matern(h[i],phi,kap))
    wss<-wss+npa[i]*((sv[i]-svm)^2)
  }
  wss<-wss/nh
  return(wss)
}


wlsnugg<-function(theta){
  
  c0<-theta[1]
  
  nh<-length(h)
  
  wss<-0
  
  for (i in 1:nh){
    svm<-c0
    wss<-wss+npa[i]*((sv[i]-svm)^2)
  }
  wss<-wss/nh
  return(wss)
}


extractCoords <- function(sp.df)
{
  results <- list()
  for(i in 1:length(sp.df@polygons[[1]]@Polygons))
  {
    results[[i]] <- sp.df@polygons[[1]]@Polygons[[i]]@coords
  }
  results <- Reduce(rbind, results)
  results
}

########################################################################

dispvar<-function(phi,c0,c1,kap){
  set.seed(19650813)
  M<-nrow(grid.df)
  Tot<-0
  for (i in 1:10000){
    I<-sample(1:M,1)
    J<-sample(1:M,1)
    hlag<-distVincentySphere(c(grid.df$Long[I],grid.df$Lat[I]),
                             c(grid.df$Long[J],grid.df$Lat[J]))/1000 #
    Tot<-Tot+c0+c1*(1-matern(hlag, phi, kap))
  }
  return(Tot/10000)
}

