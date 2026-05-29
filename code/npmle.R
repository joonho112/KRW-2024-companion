library(foreign)
library(tidyverse)
library(REBayes)


# Load the data race
vars <- read.csv("data/theta_estimates_race.csv", header=TRUE)
est <- vars$log_dif
se <- vars$log_dif_se
m <- vars$njobs

udim <- 300
vdim <- 100

# Dependent mixture
gldens <- GLVmix(est, se^2*m, m=m, u=udim, v=vdim, rtol=10e-10)
supp_theta <- gldens$u
supp_sigma <- gldens$v
dens <- matrix(, nrow = length(supp_theta), ncol = length(supp_sigma))
ns <- length(supp_theta)
for (j in 1:length(supp_sigma)) {
    start <- (j-1)*ns+1
    end <- j*ns
    dens[,j] <- gldens$fuv[start:end]
}

marg_theta = rowSums(dens)
print(c(mean(marg_theta),min(marg_theta),max(marg_theta),sd(marg_theta)))

write.table(marg_theta, 'dump/marg_theta_npmle_race.csv', sep=",", col.names=FALSE, row.names=FALSE)
write.table(supp_theta, 'dump/supp_theta_npmle_race.csv', sep=",", col.names=FALSE, row.names=FALSE)


# Load the data for gender
vars <- read.csv("data/theta_estimates_gender.csv", header=TRUE)
est <- vars$log_dif
se <- vars$log_dif_se
m <- vars$njobs

udim <- 300
vdim <- 100

# Dependent mixture
gldens <- GLVmix(est, se^2*m, m=m, u=udim, v=vdim, rtol=10e-10)
supp_theta <- gldens$u
supp_sigma <- gldens$v
dens <- matrix(, nrow = length(supp_theta), ncol = length(supp_sigma))
ns <- length(supp_theta)
for (j in 1:length(supp_sigma)) {
    start <- (j-1)*ns+1
    end <- j*ns
    dens[,j] <- gldens$fuv[start:end]
}

marg_theta = rowSums(dens)
print(c(mean(marg_theta),min(marg_theta),max(marg_theta),sd(marg_theta)))

write.table(marg_theta, 'dump/marg_theta_npmle_gender.csv', sep=",", col.names=FALSE, row.names=FALSE)
write.table(supp_theta, 'dump/supp_theta_npmle_gender.csv', sep=",", col.names=FALSE, row.names=FALSE)
