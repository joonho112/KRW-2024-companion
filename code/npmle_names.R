library(foreign)
library(REBayes)

# Load the data
vars <- read.csv("dump/npmle_info_names.csv", header=TRUE)
est <- vars[,1]
se <- vars[,2]
m <- vars[,3]

# # REbayes mixture estimate
gldens <- GLmix(est, v=500, sigma=se)
supp_theta <- gldens$x
dens <- gldens$y

write.table(dens, 'dump/npmle_names.csv', sep=",", col.names=FALSE, row.names=FALSE)
write.table(supp_theta, 'dump/npmle_supp_names.csv', sep=",", col.names=FALSE, row.names=FALSE)

