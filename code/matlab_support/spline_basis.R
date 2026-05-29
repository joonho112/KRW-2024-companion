library(splines)
it <- Sys.getenv('SLURM_ARRAY_TASK_ID')
if (it == "") {
  it <- Sys.getenv('PBS_ARRAYID')
}
spline_info <- read.csv(file =
    paste('code/matlab_support/spline_info',it,'.csv',sep=""),header = FALSE)
X <- spline_info[1]
df <- spline_info[1,2]
std_spline <- spline_info[1,3]
Q <- ns(unlist(X),df=df)
if (std_spline>0) {
  Q <- scale(splines::ns(unlist(X), df), center = TRUE, scale = FALSE)
  Q <- apply(Q, 2, function(w) w / sqrt(sum(w * w)))
}
write.table(Q, paste('code/matlab_support/Q',it,'.csv',sep=""), sep=",", col.names=F,row.names=F)