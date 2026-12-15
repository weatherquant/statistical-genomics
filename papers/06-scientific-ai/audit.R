x <- read.csv('ai-evaluation.csv')
stopifnot(nrow(x)==240, sum(!x$valid)==4)
print(aggregate(cbind(guarded_recovery,reported,guarded_error)~budget+method,x,mean))
for(b in c(96,192)) {
 t <- subset(x,budget==b & method=='target')
 for(m in setdiff(unique(x$method),'target')) {
  a <- merge(subset(x,budget==b & method==m),t,by='replicate')
  d <- na.omit(a$guarded_recovery.x-a$guarded_recovery.y)
  print(data.frame(budget=b,method=m,pairs=length(d),difference_pp=100*mean(d),wins=sum(d>0)))
 }
}
