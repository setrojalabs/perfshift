pkgs<-c('Matrix','survey','haven','dplyr','tidyselect','tibble','digest','jsonlite','ranger')
write.csv(data.frame(package=c('R',pkgs),version=c(as.character(getRversion()),vapply(pkgs,function(p)as.character(packageVersion(p)),''))),'audit/package_versions.csv',row.names=FALSE)
writeLines(capture.output(sessionInfo()),'audit/session_info.txt')
