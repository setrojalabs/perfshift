required<-c('Matrix','survey','haven','dplyr','tidyselect','tibble','digest','jsonlite','ranger')
missing<-required[!vapply(required,requireNamespace,TRUE,quietly=TRUE)]
if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
cat('Required packages available:',all(vapply(required,requireNamespace,TRUE,quietly=TRUE)),'\n')
