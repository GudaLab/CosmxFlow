#!/usr/bin/env Rscript
# Build shareable artifacts without source downloads, logs or private sessions.
source("global.R")
dir.create("dist",showWarnings=FALSE)
base<-c("app.R","global.R","ui.R","server.R","run_app.R","run.sh","run.bat",
 "README.md","DATA_SOURCES.md","VALIDATION.md",".gitignore","R","www","config","setup","scripts","docs",
 "data/enrichment_cache","data/lr_reference",".github")
base<-c(base,list.files("tests",pattern="[.](R|js)$",full.names=TRUE))
stopifnot(all(file.exists(base)))
source_zip<-"dist/CSMI-DAVis_source.zip"
standalone_zip<-"dist/CSMI-DAVis_with_example.zip"
for(out in c(source_zip,standalone_zip))if(file.exists(out))stop("Artifact already exists: ",out)
zip::zipr(source_zip,files=base,mode="mirror")
zip::zipr(standalone_zip,files=c(base,"data/example"),mode="mirror")
for(out in c(source_zip,standalone_zip)) {
 entries<-unzip(out,list=TRUE)$Name
 stopifnot("app.R" %in% entries,!any(grepl("public_source|tests/artifacts|visitor_count",entries)))
}
manifest<-data.frame(file=c(source_zip,standalone_zip),bytes=file.info(c(source_zip,standalone_zip))$size,
 sha256=vapply(c(source_zip,standalone_zip),function(p)digest::digest(file=p,algo="sha256"),character(1)))
write.csv(manifest,"dist/ARTIFACTS.csv",row.names=FALSE)
print(manifest)
