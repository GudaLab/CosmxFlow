#!/usr/bin/env Rscript
source("global.R")
dir.create(XS_EXAMPLE_DIR,recursive=TRUE,showWarnings=FALSE)
parts <- list(); provenance <- list()
source_names <- c("NormalLiverFiles","LiverCancerFiles")
conditions <- c("Normal","HCC")
for(i in seq_along(source_names)) {
  name <- source_names[i];root<-file.path("data/public_source",name)
  files<-list.files(root,full.names=TRUE)
  pick<-function(pattern) { x<-files[grepl(pattern,basename(files))];if(length(x)!=1)stop("Missing or ambiguous ",pattern,"; run python scripts/fetch_cosmx.py");x }
  txpath<-pick("complete_code_cell_target_call_coord[.]csv$")
  mdpath<-pick("Cell_Stats_F001[.]csv$")
  imagepath<-pick("^CellComposite_F001[.]jpg$")
  rawpath<-pick("^raw_.*F001[.]TIF$")
  message("Preparing ",name)
  first_channel<-tiff::readTIFF(rawpath,info=TRUE)
  config<-jsonlite::fromJSON(attr(first_channel,"description"))
  rm(first_channel);gc()
  px<-config$ImPixelSize_nm/1000
  stopifnot(length(px)==1,is.finite(px),px>0)
  out<-file.path(XS_EXAMPLE_DIR,conditions[i]);dir.create(out,showWarnings=FALSE)
  jsonlite::write_json(config,file.path(out,"image_metadata.json"),pretty=TRUE,auto_unbox=TRUE)
  tx<-data.table::fread(txpath)
  md<-data.table::fread(mdpath,data.table=FALSE)
  panel <- data.table::fread(pick("total_unambiguous_complete_calls[.]csv$"), header=FALSE)[[1]]
  gene_names<-sort(unique(panel[!xs_control_feature(panel)]))
  stopifnot(all(tx$target[!xs_control_feature(tx$target)] %in% gene_names))
  # Include every segmented cell, including zero-count cells. Unassigned molecules
  # (CellId 0) are excluded from counts but remain accounted for in provenance.
  ids<-as.character(md$CellId)
  keep<-as.character(tx$CellId) %in% ids & !xs_control_feature(tx$target)
  counts<-Matrix::sparseMatrix(i=match(tx$target[keep],gene_names),j=match(as.character(tx$CellId[keep]),ids),x=1,
    dims=c(length(gene_names),length(ids)),dimnames=list(gene_names,ids))
  md$cell_id<-ids
  md$source_fov<-1L
  md$center_x<-md$CenterX*px;md$center_y<-md$CenterY*px
  md$cell_area<-md$Area*px^2;md$volume<-md$cell_area
  md$DAPI_raw<-md[["Mean-DAPI"]]
  ctrl<-table(factor(as.character(tx$CellId[xs_control_feature(tx$target)]),levels=ids))
  md$control_probe_counts<-as.numeric(ctrl);md$control_codeword_counts<-0
  nuclear<-table(factor(as.character(tx$CellId[keep & tx$CellComp=="Nuclear"]),levels=ids))
  md$nuclear_transcript_fraction<-as.numeric(nuclear)/pmax(1,Matrix::colSums(counts))
  saveRDS(counts,file.path(out,"counts.rds"));write.csv(md,file.path(out,"metadata.csv"),row.names=FALSE)
  file.copy(imagepath,file.path(out,"morphology.jpg"),overwrite=TRUE)
  ds<-xs_load_dataset(file.path(out,"counts.rds"),file.path(out,"metadata.csv"),
    image_paths=file.path(out,"morphology.jpg"),pixel_size=px,dataset_name=paste(conditions[i],"FOV001"))
  # Raw image channel order and labels are provided by the original TIFF metadata.
  channels<-tiff::readTIFF(rawpath,all=TRUE)
  labels<-paste0("Channel_",strsplit(config$ChannelOrder, "")[[1]])
  for(ch in seq_along(channels)) {
    label<-if(length(labels)>=ch)as.character(labels[ch])else paste0("Channel",ch)
    a<-channels[[ch]]
    a<-a[unique(round(seq(1,nrow(a),length.out=min(1600,nrow(a))))),unique(round(seq(1,ncol(a),length.out=min(1600,ncol(a)))))]
    lim<-stats::quantile(a,c(.01,.995),na.rm=TRUE)
    a[]<-pmin(1,pmax(0,(a-lim[1])/max(diff(lim),.Machine$double.eps)))
    im<-magick::image_read(as.raster(a))
    file<-file.path(out,paste0(xs_safe_name(label),".jpg"));magick::image_write(im,file,format="jpg")
    preview<-xs_read_image_preview_standard(file)
    preview$original_width<-config$ImCols;preview$original_height<-config$ImRows
    ds$images[[label]]<-preview;ds$extents[[label]]<-xs_image_extent(preview,diag(c(1/px,1/px,1)))
  }
  rm(channels,im,a);gc()
  # Derive outlines from the original integer segmentation mask, within each
  # cell's bounding box. No convex-hull reconstruction of transcript positions.
  mask<-tiff::readTIFF(pick("^CellLabels_F001[.]tif$"),info=TRUE)
  mask<-round(mask*(2^attr(mask,"bits.per.sample")-1))
  boundaries<-list()
  for(k in seq_len(nrow(md))) {
    xr<-seq.int(max(1,md$CenterX[k]-md$Width[k]-3),min(ncol(mask),md$CenterX[k]+md$Width[k]+3))
    yr<-seq.int(max(1,md$CenterY[k]-md$Height[k]-3),min(nrow(mask),md$CenterY[k]+md$Height[k]+3))
    a<-mask[yr,xr,drop=FALSE]==md$CellId[k]
    if(!any(a))next
    curves<-contourLines(x=(xr-1)*px,y=(yr-1)*px,z=t(a*1),levels=.5)
    if(length(curves)) { curve<-curves[[which.max(vapply(curves,function(z)length(z$x),integer(1)))]]
      boundaries[[length(boundaries)+1]]<-data.frame(cell=ids[k],x=curve$x,y=curve$y) }
  }
  ds$boundaries<-do.call(rbind,boundaries)
  # Uniform deterministic preview across the field; counts use ALL assigned calls.
  rows<-which(keep);rows<-rows[unique(round(seq(1,length(rows),length.out=min(length(rows),30000))))]
  ds$molecules<-data.frame(cell=as.character(tx$CellId[rows]),gene=tx$target[rows],x=tx$x[rows]*px,y=tx$y[rows]*px,z=tx$z[rows],qv=NA_real_)
  write.csv(ds$boundaries,file.path(out,"boundaries.csv"),row.names=FALSE)
  write.csv(ds$molecules,file.path(out,"transcripts.csv"),row.names=FALSE)
  provenance[[i]]<-data.frame(sample=conditions[i],condition=conditions[i],donor=paste0("Donor",i),species="human",fov=1,
    cells=nrow(md),panel_genes=nrow(counts),assigned_gene_transcripts=sum(counts),source_calls=nrow(tx),
    unassigned_calls=sum(!as.character(tx$CellId)%in%ids),pixel_size_um=px,coordinate_unit="micron",
    source_url=paste0("https://smi-public.objects.liquidweb.services/",name,".zip"))
  parts[[i]]<-ds
}
# Retain the union of the released target inventories, including zero-count targets.
genes<-sort(unique(unlist(lapply(parts,function(d)rownames(d$object)))))
for(i in seq_along(parts)) {
 ds<-parts[[i]];old<-SeuratObject::LayerData(ds$object,assay="CosMx",layer="counts")
 v<-Matrix::summary(old)
 m<-Matrix::sparseMatrix(i=match(rownames(old)[v$i],genes),j=v$j,x=v$x,dims=c(length(genes),ncol(old)),dimnames=list(genes,colnames(old)))
 ds$object<-Seurat::CreateSeuratObject(m,assay="CosMx",meta.data=ds$object[[]]);ds$raw_object<-ds$object;parts[[i]]<-ds
 saveRDS(m,file.path(XS_EXAMPLE_DIR,conditions[i],"counts.rds"))
}
manifest<-data.frame(sample=conditions,condition=conditions,donor=c("Donor1","Donor2"),species="human",directory=conditions,pixel_size_um=vapply(provenance,function(x)x$pixel_size_um,numeric(1)))
ds<-xs_combine_datasets(parts,manifest,"CosMx human liver: normal vs HCC (FOV001 subset)")
ds$provenance<-do.call(rbind,provenance)
ds$example_note<-"Real CosMx RNA and morphology: FOV001 from each tissue only. Normal liver versus HCC, NOT treated versus control. One donor per group; no replicated inference. All segmented cells retained until QC; gene inventory comes from the released per-target call totals; molecule overlays are previews. Enrichment background is the released target inventory."
ds$object@misc$csmi_provenance<-ds$provenance
saveRDS(ds,file.path(XS_EXAMPLE_DIR,"cosmx_liver_example.rds"),compress="gzip")
write.csv(ds$provenance,file.path(XS_EXAMPLE_DIR,"provenance.csv"),row.names=FALSE)
write.csv(manifest,file.path(XS_EXAMPLE_DIR,"sample_manifest.csv"),row.names=FALSE)
print(ds$provenance)
cat("Ready:",ncol(ds$object),"cells;",nrow(ds$object),"panel genes;",length(ds$images),"images\n")
