# CosMx-specific flat-file import. Keep the shared SpatioProfiler analysis API.
csmi_col <- function(x, choices, required = TRUE) {
  exact <- choices[choices %in% names(x)]
  if (length(exact)) return(exact[1])
  xs_pick_col(names(x), choices, required)
}
csmi_read_table_base <- xs_read_cosmx_table
xs_read_cosmx_table <- function(path,nrows=Inf) {
  label <- names(path)[1] %||% path
  if(grepl("[.]parquet$",label,ignore.case=TRUE)) return(csmi_read_table_base(path,nrows))
  header<-names(data.table::fread(unname(path),nrows=0,check.names=FALSE))
  chars<-intersect(header,c("cell_ID","cell_id","cell","CellId","fov","FOV"))
  if(!length(chars))chars<-header[1]
  args<-list(input=unname(path),data.table=FALSE,check.names=FALSE,colClasses=list(character=chars))
  if(is.finite(nrows))args$nrows<-as.integer(nrows)
  do.call(data.table::fread,args)
}
csmi_ids <- function(x) {
  id <- csmi_col(x, c("cell_ID", "cell_id", "cell", "CellId"))
  ids <- as.character(x[[id]])
  fov <- csmi_col(x, c("fov", "FOV"), FALSE)
  if(anyNA(ids) || any(!nzchar(ids))) stop("Cell IDs must be non-empty.")
  if (!is.null(fov)) {
    if(anyNA(x[[fov]]) || any(!nzchar(as.character(x[[fov]])))) stop("FOV IDs must be non-empty.")
    ids <- paste0("f", x[[fov]], "_c", ids)
  }
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Cell IDs must be unique; include fov when CosMx cell_ID repeats across fields.")
  ids
}
xs_control_feature <- function(x) grepl("^(NegPrb|Negative|NegControl|FalseCode|SystemControl|Unassigned|DeprecatedCodeword|Intergenic|BLANK_|Blank-)", x, ignore.case=TRUE)
csmi_read_counts_base <- xs_read_counts
xs_read_counts <- function(path) {
  label <- names(path)[1] %||% path
  if (!grepl("[.](csv|csv.gz|txt|tsv)$", label, ignore.case=TRUE)) return(csmi_read_counts_base(path))
  x <- xs_read_cosmx_table(path)
  id <- csmi_col(x,c("cell_ID","cell_id","cell","CellId"),FALSE)
  if (is.null(id)) { names(x)[1] <- "cell_id"; id <- "cell_id" }
  ids <- csmi_ids(x)
  genes <- setdiff(names(x),c(id,"fov","FOV","X","Run_name","slide_ID","sample"))
  if (length(genes)<3) stop("Expected a wide cell-by-gene expression matrix with at least three gene columns.")
  tab<-data.frame(cell_id=ids,x[genes],check.names=FALSE)
  m<-xs_count_table_to_sparse(tab)
  control <- xs_control_feature(genes)
  neg <- Matrix::colSums(m[control,,drop=FALSE])
  m <- m[!control,,drop=FALSE]
  if (anyDuplicated(rownames(m))) stop("Duplicate gene names in expression matrix.")
  if(any(control))attr(m,"cosmx_controls") <- neg
  m
}
csmi_load_base <- xs_load_dataset
xs_load_dataset <- function(count_path, metadata_path, image_paths=NULL, transform_path=NULL,
  molecule_path=NULL,boundary_path=NULL,z=NULL,max_molecules=250000L,
  dataset_name="CosMx SMI dataset",pixel_size=NULL) {
  m <- xs_read_counts(count_path)
  controls <- attr(m,"cosmx_controls")
  md <- xs_read_cosmx_table(metadata_path)
  md$source_cell_id <- as.character(md[[csmi_col(md,c("cell_ID","cell_id","cell","CellId"))]])
  ids <- csmi_ids(md)
  # Canonical columns take precedence over original vendor cell_ID after namespacing.
  md$cell_id <- ids
  if ("cell_ID" %in% names(md)) md$cell_ID <- NULL
  px <- suppressWarnings(as.numeric(pixel_size))
  if (!length(px) || is.na(px)) px <- NULL
  if (!is.null(px) && (length(px)!=1 || !is.finite(px) || px<=0)) stop("Provide a positive microns-per-pixel value from the instrument configuration.")
  xc <- csmi_col(md,c("center_x","x_centroid","CenterX_global_um","CenterX_global_px","CenterX_local_px","CenterX","x"))
  yc <- csmi_col(md,c("center_y","y_centroid","CenterY_global_um","CenterY_global_px","CenterY_local_px","CenterY","y"))
  ispx <- grepl("_px$|^Center[XY]$",xc)
  if (ispx && is.null(px)) stop("CosMx pixel coordinates require pixel_size_um from the run configuration; no platform scale is assumed.")
  if (grepl("local",xc) && "fov" %in% names(md) && length(unique(md$fov))>1)
    stop("Multiple FOVs have local coordinates. Supply global coordinates, or split the manifest into one row per FOV.")
  md$center_x <- as.numeric(md[[xc]]) * if(ispx) px else 1
  md$center_y <- as.numeric(md[[yc]]) * if(ispx) px else 1
  # Do not let legacy coordinate aliases override canonical microns.
  md$x_centroid <- md$center_x;md$y_centroid <- md$center_y
  area <- csmi_col(md,c("Area.um2","cell_area","Area"),FALSE)
  if (!is.null(area)) {
    if (area=="Area" && is.null(px)) stop("Area is in pixels squared; supply pixel_size_um or Area.um2.")
    md$cell_area <- as.numeric(md[[area]]) * if(area=="Area") px^2 else 1
    md$volume <- md$cell_area
  }
  dapi <- csmi_col(md,c("Mean.DAPI","Mean_DAPI","Mean-DAPI","DAPI_raw"),FALSE)
  if (!is.null(dapi)) md$DAPI_raw <- as.numeric(md[[dapi]])
  if (is.null(controls) && "nCount_negprobes" %in% names(md)) {
    md$control_probe_counts <- as.numeric(md$nCount_negprobes)
    md$control_codeword_counts <- if("nCount_falsecode" %in% names(md)) as.numeric(md$nCount_falsecode) else 0
  }
  if (!is.null(controls)) {
    md$control_probe_counts <- as.numeric(controls[match(ids,names(controls))])
    md$control_codeword_counts <- 0
  }
  if (!"sample" %in% names(md)) md$sample <- xs_safe_name(dataset_name)
  if (!"condition" %in% names(md)) md$condition <- "Unspecified"
  # Use the existing registration/export pipeline with canonical micron metadata.
  tmp <- tempfile("csmi_import_");dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  cp <- file.path(tmp,"counts.rds");mp <- file.path(tmp,"metadata.csv")
  saveRDS(m,cp);utils::write.csv(md,mp,row.names=FALSE)
  if (length(image_paths) && "fov" %in% names(md) && length(unique(md$fov))>1 && is.null(transform_path))
    stop("Multi-FOV images require an explicit global micron-to-mosaic-pixel transform; local images need one manifest row per FOV.")
  if(length(image_paths) && is.null(transform_path) && grepl("global",xc)) {
    if(!all(c("CenterX_local_px","CenterY_local_px") %in% names(md)) || is.null(px))
      stop("A global-coordinate image requires local pixel coordinates plus calibration, or an explicit transform.")
    ox<-md$center_x/px-as.numeric(md$CenterX_local_px)
    oy<-md$center_y/px-as.numeric(md$CenterY_local_px)
    if(diff(range(ox))>2 || diff(range(oy))>2)stop("Inconsistent global/local offsets; provide an explicit image transform.")
    tr<-diag(c(1/px,1/px,1));tr[1:2,3]<- -c(stats::median(ox),stats::median(oy))
    transform_path<-file.path(tmp,"transform.csv")
    utils::write.table(tr,transform_path,sep=",",row.names=FALSE,col.names=FALSE)
  }
  ds <- csmi_load_base(cp,mp,image_paths,transform_path,NULL,NULL,z,max_molecules,dataset_name,px)
  ds$boundaries <- csmi_overlay(boundary_path,"boundary",px)
  ds$molecules <- csmi_overlay(molecule_path,"molecule",px,max_molecules)
  for(layer in c("boundaries","molecules")) {
    z<-ds[[layer]]
    if(!is.null(z) && nrow(z) && !any(z$cell %in% colnames(ds$object)))
      stop(layer," cell IDs do not match metadata; include matching fov and cell_ID columns.")
  }
  ds$object@misc$csmi_coordinate_source <- list(x=xc,y=yc,pixel_size_um=px,unit="micron")
  ds$raw_object <- ds$object
  ds
}
csmi_overlay <- function(path,type,pixel_size=NULL,max_rows=250000L) {
  if (is.null(path)) return(NULL)
  x <- xs_read_cosmx_table(path,if(type=="molecule") max_rows else Inf)
  xc <- csmi_col(x,c("x_global_um","x_global_px","vertex_x","x","x_local_px","x_location"))
  yc <- csmi_col(x,c("y_global_um","y_global_px","vertex_y","y","y_local_px","y_location"))
  pixel <- grepl("_px$",xc)
  if (pixel && is.null(pixel_size)) stop("Pixel-coordinate overlays require pixel_size_um.")
  id <- csmi_col(x,c("cell_ID","cell_id","cell","CellId"),FALSE)
  cell <- if(is.null(id)) rep(NA_character_,nrow(x)) else as.character(x[[id]])
  if (!is.null(id) && "fov" %in% names(x)) cell <- paste0("f",x$fov,"_c",cell)
  out <- data.frame(cell=cell,x=as.numeric(x[[xc]])*if(pixel)pixel_size else 1,
    y=as.numeric(x[[yc]])*if(pixel)pixel_size else 1)
  if(any(!is.finite(out$x)) || any(!is.finite(out$y))) stop("Overlay coordinates must be finite.")
  if(type=="molecule") {
    out$gene <- as.character(x[[csmi_col(x,c("target","gene","feature_name"))]])
    out$z <- NA_real_;out$qv <- NA_real_
    out <- out[!xs_control_feature(out$gene),,drop=FALSE]
    attr(out,"preview_note") <- paste("First",max_rows,"source rows; display preview only. CosMx has no Xenium Q20 filter.")
  }
  out
}
xs_load_manifest <- function(path,max_molecules=250000L) {
  man <- xs_validate_sample_info(xs_read_table(path,first_column_character=TRUE))
  if (!"directory" %in% names(man)) stop("Manifest requires directory.")
  parts <- lapply(seq_len(nrow(man)),function(i) {
    root <- path.expand(man$directory[i]);if(!grepl("^(/|[A-Za-z]:)",root))root<-file.path(dirname(path),root)
    files <- list.files(root,full.names=TRUE)
    choose <- function(field,pattern,required=FALSE) {
      if(field %in% names(man) && !is.na(man[[field]][i]) && nzchar(man[[field]][i])) {
        p <- man[[field]][i];if(!grepl("^(/|[A-Za-z]:)",p))p<-file.path(root,p)
        if(!file.exists(p))stop("Missing ",field,": ",p)
        return(p)
      }
      hit <- files[grepl(pattern,basename(files),ignore.case=TRUE)]
      if(length(hit)>1)stop("Ambiguous ",field," files; specify the filename in the manifest.")
      if(!length(hit)) { if(required)stop("Missing ",field," in ",root);return(NULL) }
      hit
    }
    pixel <- if("pixel_size_um" %in% names(man))man$pixel_size_um[i] else NULL
    xs_load_dataset(choose("counts","exprMat.*[.]csv([.]gz)?$|^cell_by_gene[.]csv([.]gz)?$|^counts[.]rds$",TRUE),
      choose("metadata","metadata.*[.]csv([.]gz)?$",TRUE),
      image_paths=choose("image","^morphology[.](jpg|png|tif|tiff)$"),
      transform_path=choose("transform","^micron_to_pixel[.]csv$"),
      boundary_path=choose("boundaries","^boundaries[.]csv([.]gz)?$"),
      molecule_path=choose("transcripts","^transcripts[.]csv([.]gz)?$"),
      dataset_name=man$sample[i],pixel_size=pixel,max_molecules=max_molecules)
  })
  xs_combine_datasets(parts,man,"CosMx multi-sample dataset")
}

xs_load_multiple_datasets <- function(count_paths,metadata_paths,sample_info=NULL,
 dataset_name="Uploaded multi-sample CosMx",pixel_size=NULL) {
 if(length(count_paths)!=length(metadata_paths))stop("Counts and metadata files need matching lengths.")
 man<-xs_validate_sample_info(sample_info,length(count_paths))
 parts<-lapply(seq_along(count_paths),function(i)xs_load_dataset(count_paths[i],metadata_paths[i],
   dataset_name=man$sample[i],pixel_size=if("pixel_size_um" %in% names(man))man$pixel_size_um[i] else pixel_size))
 xs_combine_datasets(parts,man,dataset_name)
}
csmi_fov_qc <- function(obj) {
 md<-obj[[]]
 if(!"sample" %in% names(md))md$sample<-"Sample"
 if(!"fov" %in% names(md))md$fov<-if("source_fov" %in% names(md))md$source_fov else "Unspecified"
 keys<-interaction(md$sample,md$fov,drop=TRUE,lex.order=TRUE)
 do.call(rbind,lapply(split(seq_len(nrow(md)),keys),function(ii) {
  x<-md[ii,,drop=FALSE]
  data.frame(sample=as.character(x$sample[1]),fov=as.character(x$fov[1]),cells=nrow(x),
   total_gene_transcripts=sum(x$nCount_CosMx),zero_count_cells=sum(x$nCount_CosMx==0),
   median_transcripts=median(x$nCount_CosMx),median_genes=median(x$nFeature_CosMx),
   median_area_um2=if("cell_area" %in% names(x))median(x$cell_area,na.rm=TRUE)else NA_real_,
   median_negative_pct=if("negative_control_pct" %in% names(x))median(x$negative_control_pct,na.rm=TRUE)else NA_real_)
 }))
}

csmi_read_image_fallback <- xs_read_image_preview
xs_read_image_preview <- function(path,max_dim=1600L) {
 if(is.null(path)||!file.exists(path))return(NULL)
 if(!grepl("[.]tiff?$",path,ignore.case=TRUE) || file.info(path)$size>500*1024^2)
   return(csmi_read_image_fallback(path,max_dim))
 a<-tryCatch(tiff::readTIFF(unname(path),info=TRUE),error=function(e)NULL)
 if(is.null(a))return(csmi_read_image_fallback(path,max_dim))
 h<-dim(a)[1];w<-dim(a)[2];description<-attr(a,"description")
 rows<-unique(round(seq(1,h,length.out=min(h,max_dim))));cols<-unique(round(seq(1,w,length.out=min(w,max_dim))))
 if(length(dim(a))==2) {
   a<-a[rows,cols,drop=FALSE]
   limits<-stats::quantile(a,c(.01,.995),na.rm=TRUE)
   a[]<-pmin(1,pmax(0,(a-limits[1])/max(diff(limits),.Machine$double.eps)))
 } else a<-a[rows,cols,,drop=FALSE]
 raster<-as.raster(a);raster<-raster[nrow(raster):1L,,drop=FALSE]
 px<-NULL
 if(length(description)) {
   config<-tryCatch(jsonlite::fromJSON(description),error=function(e)NULL)
   if(!is.null(config$ImPixelSize_nm))px<-as.numeric(config$ImPixelSize_nm)/1000
   if(is.null(px)) {
     xml<-tryCatch(xml2::read_xml(description),error=function(e)NULL)
     if(!is.null(xml)) {
       pixels<-xml2::xml_find_first(xml,"//*[local-name()='Pixels']")
       sx<-suppressWarnings(as.numeric(xml2::xml_attr(pixels,"PhysicalSizeX")))
       sy<-suppressWarnings(as.numeric(xml2::xml_attr(pixels,"PhysicalSizeY")))
       unit<-xml2::xml_attr(pixels,"PhysicalSizeXUnit")
       if(is.finite(sx) && is.finite(sy) && abs(sx-sy)<1e-10 && (is.na(unit)||unit %in% c("µm","um")))px<-sx
     }
   }
 }
 list(raster=raster,original_width=w,original_height=h,width=length(cols),height=length(rows),
   name=basename(path),pixel_size_um=px,preview_method="First TIFF plane; display-only 1–99.5% contrast and bounded resolution")
}
