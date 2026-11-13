CosmxFlow - example files for "Upload CosMx files"
===================================================
Bruker CosMx SMI human liver: FOV001 of normal liver (503 cells) and
hepatocellular carcinoma (868 cells), 1,000-plex panel, with morphology images.

On Data Upload choose "Upload CosMx files"; "One ZIP per sample" is already
selected.
  1. Sample ZIP files   select all the ZIP files below (Ctrl+click)
  2. Sample manifest    sample_manifest.csv (fills in condition, donor, species
                        and accession; rows are matched to the ZIPs by sample name)
  3. Check the "Uploaded samples" grid and click Load dataset.

The built-in examples on Data Upload ("Built-in normal liver vs liver cancer"
and "Built-in normal liver field with microscopy") load these same files from
the app's dist folder, so they give the same dataset as this upload.

Each ZIP holds one sample and is named after it (the file name is the sample
name). Inside are that sample's count table and cell metadata, plus the
morphology image, the micron-to-pixel transform, the cell boundaries and the
transcripts.
The files are recognized by their names.

Files
  HCC.zip               HCC.csv.gz (exprMat counts), HCC_metadata.csv,
                        HCC_morphology.jpg, HCC_micron_to_pixel.csv,
                        HCC_boundaries.csv, HCC_transcripts.csv
  Normal.zip            the same files for Normal
  sample_manifest.csv   HCC and Normal (one donor each)
