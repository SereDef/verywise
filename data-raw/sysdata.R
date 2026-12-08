# Build the internal data in R/sysdata.rda.
#
# aparc.annot: the Desikan-Killiany (aparc) annotation of fsaverage, for both
# hemispheres. Requires FreeSurfer and the freesurferformats package.
# NOTE: `R/sysdata.rda` may hold other objects too: load it first and re-save
# everything when updating a single object.

fs_home = "/Applications/freesurfer/7.4.1"
hemis <- c("lh", "rh")
aparc.annot <- lapply(hemis, function(hemi){
  annot_file <- file.path(fs_home, "subjects/fsaverage/label",
                          paste0(hemi, ".aparc.annot"))
  freesurferformats::read.fs.annot(annot_file)})
names(aparc.annot) <- hemis
usethis::use_data(aparc.annot, internal = TRUE, overwrite = TRUE)
