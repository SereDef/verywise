# build_minimal_pheno errors on duplicated sessions

    Code
      build_minimal_pheno(bad)
    Condition
      Error in `FUN()`:
      ! Sessions must be a non-empty character vector with unique labels.

# check_roi_associations errors on duplicated ROI names

    Code
      check_roi_associations(assoc, simulate_other_rois = FALSE)
    Condition
      Error in `check_roi_associations()`:
      ! 'roi_associations' contains duplicated ROI names. That is not allowed.

# build_minimal_pheno errors on n_subjects <= 0

    Code
      build_minimal_pheno(bad)
    Condition
      Error in `FUN()`:
      ! n_subjects must be a positive integer for site 'X'

# check_roi_associations errors on non-numeric association vector

    Code
      check_roi_associations(assoc, simulate_other_rois = FALSE)
    Condition
      Error in `FUN()`:
      ! is.numeric(x) && !is.null(names(x)) is not TRUE

# check_sim_pheno handles the other predictor types

    Code
      v(factor(c("a", "b", "c")))
    Condition
      Error in `as_numeric_predictor()`:
      x Cannot use "x" to simulate an association: it is categorical with 3 levels, so a single coefficient is ambiguous.
      > Add a numeric (dummy) column to `pheno` and name that in `roi_associations` instead.

# check_sim_pheno errors when required column is missing

    Code
      check_sim_pheno(pheno, ds_single, assoc)
    Condition
      Error in `check_sim_pheno()`:
      ! 'pheno' is missing required column(s): age

# check_sim_pheno errors when pheno=NULL but associations exist

    Code
      check_sim_pheno(NULL, ds_single, assoc)
    Condition
      Error in `check_sim_pheno()`:
      ! If associations are specified a matching phenotype must be provided

# simulate_freesurfer_data errors when simulate_other_rois=FALSE and roi_associations empty

    Code
      simulate_freesurfer_data(path = tmp, pheno = pheno_fs, roi_associations = list(),
      simulate_other_rois = FALSE, hemi = "lh", verbose = FALSE)
    Condition
      Error in `check_roi_associations()`:
      ! simulate_other_rois is FALSE but roi_associations is empty! No data is simulated.

# check_roi_associations errors on empty list when simulate_other_rois=FALSE

    Code
      check_roi_associations(list(), simulate_other_rois = FALSE)
    Condition
      Error in `check_roi_associations()`:
      ! simulate_other_rois is FALSE but roi_associations is empty! No data is simulated.

# build_minimal_pheno errors on missing spec keys

    Code
      build_minimal_pheno(list(X = list(sessions = "01")))
    Condition
      Error in `FUN()`:
      ! Each element of data_structure must contain 'sessions' and 'n_subjects'.

---

    Code
      build_minimal_pheno(list(X = list(n_subjects = 5)))
    Condition
      Error in `FUN()`:
      ! Each element of data_structure must contain 'sessions' and 'n_subjects'.

# simulate_freesurfer_data errors on negative vw_sd

    Code
      simulate_freesurfer_data(path = tmp, pheno = pheno_fs, roi_associations = list(
        temporalpole = c(age = 0.3)), hemi = "lh", vw_sd = -0.1, verbose = FALSE)
    Condition
      Error in `simulate_freesurfer_data()`:
      ! vw_sd >= 0 is not TRUE

