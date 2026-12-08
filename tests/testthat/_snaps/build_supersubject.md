# build_supersubject errors if missing folders exceed error_cutoff

    Code
      build_supersubject(subj_dir = subj_dir, folder_ids = too_many_missing_folders,
        supsubj_dir = supsubj_dir, measure = measure, hemi = hemi, fs_template = fs_template,
        n_cores = n_cores, error_cutoff = error_cutoff, save_rds = FALSE, verbose = FALSE)
    Message
      \ Build (lh, area) super-subject matrix
    Condition
      Error:
      x 3 observations specified in phenotype were not found in `subj_dir`.
      i Is your `folder_id` correctly specified?
      i See the 'lh.area.issues.log' file for details.
    Message
      x Build (lh, area) super-subject matrix [<time>]
      

# subset_supersubject errors when too many IDs are missing

    Code
      subset_supersubject(supsubj_dir = supsubj_dir, supsubj_file = supsubj_file,
        folder_ids = c(folder_ids[1:6], 1:25), new_supsubj_dir = new_supsubj_dir,
        fs_template = fs_template)
    Message
      \ Read super-subject file from: '<tmp>...
    Condition
      Error:
      x 25 observations specified in phenotype were not found in `subj_dir`.
      i Is your `folder_id` correctly specified?
      i See the 'lh.area.issues.log' file for details.
    Message
      x Read super-subject file from: '<tmp>...
      

