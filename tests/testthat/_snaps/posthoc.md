# extract_cluster_stats handles invalid directories

    Code
      extract_cluster_stats("mean", "invalid_ss_dir", file.path(subj_dir, "results"),
      "wisdom", "area", "lh")
    Condition
      Error in `extract_cluster_stats()`:
      ! Super-subject directory does not exist: 'invalid_ss_dir'

---

    Code
      extract_cluster_stats("mean", file.path(subj_dir, "ss"), "invalid_res_dir",
      "wisdom", "thickness", "rh")
    Condition
      Error in `extract_cluster_stats()`:
      ! Results directory does not exist: 'invalid_res_dir'

# We extract_cluster_stats with missing stack_names.txt

    Code
      extract_cluster_stats("mean", file.path(subj_dir, "ss"), file.path(subj_dir),
      "wisdom", "area", "lh")
    Condition
      Error in `extract_cluster_stats()`:
      x Cannot find 'stack_names.txt' in '<fs7>'.
      i Is this a verywise results directory?

# extract_cluster_stats with invalid term

    Code
      extract_cluster_stats("mean", file.path(subj_dir, "ss"), file.path(subj_dir,
        "results"), "invalid_term", "thickness", "lh")
    Condition
      Error in `extract_cluster_stats()`:
      x Term "invalid_term" is not in 'stack_names.txt'.
      i Available terms: "(Intercept)", "sexMale", "age", or "wisdom".

# extract_cluster_stats finds the cluster map of the requested mtc

    Code
      extract_cluster_stats("mean", file.path(subj_dir, "ss"), res_dir, term = "wisdom",
      measure = "area", hemi = "lh", mtc = "rft")
    Condition
      Error in `extract_cluster_stats()`:
      ! Could not find a unique "rft" cluster map for term "wisdom" in '<res_dir>'.
      i Looked for files matching `^lh.area.stack4\.grf\.th30\.[a-z]+\.sig\.ocn\.mgh$` (0 found).

