# We significant_cluster_stats with missing stack_names.txt

    Code
      significant_cluster_stats("mean", file.path(subj_dir, "ss"), file.path(subj_dir),
      "wisdom", "area", "lh")
    Condition
      Error in `significant_cluster_stats()`:
      ! Cannot find 'stack_names.txt' in '<fs7>'.
      i Results folder is incorrect or corrupted.

# significant_cluster_stats with invalid term

    Code
      significant_cluster_stats("mean", file.path(subj_dir, "ss"), file.path(subj_dir,
        "results"), "invalid_term", "thickness", "lh")
    Condition
      Error in `significant_cluster_stats()`:
      ! Term "invalid_term" not found in 'stack_names.txt'.

# significant_cluster_stats finds the cluster map of the requested mtc

    Code
      significant_cluster_stats("mean", file.path(subj_dir, "ss"), res_dir, term = "wisdom",
      measure = "area", hemi = "lh", mtc = "rft")
    Condition
      Error in `significant_cluster_stats()`:
      ! Could not find a unique "rft" cluster map for term "wisdom" in '<res_dir>'.
      i Looked for files matching `^lh.area.stack4\.grf\.th30\.[a-z]+\.sig\.ocn\.mgh$` (0 found).

