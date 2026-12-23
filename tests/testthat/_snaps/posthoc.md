# extract_cluster_values handles invalid directories

    Code
      extract_cluster_values("invalid_ss_dir", file.path(subj_dir, "results"),
      "wisdom", "area", "lh")
    Condition
      Error in `extract_cluster_values()`:
      ! Super-subject directory does not exist: 'invalid_ss_dir'

---

    Code
      extract_cluster_values(file.path(subj_dir, "ss"), "invalid_res_dir", "wisdom",
      "thickness", "rh")
    Condition
      Error in `extract_cluster_values()`:
      ! Results directory does not exist: 'invalid_res_dir'

# We extract_cluster_values with missing stack_names.txt

    Code
      extract_cluster_values(file.path(subj_dir, "ss"), file.path(subj_dir), "wisdom",
      "area", "lh")
    Condition
      Error in `extract_cluster_values()`:
      x Cannot find 'stack_names.txt' in '<fs7>'.
      i Is this a verywise results directory?

# extract_cluster_values with invalid term

    Code
      extract_cluster_values(file.path(subj_dir, "ss"), file.path(subj_dir, "results"),
      "invalid_term", "thickness", "lh")
    Condition
      Error in `extract_cluster_values()`:
      x Term "invalid_term" is not in 'stack_names.txt'.
      i Available terms: "(Intercept)", "sexMale", "age", or "wisdom".

# extract_cluster_values finds the cluster map of the requested mtc

    Code
      extract_cluster_values(file.path(subj_dir, "ss"), res_dir, term = "wisdom",
      measure = "area", hemi = "lh", mtc = "rft")
    Condition
      Error in `extract_cluster_values()`:
      ! Could not find a unique "rft" cluster map for term "wisdom" in '<res_dir>'.
      i Looked for files matching `^lh.area.stack4\.grf\.th30\.[a-z]+\.sig\.ocn\.mgh$` (0 found).

# generate_gitignore says what it keeps and leaves out

    Code
      generate_gitignore(res_dir)
    Message
      i Add these lines to
        '<res_dir>/.gitignore':
      # >>> verywise: group-level results only (generate_gitignore()) >>>
      /**
      !/**/
      !/**/.gitignore
      !/**/stack_names.txt
      !/**/*.model.summary.yml
      !/**/*.meta.summary.yml
      !/**/*.coef.mgh
      !/**/*.sig.ocn.mgh
      !/**/*.aic.mgh
      !/**/*.r2.mgh
      !/**/*.r2adj.mgh
      !/**/*.r2c.mgh
      !/**/*.r2m.mgh
      !/**/*.icc.mgh
      !/**/*.icc[0-9]*.mgh
      !/fed/A.tar.gz
      # <<< verywise <<<
      v Keeps 10 files (<size>)
      i Leaves out 12:
        super-subject matrices: 1
        lists of observation IDs: 1
        residuals: 1
        data tables (e.g. phenotype files): 1
        TFCE permutations: 1
        file-backed matrices: 1
        logs: 1
        archives not made by compress_local(): 1
        maps not asked for: 4
      i Also there, if you want them: singular, se, p, tfce.p (with `fit` or
        `include`).

# generate_gitignore escapes paths and checks its arguments

    Code
      generate_gitignore(res_dir, fit = "rsq")
    Condition
      Error in `generate_gitignore()`:
      ! Unknown `fit` map: "rsq".
      i Choose from "aic", "r2", "r2adj", "sigma", "r2c", "r2m", "icc", "singular", "lambda", "sigma2", or "tau2".

---

    Code
      generate_gitignore(res_dir, include = "coef")
    Condition
      Error in `generate_gitignore()`:
      ! Unknown `include` map: "coef".
      i Choose from "se", "p", "fdr", "tfce.p", "maxt.p", or "cov".

