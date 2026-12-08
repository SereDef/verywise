# missing formula or unknown outcome throws an error

    Code
      run_vw_fed_local(site_name = "site1", formula = "some ~ silly + formula",
        pheno = file.path(subj_dir, "site1", "phenotype.csv"), subj_dir = file.path(
          subj_dir, "site1"), outp_dir = outp_dir)
    Message
      -- Distributed linear mixed model (step 1: local) --- verywise <version> --
    Condition
      Error in `check_formula()`:
      ! `formula` must be a formula, e.g. `vw_thickness ~ age`.

---

    Code
      run_vw_fed_local(site_name = "site1", formula = vw_pokemon ~ sex + age, pheno = file.path(
        subj_dir, "site1", "phenotype.csv"), subj_dir = file.path(subj_dir, "site1"),
      outp_dir = outp_dir)
    Message
      -- Distributed linear mixed model (step 1: local) --- verywise <version> --
    Condition
      Error in `check_measure()`:
      x "pokemon" is not a brain surface measure.
      i Use one of "thickness", "area", "area.pial", "curv", "jacobian_white", "pial", "pial_lgi", "sulc", "volume", "w_g.pct", "white.H", or "white.K", e.g. `vw_thickness ~ age`.

# missing subj_dir throws an error

    Code
      run_vw_fed_local(site_name = "site1", formula = test_formula, pheno = file.path(
        subj_dir, "site1", "phenotype.csv"), subj_dir = file.path(subj_dir,
        "nonexistent_dir"), outp_dir = outp_dir)
    Message
      -- Distributed linear mixed model (step 1: local) --- verywise <version> --
      * Outcome: Left hemisphere - Cortical surface area (white surface)
      * Model: ~ sex + age
      * Site: site1
      
      -- User input validation and set-up --------------------------------------------
      \ Input and output paths
    Condition
      Error in `ensure_dir()`:
      ! `subj_dir` specified ('fixtures/fed/nonexistent_dir') does not exist.
    Message
      x Input and output paths [<time>]
      

# pheno missing folder_id column throws an error

    Code
      run_vw_fed_local(site_name = "site1", formula = test_formula, pheno = pheno,
        subj_dir = file.path(subj_dir, "site1"), outp_dir = outp_dir)
    Message
      -- Distributed linear mixed model (step 1: local) --- verywise <version> --
      * Outcome: Left hemisphere - Cortical surface area (white surface)
      * Model: ~ sex + age
      * Site: site1
      
      -- User input validation and set-up --------------------------------------------
      \ Input and output paths
      v Input and output paths [<time>]
      
      \ Check settings and prepare environment
      v Check settings and prepare environment [<time>]
      
      \ Load and transform phenotype
    Condition
      Error in `check_data_frame()`:
      ! Folder ID "folder_id" not found in data.
    Message
      x Load and transform phenotype [<time>]
      

