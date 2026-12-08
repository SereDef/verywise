# setup_freesurfer() errors clearly without FREESURFER_HOME

    Code
      setup_freesurfer(NULL, verbose = FALSE)
    Condition
      Error in `setup_freesurfer()`:
      ! FREESURFER_HOME needs to be specified or set up.

---

    Code
      setup_freesurfer("", verbose = FALSE)
    Condition
      Error in `setup_freesurfer()`:
      ! FREESURFER_HOME needs to be specified or set up.

# setup_freesurfer() rejects a directory that is not FreeSurfer

    Code
      setup_freesurfer(not_fs, verbose = FALSE)
    Condition
      Error in `setup_freesurfer()`:
      ! '<dir>' is not a FREESURFER_HOME directory.

# setup_freesurfer() errors when the setup script fails

    Code
      setup_freesurfer(fs_home, verbose = FALSE)
    Condition
      Error in `setup_freesurfer()`:
      ! '<dir>' is not a FREESURFER_HOME directory.

