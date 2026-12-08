# get_mesh_edges rejects unknown templates

    Code
      get_mesh_edges("fsaverage99", "lh", verbose = FALSE)
    Condition
      Error in `get_mesh_edges()`:
      x Unknown FreeSurfer template: "fsaverage99".
      i See `count_vertices()` for the supported templates.

# get_mesh_edges errors informatively when the surface is missing

    Code
      get_mesh_edges("fsaverage5", "lh", FS_HOME = tempfile("nope"), cache_dir = withr::local_tempdir(),
      verbose = FALSE)
    Condition
      Error in `get_mesh_edges()`:
      x Could not find the fsaverage5 lh surface.
      i Looked for '<tmp>/<dir>/subjects/fsaverage5/surf/lh.white'.
      > Check that FreeSurfer is installed and `FREESURFER_HOME` is set, or pass `FS_HOME` explicitly.

# create_mesh_edges rejects an unknown template or missing surface

    Code
      create_mesh_edges(fs_template = "fsaverage99", hemi = "lh", outp_path = out)
    Condition
      Error in `create_mesh_edges()`:
      ! Unknown FreeSurfer template: "fsaverage99".

---

    Code
      create_mesh_edges(freesurfer_home = out, fs_template = "fsaverage3", hemi = "lh",
        outp_path = out)
    Condition
      Error in `create_mesh_edges()`:
      x Surface not found: '<tmp>/<dir>/subjects/fsaverage3/surf/lh.white'
      > Check `freesurfer_home`.

