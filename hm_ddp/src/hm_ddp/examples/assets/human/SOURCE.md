`human.npz` is made by `build.py` from the base mesh of MakeHuman (`base.obj`) and its rig for
the CMU motion capture skeleton (`rig.cmu_mb.json`, `weights.cmu_mb.json`), taken from the
folder `src/anny/data/mpfb2` of https://github.com/naver/anny at commit
8f35dc2df1c4062fd2fae86734f9705de50c0c2b. These files are CC0 (public domain), see
`LICENSE.md`. The script keeps the body, adds simple clothes and at most four bones per vertex.
