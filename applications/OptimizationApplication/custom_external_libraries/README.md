# custom_external_libraries

Third-party sources that are compiled together with the OptimizationApplication.

## OpenSubdiv/

OpenSubdiv (Pixar) as **plain files** (no `.git`, no submodule), used for the Catmull-Clark limit surface evaluation of the subdivision shape control (`custom_utilities/control/catmull_clark_limit_core.*`).

| File | Purpose |
|---|---|
| `update_opensubdiv.py` | downloads a release zip, verifies it against the pinned commit, prunes docs/examples/regression tests, replaces `OpenSubdiv/` |
| `opensubdiv.cmake` | builds Sdc + Vtr + Far of the vendored sources as a static PIC library `KratosOptimizationOpenSubdiv` |
| `OpenSubdiv/VENDORED.txt` | written by the script: tag, commit, date, what was removed |

Install / update (needs network once, Python >= 3.8, standard library only):

    python3 update_opensubdiv.py                  # default release (see DEFAULT_TAG in the script)
    python3 update_opensubdiv.py --tag v3_6_1     # pinned alternatives: v3_6_0, v3_6_1, v3_7_0, v3_8_0
    python3 update_opensubdiv.py --zip x.zip      # offline, with a zip downloaded by hand (still verified)
    python3 update_opensubdiv.py --full           # keep documentation/examples/regression (about 110 MB)
    python3 update_opensubdiv.py --remove-nested-git   # the target currently is a clone or a submodule

Then `git add custom_external_libraries/OpenSubdiv` and commit like any other source. Only `opensubdiv/{sdc,vtr,far}` is compiled;
the rest of `opensubdiv/` (Osd, Bfr, Hbr) is kept so that a vendored copy stays a complete library.
License: see `OpenSubdiv/LICENSE.txt` and `NOTICE.txt` (modified Apache 2.0, keep them when you redistribute binaries).

Build switch: `-DOPTIMIZATION_APPLICATION_USE_OPENSUBDIV=ON` (default). With `OFF` nothing of OpenSubdiv is built, the
application compiles as before and `KratosOA.ControlUtils.CatmullClarkLimitCore.IsAvailable()` returns `False`.
