#!/bin/bash
# Fail if the commits in BASE..HEAD bring back files that were purged from
# KAMEL history on 2026-12-07 (experimental AUG data). A branch built on the
# history before that date carries them; rebase it onto the current main.
#
# Usage: ci/check_purged_history.sh <base-revision> [<head-revision>]
set -eu

base=$1
head=${2:-HEAD}

purged_paths=(
    profiles
    profiles_real
    profiles_parab/Da.dat
    python/pyABC/testing/gpec
    python/pyABC/testing/test_pyABC.ipynb
    python/KiLCA_interface/tutorial/example.ipynb
    python/kilca_interface/tutorial/example.ipynb
    python/KiLCA_interface/tutorial/poloidal_spectrum_scan.ipynb
    python/kilca_interface/tutorial/poloidal_spectrum_scan.ipynb
    Documentation/silxview.png
    Documentation/silxview_output_linearrun.png
    Documentation/silxview_output_parscan.png
    Documentation/silxview_output_timeevol.png
    docs/plans/2026-09-21-kim-aug-balance-acceptance.md
    matlab/coil/out
)

purged_blobs="
01189b32d9dca6707a5d5f741ff74c66d4f8359b
07d3198c4ee5349c6660fcadd6d2ae3e3c3e9223
09e0981e9e1812a71a0b06e23be9239049cc0322
10b7fd55491eec7d7199af29f72ff17b68edc431
10e2a38d890251d4d3c1b598d2dd16acaf5bc662
160bc0729dd9a35ec7cdb17987c606baffd9dab8
16af0d2c9afb359b6b00cd70ce37ae56baf6d0ec
1db0687a8e800d3f0c352be463ef26e5c09380de
1dbb5461a38568ae81396c451c43e81277c6dd33
1fa2919e35da2f650e1e4f492bda0f5eb5487c48
214169643aebd800b96d161af6f66d8f26b22725
28995a2128d4a9127bcab584d3f4f3967ae56112
422abd2db4aa582c0bdee2f0a87108d5e7aa893a
46decf8bf02aea85ab1e3aff92cdb1675d2b30f1
57bde349ef956223c697d5614a04cc10a0f55a4d
6d0ac69bd94b3d98ef05341bcd2e434265c4e1f3
6e57fb24b2503abcf6a2eba633f0d3e4d9e42871
70366b91c2fbfb5fba6fe6b3dbd83352e03b3a9d
77d3890d43cadd7e9ab57d8df45c8d2688066235
7c253cde856111cc3033177f735ab82da0c67e15
8f747b8713790fec079d18fe100de57db45952f2
983b752eadd5da12c6e6e7ebb869426a90a860e4
993b933f2787f05f692e088fd75730ac72b83cbc
9c74414d7ae142c6ee60384416fa3f685226424e
ab0d38bea2f447c889c433e24f7a7de0b0cdb5c3
c000efbb494d6135d311759d0f7a2052d1e98c9e
d089cb77e753eea171fe469d182d8a8f9c9f1741
dc8a5579e7e05193d134c1f741e29301ed76027c
dcf8b2ef77602449a4ffb7b861e885333b06eb4c
eea3fa9c9a33f98008300150fdcaeca8b348d12b
ef1d56898817879697be6c8457f5096098a324bd
f522aaa60f9ba30f6e9a674ffc179d2224a8f108
fa0a06832761861bd28ee99e69069595f3a2cac2
fb6d0b033c58e30ab780e4d3d7c4a578f692bc8b
fbe9a207377566cdcfb88f9a960787b08e148237
ff45764580fa2e9aa9c76b74b62197b84bdc0632
"

status=0

commits=$(git log --format='%h %s' "$base..$head" -- "${purged_paths[@]}")
if [ -n "$commits" ]; then
    echo "error: commits touch paths purged from KAMEL history:" >&2
    echo "$commits" | head -20 >&2
    status=1
fi

blobs=$(git rev-list --objects "$base..$head" | cut -c1-40 |
    grep -F -x -f <(printf '%s\n' $purged_blobs) || true)
if [ -n "$blobs" ]; then
    echo "error: $(echo "$blobs" | wc -l | tr -d ' ') purged file version(s) are back in history." >&2
    echo "This branch is built on KAMEL history from before 2026-12-07." >&2
    echo "Rebase it onto the current main: git rebase --onto origin/main <old-fork-point>" >&2
    status=1
fi

exit "$status"
