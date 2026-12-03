# Same as paths.R, for the map script.
# Run with --out=overleaf to write to the slides' Overleaf clone

import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
repo_out = os.path.join(here, "../../output/figures/cil_seminar")
overleaf_out = "/project/cil/home_dirs/mdefranciosi/repo/slides-take-stock-overleaf/figures"


def out_dir(part):
    root = overleaf_out if "--out=overleaf" in sys.argv else repo_out
    os.makedirs(os.path.join(root, part), exist_ok=True)
    return os.path.abspath(os.path.join(root, part))
