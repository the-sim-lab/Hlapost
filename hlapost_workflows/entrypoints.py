"""Resolve bundled references before importing either of the paper's original CLIs."""
import os
from .resources import reference_dir


def genotype():
    os.environ["HLAPOST_REFERENCE_DIR"] = str(reference_dir())
    from hlapost import main
    return main()


def expression():
    os.environ["HLAPOST_REFERENCE_DIR"] = str(reference_dir())
    from hlapost_beta import main
    return main()
