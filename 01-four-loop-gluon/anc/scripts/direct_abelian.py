"""Shared paths for the scripts of this package.

ROOT is the package root. FORM is needed only for the inverse Mellin
transform: set the FORM environment variable or put `form` on PATH.
(The module name is kept from the original working tree.)
"""
import os
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FORM = Path(os.environ.get('FORM') or shutil.which('form') or 'form')
