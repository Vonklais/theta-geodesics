# -*- coding: utf-8 -*-
"""Paths and the call of the C++ program (program/driver.cpp must be compiled first)."""
from pathlib import Path
import subprocess, sys
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
DRIVER = ROOT / 'program' / ('driver.exe' if sys.platform == 'win32' else 'driver')
def driver(lines):
    """lines 'D a1 a2 a3 x1 x2 x3 v1 v2 v3 s force' (direct) or 'I a1 a2 a3 x1 x2 x3 y1 y2 y3' (inverse)"""
    return subprocess.run([str(DRIVER)], input='\n'.join(lines), capture_output=True, text=True, check=True).stdout.strip().split('\n')
