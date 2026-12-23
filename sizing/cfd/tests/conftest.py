"""Put the sizing package root on sys.path so `from cfd...` imports resolve.

pytest only adds the tests directory (or the rootdir) for these modules, and
most test files import `cfd` without extending sys.path themselves.
"""
import sys
from pathlib import Path

SIZING_ROOT = Path(__file__).resolve().parents[2]
if str(SIZING_ROOT) not in sys.path:
    sys.path.insert(0, str(SIZING_ROOT))
