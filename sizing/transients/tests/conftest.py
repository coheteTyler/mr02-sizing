import sys
from pathlib import Path

WORK_DIR = str(Path(__file__).resolve().parents[3])
if WORK_DIR not in sys.path:
    sys.path.insert(0, WORK_DIR)
