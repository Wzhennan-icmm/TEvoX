"""Use the production window and return-coordinate rules."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_windows import audit,near_conflicts,read_window,ret,window
