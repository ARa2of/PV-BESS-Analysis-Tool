import sys
from pathlib import Path

# The workflow, the page and their helper modules import as top-level modules, as on PERD.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
