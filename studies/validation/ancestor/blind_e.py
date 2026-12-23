"""Draw a fresh alpha.13 C replicate. Do not score predictions here."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'multihop'))
import blind_generate

if __name__ == '__main__':
    blind_generate.SEEDS['C'] = 7712567
    blind_generate.generate(Path(sys.argv[1]), 'C')
