"""The supplemental panel exactly repeats C's simulation with a different seed."""
from argparse import ArgumentParser
from pathlib import Path
import blind_generate

if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    blind_generate.SEEDS['C'] = 5317823
    blind_generate.generate(a.output,'C')
