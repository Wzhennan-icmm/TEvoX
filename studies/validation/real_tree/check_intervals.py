"""Independently validate local FASTAs using py2bit and the saved intervals."""
import argparse
import json
from pathlib import Path
import py2bit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', type=Path, required=True)
    p.add_argument('--panels', type=Path, required=True)
    args = p.parse_args()
    verified = 0
    for db, regions in json.loads((args.panels / 'regions.json').read_text()).items():
        ref = py2bit.open(str(args.data / (db + '.2bit')))
        for window, row in regions.items():
            bases = ref.sequence(row['contig'], row['start'], row['end']).upper()
            observed = (args.panels / window / (db + '.fa')).read_text().splitlines()
            if observed[0] != '>' + db + '_' + window or bases != ''.join(observed[1:]):
                raise ValueError((db, window))
            verified += len(bases)
        ref.close()
    print('Checked bases:', verified)


if __name__ == '__main__':
    main()
