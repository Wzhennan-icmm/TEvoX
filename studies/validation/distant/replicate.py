#!/usr/bin/env python3
"""A separate, locked replication after introducing the cross-locus proximity veto."""
from argparse import ArgumentParser
from pathlib import Path
import challenge


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    challenge.PARTITIONS['replicate'] = (706189, 24)
    challenge.LOCKS['replicate'] = '463b5d6178dc5e613180b6a4ae6424607fd2507604ebd88acf6f8e14f5ae9207'
    print(challenge.generate('replicate', args.output)['partition_sha256'])
