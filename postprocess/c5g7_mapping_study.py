#!/usr/bin/env python3
"""Compare C5G7 2D runs at several mapping degrees against the transport reference.

The reference, examples/2D_C5G7/c5g7_transport.ref, is a FEMFFUSION-format file
holding the published k-effective 1.186550 and the 51x51 pin power map. Note it
spells the headline "Neutronic Power" where the code writes "Neutron Power", so
both spellings are accepted here rather than editing the reference data.

Usage:  python3 postprocess/c5g7_mapping_study.py <results.csv> <out-file>...
"""
import sys
import os
import numpy as np

sys.path.append(os.path.join(os.path.dirname(__file__)))
from utils import (get_eigenvalues, get_mesh_size, parse_file,
                   compare_eig, comparePowerC5G7)

REFERENCE = 'examples/2D_C5G7/c5g7_transport.ref'


def read_power(filename):
    """Pin power map, accepting either spelling of the headline."""
    size = get_mesh_size(filename)
    n_lines = size[1] * size[2]
    for headline in ('Neutron Power', 'Neutronic Power'):
        power = parse_file(filename, begin=headline, n_max_lines=n_lines)
        if power:
            return power
    raise RuntimeError('no power distribution found in ' + filename)


def main(argv):
    ref_k = get_eigenvalues(REFERENCE)[0]
    ref_power = read_power(REFERENCE)

    print(f'reference: k = {ref_k:.6f}, {len(ref_power)} cells, '
          f'{sum(1 for p in ref_power if abs(p) > 1e-4)} of them fuelled')
    print()
    header = (f"{'refs':>4} {'map':>4} {'cells':>8} {'k-eff':>10} {'pcm':>7} "
              f"{'AVG %':>7} {'MAX %':>7} {'RMS %':>7} {'MRE %':>7}")
    print(header)
    print('-' * len(header))

    for entry in argv:
        refs, mdeg, out = entry.split(':', 2)
        if not os.path.exists(out):
            print(f'{refs:>4} {mdeg:>4}  missing {out}')
            continue

        k = get_eigenvalues(out)[0]
        power = read_power(out)
        if len(power) != len(ref_power):
            print(f'{refs:>4} {mdeg:>4}  size mismatch '
                  f'{len(power)} vs {len(ref_power)}')
            continue

        # The reference and the run use different power normalisations.
        scale = sum(ref_power) / sum(power)
        power = [p * scale for p in power]

        avg, mx, rms, mre = comparePowerC5G7(power, ref_power)
        size = get_mesh_size(out)
        print(f'{refs:>4} {mdeg:>4} {size[0]*size[1]:>8} {k:>10.6f} '
              f'{compare_eig(k, ref_k):>7.1f} '
              f'{avg:>7.2f} {mx:>7.2f} {rms:>7.2f} {mre:>7.2f}')


if __name__ == '__main__':
    main(sys.argv[1:])
