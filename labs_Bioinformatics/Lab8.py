"""Lab 8: DNA pattern analysis and Smith-Waterman local alignment."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

DNA = 'cggactgatctatctaaaaaaaaaaaaaaaaaaaaaaaaaaacgtagcatctatcgatctatctagcgatcta'
FIRST = '0111000010101011'
SECOND = '1101001100110010'


def load_dna(filename=None):
    lines = Path(filename).read_text().splitlines() if filename else [DNA]
    if sum(line.startswith('>') for line in lines) > 1:
        raise ValueError('Please supply one FASTA record.')
    dna = ''.join(''.join(line.split()) for line in lines
                  if not line.startswith('>')).upper()
    if not dna or any(base not in 'ACGT' for base in dna):
        raise ValueError('DNA must contain only A, C, G and T.')
    return dna


def pattern_values(dna):
    letters = np.array(list(dna.upper()))
    n = len(letters)
    if not n:
        raise ValueError('Empty sequence')
    gc = 100 * np.isin(letters, ['G', 'C']).mean()
    # Average the proportion of matching symbols at each nonzero shift.
    ic = 100 * np.mean([(letters[:-d] == letters[d:]).mean()
                        for d in range(1, n)]) if n > 1 else 0.0
    return float(gc), float(ic)


def scan_pattern(dna, width=30):
    if not 1 <= width <= len(dna):
        raise ValueError('Window size must be between 1 and sequence length.')
    return np.array([pattern_values(dna[i:i + width])
                     for i in range(len(dna) - width + 1)])


def draw_pattern(points, show=True):
    center = points.mean(axis=0)
    positions = np.arange(1, len(points) + 1)
    fig, (scatter, profile) = plt.subplots(2, 1, figsize=(9, 9))
    scatter.scatter(points[:, 0], points[:, 1], alpha=.7, label='Windows')
    scatter.plot(*center, 'D', markersize=9, label='Center of weight')
    scatter.set(xlabel='GC percentage', ylabel='Kappa IC (%)', title='DNA pattern')
    profile.plot(positions, points[:, 0], label='GC percentage')
    profile.plot(positions, points[:, 1], label='Kappa IC')
    profile.set(xlabel='Window start (1-based)', ylabel='Percentage', title='Sliding-window profile')
    for ax in (scatter, profile):
        ax.legend()
        ax.grid(alpha=.25)
    fig.tight_layout()
    output = Path(__file__).with_name('dna_pattern_v2.png')
    fig.savefig(output, dpi=150)
    print('Saved:', output)
    if show:
        plt.show()
    plt.close(fig)
    return center


def local_alignment(a, b, match=10, mismatch=-5, gap=-7):
    h = np.zeros((len(a) + 1, len(b) + 1), dtype=int)
    for i, x in enumerate(a, 1):
        for j, y in enumerate(b, 1):
            h[i, j] = max(0, h[i-1, j-1] + (match if x == y else mismatch),
                          h[i-1, j] + gap, h[i, j-1] + gap)
    end = tuple(map(int, np.unravel_index(h.argmax(), h.shape)))
    i, j = end
    top, bottom = [], []
    # Recover the path directly from the score matrix.
    while h[i, j] > 0:
        value = h[i, j]
        if i and j and value == h[i-1, j-1] + (match if a[i-1] == b[j-1] else mismatch):
            top.append(a[i-1]); bottom.append(b[j-1]); i -= 1; j -= 1
        elif i and value == h[i-1, j] + gap:
            top.append(a[i-1]); bottom.append('-'); i -= 1
        else:
            top.append('-'); bottom.append(b[j-1]); j -= 1
    return h, int(h[end]), ''.join(top[::-1]), ''.join(bottom[::-1]), (i, j), end


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('file', nargs='?')
    parser.add_argument('window', nargs='?', type=int, default=30)
    parser.add_argument('--no-show', action='store_true')
    args = parser.parse_args()
    dna = load_dna(args.file)
    print('EXERCISE 1: DNA PATTERN')
    gc, ic = pattern_values(dna)
    print(f'Length: {len(dna)} | GC: {gc:.2f}% | Kappa IC: {ic:.2f}%')
    points = scan_pattern(dna, args.window)
    print('Position      GC%       IC%')
    for i, (gc, ic) in enumerate(points, 1):
        print(f'{i:8d} {gc:9.2f} {ic:9.2f}')
    center = draw_pattern(points, not args.no_show)
    print(f'Center of weight: ({center[0]:.2f}, {center[1]:.2f})')
    print('\nEXERCISE 2: SMITH-WATERMAN')
    h, score, a, b, start, end = local_alignment(FIRST, SECOND)
    print('        ' + ''.join(f'{x:4}' for x in SECOND))
    for label, row in zip(' ' + FIRST, h):
        print(f'{label:>3} ' + ''.join(f'{v:4}' for v in row))
    print('Best score:', score, 'at cell', end)
    if score:
        print(f'S1: {start[0]+1}–{end[0]}, S2: {start[1]+1}–{end[1]}')
        print(a)
        print(''.join('|' if x == y else ' ' if '-' in (x,y) else '.' for x,y in zip(a,b)))
        print(b)
    else:
        print('No positive-scoring alignment.')


if __name__ == '__main__':
    main()
